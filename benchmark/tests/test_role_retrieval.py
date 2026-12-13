import csv
import io
import json
import sys
import unittest
from contextlib import redirect_stdout
from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
from zipfile import ZipFile

HAS_DEPS = all(find_spec(p) for p in ("rdkit", "numpy", "sklearn"))
if HAS_DEPS:
    from skills.amide_coupling import predict
    from skills.amide_coupling.role_retrieval import align_query_conditions, recipe, recipe_similarity, role_profiles

DIC = "CC(C)N=C=NC(C)C"
EDC = "CCN=C=NCCCN(C)C.Cl"
DMF = "CN(C)C=O"
BASE = "CCN(CC)CC"


def entry(p, amine, acid, cid, condition, y=40):
    return dict(case_id=f"{p}-{cid}", pair_id=p, amine_smiles=amine, acid_smiles=acid, condition_id=cid,
                condition_smiles=condition, yield_pct=y, source_indices=p)


@unittest.skipUnless(HAS_DEPS, "Role retrieval requires the pinned Skill dependencies")
class RoleRetrievalTests(unittest.TestCase):
    def test_fragment_order_salts_roles_and_unsupported_chemistry(self):
        di = recipe(f"{DIC}.{BASE}.{DMF}")
        self.assertEqual(di, recipe(f"{DMF}.{DIC}.{BASE}"))
        self.assertEqual(recipe(f"{EDC}.{BASE}.{DMF}").family, "carbodiimide")
        hatu = recipe("CN(C)C(On1nnc2cccnc21)=[N+](C)C.F[P-](F)(F)(F)(F)F." + DMF)
        self.assertEqual(hatu.family, "amidinium")
        self.assertIn("azabenzotriazole", hatu.carriers)
        self.assertGreater(recipe_similarity(recipe(EDC + ".On1nnc2cccnc21." + DMF), hatu), 0)
        self.assertEqual(recipe_similarity(di, hatu), 0)
        self.assertFalse(recipe(f"{DIC}.{EDC}.{DMF}").supported)
        self.assertFalse(recipe(f"{DIC}.C#C.{DMF}").supported)

    def test_identity_alignment_and_alias_expansion(self):
        train = entry("t", "CCN", "CC(=O)O", "known", DIC + "." + DMF)
        native = entry("q", "CN", "CCC(=O)O", "known", DIC + "." + DMF)
        alias = dict(native, case_id="second", condition_id="alternative", condition_smiles=DMF + "." + DIC)
        query, aliases = align_query_conditions({"t": [train]}, {"q": [native, alias]})
        self.assertEqual(query["q"], [native])
        self.assertEqual(aliases, {"q-known": "q-known", "second": "q-known"})
        with self.assertRaisesRegex(ValueError, "different formulations"):
            align_query_conditions({"t": [train]}, {"q": [dict(native, condition_smiles=EDC + "." + DMF)]})

    def test_measurements_from_distinct_training_pairs_and_salt_leakage(self):
        train = {}
        for i, (amine, acid) in enumerate([("CCN", "CC(=O)O"), ("CCCN", "CCC(=O)O"),
                                            ("CC(C)N", "CCCC(=O)O"), ("CCCCN", "CC(C)C(=O)O"),
                                            ("C[NH3+].[Cl-]", "CCCCC(=O)O")]):
            p = "t" + str(i)
            train[p] = [entry(p, amine, acid, "a", DIC + "." + DMF, 10 + i),
                        entry(p, amine, acid, "b", DIC + "." + BASE + "." + DMF, 60 + i)]
        q = {"q": [entry("q", "CN", "O=C(O)c1ccccc1", c, s, 9999) for c, s in [
            ("new", EDC + "." + BASE + "." + DMF), ("a", DIC + "." + DMF), ("unknown", "C#C." + DMF)]]}
        sites = {"amine": {}, "acid": {}}
        for rows in (train | q).values():
            sites["amine"][rows[0]["amine_smiles"]] = {"nucleophilicity": 60, "steric_shielding": 20}
            sites["acid"][rows[0]["acid_smiles"]] = {"acyl_electrophilicity": 60, "steric_shielding": 20}
        before = {r["case_id"]: 50 for r in q["q"]}
        def run():
            return role_profiles(predict.HistoricalData(train, q), sites, before, evidence=True)
        after, audit = run()
        refs = audit["q-new"]["precedents"]
        self.assertEqual(len({r["pair_id"] for r in refs}), 3)
        self.assertNotIn("t4", {r["pair_id"] for r in refs})
        self.assertEqual(after["q-a"], 50)
        self.assertEqual(after["q-unknown"], 50)
        self.assertEqual(audit["q-unknown"]["status"], "unclassified_recipe")
        self.assertNotEqual(before["q-new"], after["q-new"])
        for rows in train.values():
            for row in rows:
                row["yield_pct"] = 1
        q["q"][0]["yield_pct"] = -9999
        second, new_audit = run()
        self.assertEqual([r["case_id"] for r in refs], [r["case_id"] for r in new_audit["q-new"]["precedents"]])
        self.assertLess(second["q-new"], after["q-new"])

    def test_new_input_cli_uses_role_evidence_and_preserves_known_predictions(self):
        inputs = [entry("q", "CN", "O=C(O)c1ccccc1", c, s) for c, s in
                  [("a", DIC + "." + DMF), ("new", EDC + "." + DMF)]]
        training = [entry(p, a, b, c, act + "." + DMF, y) for p, a, b, y in
                    [("t1", "CCN", "CC(=O)O", 10), ("t2", "CCCN", "CCC(=O)O", 65),
                     ("t3", "CC(C)N", "CCCC(=O)O", 35)] for c, act in [("a", DIC), ("b", DIC + "." + BASE)]]

        def structures_only(train, query, *unused):
            sites = {role: {rows[0][role + "_smiles"]: dict.fromkeys(fields, 50)
                            for rows in (train | query).values()} for role, fields in predict.astra.PROPERTIES.items()}
            return sites, {r["case_id"]: 45 for rows in query.values() for r in rows}

        with TemporaryDirectory() as tmp, patch.object(predict.astra, "estimate", structures_only), redirect_stdout(io.StringIO()):
            root = Path(tmp)
            for name, rows in (("train", training), ("inputs", inputs)):
                fields = list(rows[0]) if name == "train" else [k for k in rows[0] if k not in ("yield_pct", "source_indices")]
                with (root / name).open("w", newline="") as f:
                    writer = csv.DictWriter(f, fields, extrasaction="ignore")
                    writer.writeheader()
                    writer.writerows(rows)
            args = ["predict", "--train", str(root / "train"), "--inputs", str(root / "inputs")]
            for label, extra in [("default", ["--role-evidence", str(root / "evidence")]), ("old", ["--retrieval", "exact"])]:
                with patch.object(sys, "argv", args + ["--output", str(root / label)] + extra):
                    predict.main()
            records = json.loads((root / "evidence").read_text())
            self.assertEqual(records["q-new"]["precedent_count"], 3)
            self.assertEqual(records["q-a"]["status"], "known_recipe")
            def forecasts(name):
                return {r["case_id"]: float(r["predicted_yield_pct"]) for r in csv.DictReader((root / name).read_text().splitlines())}
            new, old = forecasts("default"), forecasts("old")
            self.assertEqual(new["q-a"], old["q-a"])
            self.assertNotEqual(new["q-new"], old["q-new"])


class ReleasedRoleStudyTests(unittest.TestCase):
    def test_released_forecasts_have_distinct_sources_and_complete_panels(self):
        report = Path(__file__).resolve().parents[2] / "reports/amide-role-retrieval"
        with ZipFile(report / "predictions.zip") as z:
            read = lambda name: list(csv.DictReader(io.StringIO(z.read(name).decode())))
            predictions, refs = read("predictions.csv"), read("precedents.csv")
            folds = json.loads(z.read("folds.json"))
        ids = {r["case_id"] for r in predictions}
        self.assertEqual(len(ids), sum(r["candidates"] for r in folds.values()))
        cells = {}
        for r in refs:
            self.assertNotIn(r["source_case_id"], ids)
            cells.setdefault(r["case_id"], []).append(r["source_case_id"].split("-")[0])
        for r in predictions:
            pairs = cells.get(r["case_id"], [])
            self.assertEqual(len(set(pairs)), len(pairs))
            self.assertEqual(len(pairs), int(r["precedent_count"]))
            if not pairs:
                self.assertEqual(r["role"], r["frozen"])

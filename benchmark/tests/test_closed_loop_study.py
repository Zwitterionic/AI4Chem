import csv
import hashlib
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

from benchmark import __main__ as cli
from benchmark.closed_loop_next import ARCHIVE, next_condition
from benchmark.dataset import load_dataset
from data.download import DESTINATION


class NextStepTests(unittest.TestCase):
    def test_cli_needs_only_supplied_files_and_respects_budget(self):
        with TemporaryDirectory() as td:
            root = Path(td)
            candidates = root / "candidates.csv"
            observed = root / "observations.csv"
            candidates.write_text("condition_id,predicted_yield_pct\nb,55\na,55\nc,12\nd,8\n")
            observed.write_text("condition_id,yield_pct\na,10\n")
            args = ["benchmark", "--data", "unused", "closed-loop-next", "--candidates", str(candidates),
                    "--observations", str(observed)]
            out = io.StringIO()
            with patch.object(sys, "argv", args), patch.object(cli, "load_dataset", side_effect=AssertionError), redirect_stdout(out):
                cli.main()
            self.assertEqual(json.loads(out.getvalue())["next_condition_id"], "b")
            observed.write_text("condition_id,yield_pct\na,10\nb,15\nc,0\n")
            self.assertEqual(next_condition(candidates, observed, "fixed")["status"], "complete")
            self.assertEqual(next_condition(candidates, observed, "fixed", 5)["next_condition_id"], "d")
            for budget in (0, 2, 6):
                with self.subTest(budget=budget), self.assertRaises(ValueError):
                    next_condition(candidates, observed, "fixed", budget)
            with observed.open("a") as f:
                f.write("d,3\n")
            self.assertEqual(next_condition(candidates, observed, "fixed", 5)["status"], "complete")
            for bad in ("a,10\na,11", "z,10", "a,nan", "a,-3"):
                with self.subTest(bad=bad):
                    observed.write_text("condition_id,yield_pct\n" + bad + "\n")
                    with self.assertRaises(ValueError):
                        next_condition(candidates, observed, "fixed")

    @unittest.skipUnless(find_spec("numpy"), "GP recommendation requires NumPy")
    def test_live_gp_uses_only_the_train_bank_and_matches_replay(self):
        with ZipFile(ARCHIVE) as z:
            rows = list(csv.DictReader(io.StringIO(z.read("validation/trajectories.csv").decode())))
        with (ARCHIVE.parents[2] / "astra-amide-v2/validation.csv").open() as f:
            frozen = list(csv.DictReader(f))
        pair = rows[0]["pair_id"]
        with TemporaryDirectory() as td:
            candidates, observed = (Path(td) / n for n in ("c.csv", "o.csv"))
            candidates.write_text("condition_id,predicted_yield_pct\n" + "".join(
                r["case_id"].split("-")[1] + "," + r["predicted_yield_pct"] + "\n"
                for r in frozen if r["case_id"].split("-")[0] == pair))
            original_read = ZipFile.read

            def train_only(z, name, *args):
                self.assertIn(name, ("training-residuals.csv", "model.json"))
                return original_read(z, name, *args)

            for method in ("gp_ei", "gp_mean"):
                observed.write_text("condition_id,yield_pct\n")
                with patch.object(ZipFile, "read", train_only):
                    for row in [r for r in rows if r["pair_id"] == pair and r["strategy"] == method]:
                        decision = next_condition(candidates, observed, method, 5)
                        self.assertEqual(decision["next_condition_id"], row["condition_id"])
                        with observed.open("a") as f:
                            f.write(row["condition_id"] + "," + row["revealed_yield_pct"] + "\n")
                    self.assertIsNone(next_condition(candidates, observed, method, 5)["next_condition_id"])


@unittest.skipUnless(find_spec("numpy") and DESTINATION.is_file(), "需 NumPy 和固定版本的原始数据")
class PublishedStudyTests(unittest.TestCase):
    def test_reproduction_and_calibration_exclusions(self):
        from benchmark.closed_loop_study import run_study
        ds = load_dataset(DESTINATION)
        with TemporaryDirectory() as td:
            path = Path(td) / "rerun.zip"
            run_study(ds, path)
            with ZipFile(path) as current, ZipFile(ARCHIVE) as published:
                info = json.loads(current.read("run.json"))
                self.assertEqual(info["selected_shrinkage"], 0.1)
                self.assertEqual(info["retained_policy"], "fixed")
                reference = json.loads(published.read("run.json"))
                self.assertEqual(set(current.namelist()), set(published.namelist()))
                for name, digest in reference["sha256"].items():
                    self.assertEqual(hashlib.sha256(published.read(name)).hexdigest(), digest)
                for name in ("protocol.json", "calibration.csv", "training-residuals.csv", "model.json"):
                    self.assertEqual(current.read(name), published.read(name))
                cv = list(csv.DictReader(io.StringIO(current.read("calibration.csv").decode())))
                ids = {r["pair_id"] for r in cv}
                identity = {r.pair_id: {r.amine_smiles, r.acid_smiles} for r in ds.splits["train"] if r.pair_id in ids}
                self.assertEqual((len(ids), len(cv)), (57, 171))
                for r in cv:
                    self.assertEqual(int(r["training_pairs"]), sum(identity[r["pair_id"]].isdisjoint(m) for m in identity.values()))
                for cohort, n in (("validation", 17), ("test", 39), ("cross", 52)):
                    self.assertEqual(info["cohorts"][cohort]["pairs"], n)
                    self.assertEqual(current.read(cohort + "/trajectories.csv"), published.read(cohort + "/trajectories.csv"))
                    locked = reference["primary_comparison"][cohort]
                    for key in ("delta_pp", "low95_pp", "high95_pp"):
                        self.assertAlmostEqual(info["primary_comparison"][cohort][key], locked[key], places=8)

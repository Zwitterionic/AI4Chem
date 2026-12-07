"""Retrieve measured amide-coupling precedents for unseen formulations from the supplied training rows."""

from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache
from statistics import fmean

from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.MolStandardize import rdMolStandardize


def canonical(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid condition component SMILES: {smiles}")
    return Chem.MolToSmiles(mol)


@lru_cache(None)
def substrate_identity(smiles):
    return Chem.MolToInchiKey(rdMolStandardize.ChargeParent(Chem.MolFromSmiles(smiles)))


def component_classes(groups):
    return {canonical(s): group for group, molecules in groups.items() for s in molecules}


SOLVENTS = component_classes({
    "polar amide": ["CN(C)C=O", "CC(=O)N(C)C", "CN1CCCC1=O"],
    "ether": ["C1CCOC1", "CC1CCCO1", "C1COCCO1", "CCOCC"],
    "nitrile": ["CC#N"], "ester": ["CCOC(=O)C", "CC(C)OC(=O)C"],
    "sulfoxide": ["CS(C)=O"], "halogenated": ["ClCCl", "ClCCCl"],
    "aromatic": ["Cc1ccccc1"], "alcohol": ["CO", "CCO", "CC(C)O"], "water": ["O"],
})
BASES = component_classes({
    "hindered tertiary amine": ["CCN(C(C)C)C(C)C", "CN1C(C)(C)CCCC1(C)C"],
    "tertiary amine": ["CCN(CC)CC", "CN1CCOCC1", "CN1CCN(C)CC1"],
    "nucleophilic heteroaromatic": ["Cn1ccnc1", "CN(C)c1ccncc1"],
    "pyridine": ["n1ccccc1", "Cc1cccc(C)n1"],
    "amidine/guanidine": ["C1CCC2=NCCCN2CC1", "CN(C)C(=NC(C)(C)C)N(C)C"],
})
ADDITIVES = component_classes({
    "benzotriazole": ["On1nnc2ccccc21", "On1nnc2ccc(Cl)cc21"],
    "azabenzotriazole": ["On1nnc2cccnc21"],
    "N-hydroxyimide": ["O=C1CCC(=O)N1O", "O=C1c2ccccc2C(=O)N1O"],
    "oxime": ["CCOC(=O)C(C#N)=NO", "Cn1c(O)c(N=O)c(=O)n(C)c1=O"],
    "activated phenol": ["Oc1c(F)c(F)c(F)c(F)c1F", "[O-]c1cc(Cl)c(Cl)cc1Cl"],
})
SPECTATORS = {canonical(s) for s in ("Cl", "[Cl-]", "[Br-]", "[Na+]", "[K+]",
                                     "F[P-](F)(F)(F)(F)F", "F[B-](F)(F)F")}

# Active reagent cores. Counterions are removed from this classification only.
ACTIVATORS = [(name, Chem.MolFromSmarts(smarts)) for name, smarts in (
    ("carbodiimide", "N=C=N"),
    ("amidinium", "[N]-[C;X3](=[N+])"),
    ("amidinium", "[N]-[C;X3](=[O+,Cl+])-[N]"),
    ("phosphorus", "[P+](-N)(-N)-N"),
    ("phosphorus", "P(=O)~[Cl,Br,O]"),
    ("triazine", "n1cncnc1"),
    ("carbonyl diimidazole", "O=C(n1ccnc1)n1ccnc1"),
    ("mixed anhydride", "O=C(Cl)O"),
    ("mixed anhydride", "O=C(O)N1c2ccccc2C=CC1O"),
)]
CARRIERS = [(name, Chem.MolFromSmarts(smarts)) for name, smarts in (
    ("benzotriazole", "n1nnc2ccccc21"),
    ("azabenzotriazole", "n1nnc2cccnc21"),
    ("oxime", "C=N-O"),
    ("N-hydroxyimide", "O~N(-C(=O))-C(=O)"),
    ("activated phenol", "O-c1c(F)c(F)c(F)c(F)c1F"),
    ("electrophilic halide", "[C,P;!a]~[F,Cl,Br]"),
)]
FINGERPRINT = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=512)
SITE_FIELDS = {"amine": ("nucleophilicity", "steric_shielding"),
               "acid": ("acyl_electrophilicity", "steric_shielding")}


@dataclass(frozen=True)
class Recipe:
    fragments: tuple
    activators: tuple
    families: frozenset
    carriers: frozenset
    bases: frozenset
    solvents: frozenset
    unknown: frozenset

    @property
    def family(self):
        return next(iter(self.families)) if len(self.activators) == 1 else None

    @property
    def supported(self):
        return bool(self.family and not self.unknown)


@lru_cache(None)
def recipe(smiles):
    fragments = tuple(sorted(canonical(s) for s in smiles.split(".") if s))
    if not fragments:
        raise ValueError("A reaction condition needs at least one component")
    activators, families, carriers, bases, solvents, unknown = [], set(), set(), set(), set(), set()
    for s in fragments:
        if s in BASES:
            bases.add(s)
        elif s in SOLVENTS:
            solvents.add(s)
        elif s in ADDITIVES:
            carriers.add(ADDITIVES[s])
        elif s not in SPECTATORS:
            mol = Chem.MolFromSmiles(s)
            family = next((name for name, pattern in ACTIVATORS if mol.HasSubstructMatch(pattern)), None)
            if family:
                activators.append(s)
                families.add(family)
                carriers.update(name for name, pattern in CARRIERS if mol.HasSubstructMatch(pattern))
            else:
                unknown.add(s)
    return Recipe(fragments, tuple(activators), frozenset(families), frozenset(carriers),
                  frozenset(bases), frozenset(solvents), frozenset(unknown))


def overlap(a, b):
    return len(a & b) / len(a | b) if a or b else 0.0


@lru_cache(None)
def fingerprint(s):
    return FINGERPRINT.GetFingerprint(Chem.MolFromSmiles(s))


def component_match(a, b, classes):
    identity = overlap(a, b)
    group = overlap({classes[s] for s in a}, {classes[s] for s in b})
    return (identity + group) / 2


@lru_cache(maxsize=32768)
def recipe_similarity(q, r):
    if not q.supported or not r.supported:
        return 0.0
    shared_carriers = overlap(q.carriers, r.carriers)
    if q.family != r.family and not shared_carriers:
        return 0.0
    act = DataStructs.TanimotoSimilarity(fingerprint(q.activators[0]), fingerprint(r.activators[0]))
    activation = (float(q.family == r.family) + act) / 2
    return (.45 * activation + .20 * shared_carriers + .20 * component_match(q.bases, r.bases, BASES)
            + .15 * component_match(q.solvents, r.solvents, SOLVENTS))


def description(r):
    return {"activation_family": r.family, "activators": list(r.activators), "transfer_motifs": sorted(r.carriers),
            "bases": {s: BASES[s] for s in sorted(r.bases)}, "solvents": {s: SOLVENTS[s] for s in sorted(r.solvents)},
            "unassigned": sorted(r.unknown)}


def role_profiles(history, sites, frozen_profiles, *, evidence=False):
    """Update only unsupported exact-condition profiles; choose references without looking at their yields."""
    recipes, training_recipes = {}, {}
    for groups in (history.training, history.query):
        for rows in groups.values():
            for row in rows:
                cid = row["condition_id"]
                r = recipe(row["condition_smiles"])
                if cid in recipes and recipes[cid].fragments != r.fragments:
                    raise ValueError(f"Condition ID {cid} denotes different formulations")
                recipes[cid] = r
                if groups is history.training:
                    training_recipes[cid] = r
    result, audit = dict(frozen_profiles), {}
    known = {r.fragments for r in training_recipes.values()}
    for pair, rows in history.query.items():
        pool = defaultdict(list)
        q = rows[0]
        query_mols = {substrate_identity(q[role + "_smiles"]) for role in SITE_FIELDS}
        ranked = []
        for train_pair, train in history.training.items():
            ref = train[0]
            reference_mols = {substrate_identity(ref[role + "_smiles"]) for role in SITE_FIELDS}
            if not query_mols.isdisjoint(reference_mols):
                continue
            whole, differences = [], {}
            for role, fields in SITE_FIELDS.items():
                a, b = q[role + "_smiles"], ref[role + "_smiles"]
                whole.append(DataStructs.TanimotoSimilarity(history.fingerprints[a], history.fingerprints[b]))
                for field in fields:
                    differences[f"{role}_{field}"] = abs(sites[role][a][field] - sites[role][b][field])
            substrate = (fmean(whole) + 1 - fmean(differences.values()) / 100) / 2
            ranked.append((substrate, train_pair, differences))
        for substrate, train_pair, differences in sorted(ranked, key=lambda x: (-x[0], x[1])):
            for ref in history.training[train_pair]:
                bucket = pool[ref["condition_id"]]
                if len(bucket) < 3:
                    bucket.append((substrate, ref, differences))
        for row in rows:
            cid, case = row["condition_id"], row["case_id"]
            target = recipes[cid]
            matches = []
            if cid in training_recipes:
                status = "known_recipe"
            elif target.fragments in known:
                status = "same_recipe_other_id"
            elif target.supported:
                status = "role_analogue"
            else:
                status = "unclassified_recipe"
            if status in ("role_analogue", "same_recipe_other_id"):
                for ref_id, entries in pool.items():
                    reference = training_recipes[ref_id]
                    if status == "same_recipe_other_id":
                        score = float(reference.fragments == target.fragments)
                    else:
                        score = recipe_similarity(target, reference)
                    if score > 0:
                        matches.extend((score * s, ref, score, s, diff) for s, ref, diff in entries if s > 0)
            chosen = {}
            for item in sorted(matches, key=lambda v: (-v[0], v[1]["pair_id"], v[1]["condition_id"])):
                chosen.setdefault(item[1]["pair_id"], item)
                if len(chosen) == 3:
                    break
            refs = list(chosen.values())
            if refs:
                support = refs[0][0]
                average = sum(w * float(ref["yield_pct"]) for w, ref, *_ in refs) / sum(v[0] for v in refs)
                result[case] += support * (average - result[case])
            elif status in ("role_analogue", "same_recipe_other_id"):
                status = "no_eligible_precedent"
            if evidence:
                records = []
                for w, ref, score, substrate, diff in refs:
                    other = training_recipes[ref["condition_id"]]
                    records.append({"case_id": ref["case_id"], "pair_id": ref["pair_id"], "condition_id": ref["condition_id"],
                                    "source_indices": ref["source_indices"], "yield_pct": float(ref["yield_pct"]),
                                    "condition_smiles": ref["condition_smiles"], "recipe": description(other),
                                    "shared_transfer_motifs": sorted(target.carriers & other.carriers),
                                    "same_activation_family": bool(target.family and target.family == other.family),
                                    "base_match": component_match(target.bases, other.bases, BASES),
                                    "solvent_match": component_match(target.solvents, other.solvents, SOLVENTS),
                                    "recipe_similarity": score, "site_absolute_differences": diff,
                                    "substrate_similarity": substrate, "joint_similarity": w})
                audit[case] = {"status": status, "query": description(target), "profile_weight_from_precedents": refs[0][0] if refs else 0.0,
                               "precedent_count": len(records), "precedents": records}
    return result, audit

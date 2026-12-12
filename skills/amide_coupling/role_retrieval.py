"""Retrieve measured amide-coupling precedents for unseen formulations from the supplied training rows."""

from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache
from statistics import fmean
from typing import NamedTuple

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
            "free_additives": {s: ADDITIVES[s] for s in r.fragments if s in ADDITIVES},
            "bases": {s: BASES[s] for s in sorted(r.bases)}, "solvents": {s: SOLVENTS[s] for s in sorted(r.solvents)},
            "unassigned": sorted(r.unknown)}


def align_query_conditions(training, query):
    """Resolve equivalent mixture IDs before retrieval, retaining every input case for output."""
    by_id, by_mixture = {}, {}
    for rows in (*training.values(), *query.values()):
        for row in rows:
            cid, smiles = row["condition_id"], row["condition_smiles"]
            fragments = recipe(smiles).fragments
            if cid in by_id and by_id[cid] != fragments:
                raise ValueError(f"Condition ID {cid} denotes different formulations")
            by_id[cid] = fragments
            by_mixture.setdefault(fragments, (cid, smiles))
    aligned, aliases = {}, {}
    for pair, rows in query.items():
        unique = {}
        for row in rows:
            cid, smiles = by_mixture[by_id[row["condition_id"]]]
            representative = unique.setdefault(cid, dict(row, condition_id=cid, condition_smiles=smiles))
            aliases[row["case_id"]] = representative["case_id"]
        aligned[pair] = [unique[c] for c in sorted(unique)]
    return aligned, aliases


class Precedent(NamedTuple):
    joint: float
    row: dict
    recipe_score: float
    substrate_score: float
    differences: dict


def pair_identity(row):
    return tuple(substrate_identity(row[role + "_smiles"]) for role in SITE_FIELDS)


def substrate_neighbors(history, query, sites):
    target = set(pair_identity(query))
    ranked = []
    for pair, rows in history.training.items():
        ref = rows[0]
        identity = pair_identity(ref)
        if not target.isdisjoint(identity):
            continue
        whole, differences = [], {}
        for role, fields in SITE_FIELDS.items():
            a, b = query[role + "_smiles"], ref[role + "_smiles"]
            whole.append(DataStructs.TanimotoSimilarity(history.fingerprints[a], history.fingerprints[b]))
            for field in fields:
                differences[f"{role}_{field}"] = abs(sites[role][a][field] - sites[role][b][field])
        similarity = (fmean(whole) + 1 - fmean(differences.values()) / 100) / 2
        ranked.append((similarity, pair, identity, differences))
    pool = defaultdict(dict)
    for similarity, pair, identity, differences in sorted(ranked, key=lambda x: (-x[0], x[1])):
        for ref in history.training[pair]:
            bucket = pool[ref["condition_id"]]
            # A fourth distinct pair in the same recipe cannot enter the global best three.
            if len(bucket) < 3:
                bucket.setdefault(identity, (similarity, ref, differences))
    return pool


def select_precedents(cid, target, training_recipes, known, pool):
    if cid in training_recipes:
        return "known_recipe", []
    exact = target.fragments in known
    if not (exact or target.supported):
        return "unclassified_recipe", []
    matches = []
    for ref_id, entries in pool.items():
        other = training_recipes[ref_id]
        score = float(other.fragments == target.fragments) if exact else recipe_similarity(target, other)
        if score > 0:
            for similarity, ref, differences in entries.values():
                if similarity > 0:
                    matches.append(Precedent(score * similarity, ref, score, similarity, differences))
    chosen = {}
    for match in sorted(matches, key=lambda m: (-m.joint, m.row["pair_id"], m.row["condition_id"])):
        chosen.setdefault(pair_identity(match.row), match)
        if len(chosen) == 3:
            break
    if not chosen:
        return "no_eligible_precedent", []
    return "same_recipe_other_id" if exact else "role_analogue", list(chosen.values())


def evidence_record(match, target, other):
    ref = match.row
    return {"case_id": ref["case_id"], "pair_id": ref["pair_id"], "condition_id": ref["condition_id"],
            "amine_smiles": ref["amine_smiles"], "acid_smiles": ref["acid_smiles"],
            "source_indices": ref["source_indices"], "yield_pct": float(ref["yield_pct"]),
            "condition_smiles": ref["condition_smiles"], "recipe": description(other),
            "shared_transfer_motifs": sorted(target.carriers & other.carriers),
            "same_activation_family": bool(target.family and target.family == other.family),
            "base_match": component_match(target.bases, other.bases, BASES),
            "solvent_match": component_match(target.solvents, other.solvents, SOLVENTS),
            "recipe_similarity": match.recipe_score, "site_absolute_differences": match.differences,
            "substrate_similarity": match.substrate_score, "joint_similarity": match.joint}


def role_profiles(history, sites, frozen_profiles, *, evidence=False):
    """Update only unseen formulation profiles using measurements from eligible training substrates."""
    recipes = {}
    training_recipes = {row["condition_id"]: recipe(row["condition_smiles"])
                        for rows in history.training.values() for row in rows}
    for rows in (*history.training.values(), *history.query.values()):
        for row in rows:
            cid, current = row["condition_id"], recipe(row["condition_smiles"])
            if cid in recipes and recipes[cid].fragments != current.fragments:
                raise ValueError(f"Condition ID {cid} denotes different formulations")
            recipes[cid] = current
    known = {r.fragments for r in training_recipes.values()}
    result, audit = dict(frozen_profiles), {}
    for rows in history.query.values():
        novel = any(r["condition_id"] not in training_recipes for r in rows)
        pool = substrate_neighbors(history, rows[0], sites) if novel else {}
        for row in rows:
            cid, case = row["condition_id"], row["case_id"]
            target = recipes[cid]
            status, refs = select_precedents(cid, target, training_recipes, known, pool)
            weight = refs[0].joint if refs else 0.0
            if refs:
                average = sum(m.joint * float(m.row["yield_pct"]) for m in refs) / sum(m.joint for m in refs)
                result[case] += weight * (average - result[case])
            if evidence:
                records = [evidence_record(m, target, training_recipes[m.row["condition_id"]]) for m in refs]
                audit[case] = {"status": status, "query": description(target),
                               "profile_weight_from_precedents": weight, "precedent_count": len(refs),
                               "precedents": records}
    return result, audit

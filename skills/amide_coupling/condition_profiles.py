"""Predict condition-dependent amide yields from substrate and reaction-site features."""

from __future__ import annotations

from itertools import product

import numpy as np
from scipy.linalg import solve
from scipy.special import expit, logit
from rdkit import Chem, DataStructs
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdFingerprintGenerator, rdMolDescriptors, rdPartialCharges


ROLES = ("amine", "acid")
ACID_GROUP = Chem.MolFromSmarts("[CX3](=[OX1])[OX2H1,OX1-]")
MORGAN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024, includeChirality=True)
ROOTED = rdFingerprintGenerator.GetMorganGenerator(radius=3, fpSize=1024, includeChirality=True)
FUNCTIONAL = rdFingerprintGenerator.GetMorganGenerator(
    radius=3, fpSize=1024, atomInvariantsGenerator=rdFingerprintGenerator.GetMorganFeatureAtomInvGen()
)
KERNELS = ("morgan", "site", "astra_site", "astra_properties")
TRANSFORMS = ("raw", "arcsine", "logit")
RIDGES = (0.12, 0.6, 2.5)
ROLE_WEIGHTS = {"balanced": (0.30, 0.30, 0.40), "amine": (0.55, 0.15, 0.30)}


def amide_like_neighbor(atom):
    return atom.GetAtomicNum() in (6, 15, 16) and any(
        bond.GetBondTypeAsDouble() == 2 and bond.GetOtherAtom(atom).GetSymbol() == "O" for bond in atom.GetBonds()
    )


def reactive_atom(molecule, role):
    if role == "acid":
        matches = molecule.GetSubstructMatches(ACID_GROUP)
        if matches:
            return molecule.GetAtomWithIdx(matches[0][0])
        raise ValueError(f"No carboxylic acid group in {Chem.MolToSmiles(molecule)}")
    candidates = [atom for atom in molecule.GetAtoms() if atom.GetSymbol() == "N" and atom.GetTotalNumHs() > 0]
    if not candidates:
        raise ValueError(f"No N-H amine site in {Chem.MolToSmiles(molecule)}")
    return min(candidates, key=lambda atom: (atom.GetIsAromatic(), any(amide_like_neighbor(n) for n in atom.GetNeighbors()),
                                            any(n.GetIsAromatic() for n in atom.GetNeighbors()), -atom.GetTotalNumHs(), atom.GetIdx()))


def characterize(smiles, role):
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None:
        raise ValueError(f"Unparseable SMILES: {smiles}")
    center = reactive_atom(molecule, role)
    root = center.GetIdx()
    attached = [n for n in center.GetNeighbors() if role == "amine" or n.GetSymbol() != "O"]
    aromatic = [n for n in attached if n.GetIsAromatic()]
    ortho = [n for ipso in aromatic for n in ipso.GetNeighbors() if n.GetIsAromatic() and n.GetIdx() != root]
    crowding = sum(n.GetDegree() >= 3 for n in ortho)
    hetero_ortho = sum(n.GetSymbol() != "C" for n in ortho)
    acylated = any(amide_like_neighbor(n) for n in attached)
    max_degree = max((n.GetDegree() for n in attached), default=0)
    classes = [bool(aromatic), center.GetTotalNumHs(), center.IsInRing(), min(crowding, 2),
               min(hetero_ortho, 1), max_degree, acylated]
    rdPartialCharges.ComputeGasteigerCharges(molecule)
    charges = np.nan_to_num(np.array([atom.GetDoubleProp('_GasteigerCharge') for atom in molecule.GetAtoms()]),
                            nan=0.0, posinf=0.0, neginf=0.0)
    distances = Chem.GetDistanceMatrix(molecule)[root]
    local = [*classes, center.GetDegree(), charges[root], sum(n.GetTotalNumHs() for n in attached)]
    for distance in (1, 2, 3):
        indices = np.flatnonzero(distances == distance)
        atoms = [molecule.GetAtomWithIdx(int(i)) for i in indices]
        local.extend([len(atoms), sum(a.GetAtomicNum() not in (1, 6) for a in atoms),
                      sum(a.GetIsAromatic() for a in atoms), sum(a.GetDegree() > 2 for a in atoms),
                      charges[indices].mean() if atoms else 0.0])
    descriptors = [Descriptors.MolWt(molecule), Crippen.MolLogP(molecule), rdMolDescriptors.CalcTPSA(molecule),
                   Lipinski.NumHAcceptors(molecule), Lipinski.NumHDonors(molecule), Lipinski.NumRotatableBonds(molecule),
                   rdMolDescriptors.CalcFractionCSP3(molecule), rdMolDescriptors.CalcNumAromaticRings(molecule),
                   rdMolDescriptors.CalcNumAliphaticRings(molecule), molecule.GetNumHeavyAtoms()]
    return (MORGAN.GetFingerprint(molecule), ROOTED.GetFingerprint(molecule, fromAtoms=[root]),
            FUNCTIONAL.GetFingerprint(molecule, fromAtoms=[root]), classes, local, descriptors)


def similarity_table(fingerprints):
    return np.array([DataStructs.BulkTanimotoSimilarity(fp, fingerprints) for fp in fingerprints])


def rbf(table, training, *, width=1.0):
    scale = np.maximum(np.std(table[training], axis=0), 1e-5)
    scaled = np.clip((table - table[training].mean(axis=0)) / scale, -4, 4)
    diff = scaled[:, None, :] - scaled[None, :, :]
    return np.exp(-(diff * diff).mean(axis=2) / (2 * width * width))


class Molecules:
    def __init__(self, groups, site_estimates):
        self.roles = {}
        for role in ROLES:
            smiles = sorted({rows[0][role + "_smiles"] for rows in groups.values()})
            encoded = [characterize(s, role) for s in smiles]
            whole, rooted, functional, classes, local, descriptors = zip(*encoded)
            categories = np.asarray(classes, dtype=float)
            category_kernel = np.mean(categories[:, None, :] == categories[None, :, :], axis=2)
            keys = sorted(next(iter(site_estimates[role].values())).keys())
            prior = np.array([[site_estimates[role][s][k] for k in keys] for s in smiles], dtype=float)
            self.roles[role] = {
                "index": {s: i for i, s in enumerate(smiles)}, "whole": similarity_table(whole),
                "root": similarity_table(rooted), "functional": similarity_table(functional), "classes": category_kernel,
                "local": np.asarray(local, dtype=float), "global": np.asarray(descriptors), "prior": prior,
            }

    def kernels(self, role, train_smiles):
        d = self.roles[role]
        idx = np.array(sorted({d["index"][s] for s in train_smiles}))
        site = (0.12 * d["whole"] + 0.18 * d["root"] + 0.12 * d["functional"] + 0.16 * d["classes"]
                + 0.32 * rbf(d["local"], idx, width=0.72) + 0.10 * rbf(d["global"], idx))
        electronic = rbf(d["prior"], idx, width=0.75)
        return {"morgan": d["whole"], "site": site, "astra_site": 0.5 * site + 0.5 * electronic,
                "astra_properties": 0.15 * site + 0.85 * electronic}


def transform(matrix, kind, inverse=False):
    if inverse:
        values = np.clip(matrix, 0.0, 1.0)
        if kind == "arcsine":
            return 100 * np.sin(values * np.pi / 2) ** 2
        if kind == "logit":
            return np.clip(102 * expit((2 * values - 1) * np.log(101)) - 1, 0, 100)
        return 100 * values
    if kind == "arcsine":
        return 2 / np.pi * np.arcsin(np.sqrt(matrix / 100))
    if kind == "logit":
        return (logit((matrix + 1) / 102) / np.log(101) + 1) / 2
    return matrix / 100


def complete_profiles(observed):
    present = np.isfinite(observed)
    means = np.nansum(observed, axis=0) / np.maximum(present.sum(axis=0), 1)
    filled = np.where(present, observed, means)
    rank = min(6, min(filled.shape))
    for _ in range(30):
        means = filled.mean(axis=0)
        u, singular, vt = np.linalg.svd(filled - means, full_matrices=False)
        low_rank = np.clip(means + (u[:, :rank] * np.maximum(singular[:rank] - 0.25, 0)) @ vt[:rank], 0, 1)
        updated = np.where(present, observed, low_rank)
        if np.abs(filled - updated).max() < 0.0003:
            filled = updated
            break
        filled = updated
    return 0.9 * filled + 0.1 * low_rank


class ProfileFit:
    def __init__(self, groups, fitting, query, molecules):
        self.fitting = list(fitting)
        self.query = list(query)
        self.groups = groups
        self.molecules = molecules
        self.conditions = sorted({row["condition_id"] for pair in fitting for row in groups[pair]})
        self.condition_index = {c: i for i, c in enumerate(self.conditions)}
        self.recipes = {row["condition_id"]: set(row["condition_smiles"].split(".")) for p in fitting for row in groups[p]}
        self.matrix = np.full((len(fitting), len(self.conditions)), np.nan)
        for i, pair in enumerate(fitting):
            for row in groups[pair]:
                self.matrix[i, self.condition_index[row["condition_id"]]] = float(row["yield_pct"])
        self.role_kernels = {}
        self.indices = {}
        for role in ROLES:
            names = [groups[p][0][role + "_smiles"] for p in self.fitting + self.query]
            self.role_kernels[role] = molecules.kernels(role, names[:len(fitting)])
            self.indices[role] = [molecules.roles[role]["index"][s] for s in names]
        self.case_ids = []
        self.pair_indices = []
        self.condition_indices = []
        self.unseen = {}
        for i, pair in enumerate(query):
            for row in groups[pair]:
                condition = row["condition_id"]
                self.case_ids.append(row["case_id"])
                self.pair_indices.append(i)
                self.condition_indices.append(self.condition_index.get(condition, 0))
                if condition not in self.condition_index:
                    fragments = set(row["condition_smiles"].split("."))
                    sim = np.array([len(self.recipes[c] & fragments) / len(self.recipes[c] | fragments) for c in self.conditions])
                    self.unseen[len(self.case_ids) - 1] = np.flatnonzero(sim == sim.max())

    def result(self, estimated):
        values = estimated[self.pair_indices, self.condition_indices].copy()
        for i, nearest in self.unseen.items():
            values[i] = estimated[self.pair_indices[i], nearest].mean()
        return values

    def predict(self, configs=None):
        selected = None if configs is None else set(configs)
        n = len(self.fitting)
        outputs = {}
        profiles = {kind: complete_profiles(transform(self.matrix, kind)) for kind in TRANSFORMS}
        for family, mix in product(KERNELS, ROLE_WEIGHTS):
            kernels = [self.role_kernels[r][family][np.ix_(self.indices[r], self.indices[r])] for r in ROLES]
            wa, wb, interaction = ROLE_WEIGHTS[mix]
            kernel = wa * kernels[0] + wb * kernels[1] + interaction * kernels[0] * kernels[1]
            for ridge in RIDGES:
                names = {kind: f"{family}_{mix}_{ridge}_{kind}" for kind in TRANSFORMS}
                kinds = [k for k in TRANSFORMS if selected is None or names[k] in selected]
                if not kinds:
                    continue
                columns = np.column_stack([np.ones(n)] + [profiles[k] for k in kinds])
                coeffs = solve(kernel[:n, :n] + ridge * np.eye(n), columns, assume_a="pos", check_finite=False)
                constant, weights = coeffs[:, :1], coeffs[:, 1:]
                bias = weights.sum(axis=0) / constant.sum()
                estimated = bias + kernel[n:, :n] @ (weights - constant * bias)
                for kind, part in zip(kinds, np.split(estimated, len(kinds), axis=1)):
                    outputs[names[kind]] = self.result(transform(part, kind, inverse=True))
        return outputs

    def boosted(self, configs=None):
        from lightgbm import LGBMRegressor

        fragments = {part: i for i, part in enumerate(sorted(set().union(*self.recipes.values())))}
        def features(pairs):
            vectors, weights = [], []
            for pair in pairs:
                rows = self.groups[pair]
                substrate = []
                for role in ROLES:
                    table = self.molecules.roles[role]
                    i = table["index"][rows[0][role + "_smiles"]]
                    substrate.extend(np.concatenate([table["local"][i], table["global"][i], table["prior"][i]]))
                for row in rows:
                    condition = np.zeros(len(self.conditions) + len(fragments))
                    code = self.condition_index.get(row["condition_id"])
                    if code is not None:
                        condition[code] = 1
                    for part in set(row["condition_smiles"].split(".")) & fragments.keys():
                        condition[len(self.conditions) + fragments[part]] = 1
                    vectors.append(np.concatenate([substrate, condition]))
                    weights.append(1 / len(rows))
            return np.asarray(vectors, dtype=np.float32), np.array(weights) / np.mean(weights)

        variants = {"boost_l1": ("raw", "regression_l1"), "boost_l2": ("raw", "regression"),
                    "boost_angle": ("arcsine", "regression")}
        names = [name for name in variants if configs is None or name in configs]
        if not names:
            return {}
        training, weights = features(self.fitting)
        query, _ = features(self.query)
        labels = np.array([float(row["yield_pct"]) for pair in self.fitting for row in self.groups[pair]])
        outputs = {}
        for name in names:
            kind, objective = variants[name]
            model = LGBMRegressor(objective=objective, n_estimators=220, learning_rate=0.055,
                                  max_depth=5, num_leaves=23, min_child_samples=35, reg_lambda=2.0,
                                  n_jobs=3, random_state=42, deterministic=True, force_col_wise=True, verbosity=-1)
            model.fit(training, transform(labels, kind), sample_weight=weights)
            outputs[name] = transform(model.booster_.predict(query, num_threads=3), kind, inverse=True)
        return outputs

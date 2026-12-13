"""Predict amide-coupling yields from Astra priors and experimental precedents, or replay a published run."""

import argparse
import csv
import gzip
import hashlib
import json
import tempfile
from collections import defaultdict
from pathlib import Path

import numpy as np
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator
from sklearn.ensemble import ExtraTreesRegressor
from sklearn.isotonic import IsotonicRegression
from threadpoolctl import threadpool_limits

from . import astra
from .blend import combine_yields
from .condition_profiles import Molecules, ProfileFit, ROLES


ROOT = Path(__file__).resolve().parents[2]
POLICY = json.loads(Path(__file__).with_name('policy.json').read_text())
ARCHIVE = ROOT / 'reports' / 'astra-amide-v2'
DATA = ROOT / 'benchmark' / 'runs' / 'amide-v1'


def load(path):
    with path.open(encoding='utf-8-sig', newline='') as handle:
        rows = list(csv.DictReader(handle))
    return rows, group_rows(rows, path)


def group_rows(rows, source):
    if not rows or len({r['case_id'] for r in rows}) != len(rows):
        raise ValueError(f'Empty file or duplicate case_id in {source}')
    groups = defaultdict(list)
    for row in rows:
        groups[row['pair_id']].append(row)
    ordered = {}
    for pair, records in sorted(groups.items()):
        if len({(r['amine_smiles'], r['acid_smiles']) for r in records}) != 1:
            raise ValueError(f'Ambiguous substrate pair {pair}')
        if len({r['condition_id'] for r in records}) != len(records):
            raise ValueError(f'Duplicate condition for {pair}')
        ordered[pair] = sorted(records, key=lambda r: r['condition_id'])
    return ordered


class HistoricalData:
    def __init__(self, training, query):
        if training.keys() & query.keys():
            raise ValueError('Train and query pair identifiers overlap')
        self.training = training
        self.query = query
        self.groups = training | query
        self.molecules = {}
        self.fingerprints = {}
        self.vectors = {}
        generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=512, includeChirality=True)
        for rows in self.groups.values():
            for role in ROLES:
                s = rows[0][role + '_smiles']
                if s in self.molecules:
                    continue
                mol = Chem.MolFromSmiles(s)
                if mol is None:
                    raise ValueError(f'Unparseable SMILES: {s}')
                self.molecules[s] = Chem.MolToSmiles(mol)
                fp = generator.GetFingerprint(mol)
                self.fingerprints[s] = fp
                vector = np.zeros(512, dtype=np.float32)
                DataStructs.ConvertToNumpyArray(fp, vector)
                self.vectors[s] = vector

    def neighbors(self):
        source = {p: {r['condition_id']: r for r in rows} for p, rows in self.training.items()}
        contexts, audit = {}, {}
        for pair, rows in self.query.items():
            q = [rows[0][role + '_smiles'] for role in ROLES]
            identities = {self.molecules[s] for s in q}
            similarities = {}
            for p, fitting in self.training.items():
                r = [fitting[0][role + '_smiles'] for role in ROLES]
                if identities.isdisjoint(self.molecules[s] for s in r):
                    similarities[p] = sum(DataStructs.TanimotoSimilarity(self.fingerprints[x], self.fingerprints[y])
                                          for x, y in zip(q, r)) / 2
            ranked = sorted(similarities, key=lambda p: (-similarities[p], p))
            refs, observations = {}, {}
            for row in rows:
                c = row['condition_id']
                matches = [(p, source[p][c]) for p in ranked if c in source[p]][:3]
                observations[c] = [[p, round(float(r['yield_pct']), 4)] for p, r in matches]
                audit[row['case_id']] = {p: r['source_indices'] for p, r in matches}
                for p, r in matches:
                    refs[p] = [r['amine_smiles'], r['acid_smiles'], round(similarities[p], 6)]
            contexts[pair] = {'amine_smiles': q[0], 'acid_smiles': q[1], 'conditions': [r['condition_id'] for r in rows],
                              'reference_pairs_amine_acid_similarity': refs, 'same_condition_training_yields_pct': observations}
        return contexts, audit

    def regression(self, train_rows, query_rows):
        ids = {name: i for i, name in enumerate(sorted({r['condition_id'] for r in train_rows}))}

        def encode(rows):
            matrix = np.zeros((len(rows), 1024 + len(ids)), dtype=np.float32)
            for i, row in enumerate(rows):
                matrix[i, :512] = self.vectors[row['amine_smiles']]
                matrix[i, 512:1024] = self.vectors[row['acid_smiles']]
                if row['condition_id'] in ids:
                    matrix[i, 1024 + ids[row['condition_id']]] = 1
            return matrix

        estimator = ExtraTreesRegressor(**POLICY['extra_trees'])
        estimator.fit(encode(train_rows), [float(r['yield_pct']) for r in train_rows])
        values = estimator.predict(encode(query_rows))
        return {r['case_id']: y for r, y in zip(query_rows, values)}


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def replay(split, train, inputs):
    with gzip.open(ARCHIVE / f'{split}-astra.json.gz', 'rt', encoding='utf-8') as handle:
        record = json.load(handle)
    if (record['model'] != astra.MODEL or record['train_sha256'] != sha256(train)
            or record['inputs_sha256'] != sha256(inputs)):
        raise ValueError('Replay archive and input CSV files differ')
    return record['sites'], record['retrieval']


def calibrate_retrieval(query, retrieval, regression):
    result = {}
    for rows in query.values():
        ids = [row['case_id'] for row in rows]
        raw = np.array([retrieval[c] for c in ids])
        weight = POLICY['calibration_weight']
        target = (1 - weight) * raw + weight * np.array([regression[c] for c in ids])
        iso = IsotonicRegression(y_min=0, y_max=100).fit_transform(raw, target)
        calibrated = (1 - POLICY['tie_weight']) * iso + POLICY['tie_weight'] * raw
        result.update(zip(ids, calibrated))
    return result


def fuse_profile(query, profiles, calibrated):
    result = {}
    for rows in query.values():
        ids = [row['case_id'] for row in rows]
        result.update(zip(ids, combine_yields([calibrated[c] for c in ids], [profiles[c] for c in ids],
                                             *POLICY['profile_weights'])))
    return result


def combine(query, profiles, retrieval, regression):
    return fuse_profile(query, profiles, calibrate_retrieval(query, retrieval, regression))


def add_role_precedents(history, sites, profiles, calibrated, frozen, *, evidence=False):
    from .role_retrieval import role_profiles

    revised, audit = role_profiles(history, sites, profiles, evidence=evidence)
    blended = fuse_profile(history.query, revised, calibrated)
    # A mixed candidate panel can contain both novel and familiar recipes.
    predictions = {c: blended[c] if revised[c] != profiles[c] else frozen[c] for c in frozen}
    return predictions, audit


def profile_predictions(training, query, sites):
    groups = training | query
    with threadpool_limits(limits=1, user_api='blas'):
        fit = ProfileFit(groups, list(training), list(query), Molecules(groups, sites))
        members = POLICY['profile_members']
        forecasts = fit.predict(members)
        return dict(zip(fit.case_ids, np.mean([forecasts[k] for k in members], axis=0)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--train', type=Path, default=DATA / 'train.csv')
    parser.add_argument('--inputs', type=Path, help='Unlabeled candidate rows in amide-v1 format')
    parser.add_argument('--replay', choices=('validation', 'test'), help='Use the archived model responses for this split')
    parser.add_argument('--cache', type=Path, default=DATA / 'astra-api-cache')
    parser.add_argument('--workers', type=int, default=4)
    parser.add_argument('--retrieval', choices=('exact', 'role'),
                        help='Defaults to role for new inputs and to frozen exact retrieval for published replays')
    parser.add_argument('--evidence', type=Path, help='Write the original same-condition training source indices')
    parser.add_argument('--role-evidence', type=Path, help='Write chemical-role comparisons and measured precedents')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if args.workers < 1 or (args.inputs is None and not args.replay):
        parser.error('Use --inputs or --replay and a positive worker count')
    mode = args.retrieval or ('exact' if args.replay else 'role')
    if args.role_evidence and mode != 'role':
        parser.error('--role-evidence requires role retrieval; use --retrieval role for a published replay')
    paths = [p.resolve() for p in (args.output, args.evidence, args.role_evidence) if p]
    if len(paths) != len(set(paths)):
        parser.error('Choose distinct files for predictions and evidence')
    inputs = args.inputs or (DATA / f'{args.replay}_inputs.csv')
    train_rows, training = load(args.train)
    query_rows, query = load(inputs)
    aliases = {r['case_id']: r['case_id'] for r in query_rows}
    if mode == 'role':
        from .role_retrieval import align_query_conditions
        query, aliases = align_query_conditions(training, query)
        query_rows = [r for rows in query.values() for r in rows]
    history = HistoricalData(training, query)
    if args.replay:
        sites, retrieved = replay(args.replay, args.train, inputs)
    else:
        contexts, audit = history.neighbors()
        sites, retrieved = astra.estimate(training, query, contexts, args.cache, args.workers)
    if retrieved.keys() != {r['case_id'] for r in query_rows}:
        raise ValueError('Astra retrieval coverage mismatch')
    profile = profile_predictions(training, query, sites)
    calibrated = calibrate_retrieval(query, retrieved, history.regression(train_rows, query_rows))
    predictions = fuse_profile(query, profile, calibrated)
    if mode == 'role':
        predictions, role_audit = add_role_precedents(history, sites, profile, calibrated, predictions,
                                                     evidence=bool(args.role_evidence))
    if args.evidence or args.role_evidence:
        if args.replay:
            _, audit = history.neighbors()
        if args.evidence:
            astra.save_json(args.evidence, {c: audit[rep] for c, rep in aliases.items()})
        if args.role_evidence:
            astra.save_json(args.role_evidence, {
                c: dict(role_audit[rep], same_condition_source_indices=audit[rep]) for c, rep in aliases.items()})
    predictions = {c: predictions[rep] for c, rep in aliases.items()}
    if not all(np.isfinite(v) and 0 <= v <= 100 for v in predictions.values()):
        raise ValueError('Invalid predicted yield')
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode='w', encoding='utf-8', newline='', delete=False, dir=args.output.parent) as handle:
        output = csv.writer(handle)
        output.writerow(('case_id', 'predicted_yield_pct'))
        output.writerows((c, predictions[c]) for c in sorted(predictions))
        tmp = Path(handle.name)
    tmp.replace(args.output)
    print(f'{len(predictions)} predictions across {len(query)} substrate pairs: {args.output}')


if __name__ == '__main__':
    main()

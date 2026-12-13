"""Final aryl-amine slate study with a molecule-purged, previously unscored cohort."""

import argparse
import csv
import gzip
import io
import json
import os
import subprocess
import sys
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
from statistics import fmean
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import numpy as np
from rdkit import Chem

from data.download import DESTINATION, EXPECTED_SHA256, sha256
from skills.amide_coupling import astra, predict
from skills.amide_coupling.condition_profiles import amide_like_neighbor, reactive_atom
from skills.amide_coupling.recommend import (MIN_HISTORY, SCENARIO_SCALE, ResponseHistory, complementary,
                                             forecasts_for, ranked_candidates, read_query)
from skills.amide_coupling.role_retrieval import align_query_conditions, pair_identity, recipe, substrate_identity
from .closed_loop import write_bundle
from .closed_loop_study import cluster_weights
from .condition_selection import OOF, archives, digest, write_json
from .dataset import INPUT_FIELDS, ROOT, load_dataset
from .scoring import parse_prediction_ids


REPORT = ROOT / 'reports/amide-aryl-validation'
PROTOCOL = REPORT / 'protocol.json'
WORK = predict.DATA / 'aryl-final'
METHODS = ('ranked', 'complementary', 'gate_only', 'aryl_history')
SEED = 'amide-aryl-three-final-v1|'
DISCOVERY = 'COC(=O)c1cc(F)ccc1N'


@lru_cache(None)
def aryl(smiles):
    atom = reactive_atom(Chem.MolFromSmiles(smiles), 'amine')
    return (not atom.GetIsAromatic() and not any(amide_like_neighbor(n) for n in atom.GetNeighbors())
            and any(n.GetAtomicNum() == 6 and n.GetIsAromatic() for n in atom.GetNeighbors()))


def table(fields, rows):
    stream = io.StringIO(newline='')
    writer = csv.DictWriter(stream, fields, lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode()


def masked_excluded():
    if sha256(DESTINATION) != EXPECTED_SHA256:
        raise ValueError('Original HTE source hash changed.')
    source = {}
    with DESTINATION.open(encoding='utf-8-sig', newline='') as f:
        for r in csv.DictReader(f):
            source[r['idx']] = (r['sub_1_smiles'], r['sub_2_smiles'], r['condition_SMILES'])
    rows = []
    with (predict.DATA / 'split_manifest.csv').open(newline='') as f:
        for r in csv.DictReader(f):
            if r['split'] == 'excluded':
                a, b, mix = source[r['source_indices'].split('|')[0]]
                cid = r['case_id'].split('-')[-1]
                rows.append(dict(zip(INPUT_FIELDS, (r['case_id'], r['pair_id'], a, b, cid, mix))))
    return predict.group_rows(rows, 'excluded')


def prepare(work):
    train_rows, train = predict.load(predict.DATA / 'train.csv')
    trained = {s for rs in train.values() for s in pair_identity(rs[0])}
    amines = {pair_identity(rs[0])[0] for rs in train.values()}
    acids = {pair_identity(rs[0])[1] for split in ('validation', 'test') for rs in
             read_query((predict.DATA / f'{split}_inputs.csv').read_bytes()).values()} - trained
    eligible = {}
    strata = defaultdict(set)
    for p, rs in masked_excluded().items():
        amine, acid = pair_identity(rs[0])
        if amine in amines and acid in acids and len({recipe(r['condition_smiles']).fragments for r in rs}) >= 4:
            eligible[p] = rs
            strata[aryl(rs[0]['amine_smiles'])].add(amine)
    if set(strata) != {False, True} or min(map(len, strata.values())) < 6:
        raise ValueError('Expected at least six eligible amines in each stratum.')
    selected = {key for pool in strata.values() for key in sorted(pool, key=lambda s: digest((SEED + s).encode()))[:6]}
    groups = {p: rs for p, rs in eligible.items() if pair_identity(rs[0])[0] in selected}
    held = {s for rs in groups.values() for s in pair_identity(rs[0])}
    retained = {p for p, rs in train.items() if held.isdisjoint(pair_identity(rs[0]))}
    work.mkdir(exist_ok=True, parents=True)
    (work / 'train.csv').write_bytes(table(tuple(train_rows[0]), (r for r in train_rows if r['pair_id'] in retained)))
    (work / 'inputs.csv').write_bytes(table(INPUT_FIELDS, (r for rs in groups.values() for r in rs)))
    return {'train_pairs': len(retained), 'train_cases': sum(len(train[p]) for p in retained),
            'train_sha256': sha256(work / 'train.csv'), 'inputs_sha256': sha256(work / 'inputs.csv'),
            'fresh_pairs': len(groups), 'fresh_cases': sum(map(len, groups.values())),
            'aryl_pairs': sum(aryl(rs[0]['amine_smiles']) for rs in groups.values()),
            'held_amines': sorted(selected), 'held_acids': sorted({pair_identity(rs[0])[1] for rs in groups.values()})}


def predictor(work, cache, path, *, offline=False):
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
    if offline:
        env.pop('OPENAI_API_KEY', None)
    subprocess.run([sys.executable, '-m', 'skills.amide_coupling.predict', '--train', str(work / 'train.csv'),
                    '--inputs', str(work / 'inputs.csv'), '--retrieval', 'role', '--cache', str(cache),
                    '--workers', '4', '--output', str(path)], cwd=ROOT, env=env, check=True)


def request_keys(work):
    _, train = predict.load(work / 'train.csv')
    groups = read_query((work / 'inputs.csv').read_bytes())
    groups, _ = align_query_conditions(train, groups)
    contexts, _ = predict.HistoricalData(train, groups).neighbors()
    query_jobs = astra.retrieval_jobs(groups, contexts)
    site_jobs = astra.property_jobs(train)[0] + astra.property_jobs(groups)[0]
    jobs = {}
    for kind, batch in [('site', site_jobs), ('retrieval', query_jobs)]:
        for prompt, fields in batch:
            payload = {'model': astra.MODEL, 'input': prompt, 'reasoning': {'effort': 'medium'}, **astra.response_settings(fields)}
            jobs[digest(astra.compact(payload).encode())] = (kind, fields)
    return jobs


def seal_responses(work, archive):
    records = {}
    for key, (kind, fields) in sorted(request_keys(work).items()):
        r = json.loads((work / 'cache' / (key + '.json')).read_text())
        if r['request_sha256'] != key or r['model'].casefold() != astra.MODEL.casefold() or not r['response_id']:
            raise ValueError('Mismatched Astra response.')
        records[key] = {'kind': kind, 'model': r['model'], 'response_id_sha256': digest(r['response_id'].encode()),
                        'values': astra.checked_values(r['values'], fields)}
    if len({r['response_id_sha256'] for r in records.values()}) != len(records):
        raise ValueError('Repeated response identifier.')
    raw = json.dumps(records, separators=(',', ':'), sort_keys=True).encode()
    (archive / 'fresh-responses.json.gz').write_bytes(gzip.compress(raw, mtime=0))
    (archive / 'fresh-forecasts.csv.gz').write_bytes(gzip.compress((work / 'fresh.csv').read_bytes(), mtime=0))
    return {kind: sum(r['kind'] == kind for r in records.values()) for kind in ('site', 'retrieval')}


def replay_api(work, archive):
    manifest = json.loads((archive / 'prediction-lock.json').read_text())
    if (sha256(archive / 'fresh-responses.json.gz') != manifest['responses_sha256']
            or sha256(archive / 'fresh-forecasts.csv.gz') != manifest['fresh_gzip_sha256']):
        raise ValueError('Archived response or forecast digest mismatch.')
    records = json.loads(gzip.decompress((archive / 'fresh-responses.json.gz').read_bytes()))
    if records.keys() != request_keys(work).keys():
        raise ValueError('Masked prompts differ from the registered API run.')
    with TemporaryDirectory(dir=work) as directory:
        cache = Path(directory)
        for key, r in records.items():
            write_json(cache / (key + '.json'), {'model': r['model'], 'response_id': r['response_id_sha256'],
                                                'request_sha256': key, 'values': r['values']})
        predictor(work, cache, work / 'replayed.csv', offline=True)
    groups = read_query((work / 'inputs.csv').read_bytes())
    actual = forecasts_for((work / 'replayed.csv').read_bytes(), groups)
    expected = forecasts_for(gzip.decompress((archive / 'fresh-forecasts.csv.gz').read_bytes()), groups)
    error = max(abs(v - expected[k]) for k, v in actual.items())
    if error > 1e-10:
        raise ValueError(f'Replayed forecasts differ by up to {error} pp.')
    selections = list(slates(histories(predict.load(work / 'train.csv')[1]), groups, actual))
    with ZipFile(archive / 'choices.zip') as z:
        if table(tuple(selections[0]), selections) != z.read('fresh/astra.csv'):
            raise ValueError('Refitted forecasts changed a sealed fresh recommendation.')
    print(f'Maximum absolute forecast difference {error:.3g} pp. All fresh slate IDs and ranks match.')


def histories(train):
    return ResponseHistory(train), ResponseHistory({p: rs for p, rs in train.items() if aryl(rs[0]['amine_smiles'])})


def slates(historical, groups, values):
    for pair, rs in groups.items():
        target = aryl(rs[0]['amine_smiles'])
        candidates = ranked_candidates(rs, values)
        ranked = candidates[:3]
        by_history, supports = [], []
        for history in historical:
            eligible, cols, support = history.match(rs[0], candidates)
            supports.append(support)
            errors = history.deviations(eligible, cols) if support >= MIN_HISTORY else None
            by_history.append(complementary(candidates, errors, SCENARIO_SCALE))
        all_class, same_class = by_history
        options = (ranked, all_class, all_class if target else ranked, same_class if target else ranked)
        amine, acid = pair_identity(rs[0])
        yield {'pair_id': pair, 'amine_key': amine, 'acid_key': acid, 'aryl': int(target),
               'all_support': supports[0], 'aryl_support': supports[1], 'candidates': len(candidates),
               **{m: '|'.join(c.case_id for c in choices) for m, choices in zip(METHODS, options)}}


def cohorts(work, archive, training):
    raw = gzip.decompress((archive / 'fresh-forecasts.csv.gz').read_bytes())
    inputs = (work / 'inputs.csv').read_bytes()
    yield 'fresh/astra', read_query(inputs), raw, digest(inputs)
    oof = gzip.decompress(OOF.read_bytes())
    vals, bad, _ = parse_prediction_ids(oof, {r['case_id'] for rs in training.values() for r in rs})
    groups = {p: rs for p, rs in training.items() if rs[0]['case_id'] in vals}
    if bad or len(vals) != 4280 or len(groups) != 57:
        raise ValueError('Unexpected training OOF roster.')
    roster = table(INPUT_FIELDS, ({f: r[f] for f in INPUT_FIELDS} for rs in groups.values() for r in rs))
    yield 'train-oof/astra', groups, oof, digest(roster)
    for split, model, inputs, raw in archives():
        yield f'{split}/{model}', read_query(inputs), raw, digest(inputs)


def lock(work, archive, output, *, seal=False):
    roster = prepare(work)
    output.mkdir(parents=True, exist_ok=True)
    if seal:
        counts = seal_responses(work, output)
        archive = output
    else:
        frozen = json.loads(gzip.decompress((archive / 'fresh-responses.json.gz').read_bytes()))
        counts = {kind: sum(r['kind'] == kind for r in frozen.values()) for kind in ('site', 'retrieval')}
    _, training = predict.load(predict.DATA / 'train.csv')
    old_histories = histories(training)
    fresh_histories = histories(predict.load(work / 'train.csv')[1])
    files, membership = {}, {}
    for tag, groups, raw, fingerprint in cohorts(work, archive, training):
        forecasts = forecasts_for(raw, groups)
        history = fresh_histories if tag.startswith('fresh/') else old_histories
        rows = list(slates(history, groups, forecasts))
        files[tag + '.csv'] = table(tuple(rows[0]), rows)
        membership[tag] = {'inputs_sha256': fingerprint, 'forecast_sha256': digest(raw),
                           'pairs': len(rows), 'cases': len(forecasts), 'aryl_pairs': sum(r['aryl'] for r in rows)}
    write_bundle(output / 'choices.zip', files)
    manifest = {'protocol_sha256': sha256(PROTOCOL), 'train_full_sha256': sha256(predict.DATA / 'train.csv'),
                'purged_cohort': roster, 'api_requests': counts, 'cohorts': membership,
                'choices_sha256': sha256(output / 'choices.zip'), 'responses_sha256': sha256(archive / 'fresh-responses.json.gz'),
                'fresh_gzip_sha256': sha256(archive / 'fresh-forecasts.csv.gz')}
    write_json(output / 'prediction-lock.json', manifest)
    return manifest


def paired_metrics(rows, weights, method, baseline):
    delta = np.array([r[method] - r[baseline] for r in rows])
    return {'gain_pp': float(delta.mean()), 'ci95_pp': np.quantile(weights @ delta, [.025, .975]).tolist(),
            'wins_ties_losses': [int((delta > 0).sum()), int((delta == 0).sum()), int((delta < 0).sum())]}


def summarize(rows):
    keys = [r['pair_id'] for r in rows]
    identities = {r['pair_id']: (r['amine_key'], r['acid_key']) for r in rows}
    weights = cluster_weights(keys, identities, {'draws': 10000, 'seed': 42})
    return {'pairs': len(rows), 'amines': len({r['amine_key'] for r in rows}), 'acids': len({r['acid_key'] for r in rows}),
            'covered_aryl_pairs': sum(r['aryl'] and r['aryl_support'] >= MIN_HISTORY for r in rows),
            'methods': {m: {'best_pct': fmean(r[m] for r in rows), 'regret_pp': fmean(r['best_available'] - r[m] for r in rows),
                            **paired_metrics(rows, weights, m, 'ranked')} for m in METHODS},
            'aryl_vs_gate_only': paired_metrics(rows, weights, 'aryl_history', 'gate_only')}


def score(archive, output):
    manifest = json.loads((archive / 'prediction-lock.json').read_text())
    if (manifest != json.loads((REPORT / 'prediction-lock.json').read_text()) or manifest['protocol_sha256'] != sha256(PROTOCOL)
            or manifest['choices_sha256'] != sha256(archive / 'choices.zip')):
        raise ValueError('Score only the published, sealed slates.')
    dataset = load_dataset(DESTINATION)
    pools = {}
    for split, cases in dataset.splits.items():
        grouped = defaultdict(dict)
        for c in cases:
            grouped[c.pair_id][c.case_id] = c.yield_pct
        pools[split] = grouped
    results, pair_files = {}, {}
    with ZipFile(archive / 'choices.zip') as z:
        for tag, meta in manifest['cohorts'].items():
            rs = list(csv.DictReader(io.StringIO(z.read(tag + '.csv').decode())))
            split = tag.split('/')[0]
            if split == 'bms':
                results[tag] = {'screened': len(rs), 'aryl_pairs': meta['aryl_pairs'],
                                'changed_candidate_sets': sum(set(r['aryl_history'].split('|')) != set(r['ranked'].split('|')) for r in rs)}
                continue
            ys = pools[{'fresh': 'excluded', 'cross': 'excluded', 'train-oof': 'train'}.get(split, split)]
            if len(rs) != meta['pairs'] or sum(len(ys[r['pair_id']]) for r in rs) != meta['cases']:
                raise ValueError(f'Measured roster mismatch in {tag}')
            measured = []
            for r in rs:
                y = ys[r['pair_id']]
                item = {'pair_id': r['pair_id'], 'amine_key': r['amine_key'], 'acid_key': r['acid_key'], 'aryl': int(r['aryl']),
                        'aryl_support': int(r['aryl_support']), 'best_available': max(y.values())}
                for method in METHODS:
                    ids = r[method].split('|')
                    if len(set(ids)) != min(3, int(r['candidates'])) or len(set(ids)) != len(ids) or ids[0] != r['ranked'].split('|')[0]:
                        raise ValueError(f'Invalid budget or first choice in {tag}')
                    item[method] = max(y[c] for c in ids)
                measured.append(item)
            pair_files[tag + '.csv'] = table(tuple(measured[0]), measured)
            subsets = {'all': measured, 'aryl': [r for r in measured if r['aryl']], 'control': [r for r in measured if not r['aryl']]}
            if split == 'test':
                subsets['aryl_without_discovery'] = [r for r in subsets['aryl'] if r['amine_key'] != substrate_identity(DISCOVERY)]
            results[tag] = {k: summarize(v) for k, v in subsets.items() if v}
    primary = results['fresh/astra']['aryl']
    candidate = primary['methods']['aryl_history']
    gates = {'fresh_gain_at_least_1pp': candidate['gain_pp'] >= 1, 'fresh_lower_bound_positive': candidate['ci95_pp'][0] > 0,
             'fresh_at_least_gate_only': primary['aryl_vs_gate_only']['gain_pp'] >= 0,
             'validation_nonnegative': results['validation/astra']['aryl']['methods']['aryl_history']['gain_pp'] >= 0}
    result = {'choices_sha256': manifest['choices_sha256'], 'adopt': all(gates.values()), 'criteria': gates, 'results': results}
    output.mkdir(parents=True, exist_ok=True)
    write_bundle(output / 'pair-scores.zip', pair_files)
    write_json(output / 'scores.json', result)
    return gates


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('prepare', 'predict', 'seal', 'replay', 'score'))
    parser.add_argument('--work', type=Path, default=WORK)
    parser.add_argument('--archive', type=Path, default=REPORT)
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    work = args.work.resolve()
    if args.stage == 'prepare':
        print(json.dumps(prepare(work)))
    elif args.stage == 'predict':
        prepare(work)
        predictor(work, work / 'cache', work / 'fresh.csv')
    elif args.stage == 'seal':
        lock(work, args.archive, args.out or work / 'sealed', seal=True)
    elif args.stage == 'replay':
        prepare(work)
        replay_api(work, args.archive)
        result = lock(work, args.archive, args.out or work / 'replay')
        if result != json.loads((args.archive / 'prediction-lock.json').read_text()):
            raise ValueError('Replay differs from the published choices or manifest.')
        print('Reproduced all forecasts and recommendation lists.')
    else:
        print(json.dumps(score(args.archive, args.out or work / 'replay')))


if __name__ == '__main__':
    main()

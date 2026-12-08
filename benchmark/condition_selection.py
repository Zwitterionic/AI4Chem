"""Calibrate, seal and evaluate a static three-formulation recommendation on frozen forecasts."""

import argparse
import csv
import gzip
import hashlib
import io
import json
from collections import defaultdict
from pathlib import Path
from statistics import fmean
from typing import NamedTuple
from zipfile import ZipFile

import numpy as np

from data.download import DESTINATION, sha256
from skills.amide_coupling.predict import DATA, POLICY, load
from skills.amide_coupling.recommend import (BUDGET, FORECAST_GAP_PENALTY, MAX_FORECAST_GAP, MAX_NEIGHBORS,
                                             MIN_HISTORY, Choice, ResponseHistory, complementary, forecasts_for,
                                             ranked_candidates, read_query, recommendations)
from skills.amide_coupling.role_retrieval import recipe
from .closed_loop import csv_bytes, write_bundle
from .closed_loop_study import cluster_weights
from .dataset import ROOT, load_dataset
from .scoring import parse_prediction_ids


REPORTS = ROOT / 'reports'
REPORT = REPORTS / 'amide-condition-selection'
PROTOCOL = REPORT / 'protocol.json'
ADDENDUM = REPORT / 'third-slot-protocol.json'
SERIES = REPORTS / 'astra-mechanism-series'
OOF = SERIES / 'start-oof.csv.gz'
TEMPORAL = REPORTS / 'amide-closed-loop/temporal'
DOMESTIC = ('glm-5.4', 'deepseek-flash', 'doubao-seed-2.1-pro')


def digest(content):
    return hashlib.sha256(content).hexdigest()


def write_json(path, obj):
    path.write_text(json.dumps(obj, indent=2, ensure_ascii=False, allow_nan=False) + '\n', encoding='utf-8')


def calibration(training, history, protocol):
    all_ids = {r['case_id'] for rows in training.values() for r in rows}
    values, invalid, _ = parse_prediction_ids(gzip.decompress(OOF.read_bytes()), all_ids)
    panels = {p: rows for p, rows in training.items() if any(r['case_id'] in values for r in rows)}
    if invalid or len(values) != 4280 or len(panels) != 57 or any(
            r['case_id'] not in values for rows in panels.values() for r in rows):
        raise ValueError('Expected all conditions for the 57 blocked OOF training pairs.')
    best = defaultdict(list)
    third_best = []
    for rows in panels.values():
        candidates = ranked_candidates(rows, values)
        eligible, columns, support = history.match(rows[0], candidates)
        errors = history.deviations(eligible, columns) if support >= MIN_HISTORY else None
        measured = {r['case_id']: float(r['yield_pct']) for r in rows}
        best[0].append(max(measured[c.case_id] for c in candidates[:BUDGET]))
        for scale in protocol['scale_grid']:
            choices = complementary(candidates, errors, scale)
            best[scale].append(max(measured[c.case_id] for c in choices))
        third = history.paired_third(rows[0], candidates, eligible, columns) if support >= MIN_HISTORY else candidates[:BUDGET]
        third_best.append(max(measured[c.case_id] for c in third))
    means = {scale: fmean(results) for scale, results in best.items()}
    selected = max(protocol['scale_grid'], key=lambda scale: (means[scale], -scale))
    return {'pairs': len(panels), 'cases': len(values), 'ranked_best_pct': means[0], 'third_best_pct': fmean(third_best),
            'challenger_best_pct': {str(s): means[s] for s in protocol['scale_grid']}, 'selected': selected}


def family_choices(candidates):
    remaining = list(candidates)
    selected = [remaining.pop(0)]
    while remaining and len(selected) < BUDGET:
        seen = {recipe(c.condition_smiles).family for c in selected}
        cutoff = remaining[0].forecast - 10
        index = next((i for i, c in enumerate(remaining) if c.forecast >= cutoff
                      and recipe(c.condition_smiles).family and recipe(c.condition_smiles).family not in seen), 0)
        selected.append(remaining.pop(index))
    return selected


def archives():
    with ZipFile(REPORTS / 'amide-process-stereo/standard/predictions.zip') as astra, \
            ZipFile(REPORTS / 'amide-domestic-models/submissions.zip') as domestic:
        for split in ('validation', 'test'):
            inputs = (DATA / f'{split}_inputs.csv').read_bytes()
            yield split, 'astra', inputs, astra.read(f'{split}/role.csv')
            for name in DOMESTIC:
                yield split, name, inputs, domestic.read(f'{split}/{name}/site/site_fusion.csv')
    from .mechanism_holdout import CROSS, masked_inputs
    if not CROSS.is_file():
        masked_inputs()
    with ZipFile(SERIES / 'submissions.zip') as z:
        yield 'cross', 'astra-start', CROSS.read_bytes(), z.read('supplementary/start.csv')
    with ZipFile(TEMPORAL / 'bms-results.zip') as z:
        yield 'bms', 'astra-start', z.read('inputs.csv'), gzip.decompress((TEMPORAL / 'astra-predictions.csv.gz').read_bytes())


def lock(output, training, history, protocol):
    tuning = calibration(training, history, protocol)
    scale = tuning['selected']
    if (scale, BUDGET, MIN_HISTORY) != (POLICY['static_three_scale'], protocol['budget'], protocol['minimum_history']):
        raise ValueError('Skill policy and training-selected protocol differ.')
    if json.loads(ADDENDUM.read_text())['fixed'] != dict(max_forecast_gap_pp=MAX_FORECAST_GAP, max_neighbors=MAX_NEIGHBORS,
                                                         min_complete_pairs=MIN_HISTORY, forecast_gap_penalty=FORECAST_GAP_PENALTY):
        raise ValueError('Third-slot settings and registration differ.')
    files, cohorts = {}, {}
    for split, model, inputs, raw in archives():
        groups = read_query(inputs)
        values = forecasts_for(raw, groups)
        tag = f'{split}/{model}'
        for method in ('ranked', 'complementary', 'paired_third'):
            choices = list(recommendations(history, groups, values, method, scale))
            files[f'{tag}/{method}.csv'] = csv_bytes(Choice, choices)
        cohorts[tag] = {'pairs': len(groups), 'cases': len(values), 'inputs_sha256': digest(inputs),
                        'forecast_sha256': digest(raw), 'supported_pairs': sum(c.rank == 1 and
                        c.strategy_used == 'paired_third' for c in choices)}
        if split != 'bms':
            family = []
            for pair, rows in groups.items():
                candidates = ranked_candidates(rows, values)
                selected = family_choices(candidates)
                for rank, c in enumerate(selected, 1):
                    family.append(Choice(pair, rank, *c, 'family', ''))
            files[f'{tag}/family.csv'] = csv_bytes(Choice, family)
    write_bundle(output / 'choices.zip', files)
    manifest = {'protocol_sha256': sha256(PROTOCOL), 'addendum_sha256': sha256(ADDENDUM), 'train_sha256': sha256(DATA / 'train.csv'),
                'training_oof_sha256': sha256(OOF), 'calibration': tuning, 'cohorts': cohorts,
                'choices_sha256': sha256(output / 'choices.zip')}
    write_json(output / 'prediction-lock.json', manifest)
    return manifest


class PairResult(NamedTuple):
    split: str
    model: str
    pair_id: str
    method: str
    case_ids: str
    best_available_pct: float
    best_selected_pct: float
    regret_pp: float
    gain_vs_ranked_pp: float


def read_choices(archive, tag, method):
    result = defaultdict(list)
    raw = archive.read(f'{tag}/{method}.csv')
    for row in csv.DictReader(io.StringIO(raw.decode())):
        ids = result[row['pair_id']]
        if int(row['rank']) != len(ids) + 1 or row['case_id'] in ids:
            raise ValueError(f'Invalid choices in {tag}/{method}')
        ids.append(row['case_id'])
    return result


def score(directory, output, protocol):
    manifest = json.loads((directory / 'prediction-lock.json').read_text())
    registered = json.loads((REPORT / 'prediction-lock.json').read_text())
    if (manifest != registered or manifest['choices_sha256'] != sha256(directory / 'choices.zip')
            or manifest['protocol_sha256'] != sha256(PROTOCOL) or manifest['addendum_sha256'] != sha256(ADDENDUM)):
        raise ValueError('Choices or manifest differ from the registered prediction lock.')
    dataset = load_dataset(DESTINATION)
    results, rows = {}, []
    with ZipFile(directory / 'choices.zip') as z:
        for tag, meta in manifest['cohorts'].items():
            split, model = tag.split('/')
            ranked = read_choices(z, tag, 'ranked')
            if len(ranked) != meta['pairs']:
                raise ValueError(f'Incomplete pair roster for {tag}')
            if split == 'bms':
                results[tag] = {'screened_panels': len(ranked), 'supported_panels': meta['supported_pairs'],
                                'changed_panels': {m: sum(ranked[p] != ids for p, ids in read_choices(z, tag, m).items())
                                                   for m in ('complementary', 'paired_third')}}
                continue
            pool = dataset.splits['excluded' if split == 'cross' else split]
            actual, molecules = defaultdict(dict), {}
            for c in pool:
                if c.pair_id in ranked:
                    molecules[c.pair_id] = (c.amine_smiles, c.acid_smiles)
                    actual[c.pair_id][c.case_id] = c.yield_pct
            if set(actual) != set(ranked) or sum(map(len, actual.values())) != meta['cases']:
                raise ValueError(f'Incomplete measured panels for {tag}')
            pairs = sorted(ranked)
            weights = cluster_weights(pairs, molecules, protocol['uncertainty'])
            results[tag] = {}
            for method in ('ranked', 'complementary', 'paired_third', 'family'):
                selected = read_choices(z, tag, method)
                if set(selected) != set(ranked):
                    raise ValueError(f'Method pair roster differs for {tag}/{method}')
                method_rows = []
                for p in pairs:
                    ids = selected[p]
                    if len(ids) != min(BUDGET, len(actual[p])) or ids[0] != ranked[p][0]:
                        raise ValueError(f'Budget or first-choice violation for {tag}/{p}')
                    optimum = max(actual[p].values())
                    best = max(actual[p][cid] for cid in ids)
                    baseline = max(actual[p][cid] for cid in ranked[p])
                    method_rows.append(PairResult(split, model, p, method, '|'.join(ids), optimum, best,
                                                   optimum - best, best - baseline))
                rows.extend(method_rows)
                delta = np.array([r.gain_vs_ranked_pp for r in method_rows])
                draws = weights @ delta
                interval = np.quantile(draws, [0.025, 0.975])
                results[tag][method] = {'pairs': len(pairs), 'mean_best_pct': fmean(r.best_selected_pct for r in method_rows),
                    'mean_regret_pp': fmean(r.regret_pp for r in method_rows), 'gain_pp': float(delta.mean()),
                    'ci95_pp': interval.tolist(), 'wins_ties_losses': [int(sum(delta > 0)), int(sum(delta == 0)), int(sum(delta < 0))],
                    'ci97_5_pp': np.quantile(draws, [0.0125, 0.9875]).tolist(),
                    'within_5pp': sum(r.regret_pp <= 5 for r in method_rows),
                    'changed_sets': sum(set(selected[p]) != set(ranked[p]) for p in pairs)}
    chosen = manifest['calibration']
    promoted = (chosen['challenger_best_pct'][str(chosen['selected'])] > chosen['ranked_best_pct']
                and results['validation/astra']['complementary']['gain_pp'] > 0
                and results['test/astra']['complementary']['ci95_pp'][0] > 0
                and results['cross/astra-start']['complementary']['gain_pp'] >= 0)
    third_promoted = (chosen['third_best_pct'] > chosen['ranked_best_pct']
                      and results['validation/astra']['paired_third']['gain_pp'] > 0
                      and results['test/astra']['paired_third']['ci97_5_pp'][0] > 0
                      and results['cross/astra-start']['paired_third']['gain_pp'] >= 0)
    output.mkdir(exist_ok=True, parents=True)
    write_bundle(output / 'pair-scores.zip', {'pairs.csv': csv_bytes(PairResult, rows)})
    summary = {'choices_sha256': manifest['choices_sha256'], 'routine_complementary': promoted,
               'routine_paired_third': third_promoted, 'results': results}
    write_json(output / 'scores.json', summary)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('calibrate', 'lock', 'score'))
    parser.add_argument('--out', type=Path, default=DATA / 'static-three')
    parser.add_argument('--locked', type=Path, default=REPORT)
    args = parser.parse_args()
    protocol = json.loads(PROTOCOL.read_text())
    if args.stage == 'score':
        print(json.dumps(score(args.locked, args.out, protocol)))
        return
    _, training = load(DATA / 'train.csv')
    history = ResponseHistory(training)
    if args.stage == 'calibrate':
        print(json.dumps(calibration(training, history, protocol)))
    else:
        print(json.dumps(lock(args.out, training, history, protocol)))


if __name__ == '__main__':
    main()

"""Pick up to three amide formulations before observing any of their yields."""

import argparse
import csv
import io
from collections import defaultdict
from pathlib import Path
from statistics import median
from typing import NamedTuple

import numpy as np
from rdkit import DataStructs

from benchmark.dataset import INPUT_FIELDS
from benchmark.scoring import parse_prediction_ids
from .predict import POLICY, group_rows, load
from .role_retrieval import fingerprint, pair_identity, recipe


BUDGET = 3
MIN_HISTORY = 8
MAX_NEIGHBORS = 24
MAX_FORECAST_GAP = 10
FORECAST_GAP_PENALTY = 0.25


class Candidate(NamedTuple):
    case_id: str
    condition_id: str
    condition_smiles: str
    forecast: float

    @property
    def mixture(self):
        return recipe(self.condition_smiles).fragments


class Choice(NamedTuple):
    pair_id: str
    rank: int
    case_id: str
    condition_id: str
    condition_smiles: str
    predicted_yield_pct: float
    strategy_used: str
    min_history_pairs: int


def read_query(content):
    reader = csv.DictReader(io.StringIO(content.decode('utf-8-sig'), newline=''), strict=True)
    fields = reader.fieldnames or []
    if len(fields) != len(set(fields)) or set(fields) != set(INPUT_FIELDS):
        raise ValueError('Expected the six amide-v1 candidate fields without experimental outcomes.')
    rows = list(reader)
    if any(None in row or not all(row.values()) for row in rows):
        raise ValueError('Empty or malformed candidate fields.')
    mixtures = {}
    for row in rows:
        mix = recipe(row['condition_smiles']).fragments
        if mixtures.setdefault(row['condition_id'], mix) != mix:
            raise ValueError(f"Conflicting formulations for {row['condition_id']}")
    return group_rows(rows, 'candidates')


def forecasts_for(content, groups):
    expected = {r['case_id'] for rows in groups.values() for r in rows}
    values, invalid, _ = parse_prediction_ids(content, expected)
    if invalid or values.keys() != expected:
        raise ValueError('Every candidate needs one finite forecast between 0 and 100.')
    return values


def ranked_candidates(rows, forecasts):
    ordered = sorted((Candidate(r['case_id'], r['condition_id'], r['condition_smiles'], forecasts[r['case_id']])
                      for r in rows), key=lambda c: (-c.forecast, c.condition_id))
    unique = {}
    for candidate in ordered:
        unique.setdefault(candidate.mixture, candidate)
    return list(unique.values())


class ResponseHistory:
    def __init__(self, training):
        # A substrate pair contributes at most one value per canonical formulation.
        measurements = defaultdict(lambda: defaultdict(list))
        structures = defaultdict(set)
        for rows in training.values():
            key = pair_identity(rows[0])
            panel = measurements[key]
            structures[key].add((rows[0]['amine_smiles'], rows[0]['acid_smiles']))
            for row in rows:
                value = float(row['yield_pct'])
                if not 0 <= value <= 100:
                    raise ValueError(f"Invalid training yield for {row['case_id']}")
                panel[recipe(row['condition_smiles']).fragments].append(value)
        self.pairs = sorted(measurements)
        self.fingerprints = [tuple(fingerprint(s) for s in min(structures[key])) for key in self.pairs]
        mixtures = sorted({m for panel in measurements.values() for m in panel})
        self.columns = {m: j for j, m in enumerate(mixtures)}
        self.yields = np.full((len(self.pairs), len(mixtures)), np.nan)
        for i, pair in enumerate(self.pairs):
            for m, values in measurements[pair].items():
                self.yields[i, self.columns[m]] = median(values)

    def match(self, row, candidates):
        substrates = set(pair_identity(row))
        eligible = [i for i, pair in enumerate(self.pairs) if substrates.isdisjoint(pair)]
        counts = np.isfinite(self.yields[eligible]).sum(axis=0)
        indices = [self.columns.get(c.mixture) for c in candidates]
        support = min(0 if j is None else int(counts[j]) for j in indices)
        return eligible, indices, support

    def deviations(self, eligible, columns):
        # Preserve joint departures from average formulation and substrate performance.
        observed = self.yields[eligible]
        present = np.isfinite(observed)
        column_sizes = np.maximum(present.sum(axis=0), 1)
        residual = observed - np.nansum(observed, axis=0) / column_sizes
        row_sizes = present.sum(axis=1)
        residual -= (np.nansum(residual, axis=1) / row_sizes)[:, None]
        residual -= np.nansum(residual, axis=0) / column_sizes
        return np.nan_to_num(residual[:, columns])

    def paired_third(self, row, candidates, eligible, columns):
        ranked = candidates[:BUDGET]
        if len(candidates) <= BUDGET:
            return ranked
        amine, acid = (fingerprint(row[role + '_smiles']) for role in ('amine', 'acid'))
        # Equal similarities keep the identity order of the training pairs.
        nearest = sorted(eligible, key=lambda i: -(DataStructs.TanimotoSimilarity(amine, self.fingerprints[i][0])
                                                  + DataStructs.TanimotoSimilarity(acid, self.fingerprints[i][1])))
        observed = self.yields[np.ix_(nearest, columns)]
        complete = observed[np.isfinite(observed[:, :3]).all(axis=1)]
        anchor = np.max(complete[:, :2], axis=1)
        original = np.maximum(anchor, complete[:, 2])
        third = ranked[2]
        best_gain = 0.0
        for j, alternative in enumerate(candidates[BUDGET:], BUDGET):
            gap = ranked[2].forecast - alternative.forecast
            if gap > MAX_FORECAST_GAP:
                break
            neighbors = np.flatnonzero(np.isfinite(complete[:, j]))[:MAX_NEIGHBORS]
            if len(neighbors) < MIN_HISTORY:
                continue
            replaced = np.maximum(anchor[neighbors], complete[neighbors, j])
            gain = float(np.mean(replaced - original[neighbors])) - FORECAST_GAP_PENALTY * gap
            if gain > best_gain:
                third, best_gain = alternative, gain
        return [*ranked[:2], third]


def complementary(candidates, deviations, scale):
    """Greedily maximize the expected best of three under joint historical scenarios."""
    if deviations is None or len(candidates) <= 1:
        return candidates[:BUDGET]
    forecasts = np.asarray([c.forecast for c in candidates])
    scenarios = np.clip(forecasts + scale * deviations, 0, 100)
    indices = [0]
    best = scenarios[:, 0]
    while len(indices) < min(BUDGET, len(candidates)):
        gains = np.maximum(scenarios - best[:, None], 0).mean(axis=0)
        gains[indices] = -np.inf
        index = int(np.argmax(gains))  # Candidates are in forecast, then ID order.
        indices.append(index)
        best = np.maximum(best, scenarios[:, index])
    return [candidates[i] for i in indices]


def recommendations(history, groups, forecasts, strategy, scale):
    if strategy not in ('ranked', 'complementary', 'paired_third'):
        raise ValueError(f'Unknown recommendation strategy {strategy}')
    for pair, rows in groups.items():
        candidates = ranked_candidates(rows, forecasts)
        eligible, columns, support = history.match(rows[0], candidates)
        method = 'ranked_fallback' if strategy != 'ranked' and support < MIN_HISTORY else strategy
        selected = candidates[:BUDGET]
        if method == 'complementary':
            selected = complementary(candidates, history.deviations(eligible, columns), scale)
        elif method == 'paired_third':
            selected = history.paired_third(rows[0], candidates, eligible, columns)
        for rank, c in enumerate(selected, 1):
            yield Choice(pair, rank, *c, method, support)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('train', 'inputs', 'predictions', 'output'):
        parser.add_argument('--' + name, type=Path, required=True)
    parser.add_argument('--strategy', choices=('ranked', 'complementary', 'paired_third'), default='ranked')
    args = parser.parse_args()
    _, training = load(args.train)
    groups = read_query(args.inputs.read_bytes())
    forecasts = forecasts_for(args.predictions.read_bytes(), groups)
    choices = list(recommendations(ResponseHistory(training), groups, forecasts, args.strategy,
                                   POLICY['static_three_scale']))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.writer(stream, lineterminator='\n')
        writer.writerow(Choice._fields)
        writer.writerows(choices)


if __name__ == '__main__':
    main()

"""Replay budgeted amide condition selection using only observations already revealed."""

from __future__ import annotations

import csv
import hashlib
import io
import json
import random
from collections import defaultdict
from collections.abc import Callable, Iterator, Mapping, Sequence
from functools import partial
from itertools import chain, combinations
from math import fsum, isclose, isfinite
from pathlib import Path
from statistics import fmean
from tempfile import TemporaryDirectory
from types import MappingProxyType
from typing import NamedTuple
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from .dataset import ROOT, Case, Dataset
from .scoring import evaluate, read_predictions


FROZEN_PRIOR = ROOT / "reports" / "astra-amide-v2" / "validation.csv"
FROZEN_SHA256 = "2d426560457fd96cf418f132ade18888b97b38c88a8fbdd645543eea55bbbfaf"
MAX_BUDGET = 5
RANDOM_SEEDS = range(100)
RIDGE_VARIANCE = 100.0  # Square percentage points, fixed before validation.
STRATEGIES = ("random", "fixed", "feedback")

Scores = Mapping[str, float]
Picker = Callable[[Scores, Scores], str]
Slopes = dict[str, dict[str, float]]


class Trial(NamedTuple):
    strategy: str
    seed: int | None
    pair_id: str
    step: int
    case_id: str
    condition_id: str
    initial_yield_pct: float
    revealed_yield_pct: float
    best_so_far_pct: float


class PairBudget(NamedTuple):
    strategy: str
    pair_id: str
    budget: int
    runs: int
    mean_best_yield_pct: float
    mean_regret_pp: float


class Budget(NamedTuple):
    strategy: str
    budget: int
    eligible_pairs: int
    mean_best_yield_pct: float | None
    mean_regret_pp: float | None


def training_slopes(cases: Sequence[Case]) -> Slopes:
    """Fit directional slopes on jointly measured training pairs, both ways."""
    profiles = defaultdict(dict)
    for case in cases:
        profiles[case.condition_id][case.pair_id] = case.yield_pct

    slopes = {condition: {} for condition in profiles}
    for a, b in combinations(sorted(profiles), 2):
        common = sorted(profiles[a].keys() & profiles[b].keys())
        if len(common) < 2:
            continue
        x = [profiles[a][pair] for pair in common]
        y = [profiles[b][pair] for pair in common]
        x_mean, y_mean = fmean(x), fmean(y)
        cross = fsum((u - x_mean) * (v - y_mean) for u, v in zip(x, y))
        penalty = len(common) * RIDGE_VARIANCE
        slopes[a][b] = cross / (fsum((u - x_mean) ** 2 for u in x) + penalty)
        slopes[b][a] = cross / (fsum((v - y_mean) ** 2 for v in y) + penalty)
    return slopes


def ranked_choice(prior: Scores, observed: Scores, *, slopes: Slopes | None = None) -> str:
    def score(condition: str) -> float:
        if not observed or slopes is None:
            return prior[condition]
        update = fmean(slopes.get(source, {}).get(condition, 0.0) * (value - prior[source])
                       for source, value in observed.items())
        return min(100.0, max(0.0, prior[condition] + update))

    return min((c for c in prior if c not in observed), key=lambda c: (-score(c), c))


def rollout(prior: Scores, choose: Picker, reveal: Callable[[str], float], budget: int) -> dict[str, float]:
    """Only the evaluator owns reveal(). A strategy sees predictions and its own past measurements."""
    observed = {}
    candidates = MappingProxyType(prior)
    observations = MappingProxyType(observed)
    for _ in range(min(budget, len(prior))):
        condition = choose(candidates, observations)
        if condition not in prior or condition in observed:
            raise ValueError(f"Strategy selected an unknown or repeated condition: {condition}")
        value = reveal(condition)
        if not isfinite(value) or not 0 <= value <= 100:
            raise ValueError(f"Invalid measured yield for {condition}")
        observed[condition] = value
    return observed


def pair_rollouts(pair: str, prior: Scores, reveal: Callable[[str], float], slopes: Slopes,
                  seeds: Sequence[int]) -> Iterator[tuple[str, int | None, dict[str, float]]]:
    yield "fixed", None, rollout(prior, ranked_choice, reveal, MAX_BUDGET)
    yield "feedback", None, rollout(prior, partial(ranked_choice, slopes=slopes), reveal, MAX_BUDGET)
    for seed in seeds:
        order = sorted(prior)
        random.Random(f"amide-closed-loop-v1/{seed}/{pair}").shuffle(order)
        yield "random", seed, rollout(prior, lambda _, seen: order[len(seen)], reveal, MAX_BUDGET)


def replay(training: Sequence[Case], cases: Sequence[Case], predictions: Scores,
           seeds: Sequence[int] = RANDOM_SEEDS, *, extra_pickers: Mapping[str, Picker] | None = None
           ) -> tuple[list[Trial], list[PairBudget], list[Budget]]:
    extra_pickers = extra_pickers or {}
    if set(extra_pickers).intersection(STRATEGIES):
        raise ValueError("Extra strategies must have distinct names.")
    slopes = training_slopes(training)
    groups = defaultdict(dict)
    for case in cases:
        groups[case.pair_id][case.condition_id] = case
    trials = []
    for pair, members in sorted(groups.items()):
        prior = {c: predictions[case.case_id] for c, case in members.items()}
        measured = {c: case.yield_pct for c, case in members.items()}
        baseline = pair_rollouts(pair, prior, measured.__getitem__, slopes, seeds)
        extra = ((name, None, rollout(prior, pick, measured.__getitem__, MAX_BUDGET))
                 for name, pick in extra_pickers.items())
        for strategy, seed, history in chain(baseline, extra):
            best = 0.0
            for step, (condition, value) in enumerate(history.items(), 1):
                best = max(best, value)
                trials.append(Trial(strategy, seed, pair, step, members[condition].case_id, condition,
                                    prior[condition], value, best))

    # Unrevealed outcomes enter the regret calculation only after all trajectories finish.
    optima = {p: max(case.yield_pct for case in rows.values()) for p, rows in groups.items()}
    samples = defaultdict(list)
    for trial in trials:
        samples[trial.strategy, trial.pair_id, trial.step].append(trial.best_so_far_pct)
    pairs = []
    for (strategy, pair, budget), values in sorted(samples.items()):
        best = fmean(values)
        pairs.append(PairBudget(strategy, pair, budget, len(values), best, optima[pair] - best))

    curve = []
    for strategy in (*STRATEGIES, *extra_pickers):
        for budget in range(1, MAX_BUDGET + 1):
            eligible = [r for r in pairs if r.strategy == strategy and r.budget == budget]
            curve.append(Budget(strategy, budget, len(eligible),
                                fmean(r.mean_best_yield_pct for r in eligible) if eligible else None,
                                fmean(r.mean_regret_pp for r in eligible) if eligible else None))
    return trials, pairs, curve


def csv_bytes(record_type, rows) -> bytes:
    buffer = io.StringIO(newline="")
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerow(record_type._fields)
    writer.writerows(rows)
    return buffer.getvalue().encode("utf-8")


def write_bundle(output: Path, files: dict[str, bytes]) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as temp:
        archive = Path(temp) / "result.zip"
        with ZipFile(archive, "w") as bundle:
            for name, data in files.items():
                bundle.writestr(ZipInfo(name, (1980, 1, 1, 0, 0, 0)), data, compress_type=ZIP_DEFLATED)
        archive.replace(output)


def run_validation(dataset: Dataset, prior_path: Path, output: Path | None) -> dict:
    cases = dataset.splits["validation"]
    predictions, invalid, prior_digest = read_predictions(prior_path, cases)
    if invalid or len(predictions) != len(cases):
        raise ValueError("每个验证条件都需要一条 0 至 100 的有效初始预测。")
    if prior_path.resolve() == FROZEN_PRIOR.resolve() and prior_digest != FROZEN_SHA256:
        raise ValueError("冻结的 Astra 验证预测与发布指纹不一致。")

    training = dataset.splits["train"]
    trials, pairs, curve = replay(training, cases, predictions)
    third = next(r for r in curve if r.strategy == "fixed" and r.budget == 3)
    eligible = {r.pair_id for r in pairs if r.strategy == "fixed" and r.budget == 3}
    reference = None
    if eligible:
        reference = evaluate([c for c in cases if c.pair_id in eligible], predictions).top3_regret_pp
        if not isclose(reference, third.mean_regret_pp, abs_tol=1e-10):
            raise ValueError("静态排名三次预算的结果与原评分器不符。")

    files = {"curve.csv": csv_bytes(Budget, curve), "pairs.csv": csv_bytes(PairBudget, pairs),
             "trajectories.csv": csv_bytes(Trial, trials)}
    metadata = {
        "protocol": "amide-closed-loop-v1", "benchmark": dataset.version, "split": "validation",
        "dataset_sha256": dataset.digest, "prior_sha256": prior_digest,
        "train_pairs": len({c.pair_id for c in training}), "train_cases": len(training),
        "validation_pairs": len({c.pair_id for c in cases}), "validation_cases": len(cases),
        "trajectory_steps": len(trials), "reported_budgets": [1, 3, 5],
        "random_seeds": list(RANDOM_SEEDS), "rng_key": "amide-closed-loop-v1/{seed}/{pair_id}",
        "ridge_variance_pp2": RIDGE_VARIANCE, "minimum_joint_training_pairs": 2,
        "official_static_top3_regret_pp": reference,
        "sha256": {name: hashlib.sha256(content).hexdigest() for name, content in files.items()},
    }
    files["run.json"] = (json.dumps(metadata, indent=2) + "\n").encode()
    if output is None:
        name = "validation.zip" if prior_digest == FROZEN_SHA256 else f"validation-{prior_digest[:12]}.zip"
        output = ROOT / "benchmark" / "runs" / dataset.version / "closed-loop" / name
    write_bundle(output, files)
    return {"archive": str(output), "validation_pairs": metadata["validation_pairs"],
            "official_static_top3_regret_pp": reference,
            "results": [r._asdict() for r in curve if r.budget in metadata["reported_budgets"]]}

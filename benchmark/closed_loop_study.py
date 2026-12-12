"""Compare a train-calibrated GP and expected improvement against the frozen amide replay."""

import gzip
import hashlib
import json
from collections import Counter, defaultdict
from math import isclose
from pathlib import Path
from statistics import fmean
from typing import NamedTuple
from zipfile import ZipFile

import numpy as np

from data.download import sha256
from .closed_loop import MAX_BUDGET, PairBudget, Trial, csv_bytes, replay, rollout, write_bundle
from .condition_gp import ConditionGP
from .dataset import MANIFEST, ROOT, Case, Dataset
from .scoring import evaluate, parse_predictions


REPORT = ROOT / "reports/amide-closed-loop/literature"
PRIORS = ROOT / "reports/astra-amide-v2"
MECHANISM = ROOT / "reports/astra-mechanism-series"
PROTOCOL = REPORT / "protocol.json"


class Calibration(NamedTuple):
    pair_id: str
    training_pairs: int
    shrinkage: float
    choices: str
    best_at_three_pct: float


class Residual(NamedTuple):
    pair_id: str
    condition_id: str
    observed_minus_prior_pp: float


class HitRate(NamedTuple):
    strategy: str
    budget: int
    eligible_pairs: int
    mean_best_yield_pct: float
    mean_regret_pp: float
    attainable_70_pairs: int
    hit_70_pct: float
    within_5pp_pct: float


class Comparison(NamedTuple):
    strategy: str
    comparator: str
    budget: int
    pairs: int
    delta_pp: float
    low95_pp: float
    high95_pp: float
    wins: int
    ties: int
    losses: int
    bootstrap_nonempty: int


def checked_predictions(raw, cases, digest, *, complete=True):
    values, invalid, found = parse_predictions(raw, cases)
    if found != digest or invalid or not values or (complete and len(values) != len(cases)):
        raise ValueError("Archived forecast digest, validity or coverage mismatch.")
    return values


def calibrate(training: list[Case], protocol):
    artifact = MECHANISM / "start-oof.csv.gz"
    if sha256(artifact) != protocol["train_oof_gzip_sha256"]:
        raise ValueError("Training OOF archive differs from the study protocol.")
    predictions, invalid, _ = parse_predictions(gzip.decompress(artifact.read_bytes()), training)
    profiles = defaultdict(dict)
    actual = defaultdict(dict)
    molecules = {}
    for row in training:
        if row.case_id in predictions:
            profiles[row.pair_id][row.condition_id] = predictions[row.case_id]
            actual[row.pair_id][row.condition_id] = row.yield_pct
            molecules[row.pair_id] = {row.amine_smiles, row.acid_smiles}
    if (invalid or len(predictions) != 4280 or len(profiles) != 57
            or any(r.case_id not in predictions for r in training if r.pair_id in profiles)):
        raise ValueError("Expected the complete archived OOF forecasts on 57 training pairs.")
    errors = {p: {c: y - profiles[p][c] for c, y in row.items()} for p, row in actual.items()}
    noise = protocol["noise_variance_pp2"]
    calibration = []
    scores = {}
    for shrinkage in protocol["shrinkage_grid"]:
        found = []
        for pair, prior in sorted(profiles.items()):
            allowed = {p: row for p, row in errors.items() if molecules[p].isdisjoint(molecules[pair])}
            model = ConditionGP(allowed, shrinkage, noise)
            history = rollout(prior, model.ei_choice, actual[pair].__getitem__, protocol["primary_budget"])
            found.append(max(history.values()))
            calibration.append(Calibration(pair, len(allowed), shrinkage, "|".join(history), found[-1]))
        scores[shrinkage] = fmean(found)
    selected = max(scores, key=lambda s: (scores[s], s))
    bank = [Residual(p, c, row[c]) for p, row in sorted(errors.items()) for c in sorted(row)]
    return ConditionGP(errors, selected, noise), selected, scores, calibration, bank


def cohorts(dataset: Dataset, protocol):
    for name in ("validation", "test"):
        cases = dataset.splits[name]
        raw = (PRIORS / f"{name}.csv").read_bytes()
        yield name, cases, checked_predictions(raw, cases, protocol["prior_sha256"][name])

    with ZipFile(MECHANISM / "submissions.zip") as archive:
        raw = archive.read("supplementary/start.csv")
    excluded = dataset.splits["excluded"]
    predictions = checked_predictions(raw, excluded, protocol["prior_sha256"]["cross"], complete=False)
    cases = [c for c in excluded if c.case_id in predictions]
    pair_ids = {c.pair_id for c in cases}
    train_molecules = {s for c in dataset.splits["train"] for s in (c.amine_smiles, c.acid_smiles)}
    if (len(cases) != 3842 or len(pair_ids) != 52 or
            any(r.case_id not in predictions for r in excluded if r.pair_id in pair_ids) or
            any(train_molecules.intersection((r.amine_smiles, r.acid_smiles)) for r in cases)):
        raise ValueError("Supplementary forecast membership or substrate holdout mismatch.")
    yield "cross", cases, predictions


def cluster_weights(pair_ids, molecules, spec):
    """Resample amines and acids separately; apply identical weights to each strategy."""
    rng = np.random.default_rng(spec["seed"])
    weights = np.ones((spec["draws"], len(pair_ids)))
    for role in (0, 1):
        levels, ix = np.unique([molecules[p][role] for p in pair_ids], return_inverse=True)
        n = len(levels)
        weights *= rng.multinomial(n, np.full(n, 1 / n), size=spec["draws"])[:, ix]
    valid = weights.sum(axis=1) > 0
    weights = weights[valid]
    return weights / weights.sum(axis=1, keepdims=True)


def diagnostics(cases, trials, pairs, curve, protocol):
    optima = defaultdict(float)
    molecules = {}
    for case in cases:
        optima[case.pair_id] = max(optima[case.pair_id], case.yield_pct)
        molecules[case.pair_id] = (case.amine_smiles, case.acid_smiles)
    high, near = protocol["high_yield_pct"], protocol["near_best_pp"]
    high_hits, near_hits = Counter(), Counter()
    for r in trials:
        key = (r.strategy, r.pair_id, r.step)
        high_hits[key] += r.best_so_far_pct >= high
        near_hits[key] += optima[r.pair_id] - r.best_so_far_pct <= near
    by_budget = defaultdict(dict)
    for r in pairs:
        by_budget[r.strategy, r.budget][r.pair_id] = r
    rates = []
    for r in curve:
        rows = by_budget[r.strategy, r.budget]
        if rows:
            def rate(counter):
                return 100 * fmean(counter[r.strategy, p, r.budget] / row.runs for p, row in rows.items())
            rates.append(HitRate(*r, sum(optima[p] >= high for p in rows), rate(high_hits), rate(near_hits)))

    contrasts = [("fixed", "random"), ("feedback", "fixed"), ("gp_mean", "fixed"),
                 ("gp_ei", "fixed"), ("gp_ei", "gp_mean")]
    comparisons = []
    for k in range(1, MAX_BUDGET + 1):
        ids = sorted(by_budget["fixed", k])
        if not ids:
            continue
        weights = cluster_weights(ids, molecules, protocol["uncertainty"])
        for method, comparator in contrasts:
            change = np.array([by_budget[method, k][p].mean_best_yield_pct
                               - by_budget[comparator, k][p].mean_best_yield_pct for p in ids])
            low, upper = np.quantile(np.sum(weights * change, axis=1), protocol["uncertainty"]["interval"])
            wins, losses = int((change > 1e-9).sum()), int((change < -1e-9).sum())
            comparisons.append(Comparison(method, comparator, k, len(ids), fmean(change), float(low),
                                          float(upper), wins, len(ids) - wins - losses, losses, len(weights)))
    return rates, comparisons


def run_study(dataset: Dataset, output: Path | None) -> dict:
    protocol = json.loads(PROTOCOL.read_text(encoding="utf-8"))
    if dataset.digest != protocol["data_sha256"] or sha256(MANIFEST) != protocol["split_manifest_sha256"]:
        raise ValueError("Study requires the registered dataset and split manifest.")
    model, selected, cv, calibration, bank = calibrate(dataset.splits["train"], protocol)
    files = {"protocol.json": PROTOCOL.read_bytes(), "calibration.csv": csv_bytes(Calibration, calibration),
             "training-residuals.csv": csv_bytes(Residual, bank)}
    model_card = {"shrinkage": selected, "noise_variance_pp2": protocol["noise_variance_pp2"],
                  "bank_sha256": hashlib.sha256(files["training-residuals.csv"]).hexdigest(),
                  "source_oof_sha256": protocol["train_oof_gzip_sha256"]}
    files["model.json"] = (json.dumps(model_card, indent=2) + "\n").encode()
    info = {"protocol_sha256": sha256(PROTOCOL), "selected_shrinkage": selected, "training_cv_best_pct": cv,
            "training_oof_pairs": 57, "training_oof_cases": 4280, "cohorts": {}}
    primary = {}
    start, stop = protocol["random_seeds"]
    pickers = {"gp_mean": model.mean_choice, "gp_ei": model.ei_choice}
    for name, cases, predictions in cohorts(dataset, protocol):
        trials, pairs, curve = replay(dataset.splits["train"], cases, predictions, range(start, stop + 1),
                                      extra_pickers=pickers)
        rates, comparisons = diagnostics(cases, trials, pairs, curve, protocol)
        third = next(r for r in curve if r.strategy == "fixed" and r.budget == 3)
        eligible = {r.pair_id for r in pairs if r.strategy == "fixed" and r.budget == 3}
        official = evaluate([c for c in cases if c.pair_id in eligible], predictions).top3_regret_pp
        if not isclose(official, third.mean_regret_pp, abs_tol=1e-10):
            raise ValueError(f"Frozen three-step ranking differs from the original scorer on {name}.")
        info["cohorts"][name] = {"pairs": len({c.pair_id for c in cases}), "cases": len(cases),
                                 "steps": len(trials), "official_top3_regret_pp": official}
        primary[name] = next(r for r in comparisons if r.strategy == protocol["primary_strategy"]
                             and r.comparator == "fixed" and r.budget == protocol["primary_budget"])
        for filename, record, rows in [("trajectories", Trial, trials), ("pairs", PairBudget, pairs),
                                        ("metrics", HitRate, rates), ("comparisons", Comparison, comparisons)]:
            files[f"{name}/{filename}.csv"] = csv_bytes(record, rows)
    info["primary_comparison"] = {k: v._asdict() for k, v in primary.items()}
    info["retained_policy"] = ("gp_ei" if primary["validation"].delta_pp > 0 and primary["test"].low95_pp > 0
                               else "fixed")
    info["sha256"] = {name: hashlib.sha256(data).hexdigest() for name, data in files.items()}
    files["run.json"] = (json.dumps(info, indent=2) + "\n").encode()
    destination = output or ROOT / "benchmark/runs" / dataset.version / "closed-loop/literature.zip"
    write_bundle(destination, files)
    return {"archive": str(destination), "selected_shrinkage": selected,
            "retained_policy": info["retained_policy"], "primary_comparison": info["primary_comparison"]}

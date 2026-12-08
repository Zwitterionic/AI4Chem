"""Build train-only baselines and score a submission."""

from __future__ import annotations

import csv
import hashlib
import io
from collections import Counter, defaultdict
from dataclasses import dataclass
from math import isfinite
from pathlib import Path
from statistics import mean, median

from .dataset import Case


PREDICTION_FIELDS = ("case_id", "predicted_yield_pct")
CASE_SCORE_FIELDS = (
    "case_id", "pair_id", "condition_id", "yield_pct", "predicted_yield_pct",
    "absolute_error_pp", "status", "source_indices",
)
PAIR_SCORE_FIELDS = (
    "pair_id", "cases", "valid_predictions", "mae_pp", "top3_regret_pp",
    "best_measured_yield_pct", "best_recommended_yield_pct", "recommended_case_ids",
)
YIELD_POINTS = 60
RANKING_POINTS = 40
MAX_ERROR = 100.0


@dataclass(frozen=True)
class Evaluation:
    mae_pp: float
    top3_regret_pp: float
    coverage: dict
    case_rows: list[tuple]
    pair_rows: list[tuple]


def median_predictions(
    train: list[Case], cases: list[Case], *, per_condition: bool = True
) -> dict[str, float]:
    overall = median(case.yield_pct for case in train)
    if not per_condition:
        return {case.case_id: overall for case in cases}

    by_condition: dict[str, list[float]] = defaultdict(list)
    for case in train:
        by_condition[case.condition_id].append(case.yield_pct)
    medians = {condition: median(values) for condition, values in by_condition.items()}
    return {case.case_id: medians.get(case.condition_id, overall) for case in cases}


def read_predictions(path: Path, cases: list[Case]) -> tuple[dict[str, float], set[str], str]:
    return parse_predictions(path.read_bytes(), cases)


def parse_predictions(content: bytes, cases: list[Case]) -> tuple[dict[str, float], set[str], str]:
    return parse_prediction_ids(content, {case.case_id for case in cases})


def parse_prediction_ids(content: bytes, expected_ids: set[str]) -> tuple[dict[str, float], set[str], str]:
    seen: set[str] = set()
    invalid: set[str] = set()
    predictions: dict[str, float] = {}

    with io.StringIO(content.decode("utf-8-sig"), newline="") as source:
        reader = csv.DictReader(source, strict=True)
        fields = reader.fieldnames or []
        if not all(field in fields for field in PREDICTION_FIELDS) or len(set(fields)) != len(fields):
            raise ValueError("预测 CSV 需要 case_id 和 predicted_yield_pct 两列，列名不能重复。")

        for row in reader:
            if None in row:
                raise ValueError(f"预测 CSV 第 {reader.line_num} 行的字段数量超出表头。")
            case_id = (row["case_id"] or "").strip()
            if case_id not in expected_ids:
                raise ValueError(f"预测 CSV 第 {reader.line_num} 行的 case_id 不属于所选划分。")
            if case_id in seen:
                raise ValueError(f"预测 CSV 重复提交了 case_id {case_id}。")
            seen.add(case_id)

            raw_value = (row["predicted_yield_pct"] or "").strip()
            if raw_value == "":
                continue
            try:
                value = float(raw_value)
            except ValueError:
                invalid.add(case_id)
                continue
            if not isfinite(value) or not 0 <= value <= 100:
                invalid.add(case_id)
                continue
            predictions[case_id] = value

    return predictions, invalid, hashlib.sha256(content).hexdigest()


def evaluate(
    cases: list[Case], predictions: dict[str, float], invalid_ids: set[str] | None = None
) -> Evaluation:
    invalid_ids = invalid_ids or set()
    by_pair: dict[str, list[Case]] = defaultdict(list)
    for case in cases:
        by_pair[case.pair_id].append(case)

    statuses: Counter[str] = Counter()
    case_rows = []
    pair_rows = []
    pair_errors = []
    pair_regrets = []
    for pair_id, candidates in by_pair.items():
        errors = []
        scored = []
        for case in candidates:
            prediction = predictions.get(case.case_id)
            if prediction is None:
                error = MAX_ERROR
                status = "invalid" if case.case_id in invalid_ids else "missing"
            else:
                error = abs(prediction - case.yield_pct)
                status = "valid"
                scored.append((case, prediction))
            errors.append(error)
            statuses[status] += 1
            case_rows.append((
                case.case_id, pair_id, case.condition_id, case.yield_pct, prediction,
                error, status, "|".join(map(str, case.source_indices)),
            ))

        k = min(3, len(candidates))
        recommended = sorted(scored, key=lambda item: (-item[1], item[0].condition_id))[:k]
        best_measured = max(case.yield_pct for case in candidates)
        best_recommended = max((case.yield_pct for case, _ in recommended), default=None)
        if len(recommended) < k:
            regret = MAX_ERROR
        else:
            regret = best_measured - best_recommended

        mae = mean(errors)
        pair_errors.append(mae)
        pair_regrets.append(regret)
        pair_rows.append((
            pair_id, len(candidates), len(scored), mae, regret, best_measured, best_recommended,
            "|".join(case.case_id for case, _ in recommended),
        ))

    return Evaluation(
        mae_pp=mean(pair_errors),
        top3_regret_pp=mean(pair_regrets),
        coverage={
            "cases": len(cases),
            "valid": statuses["valid"],
            "missing": statuses["missing"],
            "invalid": statuses["invalid"],
            "percent": round(100 * statuses["valid"] / len(cases), 4),
        },
        case_rows=case_rows,
        pair_rows=pair_rows,
    )


def points(loss: float, baseline_loss: float, weight: int) -> float:
    if baseline_loss == 0:
        return float(weight) if loss == 0 else 0.0
    return weight * max(0.0, 1.0 - loss / (2 * baseline_loss))


def score_summary(evaluation: Evaluation, reference: Evaluation) -> dict:
    yield_score = points(evaluation.mae_pp, reference.mae_pp, YIELD_POINTS)
    ranking_score = points(evaluation.top3_regret_pp, reference.top3_regret_pp, RANKING_POINTS)
    return {
        "score": round(yield_score + ranking_score, 4),
        "substrate_pairs": len(evaluation.pair_rows),
        "yield_prediction": {
            "points": round(yield_score, 4),
            "max_points": YIELD_POINTS,
            "mae_pp": round(evaluation.mae_pp, 6),
            "baseline_mae_pp": round(reference.mae_pp, 6),
        },
        "condition_ranking": {
            "points": round(ranking_score, 4),
            "max_points": RANKING_POINTS,
            "top3_regret_pp": round(evaluation.top3_regret_pp, 6),
            "baseline_top3_regret_pp": round(reference.top3_regret_pp, 6),
        },
        "coverage": evaluation.coverage,
    }

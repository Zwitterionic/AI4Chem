"""Choose one untried condition from a user's forecasts and completed observations."""

import csv
import hashlib
import io
import json
from collections import defaultdict
from math import isfinite
from pathlib import Path
from zipfile import ZipFile

from .closed_loop import MAX_BUDGET, ranked_choice
from .dataset import ROOT


ARCHIVE = ROOT / "reports/amide-closed-loop/literature/results.zip"
DEFAULT_BUDGET = 3


def condition_values(path: Path, field: str) -> dict[str, float]:
    with path.open(encoding="utf-8-sig", newline="") as source:
        reader = csv.DictReader(source, strict=True)
        headers = reader.fieldnames or []
        if not {"condition_id", field}.issubset(headers) or len(headers) != len(set(headers)):
            raise ValueError(f"{path.name} 需要 condition_id 和 {field} 两列且列名唯一。")
        values = {}
        for row in reader:
            condition = (row["condition_id"] or "").strip()
            if None in row or not condition or condition in values:
                raise ValueError(f"{path.name} 第 {reader.line_num} 行的条件缺失、重复或字段过多。")
            value = float(row[field] or "")
            if not isfinite(value) or not 0 <= value <= 100:
                raise ValueError(f"{field} 必须是 0 至 100 的有限数值。")
            values[condition] = value
    return values


def frozen_gp():
    from .condition_gp import ConditionGP

    with ZipFile(ARCHIVE) as z:
        model = json.loads(z.read("model.json"))
        data = z.read("training-residuals.csv")
    if hashlib.sha256(data).hexdigest() != model["bank_sha256"]:
        raise ValueError("训练误差归档的指纹不符。")
    bank = defaultdict(dict)
    for r in csv.DictReader(io.StringIO(data.decode())):
        bank[r["pair_id"]][r["condition_id"]] = float(r["observed_minus_prior_pp"])
    return ConditionGP(bank, model["shrinkage"], model["noise_variance_pp2"])


def next_condition(candidates: Path, observations: Path | None, strategy: str, budget: int = DEFAULT_BUDGET) -> dict:
    if strategy not in ("fixed", "gp_mean", "gp_ei"):
        raise ValueError("未知的条件选择策略。")
    if not 1 <= budget <= MAX_BUDGET:
        raise ValueError(f"预算必须在 1 至 {MAX_BUDGET} 次之间。")
    prior = condition_values(candidates, "predicted_yield_pct")
    seen = condition_values(observations, "yield_pct") if observations else {}
    if not prior or not seen.keys() <= prior.keys():
        raise ValueError("需要非空候选集，已做实验的编号必须来自此候选集。")
    if len(seen) > budget:
        raise ValueError(f"已做实验数超出设定的 {budget} 次预算。")
    result = {"strategy": strategy, "budget": budget, "tried": len(seen), "best_seen_pct": max(seen.values(), default=None)}
    if len(seen) == min(budget, len(prior)):
        return {**result, "status": "complete", "next_condition_id": None}
    if not seen or strategy == "fixed":
        choice = ranked_choice(prior, seen)
    else:
        chosen = frozen_gp().best_forecast(prior, seen, "ei" if strategy == "gp_ei" else "mean")
        choice = chosen.condition
        result.update({"posterior_mean_pct": chosen.mean, "posterior_sd_pp": chosen.sd,
                       "expected_improvement_pp": chosen.ei})
    return {**result, "status": "choose", "next_condition_id": choice, "initial_yield_pct": prior[choice]}

"""Rank isolated-yield experiments with operating parameters or a stereochemical target."""

import argparse
import hashlib
import json
import math
from pathlib import Path

from . import astra


NUMERIC = {"acid_equiv", "amine_equiv", "activator_equiv", "base_equiv", "amine_concentration_M",
           "time_min", "temperature_c"}
CATEGORICAL = {"agitation", "temperature_profile"}
ENDPOINTS = {"isolated_amide", "combined_isolated_amides"}
API = "https://api.openai.com/v1/responses"
DIRECT_YIELD = ("Predict the experimentally isolated amide yield (0-100%) for every option. "
                "For combined_isolated_amides predict the total isolated stereoisomer mixture.")
PROCESS = ("Compare options as matched experiments on the same substrates. Establish a common recipe expectation, "
           "then compare changes in concentration, equivalents, agitation, thermal history and exposure time. "
           "When only one factor changes, compare that pair before reasoning about confounded changes. Weigh "
           "productive acyl transfer against hydrolysis, reagent depletion, side reactions and recovery in workup. "
           "The useful direction and size of a change depend on the substrates and recipe; do not assume that "
           "stronger activation, heating, ultrasound, longer time or greater concentration always helps. "
           "Leave unreported fields unknown. Give one isolated-yield estimate per physical option.")
DIRECT_STEREO = ("Estimate the fraction (0-100%) of the specified target stereoisomer in the isolated amide "
                 "under each condition. Return assessable=100 when a directional estimate can be made, "
                 "otherwise assessable=0 and target_pct=0 as an unused placeholder.")
STEREO = ("Follow the specified stereocentre from substrate to product. Distinguish loss of configuration "
          "through reversible activation, base-assisted deprotonation or oxazolone formation from stereochemical "
          "selection by a chiral partner. Consider protecting group, acidity of the alpha proton, lifetime of "
          "activated intermediates, base, temperature and nucleophile trapping. A high coupling yield supplies "
          "no evidence of stereoretention. er is the target fraction in an enantiomer pair; dr compares the "
          "specified diastereomers. Do not convert either to ee, infer the target from the major peak, or assume "
          "that unreported purity meets a target. When target assignment or stereochemical information cannot "
          "support even a prediction, mark that option unassessable. Predicted fractions are estimates, never assays.")


def number(value):
    return type(value) in (int, float) and math.isfinite(value)


def nonempty(value):
    return isinstance(value, str) and bool(value.strip())


def validate(panel):
    required = {"acid", "amine", "endpoint", "candidates"}
    if (not isinstance(panel, dict) or not required <= panel.keys() <= required | {"goal", "common"}
            or panel["endpoint"] not in ENDPOINTS
            or (panel.get("common") is not None and not isinstance(panel["common"], str))
            or not all(nonempty(panel[k]) for k in ("acid", "amine"))):
        raise ValueError("Expected substrate identities, common conditions and a supported isolated-yield endpoint")
    if not isinstance(panel["candidates"], dict) or not panel["candidates"]:
        raise ValueError("At least one physical candidate with a distinct ID is required")
    for cid, entry in panel["candidates"].items():
        if (not nonempty(cid) or not isinstance(entry, dict) or set(entry) != {"recipe", "operations"}
                or not nonempty(entry["recipe"]) or not isinstance(entry["operations"], dict)):
            raise ValueError("Each candidate needs an ID, a recipe and a mapping of operating conditions")
        for key, value in entry["operations"].items():
            if key not in NUMERIC | CATEGORICAL:
                raise ValueError(f"Unknown operation: {key}")
            if value is None:
                continue
            if key in NUMERIC:
                if not number(value) or (key != "temperature_c" and value < 0):
                    raise ValueError(f"Invalid numerical operation: {key}")
            elif not nonempty(value):
                raise ValueError(f"Invalid categorical operation: {key}")
    if "goal" in panel:
        goal = panel["goal"]
        if (not isinstance(goal, dict) or set(goal) != {"kind", "target", "minimum_target_pct"}
                or goal["kind"] not in ("er", "dr") or not nonempty(goal["target"])
                or not number(goal["minimum_target_pct"]) or not 0 <= goal["minimum_target_pct"] <= 100):
            raise ValueError("Specify er or dr, the target configuration, and its minimum percentage")


def read_panels(path):
    def unique(pairs):
        obj = {}
        for key, value in pairs:
            if key in obj:
                raise ValueError(f"Duplicate JSON key: {key}")
            obj[key] = value
        return obj

    data = json.loads(path.read_bytes(), object_pairs_hook=unique)
    if not isinstance(data, dict) or not data or not all(nonempty(k) for k in data):
        raise ValueError("Supply a nonempty mapping of named panels")
    return data


def jobs(panel, replicate=1, *, controls=False):
    validate(panel)
    order = sorted(panel["candidates"], key=lambda cid: hashlib.sha256(f"{replicate}/{cid}".encode()).hexdigest())
    context = {"acid": panel["acid"], "amine": panel["amine"], "common": panel.get("common") or "",
               "endpoint": panel["endpoint"]}
    context["candidates"] = {cid: panel["candidates"][cid] for cid in order}
    prefix = f"Independent blind batch {replicate}. Use only these reaction inputs.\n"

    def job(instructions, fields, data):
        return prefix + instructions + "\n" + astra.compact(data), {cid: fields for cid in order}

    result = {"process_yield": job(DIRECT_YIELD + " " + PROCESS, ["yield_pct"], context)}
    if "goal" in panel:
        stereo_context = {**context, "goal": panel["goal"]}
        fields = ["assessable", "target_pct"]
        result["guided_stereo"] = job(DIRECT_STEREO + " " + STEREO, fields, stereo_context)
        if controls:
            result["direct_stereo"] = job(DIRECT_STEREO, fields, stereo_context)
    elif controls:
        result["direct_yield"] = job(DIRECT_YIELD, ["yield_pct"], context)
    return result


def process_portfolio(candidates, yields, budget=3):
    if budget < 1 or not yields or yields.keys() != candidates.keys():
        raise ValueError("Provide a positive budget and one yield per physical candidate")
    ops = {cid: record["operations"] for cid, record in candidates.items()}
    spans = {}
    for key in sorted(NUMERIC | CATEGORICAL):
        observed = {op[key] for op in ops.values() if op.get(key) is not None}
        if len(observed) > 1:
            spans[key] = max(observed) - min(observed) if key in NUMERIC else None

    def distance(a, b):
        differences = []
        for field, span in spans.items():
            x, y = ops[a].get(field), ops[b].get(field)
            if x is not None and y is not None:
                differences.append(abs(x - y) / span if span is not None else float(x != y))
        return sum(differences) / max(1, len(spans))

    remaining = sorted(yields, key=lambda c: (-yields[c], c))
    chosen = [remaining.pop(0)]
    while remaining and len(chosen) < budget:
        eligible = [c for c in remaining if yields[c] >= yields[remaining[0]] - 10]
        winner = min(eligible, key=lambda c: (-min(distance(c, prev) for prev in chosen), -yields[c], c))
        remaining.remove(winner)
        chosen.append(winner)
    return chosen


def stereo_decision(yields, estimates, threshold):
    if yields.keys() != estimates.keys() or not number(threshold) or not 0 <= threshold <= 100:
        raise ValueError("Threshold or stereo candidate IDs are invalid")
    for values in estimates.values():
        if (values["assessable"] not in (0, 100) or not number(values["target_pct"])
                or not 0 <= values["target_pct"] <= 100 or (values["assessable"] == 0 and values["target_pct"] != 0)):
            raise ValueError("An unassessable option requires an explicit zero flag and placeholder")
    feasible = [c for c, v in estimates.items() if v["assessable"] == 100 and v["target_pct"] >= threshold]
    ranked = sorted(feasible, key=lambda c: (-yields[c], c))
    return {"status": "predicted_match" if ranked else "abstain", "condition_id": ranked[0] if ranked else None,
            "predicted_eligible": ranked}


def recommendation(panel, answers, budget=3):
    yields = {c: v["yield_pct"] for c, v in answers["process_yield"].items()}
    out = {"endpoint": panel["endpoint"], "predicted_yield_pct": yields}
    if "goal" in panel:
        out["goal"] = panel["goal"]
        stereo = answers["guided_stereo"]
        out["target_predictions_pct"] = {c: v["target_pct"] if v["assessable"] else None for c, v in stereo.items()}
        out["stereo_decision"] = stereo_decision(yields, stereo, panel["goal"]["minimum_target_pct"])
    else:
        out["process_choices"] = process_portfolio(panel["candidates"], yields, budget)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True, help="JSON object keyed by substrate/recipe panel ID")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--cache", type=Path, default=Path("benchmark/runs/panel-api"))
    parser.add_argument("--budget", type=int, default=3)
    args = parser.parse_args()
    if args.budget < 1:
        parser.error("The budget must be positive")
    data = read_panels(args.inputs)
    plan = {p: jobs(panel) for p, panel in data.items()}
    output = {}
    for p, batch in plan.items():
        answers = {k: astra.fetch(job, args.cache) for k, job in batch.items()}
        output[p] = recommendation(data[p], answers, args.budget)
    astra.save_json(args.output, output)


if __name__ == "__main__":
    main()

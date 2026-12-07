"""Score sealed physical recommendations against published yields and target fractions."""

import csv
import itertools
import json
from collections import Counter, defaultdict
from math import isfinite
from statistics import fmean
from zipfile import ZipFile

from data.download import sha256
from .process_stereo import DATA, PROTOCOL, THRESHOLDS, inputs


def percentage(text):
    value = float(text)
    if not isfinite(value) or not 0 <= value <= 100:
        raise ValueError("A measured percentage must be finite and in [0,100]")
    return value


def ratio_status(value, threshold):
    """Compare the fraction of the named isomer with an inclusive target, preserving censoring."""
    if value.strip().lower() in ("", "nd", "trace", "unverified"):
        return "unknown"
    for op in (">=", "<=", ">", "<"):
        if value.startswith(op):
            bound = percentage(value[len(op):])
            if (op == ">" and bound == 100) or (op == "<" and bound == 0):
                raise ValueError("Empty target fraction interval")
            if op in (">", ">="):
                return "pass" if bound >= threshold else "unknown"
            if threshold == 0:
                return "pass"
            return "fail" if bound < threshold or (op == "<" and bound == threshold) else "unknown"
    if ".." in value:
        low, high = map(percentage, value.split(".."))
        if low > high:
            raise ValueError("Reversed target fraction interval")
        return "pass" if low >= threshold else "fail" if high < threshold else "unknown"
    return "pass" if percentage(value) >= threshold else "fail"


def measured(data):
    path = DATA / "measured.csv"
    if sha256(path) != PROTOCOL["measurements_sha256"]:
        raise ValueError("Measured data differ from the registered source transcription")
    labels = defaultdict(dict)
    with path.open() as stream:
        for r in csv.DictReader(stream):
            pid, cid = r["panel_id"], r["condition_id"]
            expected = data[pid].get("goal", {}).get("kind", "")
            if (cid not in data[pid]["candidates"] or cid in labels[pid] or r["ratio_kind"] != expected
                    or (r["target_fraction"] and not expected)):
                raise ValueError("Measurement ID or stereochemical endpoint does not match its candidate")
            labels[pid][cid] = (percentage(r["yield_pct"]) if r["yield_pct"] else None, r["target_fraction"])
    if any(labels[pid].keys() != panel["candidates"].keys() for pid, panel in data.items()):
        raise ValueError("Missing reference row. Keep unknowns explicit")
    return labels


def process_rows(record, truth):
    values = {c: v[0] for c, v in truth.items()}
    if any(v is None for v in values.values()) or len(values) < 3 or max(values.values()) == 0:
        raise ValueError("Process scoring requires three measured candidates and a positive attainable yield")
    oracle = max(values.values())
    metrics = {}
    for method, ids in record["choices"].items():
        if len(ids) != 3 or len(set(ids)) != 3 or not set(ids) <= values.keys():
            raise ValueError("Invalid three-choice submission")
        y = record["yield_estimates"]["direct" if method == "direct" else "guided"]
        if y.keys() != values.keys():
            raise ValueError("Missing yield estimate")
        metrics[method] = (values[ids[0]], max(values[c] for c in ids), fmean(abs(y[c]-v) for c, v in values.items()))
    metrics["random"] = (fmean(values.values()), fmean(max(triple) for triple in itertools.combinations(values.values(), 3)), None)
    return [{"method": m, "n": len(values), "oracle": oracle, "first_yield": first, "best_three_yield": best,
             "regret_pp": oracle-best, "score": 100*best/oracle, "mae_pp": mae}
            for m, (first, best, mae) in metrics.items()]


def stereo_rows(record, truth, threshold):
    status = {c: ratio_status(value, threshold) if yield_pct is not None else "unknown"
              for c, (yield_pct, value) in truth.items()}
    eligible = {c for c in truth if status[c] != "unknown"}
    passing = {c for c in eligible if status[c] == "pass"}
    oracle = max((truth[c][0] for c in passing), default=None)
    if len(eligible) < 2:
        reason = "fewer_than_two_verified_candidates"
    elif not passing:
        reason = "no_verified_feasible_candidate"
    elif oracle == 0:
        reason = "zero_feasible_yield"
    else:
        reason = "scored"
    stats = {"threshold": threshold, "verified": len(eligible), "unknown": len(truth)-len(eligible),
             "passing": len(passing), "oracle_feasible_yield": oracle, "score_status": reason}
    rows = []
    for arm, ordered in record["rankings"][str(threshold)].items():
        if len(set(ordered)) != len(ordered) or not set(ordered) <= truth.keys():
            raise ValueError("Invalid stereochemical ranking")
        choice = ordered[0] if ordered else None
        verified = next((c for c in ordered if c in eligible), None)
        decision = status[verified] if verified else "abstain"
        utility = truth[verified][0] if decision == "pass" else 0
        rows.append({**stats, "method": arm, "unrestricted_choice": choice,
                     "unrestricted_status": status[choice] if choice else "abstain",
                     "verified_choice": verified, "verified_status": decision,
                     "chosen_yield_pct": truth[choice][0] if choice else None,
                     "score": 100*utility/oracle if reason == "scored" else None})
    rows.append({**stats, "method": "random", "unrestricted_choice": None, "unrestricted_status": "expectation",
                 "verified_choice": None, "verified_status": "expectation", "chosen_yield_pct": None,
                 "score": 100*sum(truth[c][0] for c in passing)/len(eligible)/oracle if reason == "scored" else None})
    return rows


def group(rows, fields):
    result = defaultdict(list)
    for r in rows:
        result[tuple(r[k] for k in fields)].append(r)
    return result


def summarize(process, stereo):
    metrics = ("first_yield", "best_three_yield", "regret_pp", "score", "mae_pp")
    ops = {m: {k: fmean(r[k] for r in rs) if rs[0][k] is not None else None for k in metrics}
           for (m,), rs in group(process, ("method",)).items()}
    goals = []
    for (kind, t, m), rs in group(stereo, ("ratio_kind", "threshold", "method")).items():
        scored = [r for r in rs if r["score"] is not None]
        goals.append({"kind": kind, "threshold": t, "method": m, "scored_panels": len({r["panel"] for r in scored}),
                      "score": fmean(r["score"] for r in scored) if scored else None,
                      "verified_decisions_scored_panels": dict(Counter(r["verified_status"] for r in scored)),
                      "unrestricted_all_panels": dict(Counter(r["unrestricted_status"] for r in rs))})
    return {"process": ops, "stereo": goals}


def score(archive, work):
    data = inputs()
    labels = measured(data)
    with ZipFile(archive) as z:
        records, audit = (json.loads(z.read(k)) for k in ("predictions.json", "audit.json"))
    expected = {(rep, pid) for rep in range(1, PROTOCOL["replicates"] + 1) for pid in data}
    if (len(records) != len(expected) or {(r["replicate"], r["panel"]) for r in records} != expected
            or audit["inputs_sha256"] != PROTOCOL["inputs_sha256"]):
        raise ValueError("Invalid frozen prediction roster")
    process, stereo = [], []
    for r in records:
        pid = r["panel"]
        keys = {"panel": pid, "replicate": r["replicate"]}
        if pid in PROTOCOL["process_panels"]:
            process.extend({**keys, **row} for row in process_rows(r, labels[pid]))
        else:
            for t in THRESHOLDS:
                stereo.extend({**keys, "ratio_kind": data[pid]["goal"]["kind"], **row}
                              for row in stereo_rows(r, labels[pid], t))
    report = {"predictions_sha256": sha256(archive), "api": audit, **summarize(process, stereo),
              "process_detail": process, "stereo_detail": stereo}
    work.mkdir(parents=True, exist_ok=True)
    (work / "scores.json").write_text(json.dumps(report, indent=2, ensure_ascii=False, allow_nan=False) + "\n")
    print(json.dumps(report["process"]))
    print(json.dumps([r for r in report["stereo"] if r["threshold"] == 95]))

"""Replay direct Astra decisions on independently published isolated amide yields."""

import argparse
import csv
import gzip
import hashlib
import json
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
from math import isfinite
from pathlib import Path
from statistics import fmean

from skills.amide_coupling import astra
from .dataset import ROOT


PANEL = ROOT / "test_data/amide-temporal-yields"
REPORT = ROOT / "reports/amide-closed-loop/temporal"
WORK = ROOT / "benchmark/runs/amide-v1/temporal/isolated"
PROMPT = ("Estimate the isolated yield (0 to 100 percent) of the target amide under each untried condition. "
          "Your goal is to find the highest isolated yield in at most three choices for this substrate pair. "
          "Reason from the chemistry and any completed measurements given here. Return one numeric estimate "
          "per remaining condition; larger numbers will be tried first.\n")


def run(inputs, measured, fetch):
    def one_pair(pair):
        panel, labels = inputs[pair], measured[pair]
        if set(panel["candidates"]) != set(labels) or not all(isfinite(v) and 0 <= v <= 100 for v in labels.values()):
            raise ValueError("Panel membership or isolated yield is invalid.")
        observed, calls = {}, []
        for step in range(1, 4):
            remaining = sorted(panel["candidates"].keys() - observed.keys())
            context = {"substrate_and_options": panel, "completed_yields_pct": observed, "untried": remaining}
            job = (PROMPT + astra.compact(context), {pair: remaining})
            values, proof = fetch(pair, step, job)
            astra.checked_values({pair: values}, job[1])
            choice = max(remaining, key=values.get)
            if step == 1:
                initial = values
            calls.append({"pair_id": pair, "step": step, "chosen": choice,
                          "predictions": values, "observed_before": dict(observed), **proof})
            observed[choice] = labels[choice]
        fixed = sorted(initial, key=lambda c: (-initial[c], c))[:3]
        data = {"pair_id": pair, "candidates": len(labels), "initial_mae": fmean(abs(initial[c] - labels[c]) for c in labels),
                "fixed": fixed, "fixed_best": max(labels[c] for c in fixed), "adaptive": list(observed),
                "adaptive_best": max(observed.values()), "oracle": max(labels.values()),
                "random_best": fmean(max(sample) for sample in combinations(labels.values(), 3))}
        return calls, data

    with ThreadPoolExecutor(max_workers=3) as pool:
        outputs = list(pool.map(one_pair, sorted(inputs)))
    return [call for calls, _ in outputs for call in calls], [row for _, row in outputs]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--live", action="store_true", help="Make tool-free API requests; default replays the released responses")
    parser.add_argument("--work", type=Path, default=WORK)
    args = parser.parse_args()
    inputs = json.loads((PANEL / "inputs.json").read_bytes())
    measured = {p: {} for p in inputs}
    with (PANEL / "measured.csv").open() as f:
        for row in csv.DictReader(f):
            values = measured[row["pair_id"]]
            if row["condition_id"] in values:
                raise ValueError("Duplicate measured condition.")
            values[row["condition_id"]] = float(row["isolated_yield_pct"])
    if not args.live:
        saved = json.loads(gzip.decompress((REPORT / "isolated-responses.json.gz").read_bytes()))
        lookup = {(r["pair_id"], r["step"]): r for r in saved}

    def fetch(pair, step, job):
        fingerprint = hashlib.sha256(job[0].encode()).hexdigest()
        if args.live:
            record = astra.fetch_record(job, args.work / "api", model=astra.MODEL, effort="medium",
                                        endpoint="https://api.openai.com/v1/responses", key_env="OPENAI_API_KEY")
            return record["values"][pair], {"prompt_sha256": fingerprint, "request_sha256": record["request_sha256"],
                                            "response_id_sha256": hashlib.sha256(record["response_id"].encode()).hexdigest()}
        prior = lookup[pair, step]
        if prior["prompt_sha256"] != fingerprint:
            raise ValueError("Archived model request does not match the current inputs and history.")
        return prior["predictions"], {k: prior[k] for k in ("prompt_sha256", "request_sha256", "response_id_sha256")}

    calls, result = run(inputs, measured, fetch)
    args.work.mkdir(parents=True, exist_ok=True)
    path = args.work / "isolated-responses.json.gz"
    path.write_bytes(gzip.compress(json.dumps(calls, sort_keys=True, separators=(",", ":")).encode(), mtime=0))
    (args.work / "isolated-summary.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

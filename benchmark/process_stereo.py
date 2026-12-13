"""Register, run and replay the two isolated-amide recommendation tests."""

import argparse
import hashlib
import json
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path
from zipfile import ZipFile

from data.download import sha256
from skills.amide_coupling import astra, panels
from .closed_loop import write_bundle
from .dataset import ROOT


DATA = ROOT / "test_data/amide-process-stereo"
REPORT = ROOT / "reports/amide-process-stereo"
WORK = ROOT / "benchmark/runs/amide-process-stereo-v1/specialist"
PROTOCOL = json.loads((REPORT / "protocol.json").read_bytes())
THRESHOLDS = (90, 95, 99)


def encode(data):
    return (json.dumps(data, ensure_ascii=False, allow_nan=False, sort_keys=True, separators=(",", ":")) + "\n").encode()


def inputs():
    path = DATA / "inputs.json"
    if sha256(path) != PROTOCOL["inputs_sha256"]:
        raise ValueError("Input panel differs from the registered version")
    data = panels.read_panels(path)
    if set(data) != set(PROTOCOL["process_panels"] + PROTOCOL["stereo_panels"]):
        raise ValueError("Incorrect roster")
    return data


def requests(data):
    for rep in range(1, PROTOCOL["replicates"] + 1):
        for pid, panel in sorted(data.items()):
            for method, job in panels.jobs(panel, rep, controls=True).items():
                payload = {"model": PROTOCOL["model"], "input": job[0], "reasoning": {"effort": PROTOCOL["effort"]},
                           **astra.response_settings(job[1])}
                digest = hashlib.sha256(astra.compact(payload).encode()).hexdigest()
                yield (rep, pid, method), digest, job


def fetch(work, workers):
    if workers < 1:
        raise ValueError("A positive worker count is required")
    work.mkdir(exist_ok=True, parents=True)
    start, cache = work / "start.txt", work / "api"
    if not start.exists():
        if cache.exists() and any(cache.iterdir()):
            raise ValueError("Starting a replicate requires an empty cache")
        with start.open("x") as f:
            f.write(datetime.now(timezone.utc).isoformat() + "\n")
    begun = datetime.fromisoformat(start.read_text().strip())
    batch = {digest: job for _, digest, job in requests(inputs())}

    def one(digest):
        rec = astra.fetch_record(batch[digest], cache, model=PROTOCOL["model"], effort=PROTOCOL["effort"],
                                 endpoint=panels.API, key_env="OPENAI_API_KEY")
        if rec["request_sha256"] != digest or datetime.fromisoformat(rec["completed_utc"]) < begun:
            raise ValueError("Request fingerprint or time differs from this replicate")
        return {**{k: rec[k] for k in ("model", "completed_utc", "attempts", "usage", "values")},
                "response_id_sha256": hashlib.sha256(rec["response_id"].encode()).hexdigest()}

    records = {}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        pending = {pool.submit(one, digest): digest for digest in batch}
        for future in as_completed(pending):
            records[pending[future]] = future.result()
            if len(records) % 10 == 0 or len(records) == len(batch):
                print(f"Verified {len(records)}/{len(batch)} specialist responses", flush=True)
    write_bundle(work / "responses.zip", {"records.json": encode(records), "start.txt": start.read_bytes()})


def ranked(panel, answers):
    public = panels.recommendation(panel, answers)
    guided_yields = public["predicted_yield_pct"]
    sorted_by_yield = sorted(guided_yields, key=lambda c: (-guided_yields[c], c))
    if "goal" not in panel:
        direct = {c: v["yield_pct"] for c, v in answers["direct_yield"].items()}
        return {"yield_estimates": {"direct": direct, "guided": guided_yields},
                "choices": {"direct": sorted(direct, key=lambda c: (-direct[c], c))[:3],
                            "guided_yield": sorted_by_yield[:3], "portfolio": public["process_choices"]}}
    rankings = {}
    for t in THRESHOLDS:
        choices = {"yield_only": sorted_by_yield}
        for method in ("direct_stereo", "guided_stereo"):
            decision = panels.stereo_decision(guided_yields, answers[method], t)
            choices[method] = decision["predicted_eligible"]
        rankings[str(t)] = choices
    return {"yield_estimates": guided_yields, "direct_stereo": answers["direct_stereo"],
            "guided_stereo": answers["guided_stereo"], "rankings": rankings}


def forecast(archive, output):
    data = inputs()
    with ZipFile(archive) as z:
        records = json.loads(z.read("records.json"))
        started = datetime.fromisoformat(z.read("start.txt").decode().strip())
    answers, used = {}, set()
    ids = [r["response_id_sha256"] for r in records.values()]
    if len(ids) != len(set(ids)):
        raise ValueError("Duplicate API response ID")
    for (rep, pid, method), digest, job in requests(data):
        r = records[digest]
        if r["model"].lower() != PROTOCOL["model"] or datetime.fromisoformat(r["completed_utc"]) < started:
            raise ValueError("Invalid archived API model or completion time")
        answers.setdefault((rep, pid), {})[method] = astra.checked_values(r["values"], job[1])
        used.add(digest)
    if used != records.keys():
        raise ValueError("Unexpected requests in archive")
    rows = [{"replicate": rep, "panel": pid, **ranked(data[pid], methods)} for (rep, pid), methods in answers.items()]
    audit = {"model": PROTOCOL["model"], "reasoning": PROTOCOL["effort"], "tools": [],
             "request_count": len(records), "started_utc": started.isoformat(),
             "last_response_utc": max(r["completed_utc"] for r in records.values()),
             "attempts": sum(r["attempts"] for r in records.values()),
             "tokens": {k: sum(r["usage"][k] for r in records.values()) for k in ("input_tokens", "output_tokens")},
             "response_archive_sha256": sha256(archive), "inputs_sha256": PROTOCOL["inputs_sha256"]}
    write_bundle(output, {"predictions.json": encode(rows), "audit.json": encode(audit)})
    print(f"Sealed {len(rows)} panel replicates: {sha256(output)}", flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=("fetch", "forecast", "score"))
    p.add_argument("--work", type=Path, default=WORK)
    p.add_argument("--responses", type=Path)
    p.add_argument("--predictions", type=Path)
    p.add_argument("--workers", type=int, default=5)
    args = p.parse_args()
    if args.action == "fetch":
        fetch(args.work, args.workers)
    elif args.action == "forecast":
        forecast(args.responses or args.work / "responses.zip", args.work / "predictions.zip")
    else:
        from .process_stereo_scoring import score
        score(args.predictions or args.work / "predictions.zip", args.work)


if __name__ == "__main__":
    main()

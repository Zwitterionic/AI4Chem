"""Run or replay the paired Astra API score test with the published amide Skill."""

import argparse
import csv
import hashlib
import io
import json
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path
from statistics import fmean
from zipfile import ZipFile

import numpy as np

from data.download import DESTINATION, sha256
from skills.amide_coupling import astra, predict
from skills.amide_coupling.role_retrieval import align_query_conditions
from . import role_retrieval as roles
from .closed_loop import write_bundle
from .closed_loop_study import cluster_weights
from .dataset import EVALUATION_SPLITS, load_dataset
from .partner_models import INPUT_HASHES, build_jobs, collect_predictions
from .scoring import PREDICTION_FIELDS, RANKING_POINTS, YIELD_POINTS, evaluate, median_predictions, parse_predictions, points, score_summary


REPORT = roles.REPORT / "api-repeat"
POLICY = json.loads((REPORT / "protocol.json").read_text())
DEFAULT_WORK = predict.DATA / "role-api-repeat"
OFFICIAL = ("direct", "frozen", "role")


def panels(standard_only=False):
    paths = {s: predict.DATA / f"{s}_inputs.csv" for s in EVALUATION_SPLITS}
    paths["train"] = predict.DATA / "train.csv"
    if any(sha256(p) != INPUT_HASHES[s] for s, p in paths.items()):
        raise ValueError("Prepared inputs differ from the released CSVs")
    rows, train = predict.load(paths["train"])
    families = roles.families(rows)
    for split in EVALUATION_SPLITS:
        blind, query = predict.load(paths[split])
        if not roles.molecules(train).isdisjoint(roles.molecules(query)):
            raise ValueError("Substrate leakage")
        yield split, train, query
        if split == "test" and not standard_only:
            for family, held in roles.family_panels(blind):
                subset = {p: [r for r in rs if families[r["condition_id"]] != family] for p, rs in train.items()}
                yield family, {p: rs for p, rs in subset.items() if rs}, held


def panel_jobs(name, train, query):
    query, aliases = align_query_conditions(train, query)
    if any(c != original for c, original in aliases.items()):
        raise ValueError("The released benchmark should have one case per formulation")
    history = predict.HistoricalData(train, query)
    jobs, identities = build_jobs(train, query, history, site_skill=True)
    if name not in EVALUATION_SPLITS:
        train_recipes = {roles.recipe(r["condition_smiles"]).fragments for rows in train.values() for r in rows}
        if any(roles.recipe(r["condition_smiles"]).fragments in train_recipes for rows in query.values() for r in rows):
            raise ValueError("A withheld formulation has a chemical equivalent in training")
        jobs = {k: job for k, job in jobs.items() if not k.startswith("direct/")}
        for key, (prompt, _) in jobs.items():
            if key.startswith("retrieval/"):
                payload = json.loads(prompt.rstrip().rsplit("\n\n", 1)[1])
                for context in payload["substrate_pairs"].values():
                    if context["reference_pairs_amine_acid_similarity"] or any(context["same_condition_training_yields_pct"].values()):
                        raise ValueError("A withheld family supplied historical outcomes to the API")
    return history, jobs, identities


def fingerprint(job, model=POLICY["model"]):
    payload = {"model": model, "input": job[0], "reasoning": {"effort": POLICY["reasoning"]},
               **astra.response_settings(job[1])}
    return hashlib.sha256(astra.compact(payload).encode()).hexdigest()


def encoded(obj):
    return (json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n").encode()


def fetch(work, workers, standard_only=False, *, model=POLICY["model"]):
    if workers < 1:
        raise ValueError("workers must be positive")
    work.mkdir(parents=True, exist_ok=True)
    start = work / "start.txt"
    cache = work / "api"
    if not start.exists():
        if cache.exists() and any(cache.iterdir()):
            raise ValueError("Choose a fresh directory to start a new API replicate")
        with start.open("x") as stream:
            stream.write(datetime.now(timezone.utc).isoformat() + "\n")
    begun = datetime.fromisoformat(start.read_text().strip())
    unique, membership = {}, {}
    for name, train, query in panels(standard_only):
        _, jobs, _ = panel_jobs(name, train, query)
        for key, job in jobs.items():
            digest = fingerprint(job, model)
            unique[digest] = job
            membership[f"{name}/{key}"] = digest
    print(f"{len(unique)} unique requests across {len(membership)} panel batches", flush=True)
    def one(digest):
        rec = astra.fetch_record(unique[digest], cache, model=model, effort=POLICY["reasoning"],
                                 endpoint=POLICY["endpoint"], key_env="OPENAI_API_KEY")
        if rec["request_sha256"] != digest or datetime.fromisoformat(rec["completed_utc"]) < begun:
            raise ValueError("Request record predates this replicate or has the wrong fingerprint")
        return {**{k: rec[k] for k in ("model", "completed_utc", "values", "usage", "attempts")},
                "response_id_sha256": hashlib.sha256(rec["response_id"].encode()).hexdigest()}

    records = {}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        pending = {pool.submit(one, digest): digest for digest in unique}
        for future in as_completed(pending):
            records[pending[future]] = future.result()
            if len(records) % 15 == 0 or len(records) == len(unique):
                print(f"Verified {len(records)}/{len(unique)} requests", flush=True)
    if len({r["response_id_sha256"] for r in records.values()}) != len(records):
        raise ValueError("A response ID was reused across different requests")
    write_bundle(work / "responses.zip", {"membership.json": encoded(membership), "responses.json": encoded(records),
                                          "start.txt": start.read_bytes()})


def table(fields, rows):
    buf = io.StringIO(newline="")
    writer = csv.writer(buf, lineterminator="\n")
    writer.writerow(fields)
    writer.writerows(rows)
    return buf.getvalue().encode()


def forecast(response_zip, output, standard_only=False, *, model=POLICY["model"], include_stages=False):
    with ZipFile(response_zip) as z:
        records = json.loads(z.read("responses.json"))
        membership = json.loads(z.read("membership.json"))
        start = z.read("start.txt").decode().strip()
    if (len({r["response_id_sha256"] for r in records.values()}) != len(records)
            or any(datetime.fromisoformat(r["completed_utc"]) < datetime.fromisoformat(start) for r in records.values())):
        raise ValueError("Repeated response identifier or response predating this replicate")
    seen = set()
    files, cold, support = {}, [], {}
    for name, train, query in panels(standard_only):
        h, jobs, identities = panel_jobs(name, train, query)
        answers = {}
        sites = {role: {} for role in astra.PROPERTIES}
        for key, job in jobs.items():
            digest = fingerprint(job, model)
            address = f"{name}/{key}"
            if membership[address] != digest or records[digest]["model"].casefold() != model:
                raise ValueError(f"Archived request mismatch: {address}")
            seen.add(address)
            values = astra.checked_values(records[digest]["values"], job[1])
            answers[key] = values
            if key.startswith("site-"):
                for code, props in values.items():
                    role, smiles = identities[code]
                    sites[role][smiles] = props
        query = h.query
        qr = [r for rs in query.values() for r in rs]
        tr = [r for rs in train.values() for r in rs]
        raw = collect_predictions(query, answers, "retrieval")
        profile = predict.profile_predictions(train, query, sites)
        calibrated = predict.calibrate_retrieval(query, raw, h.regression(tr, qr))
        frozen = predict.fuse_profile(query, profile, calibrated)
        role, evidence = predict.add_role_precedents(h, sites, profile, calibrated, frozen, evidence=True)
        support[name] = dict(Counter(r["status"] for r in evidence.values()))
        if name in EVALUATION_SPLITS:
            forecasts = {"direct": collect_predictions(query, answers, "direct"), "frozen": frozen, "role": role}
            if include_stages:
                forecasts.update(retrieval=raw, calibrated=calibrated, site_profile=profile)
            for method, pred in forecasts.items():
                files[f"{name}/{method}.csv"] = table(PREDICTION_FIELDS, sorted(pred.items()))
        else:
            base = roles.ingredient_baseline(tr, qr)
            for r in qr:
                c = r["case_id"]
                cold.append(roles.Prediction(name, r["pair_id"], c, r["condition_id"], frozen[c], role[c],
                                             base[c], evidence[c]["status"], evidence[c]["precedent_count"]))
    if seen != membership.keys() or set(membership.values()) != records.keys():
        raise ValueError("Unused or missing archived requests")
    if not standard_only:
        files["predictions.csv"] = table(roles.Prediction._fields, cold)
    files["support.json"] = encoded(support)
    files["audit.json"] = encoded({
        "model": model, "reasoning": POLICY["reasoning"], "tools": POLICY["tools"], "endpoint": POLICY["endpoint"],
        "started_utc": start, "last_response_utc": max(r["completed_utc"] for r in records.values()),
        "response_archive_sha256": sha256(response_zip), "unique_requests": len(records), "panel_batch_uses": len(membership),
        "token_usage": {k: sum(r["usage"][k] for r in records.values()) for k in ("input_tokens", "output_tokens")},
        "attempts_per_success": dict(Counter(r["attempts"] for r in records.values()))})
    write_bundle(output, files)
    print(f"Sealed predictions {sha256(output)}", flush=True)


def cold_score(predictions, dataset):
    """Apply the official points function with fold-local reference losses and pair-first macro averaging."""
    test = {c.case_id: c for c in dataset.splits["test"]}
    _, blind = predict.load(predict.DATA / "test_inputs.csv")
    expected = {f: {r["case_id"] for rs in q.values() for r in rs} for f, q in roles.family_panels(
        [r for rs in blind.values() for r in rs])}
    by_family = defaultdict(dict)
    for r in predictions:
        c, family = r["case_id"], r["family"]
        if (c in by_family[family] or c not in expected.get(family, set()) or test[c].pair_id != r["pair_id"]
                or test[c].condition_id != r["condition_id"]):
            raise ValueError("Unknown or duplicate held-out forecast")
        by_family[family][c] = r
    if {f: set(rs) for f, rs in by_family.items()} != expected:
        raise ValueError("Incomplete held-family roster")
    methods = (*roles.METHODS, "median")
    pair_losses = {m: defaultdict(list) for m in methods}
    detail, family_summary = [], {}
    for family, rows in sorted(by_family.items()):
        samples = [test[c] for c in sorted(rows)]
        train = [c for c in dataset.splits["train"] if roles.recipe(c.condition_smiles).family != family]
        ref = median_predictions(train, samples)
        if len(set(ref.values())) != 1:
            raise ValueError("A held-out condition matched a training median")
        family_summary[family] = {"panels": len({c.pair_id for c in samples}), "candidates": len(samples),
                                  "fold_training_median": next(iter(ref.values()))}
        for m in methods:
            values = ref if m == "median" else {c: float(r[m]) for c, r in rows.items()}
            if not all(0 <= v <= 100 for v in values.values()):
                raise ValueError("Invalid prediction")
            ev = evaluate(samples, values)
            for row in ev.pair_rows:
                pair_losses[m][row[0]].append(row[3:5])
                detail.append((family, m, *row))
            family_summary[family][m] = {"mae_pp": ev.mae_pp, "top3_regret_pp": ev.top3_regret_pp}
    ids = sorted(pair_losses["median"])
    losses = {m: np.array([np.mean(v[p], axis=0) for p in ids]) for m, v in pair_losses.items()}

    def score_parts(row, ref):
        return (points(row[0], ref[0], YIELD_POINTS), points(row[1], ref[1], RANKING_POINTS))

    ref = losses["median"].mean(axis=0)
    summary = {}
    for m, matrix in losses.items():
        mean = matrix.mean(axis=0)
        yp, rp = score_parts(mean, ref)
        summary[m] = {"score": yp + rp, "yield_points": yp, "ranking_points": rp,
                      "mae_pp": mean[0], "top3_regret_pp": mean[1]}
    molecules = {c.pair_id: (c.amine_smiles, c.acid_smiles) for c in test.values()}
    weights = cluster_weights(ids, molecules, roles.PROTOCOL["uncertainty"])
    anchors = weights @ losses["median"]
    def score_draws(method):
        return np.array([sum(score_parts(row, ref)) for row, ref in zip(weights @ losses[method], anchors)])
    improvement = losses["frozen"][:, 1] - losses["role"][:, 1]
    diff_scores = score_draws("role") - score_draws("frozen")
    comparison = {"delta_score": summary["role"]["score"] - summary["frozen"]["score"],
                  "score_interval95": np.quantile(diff_scores, [.025, .975]).tolist(),
                  "top3_gap_reduction_pp": float(improvement.mean()),
                  "top3_reduction_interval95": np.quantile(weights @ improvement, [.025, .975]).tolist(),
                  "better_pairs": int(sum(improvement > 1e-9)), "worse_pairs": int(sum(improvement < -1e-9)),
                  "tied_pairs": int(sum(abs(improvement) <= 1e-9))}
    return {"pairs": len(ids), "panels": sum(len(g) for g in pair_losses["median"].values()),
            "cases": len(predictions), "methods": summary, "role_vs_frozen": comparison, "families": family_summary}, detail


def score(archive, work, standard_only=False):
    from .scoring import PAIR_SCORE_FIELDS

    ds = load_dataset(DESTINATION)
    result = {"predictions_sha256": sha256(archive), "official": {}}
    details = []
    with ZipFile(archive) as z:
        for split in EVALUATION_SPLITS:
            samples = ds.splits[split]
            ref = evaluate(samples, median_predictions(ds.splits["train"], samples))
            result["official"][split] = {}
            values = {}
            for method in OFFICIAL:
                pred, invalid, _ = parse_predictions(z.read(f"{split}/{method}.csv"), samples)
                if invalid or len(pred) != len(samples):
                    raise ValueError("Incomplete official submission")
                ev = evaluate(samples, pred)
                result["official"][split][method] = score_summary(ev, ref)
                details.extend((split, method, *r) for r in ev.pair_rows)
                values[method] = pred
            result["official"][split]["identical_role_vs_frozen"] = values["role"] == values["frozen"]
        expect_holdout = not standard_only
        if ("predictions.csv" in z.namelist()) != expect_holdout:
            raise ValueError("Archive and --standard-only selection disagree")
        if expect_holdout:
            result["double_holdout"], more = cold_score(roles.csv_rows(z.read("predictions.csv")), ds)
            details.extend(more)
        result["support"] = json.loads(z.read("support.json"))
        result["api"] = json.loads(z.read("audit.json"))
    work.mkdir(parents=True, exist_ok=True)
    (work / "scores.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    write_bundle(work / "pair-scores.zip", {"pairs.csv": table(("panel", "method", *PAIR_SCORE_FIELDS), details)})
    print(json.dumps({s: {m: result["official"][s][m]["score"] for m in OFFICIAL} for s in EVALUATION_SPLITS}))
    if "double_holdout" in result:
        print(json.dumps(result["double_holdout"]["methods"]))
        print(json.dumps(result["double_holdout"]["role_vs_frozen"]))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=("fetch", "forecast", "score"))
    p.add_argument("--work", type=Path, default=DEFAULT_WORK, help="Working directory for this replicate")
    p.add_argument("--responses", type=Path, help="Archived responses for offline forecasting")
    p.add_argument("--predictions", type=Path, help="Sealed forecast archive for scoring")
    p.add_argument("--standard-only", action="store_true", help="Run only the official validation and test panels")
    p.add_argument("--model", choices=(POLICY["model"], "gpt-6.3-astra"), default=POLICY["model"])
    p.add_argument("--include-stages", action="store_true", help="Also save retrieval, calibration and site-only forecasts")
    p.add_argument("--workers", type=int, default=6)
    args = p.parse_args()
    if args.model != POLICY["model"] and (not args.standard_only or args.work == DEFAULT_WORK):
        p.error("Use a separate --work directory and --standard-only for a different model")
    if args.action == "fetch":
        fetch(args.work, args.workers, args.standard_only, model=args.model)
    elif args.action == "forecast":
        forecast(args.responses or args.work / "responses.zip", args.work / "predictions.zip", args.standard_only,
                 model=args.model, include_stages=args.include_stages)
    else:
        score(args.predictions or args.work / "predictions.zip", args.work, args.standard_only)


if __name__ == "__main__":
    main()

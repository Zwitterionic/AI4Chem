"""Re-score the released partner submissions and compare matched arms on the amide-v1 splits."""

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path
from zipfile import ZipFile

import numpy as np

REPORT = Path(__file__).resolve().parent
ROOT = REPORT.parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from benchmark import partner_models as partner
from benchmark.closed_loop_study import cluster_weights
from benchmark.dataset import load_dataset
from benchmark.scoring import (RANKING_POINTS, YIELD_POINTS, evaluate, median_predictions, parse_predictions,
                               points, score_summary)
from data.download import DESTINATION, sha256
from skills.amide_coupling import astra, predict


GPT_HISTORY = ROOT / "reports/amide-progress"
ASTRA_REPEAT = ROOT / "reports/amide-process-stereo/standard"
CORE = ("direct", "retrieval", "calibrated")
SITE = ("site_profile", "site_fusion")
BOOTSTRAP = {"draws": 10000, "seed": 42}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def fingerprint(obj):
    return digest(json.dumps(obj, ensure_ascii=False, sort_keys=True, separators=(",", ":")).encode())


def write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def predictions(raw, cases, expected_digest=None):
    values, invalid, checksum = parse_predictions(raw, cases)
    if invalid or len(values) != len(cases) or (expected_digest and checksum != expected_digest):
        raise ValueError("The submission is incomplete, invalid or differs from its recorded digest")
    return values


def max_difference(left, right):
    if left.keys() != right.keys():
        raise ValueError("Forecasts cover different candidate IDs")
    return max(abs(v - right[c]) for c, v in left.items())


class SplitScores:
    def __init__(self, cases, train):
        self.cases = cases
        self.reference = evaluate(cases, median_predictions(train, cases))
        self.ids = sorted({c.pair_id for c in cases})
        structures = {c.pair_id: (c.amine_smiles, c.acid_smiles) for c in cases}
        self.weights = cluster_weights(self.ids, structures, BOOTSTRAP)
        self.anchors = self.weights @ self.losses(self.reference)
        self.results = {}

    def losses(self, evaluation):
        by_pair = {row[0]: row[3:5] for row in evaluation.pair_rows}
        return np.array([by_pair[p] for p in self.ids])

    def add(self, rid, model, suite, mode, effort, origin, ev):
        summary = score_summary(ev, self.reference)
        weighted = self.weights @ self.losses(ev)
        draws = np.array([points(m, rm, YIELD_POINTS) + points(r, rr, RANKING_POINTS)
                          for (m, r), (rm, rr) in zip(weighted, self.anchors)])
        low, high = np.quantile(draws, (.025, .975))
        self.results[rid, mode] = (summary, draws)
        return {"split": rid.split("/")[0], "run": rid, "model": model, "suite": suite, "mode": mode,
                "effort": effort, "origin": origin, "pairs": summary["substrate_pairs"],
                "valid_cases": summary["coverage"]["valid"], "coverage_pct": summary["coverage"]["percent"],
                "score": summary["score"], "ci_low": round(low, 4), "ci_high": round(high, 4),
                "yield_points": summary["yield_prediction"]["points"], "mae_pp": round(ev.mae_pp, 6),
                "ranking_points": summary["condition_ranking"]["points"],
                "top3_regret_pp": round(ev.top3_regret_pp, 6)}

    def contrast(self, rid, mode, base_rid, base_mode):
        result, draws = self.results[rid, mode]
        baseline, base_draws = self.results[base_rid, base_mode]
        low, high = np.quantile(draws - base_draws, (.025, .975))
        return {"split": rid.split("/")[0], "run": rid, "mode": mode, "reference_run": base_rid,
                "reference_mode": base_mode, "score_delta": round(result["score"] - baseline["score"], 4),
                "delta_ci_low": round(low, 4), "delta_ci_high": round(high, 4),
                "mae_delta_pp": round(result["yield_prediction"]["mae_pp"] - baseline["yield_prediction"]["mae_pp"], 6),
                "top3_regret_delta_pp": round(result["condition_ranking"]["top3_regret_pp"]
                                              - baseline["condition_ranking"]["top3_regret_pp"], 6)}


def historical_controls(split, study):
    rows = []
    if split == "validation":
        with (GPT_HISTORY / "validation-scores.csv").open() as f, ZipFile(GPT_HISTORY / "validation-submissions.zip") as z:
            for r in csv.DictReader(f):
                if r["experiment"] != "eight-models":
                    continue
                model = r["model"]
                mode = "retrieval" if r["mode"] == "original_retrieval" else r["mode"]
                y = predictions(z.read(r["archive_entry"]), study.cases, r["submission_sha256"])
                row = study.add(f"{split}/{model}/eight-models", model, "core", mode, "medium", "project",
                                evaluate(study.cases, y))
                if row["score"] != float(r["score"]):
                    raise ValueError("Historical GPT validation score mismatch")
                rows.append(row)
    rid = f"{split}/gpt-6.2-astra/dec07"
    official = json.loads((ASTRA_REPEAT / "scores.json").read_bytes())["official"][split]
    with ZipFile(ASTRA_REPEAT / "predictions.zip") as z:
        for source, mode in (("direct", "direct"), ("role", "site_fusion")):
            y = predictions(z.read(f"{split}/{source}.csv"), study.cases)
            row = study.add(rid, "gpt-6.2-astra", "dec07", mode, "medium", "project", evaluate(study.cases, y))
            if row["score"] != official[source]["score"]:
                raise ValueError("Astra reference score mismatch")
            rows.append(row)
    return rows


def verify_pipeline(split, archive, runs, study):
    """Check prompt bodies and downstream computations without making any API calls."""
    cases, reference = study.cases, study.reference
    train_rows, train = predict.load(predict.DATA / "train.csv")
    qrows, query = predict.load(predict.DATA / f"{split}_inputs.csv")
    history = predict.HistoricalData(train, query)
    jobs, _ = partner.build_jobs(train, query, history, True)
    reg = history.regression(train_rows, qrows)
    prompt_sets = {}
    for cap in (18000, 32000):
        bodies = {k: digest(partner.encoded({**partner.request_body(j), "max_output_tokens": cap}))
                  for k, j in jobs.items()}
        for suite in ("core", "site"):
            manifest = {k: v for k, v in bodies.items() if suite == "site" or k.startswith(("direct/", "retrieval/"))}
            prompt_sets[suite, fingerprint(manifest)] = (cap, len(manifest))

    def top3_sets(ev):
        return {r[0]: frozenset(r[7].split("|")) for r in ev.pair_rows}

    # Erase only discrimination by model-supplied properties. Keep the trained structural model intact.
    molecules = {role: {rs[0][role+"_smiles"] for rs in (train | query).values()} for role in astra.PROPERTIES}
    constant = {role: {mol: dict.fromkeys(astra.PROPERTIES[role], 50.0) for mol in smiles}
                for role, smiles in molecules.items()}
    control = f"{split}/constant-properties"
    control_yields = predict.profile_predictions(train, query, constant)
    control_row = study.add(control, "constant properties", "diagnostic", "site_profile", "", "project",
                            evaluate(cases, control_yields))

    rows, effects = [], []
    for rid, meta in runs.items():
        if not rid.startswith(split + "/"):
            continue
        suite = rid.split("/")[-1]
        cap, count = prompt_sets[suite, meta["batch_manifest_sha256"]]
        if count != meta["prompt_batches"]:
            raise ValueError("Prompt roster mismatch")
        ys = {mode: predictions(archive.read(f"{rid}/{mode}.csv"), cases, meta["files"][mode+".csv"])
              for mode in (*CORE, *(SITE if suite == "site" else ()))}
        calibration = predict.calibrate_retrieval(query, ys["retrieval"], reg)
        delta = max_difference(calibration, ys["calibrated"])
        if delta > 1e-8:
            raise ValueError(f"Frozen calibration mismatch in {rid}")
        audit = {"run": rid, "prompt_batch_count": count, "template_output_token_cap": cap,
                 "calibrated_max_abs_diff_pp": round(delta, 10), "fusion_from_submitted_parts_max_abs_diff_pp": "",
                 "local_profile_max_abs_diff_pp": "", "local_fusion_max_abs_diff_pp": "",
                 "local_profile_score": "", "local_fusion_score": "", "profile_changed_top3_sets": "",
                 "fusion_changed_top3_sets": ""}
        if suite == "site":
            raw = archive.read(rid + "/sites.json")
            if digest(raw) != meta["files"]["sites.json"]:
                raise ValueError("Site descriptor checksum mismatch")
            sites = json.loads(raw)
            for role, fields in astra.PROPERTIES.items():
                astra.checked_values(sites[role], {mol: list(fields) for mol in molecules[role]})
            from_parts = predict.fuse_profile(query, ys["site_profile"], ys["calibrated"])
            fusion_diff = max_difference(from_parts, ys["site_fusion"])
            if fusion_diff > 1e-8:
                raise ValueError(f"Fusion weights or submitted components differ in {rid}")
            audit["fusion_from_submitted_parts_max_abs_diff_pp"] = round(fusion_diff, 10)
            local_profile = predict.profile_predictions(train, query, sites)
            local_fusion = predict.fuse_profile(query, local_profile, calibration)
            for name, submitted, local in (("profile", ys["site_profile"], local_profile),
                                           ("fusion", ys["site_fusion"], local_fusion)):
                external = top3_sets(evaluate(cases, submitted))
                ev = evaluate(cases, local)
                audit[f"local_{name}_max_abs_diff_pp"] = round(max_difference(submitted, local), 8)
                audit[f"local_{name}_score"] = score_summary(ev, reference)["score"]
                audit[f"{name}_changed_top3_sets"] = sum(ids != external[p] for p, ids in top3_sets(ev).items())
            with_sites = study.add(rid, meta["model"], "diagnostic", "local_profile", meta["effort"],
                                   "project", evaluate(cases, local_profile))
            change = study.contrast(rid, "local_profile", control, "site_profile")
            effects.append({"split": split, "model": meta["model"], "pairs": len(study.ids),
                            "constant_profile_score": control_row["score"], "model_profile_score": with_sites["score"],
                            **{k: change[k] for k in ("score_delta", "delta_ci_low", "delta_ci_high",
                                                    "mae_delta_pp", "top3_regret_delta_pp")}})
        rows.append(audit)
    return rows, effects


def analyze(out, pipeline):
    meta = json.loads((REPORT / "provenance.json").read_bytes())
    archive = REPORT / "submissions.zip"
    ds = load_dataset(DESTINATION)
    if ds.version != meta["benchmark"] or ds.digest != meta["dataset_sha256"] or sha256(archive) != meta["predictions_archive_sha256"]:
        raise ValueError("Released data or submission archive fingerprint mismatch")
    if pipeline:
        for name, path in (("train", "train.csv"), ("validation", "validation_inputs.csv"), ("test", "test_inputs.csv")):
            if sha256(predict.DATA / path) != meta["input_sha256"][name]:
                raise ValueError("Prepare the registered input exports first")
    rows, contrasts, audit, effects = [], [], [], []
    with ZipFile(archive) as z:
        if set(z.namelist()) != {rid+"/"+file for rid, run in meta["runs"].items() for file in run["files"]}:
            raise ValueError("Source archive membership mismatch")
        for split in ("validation", "test"):
            cases = ds.splits[split]
            study = SplitScores(cases, ds.splits["train"])
            anchor = f"{split}/training-median"
            rows.append(study.add(anchor, "training median", "reference", "median", "", "project", study.reference))
            rows.extend(historical_controls(split, study))
            astra_repeat = f"{split}/gpt-6.2-astra/dec07"
            contrasts.append(study.contrast(astra_repeat, "site_fusion", astra_repeat, "direct"))
            shared = {}
            for rid, run in sorted(meta["runs"].items()):
                if not rid.startswith(split + "/"):
                    continue
                suite, model = rid.split("/")[-1], run["model"]
                signature = (model, run["effort"], run["core_evidence_sha256"])
                modes = (*CORE, *(SITE if suite == "site" else ()))
                repeated = signature in shared
                official, base_values = {}, {}
                retrieval_choices = {}
                for mode in modes:
                    name = mode + ".csv"
                    y = predictions(z.read(rid+"/"+name), cases, run["files"][name])
                    ev = evaluate(cases, y)
                    if mode in ("retrieval", "calibrated"):
                        choices = {r[0]: r[7] for r in ev.pair_rows}
                        if mode == "retrieval":
                            retrieval_choices = choices
                        elif choices != retrieval_choices:
                            raise ValueError(f"Rank-preserving calibration reordered the top three in {rid}")
                    row = study.add(rid, model, suite, mode, run["effort"], run["source"], ev)
                    official[mode] = dict(study.results[rid, mode][0])
                    official[mode]["delta_vs_direct"] = round(row["score"] - official["direct"]["score"], 4)
                    if mode in CORE:
                        base_values[mode] = y
                        if repeated:
                            if max_difference(shared[signature][mode], y) > 1e-9:
                                raise ValueError("Shared batch evidence gave different predictions")
                            continue
                    rows.append(row)
                if fingerprint(official) != run["submitted_scores_sha256"]:
                    raise ValueError(f"Official scorer disagrees with original submission {rid}")
                shared[signature] = base_values
                if not repeated:
                    for mode, base in (("retrieval", "direct"), ("calibrated", "retrieval"), ("calibrated", "direct")):
                        contrasts.append(study.contrast(rid, mode, rid, base))
                    contrasts.append(study.contrast(rid, "calibrated", anchor, "median"))
                if suite == "site":
                    for mode, base in (("site_profile", "retrieval"), ("site_profile", "calibrated"),
                                       ("site_fusion", "calibrated"), ("site_fusion", "site_profile"),
                                       ("site_fusion", "direct")):
                        contrasts.append(study.contrast(rid, mode, rid, base))
                    contrasts.append(study.contrast(rid, "site_fusion", anchor, "median"))
                    contrasts.append(study.contrast(rid, "site_fusion", f"{split}/gpt-6.2-astra/dec07", "site_fusion"))
            if pipeline:
                checks, ablation = verify_pipeline(split, z, meta["runs"], study)
                audit.extend(checks)
                effects.extend(ablation)
    out.mkdir(exist_ok=True, parents=True)
    write_csv(out / "scores.csv", rows)
    write_csv(out / "comparisons.csv", contrasts)
    if pipeline:
        write_csv(out / "pipeline-audit.csv", audit)
        write_csv(out / "descriptor-control.csv", effects)
    print(f"{len(rows)} score rows including project controls, {len(contrasts)} paired contrasts")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "benchmark/runs/domestic-models")
    parser.add_argument("--pipeline", action="store_true", help="Rebuild prompt manifests, calibration, site estimates and fusion")
    args = parser.parse_args()
    analyze(args.out, args.pipeline)

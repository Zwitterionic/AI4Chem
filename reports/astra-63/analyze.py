"""Reproduce matched Astra scores from sealed predictions, without any API calls."""

import argparse
import csv
import json
import sys
from pathlib import Path
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from benchmark.closed_loop import write_bundle
from benchmark.dataset import EVALUATION_SPLITS, load_dataset
from benchmark.paired_scores import SplitScores
from benchmark.role_api_repeat import table
from benchmark.scoring import PAIR_SCORE_FIELDS, evaluate, parse_predictions
from data.download import DESTINATION, sha256

DEC07 = HERE.parent / "amide-process-stereo/standard"
MODES = ("direct", "retrieval", "calibrated", "site_profile", "site_fusion")
PREVIOUS, CURRENT = "gpt-6.2-astra", "gpt-6.3-astra"


def validation_group(scores):
    """Append 6.3 to the original three-mode table, keeping the original eight runs."""
    fields = ("model", "mode", "score", "mae_pp", "top3_regret_pp", "coverage_pct", "submission_sha256")
    with (HERE.parent / "amide-progress/validation-scores.csv").open() as f:
        rows = [{k: r[k] for k in fields} for r in csv.DictReader(f) if r["experiment"] == "eight-models"]
    for row in rows:
        if row["mode"] == "original_retrieval":
            row["mode"] = "retrieval"
    rows.extend({k: r[k] for k in fields} for r in scores
                if r["model"] == CURRENT and r["split"] == "validation" and r["mode"] in MODES[:3])
    models = {r["model"] for r in rows}
    if (len(models) != 9 or len(rows) != 27
            or {(r["model"], r["mode"]) for r in rows} != {(m, k) for m in models for k in MODES[:3]}):
        raise ValueError("Expected three validation modes for each of the nine models")
    return rows


def compare(work, out):
    archives = {PREVIOUS: (work / "dec07/predictions.zip", DEC07 / "responses.zip"),
                CURRENT: (work / "predictions.zip", work / "responses.zip")}
    ds = load_dataset(DESTINATION)
    scores, contrasts, pairs = [], [], []
    for split in EVALUATION_SPLITS:
        cases = ds.splits[split]
        study = SplitScores(cases, ds.splits["train"])
        for model, (predictions, responses) in archives.items():
            rid = f"{split}/{model}"
            with ZipFile(predictions) as z:
                audit = json.loads(z.read("audit.json"))
                if (audit["model"] != model or audit["reasoning"] != "medium" or audit["tools"]
                        or audit["response_archive_sha256"] != sha256(responses)):
                    raise ValueError("Mismatched model, settings or response archive")
                if z.read(f"{split}/role.csv") != z.read(f"{split}/frozen.csv"):
                    raise ValueError("Expected known recipes for the standard panels")
                for mode in MODES:
                    path = f"{split}/{'role' if mode == 'site_fusion' else mode}.csv"
                    raw = z.read(path)
                    if model == PREVIOUS and mode in ("direct", "site_fusion"):
                        with ZipFile(DEC07 / "predictions.zip") as old:
                            published = old.read(path)
                        # Parallel tree predictions can differ in the last few floating-point digits.
                        saved, invalid, _ = parse_predictions(published, cases)
                        replay, missing, _ = parse_predictions(raw, cases)
                        if (invalid or missing or saved.keys() != replay.keys()
                                or max(abs(v - replay[k]) for k, v in saved.items()) > 1e-10):
                            raise ValueError(f"Replay differs from the published {path}")
                        raw = published
                    values, invalid, digest = parse_predictions(raw, cases)
                    if invalid or len(values) != len(cases):
                        raise ValueError(f"Incomplete predictions for {rid}/{mode}")
                    ev = evaluate(cases, values)
                    row = study.add(rid, model, "standard", mode, "medium", "project", ev)
                    scores.append({**row, "submission_sha256": digest})
                    pairs.extend((split, model, mode, *r) for r in ev.pair_rows)
                    if mode != "direct":
                        contrasts.append(study.contrast(rid, mode, rid, "direct"))
                    if model == CURRENT:
                        contrasts.append(study.contrast(rid, mode, f"{split}/{PREVIOUS}", mode))
                contrasts.append(study.contrast(rid, "site_fusion", rid, "site_profile"))
    out.mkdir(parents=True, exist_ok=True)
    for name, rows in (("scores", scores), ("comparisons", contrasts), ("gpt-validation", validation_group(scores))):
        with (out / f"{name}.csv").open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    fields = ("split", "model", "mode", *PAIR_SCORE_FIELDS)
    write_bundle(out / "pair-scores.zip", {"pairs.csv": table(fields, pairs)})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, default=HERE, help="Directory holding both versions of predictions")
    parser.add_argument("--out", type=Path, default=ROOT / "benchmark/runs/astra-comparison")
    options = parser.parse_args()
    compare(options.work, options.out)

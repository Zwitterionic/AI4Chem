"""Recalculate the published historical validation scores with the amide-v1 scorer."""

import csv
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

REPORT = Path(__file__).resolve().parent
sys.path.insert(0, str(REPORT.parents[1]))

from benchmark.dataset import load_dataset
from benchmark.scoring import evaluate, median_predictions, read_predictions, score_summary
from data.download import DESTINATION


def main():
    dataset = load_dataset(DESTINATION)
    cases = dataset.splits["validation"]
    reference = evaluate(cases, median_predictions(dataset.splits["train"], cases))
    with (REPORT / "validation-scores.csv").open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))

    checked = {}
    with ZipFile(REPORT / "validation-submissions.zip") as archive, TemporaryDirectory() as temporary:
        if set(archive.namelist()) != {row["archive_entry"] for row in rows}:
            raise ValueError("提交清单与压缩包内容不一致")
        submission = Path(temporary) / "prediction.csv"
        for row in rows:
            entry = row["archive_entry"]
            if entry not in checked:
                submission.write_bytes(archive.read(entry))
                values, invalid, digest = read_predictions(submission, cases)
                result = score_summary(evaluate(cases, values, invalid), reference)
                checked[entry] = digest, {
                    "score": result["score"],
                    "yield_points": result["yield_prediction"]["points"],
                    "mae_pp": result["yield_prediction"]["mae_pp"],
                    "ranking_points": result["condition_ranking"]["points"],
                    "top3_regret_pp": result["condition_ranking"]["top3_regret_pp"],
                    "substrate_pairs": result["substrate_pairs"],
                    "cases": result["coverage"]["cases"],
                    "coverage_pct": result["coverage"]["percent"],
                }
            digest, metrics = checked[entry]
            if (row["split"] != "validation" or row["dataset_sha256"] != dataset.digest
                    or row["submission_sha256"] != digest
                    or any(float(row[key]) != value for key, value in metrics.items())):
                raise ValueError(f"复算不一致 {row['experiment']}/{row['model']}/{row['mode']}")

    print(f"已复核 {len(rows)} 条验证成绩和 {len(checked)} 份不同的预测文件。")


if __name__ == "__main__":
    main()

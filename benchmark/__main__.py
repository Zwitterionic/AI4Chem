"""Prepare inputs, run a baseline, or score predictions."""

from __future__ import annotations

import argparse
import csv
import json
from contextlib import contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory

from data.download import DESTINATION

from .closed_loop import FROZEN_PRIOR, MAX_BUDGET, run_validation
from .closed_loop_next import DEFAULT_BUDGET, next_condition
from .dataset import EVALUATION_SPLITS, INPUT_FIELDS, ROOT, Dataset, load_dataset
from .scoring import (
    CASE_SCORE_FIELDS,
    PAIR_SCORE_FIELDS,
    PREDICTION_FIELDS,
    evaluate,
    median_predictions,
    read_predictions,
    score_summary,
)


def write_csv(path: Path, fields, rows) -> None:
    with path.open("w", encoding="utf-8", newline="") as output:
        writer = csv.writer(output)
        writer.writerow(fields)
        writer.writerows(rows)


def write_json(path: Path, result: dict) -> None:
    path.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


@contextmanager
def staged_output(directory: Path):
    directory.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=directory) as temporary:
        stage = Path(temporary)
        yield stage
        for artifact in sorted(stage.iterdir(), key=lambda path: (path.suffix == ".json", path.name)):
            artifact.replace(directory / artifact.name)


def prepare(dataset: Dataset, destination: Path) -> dict:
    summary = {
        "benchmark_version": dataset.version,
        "dataset_sha256": dataset.digest,
        "splits": dataset.split_summary(),
    }
    with staged_output(destination) as stage:
        write_csv(
            stage / "train.csv",
            (*INPUT_FIELDS, "yield_pct", "source_indices"),
            ((*case.inputs(), case.yield_pct, "|".join(map(str, case.source_indices)))
             for case in dataset.splits["train"]),
        )
        for split in EVALUATION_SPLITS:
            cases = dataset.splits[split]
            write_csv(stage / f"{split}_inputs.csv", INPUT_FIELDS, (case.inputs() for case in cases))
            write_csv(
                stage / f"{split}_submission.csv",
                PREDICTION_FIELDS,
                ((case.case_id, "") for case in cases),
            )
        write_csv(
            stage / "split_manifest.csv",
            ("split", "case_id", "pair_id", "source_indices"),
            ((split, case.case_id, case.pair_id, "|".join(map(str, case.source_indices)))
             for split, cases in dataset.splits.items() for case in cases),
        )
        write_json(stage / "split_summary.json", summary)
    return summary


def report_scores(dataset: Dataset, args: argparse.Namespace, runs: Path) -> dict:
    cases = dataset.splits[args.split]
    train = dataset.splits["train"]
    reference_predictions = median_predictions(train, cases)
    reference = evaluate(cases, reference_predictions)

    if args.command == "baseline":
        method = args.method
        destination = args.output_dir or runs / "baselines" / args.split / method
        if method == "condition-median":
            predictions = reference_predictions
            evaluation = reference
        else:
            predictions = median_predictions(train, cases, per_condition=False)
            evaluation = evaluate(cases, predictions)
    else:
        method = args.name or args.submission.stem
        predictions, invalid, submission_digest = read_predictions(args.submission, cases)
        evaluation = evaluate(cases, predictions, invalid)
        directory_name = f"{args.submission.stem}-{submission_digest[:12]}"
        destination = args.output_dir or runs / "scores" / args.split / directory_name

    result = {
        "benchmark_version": dataset.version,
        "dataset_sha256": dataset.digest,
        "split": args.split,
        "method": method,
        **score_summary(evaluation, reference),
    }
    if args.command == "score":
        result["submission_sha256"] = submission_digest

    with staged_output(destination) as stage:
        if args.command == "baseline":
            write_csv(stage / "predictions.csv", PREDICTION_FIELDS, predictions.items())
        write_csv(stage / "case_scores.csv", CASE_SCORE_FIELDS, evaluation.case_rows)
        write_csv(stage / "pair_scores.csv", PAIR_SCORE_FIELDS, evaluation.pair_rows)
        write_json(stage / "report.json", result)
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description="AI4Chem 酰胺偶联离线评测")
    parser.add_argument("--data", type=Path, default=DESTINATION, help="固定版本的原始 CSV 路径")
    commands = parser.add_subparsers(dest="command", required=True)
    prepare_parser = commands.add_parser("prepare", help="导出训练集、无标签输入和提交模板")
    baseline_parser = commands.add_parser("baseline", help="生成并评分统计基线")
    baseline_parser.add_argument(
        "--method", choices=("condition-median", "global-median"), default="condition-median",
        help="训练集按条件分组的中位数，或训练集全局中位数",
    )
    score_parser = commands.add_parser("score", help="评分一份预测 CSV")
    score_parser.add_argument("submission", type=Path, help="含 case_id 和 predicted_yield_pct 的 CSV")
    score_parser.add_argument("--name", help="报告中的方法名，默认取 CSV 文件名")
    loop_parser = commands.add_parser("closed-loop", help="在验证集回放 1 至 5 次条件选择")
    loop_parser.add_argument("--predictions", type=Path, default=FROZEN_PRIOR, help="初始排名的完整验证集预测 CSV")
    loop_parser.add_argument("--output", type=Path, help="写入轨迹、按底物结果和策略曲线的 ZIP")
    study = commands.add_parser("closed-loop-study", help="复算按训练残差校准的高斯过程和期望改进对照")
    study.add_argument("--output", type=Path, help="训练选择与三组回放结果的 ZIP 路径")
    step = commands.add_parser("closed-loop-next", help="只用一对底物的候选和已揭晓结果推荐下一组条件")
    step.add_argument("--candidates", type=Path, required=True, help="condition_id,predicted_yield_pct")
    step.add_argument("--observations", type=Path, help="condition_id,yield_pct，依次记录已做的实验")
    step.add_argument("--strategy", choices=("fixed", "gp_mean", "gp_ei"), default="fixed")
    step.add_argument("--budget", type=int, choices=range(1, MAX_BUDGET + 1), default=DEFAULT_BUDGET,
                      help=f"该底物对最多尝试的条件数，默认 {DEFAULT_BUDGET} 次")

    for command_parser in (baseline_parser, score_parser):
        command_parser.add_argument("--split", choices=EVALUATION_SPLITS, default="test")
    for command_parser in (prepare_parser, baseline_parser, score_parser):
        command_parser.add_argument("--output-dir", type=Path, help="输出目录，默认在 benchmark/runs 下")

    args = parser.parse_args()
    try:
        if args.command == "closed-loop-next":
            result = next_condition(args.candidates, args.observations, args.strategy, args.budget)
            print(json.dumps(result, ensure_ascii=False, indent=2))
            return
        dataset = load_dataset(args.data)
        runs = ROOT / "benchmark" / "runs" / dataset.version
        if args.command == "prepare":
            result = prepare(dataset, args.output_dir or runs)
        elif args.command == "closed-loop":
            result = run_validation(dataset, args.predictions, args.output)
        elif args.command == "closed-loop-study":
            from .closed_loop_study import run_study

            result = run_study(dataset, args.output)
        else:
            result = report_scores(dataset, args, runs)
    except (OSError, ValueError, csv.Error) as error:
        parser.exit(2, f"benchmark: {error}\n")
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

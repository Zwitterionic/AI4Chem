import csv
import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from benchmark.dataset import Case, load_dataset
from benchmark.scoring import evaluate, median_predictions, read_predictions, score_summary
from data.download import sha256


def make_case(condition: int, yield_pct: float, pair_id: str = "p0001") -> Case:
    condition_id = f"c{condition:03d}"
    return Case(
        f"{pair_id}-{condition_id}", pair_id, "amine", "acid", condition_id, "condition",
        yield_pct, (condition,),
    )


class DatasetTests(unittest.TestCase):
    def test_merges_replicates_and_quarantines_mixed_partitions(self):
        with TemporaryDirectory() as directory:
            source = Path(directory) / "data.csv"
            manifest = Path(directory) / "manifest.json"
            with source.open("w", encoding="utf-8", newline="") as output:
                csv.writer(output).writerows([
                    ("idx", "sub_1_smiles", "sub_2_smiles", "condition_SMILES", "yield"),
                    (1, "amine-a", "acid-a", "condition", 0.2),
                    (2, "amine-a", "acid-a", "condition", 0.6),
                    (3, "amine-b", "acid-b", "condition", 0.7),
                    (4, "amine-c", "acid-c", "condition", 0.8),
                    (5, "amine-c", "acid-a", "condition", 0.9),
                ])
            manifest.write_text(json.dumps({
                "version": "fixture",
                "dataset_sha256": sha256(source),
                "holdouts": {
                    "validation": {"amine_source_indices": [3], "acid_source_indices": [3]},
                    "test": {"amine_source_indices": [4], "acid_source_indices": [4]},
                },
            }), encoding="utf-8")

            dataset = load_dataset(source, manifest)
            self.assertEqual({split: len(cases) for split, cases in dataset.splits.items()},
                             {"train": 1, "validation": 1, "test": 1, "excluded": 1})
            train_case = dataset.splits["train"][0]
            self.assertEqual(train_case.source_indices, (1, 2))
            self.assertEqual(train_case.yield_pct, 40)
            self.assertEqual(dataset.splits["test"][0].amine_smiles, "amine-c")
            self.assertEqual(dataset.splits["excluded"][0].acid_smiles, "acid-a")

            source.write_bytes(source.read_bytes() + b"\n")
            with self.assertRaisesRegex(ValueError, "SHA-256"):
                load_dataset(source, manifest)


class ScoringTests(unittest.TestCase):
    def setUp(self):
        self.cases = [make_case(i, value) for i, value in enumerate((20, 30, 40, 90), 1)]
        self.reference = evaluate(self.cases, {case.case_id: 0.0 for case in self.cases})

    def test_scores_reference_perfect_and_empty_submissions(self):
        self.assertEqual(self.reference.top3_regret_pp, 50)
        baseline = score_summary(self.reference, self.reference)
        self.assertEqual(baseline["score"], 50)
        self.assertEqual(baseline["yield_prediction"]["points"], 30)
        self.assertEqual(baseline["condition_ranking"]["points"], 20)

        perfect = evaluate(self.cases, {case.case_id: case.yield_pct for case in self.cases})
        self.assertEqual(score_summary(perfect, self.reference)["score"], 100)
        self.assertEqual(score_summary(evaluate(self.cases, {}), self.reference)["score"], 0)

    def test_gives_each_substrate_pair_equal_weight(self):
        cases = [make_case(1, 0), *[make_case(i, 100, "p0002") for i in range(1, 4)]]
        predictions = {case.case_id: 100.0 for case in cases}
        result = evaluate(cases, predictions)
        self.assertEqual(result.mae_pp, 50)
        self.assertEqual(result.top3_regret_pp, 0)

    def test_penalizes_invalid_and_missing_predictions(self):
        with TemporaryDirectory() as directory:
            submission = Path(directory) / "predictions.csv"
            submission.write_text(
                "case_id,predicted_yield_pct\np0001-c001,20\np0001-c002,NaN\np0001-c003,\n",
                encoding="utf-8",
            )
            predictions, invalid, digest = read_predictions(submission, self.cases)
            self.assertEqual(digest, sha256(submission))
        result = evaluate(self.cases, predictions, invalid)
        self.assertEqual(result.coverage, {"cases": 4, "valid": 1, "missing": 2,
                                           "invalid": 1, "percent": 25})
        self.assertEqual(result.mae_pp, 75)
        self.assertEqual(result.top3_regret_pp, 100)

    def test_rejects_duplicate_and_out_of_split_case_ids(self):
        invalid_rows = (
            ("p0001-c001,20\np0001-c001,25\n", "重复"),
            ("p0099-c001,22\n", "不属于"),
        )
        with TemporaryDirectory() as directory:
            submission = Path(directory) / "predictions.csv"
            for rows, message in invalid_rows:
                with self.subTest(rows=rows):
                    submission.write_text("case_id,predicted_yield_pct\n" + rows, encoding="utf-8")
                    with self.assertRaisesRegex(ValueError, message):
                        read_predictions(submission, self.cases)

    def test_condition_median_falls_back_to_train_median(self):
        train = [make_case(1, 20), make_case(1, 40, "p0002"), make_case(2, 80, "p0003")]
        test = [make_case(1, 100, "p0004"), make_case(3, 100, "p0004")]
        self.assertEqual(median_predictions(train, test), {"p0004-c001": 30, "p0004-c003": 40})

import csv
import hashlib
import io
import json
import unittest
from collections import Counter
from functools import partial
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from benchmark.closed_loop import FROZEN_PRIOR, ranked_choice, replay, rollout, run_validation, training_slopes
from benchmark.dataset import ROOT, Case, Dataset, load_dataset
from benchmark.scoring import evaluate
from data.download import DESTINATION


def case(pair, condition, value):
    return Case(f"{pair}-{condition}", pair, "amine", "acid", condition, "recipe", value, ())


class ClosedLoopTests(unittest.TestCase):
    def setUp(self):
        self.training = [case(p, c, y) for p, values in (("t1", (0, 0, 100)), ("t2", (100, 100, 0)))
                         for c, y in zip("abc", values)]
        self.prior = {"b": 55.0, "a": 60.0, "c": 50.0}
        self.feedback = partial(ranked_choice, slopes=training_slopes(self.training))

    def test_training_coefficients_use_only_common_pairs(self):
        extra = [case("t1", "d", 77), case("t3", "d", 20), case("t3", "b", 19)]
        slopes = training_slopes(self.training + extra)
        self.assertAlmostEqual(slopes["a"]["b"], 2500 / 2600)
        self.assertAlmostEqual(slopes["a"]["c"], -2500 / 2600)
        self.assertNotIn("d", slopes["a"])
        self.assertEqual(ranked_choice(self.prior, {"a": 5}, slopes={}), "b")

    def test_unrevealed_labels_cannot_change_a_decision_but_feedback_can(self):
        def choose(first, hidden):
            labels = {"a": first, "b": hidden, "c": 70}
            reads = []
            def reveal(condition):
                reads.append(condition)
                return labels[condition]
            history = rollout(self.prior, self.feedback, reveal, 2)
            self.assertEqual(reads, list(history))
            return list(history)
        self.assertEqual(choose(5, 0), ["a", "c"])
        self.assertEqual(choose(5, 100), ["a", "c"])
        self.assertEqual(choose(90, 0), ["a", "b"])
        self.assertEqual(ranked_choice({"b": 50, "a": 50}, {}), "a")

    def test_invalid_selections_are_rejected_before_revealing_again(self):
        for choices, expected_reads in ((["a", "a"], ["a"]), (["missing"], [])):
            with self.subTest(choices=choices):
                selections = iter(choices)
                reads = []
                def reveal(condition):
                    reads.append(condition)
                    return 42
                with self.assertRaises(ValueError):
                    rollout(self.prior, lambda _, seen: next(selections), reveal, 2)
                self.assertEqual(reads, expected_reads)

    def test_histories_are_local_and_readonly(self):
        def choose(prior, seen):
            with self.assertRaises(TypeError):
                prior["bogus"] = 0
            with self.assertRaises(TypeError):
                seen["bogus"] = 100
            return ranked_choice(prior, seen)
        for _ in range(2):
            self.assertEqual(list(rollout(self.prior, choose, lambda _: 25, 9)), ["a", "b", "c"])

    def test_macro_average_eligibility_random_seeds_and_scorer(self):
        cases = [case("q1", c, y) for c, y in zip("abcd", (20, 10, 30, 100))] + [case("q2", "a", 80)]
        prior = {r.case_id: self.prior.get(r.condition_id, 0) for r in cases}
        trials, pairs, curve = replay(self.training, cases, prior, range(4))
        reordered = replay(self.training[::-1], cases[::-1], prior, range(4))
        self.assertEqual((trials, pairs, curve), reordered)
        budgets = {(r.strategy, r.budget): r for r in curve}
        self.assertEqual(budgets["fixed", 1].mean_best_yield_pct, 50.0)
        self.assertEqual(budgets["fixed", 2].eligible_pairs, 1)
        self.assertIsNone(budgets["random", 5].mean_regret_pp)
        self.assertEqual(budgets["fixed", 3].mean_regret_pp, evaluate(cases[:-1], prior).top3_regret_pp)
        self.assertTrue(all(r.runs == (4 if r.strategy == "random" else 1) for r in pairs))
        by_run = Counter((r.strategy, r.seed, r.pair_id, r.condition_id) for r in trials)
        self.assertEqual(set(by_run.values()), {1})
        first = {r.strategy: r.condition_id for r in trials if r.pair_id == "q1" and r.step == 1}
        self.assertEqual(first["fixed"], first["feedback"])

    def test_submission_archive_and_incomplete_prior(self):
        cases = [case("q1", c, y) for c, y in zip("abc", (12, 20, 90))]
        dataset = Dataset("fixture", "digest", {"train": self.training, "validation": cases})
        with TemporaryDirectory() as directory:
            root = Path(directory)
            prior = root / "prior.csv"
            prior.write_text("case_id,predicted_yield_pct\nq1-a,60\nq1-b,55\nq1-c,50\n")
            out = root / "result.zip"
            run_validation(dataset, prior, out)
            with ZipFile(out) as z:
                meta = json.loads(z.read("run.json"))
                for name, digest in meta["sha256"].items():
                    self.assertEqual(hashlib.sha256(z.read(name)).hexdigest(), digest)
                trials = list(csv.DictReader(io.StringIO(z.read("trajectories.csv").decode())))
                self.assertEqual(len(trials), 3 * 102)
                self.assertEqual(meta["official_static_top3_regret_pp"], 0.0)
            original = out.read_bytes()
            run_validation(dataset, prior, out)
            self.assertEqual(out.read_bytes(), original)
            prior.write_text("case_id,predicted_yield_pct\nq1-a,50\n")
            with self.assertRaises(ValueError):
                run_validation(dataset, prior, out)
            self.assertEqual(out.read_bytes(), original)

    @unittest.skipUnless(DESTINATION.is_file(), "先运行 python3 data/download.py 可复核归档验证集")
    def test_real_validation_reproduces_all_choices_and_official_top_three(self):
        published = ROOT / "reports/amide-closed-loop/validation.zip"
        with TemporaryDirectory() as directory:
            output = Path(directory) / "validation.zip"
            result = run_validation(load_dataset(DESTINATION), FROZEN_PRIOR, output)
            self.assertAlmostEqual(result["official_static_top3_regret_pp"], 8.563326, places=6)
            self.assertEqual(result["validation_pairs"], 17)
            with ZipFile(output) as rerun, ZipFile(published) as archived:
                self.assertEqual(rerun.read("trajectories.csv"), archived.read("trajectories.csv"))
                for archive in (rerun, archived):
                    meta = json.loads(archive.read("run.json"))
                    self.assertEqual(meta["trajectory_steps"], 8670)
                    self.assertEqual(meta["validation_cases"], 1278)
                def curve(archive):
                    return list(csv.DictReader(io.StringIO(archive.read("curve.csv").decode())))
                actual, expected = curve(rerun), curve(archived)
                self.assertEqual(len(actual), 15)
                self.assertEqual(len(expected), 15)
                for a, b in zip(actual, expected):
                    self.assertEqual((a["strategy"], a["budget"]), (b["strategy"], b["budget"]))
                    self.assertEqual(int(a["eligible_pairs"]), 17)
                    for metric in ("mean_best_yield_pct", "mean_regret_pp"):
                        self.assertAlmostEqual(float(a[metric]), float(b[metric]), places=8)


if __name__ == "__main__":
    unittest.main()

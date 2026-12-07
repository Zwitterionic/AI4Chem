import copy
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from benchmark import process_stereo as bench
from benchmark import process_stereo_scoring as scoring
from skills.amide_coupling import panels


class ProcessStereoTests(unittest.TestCase):
    def setUp(self):
        self.data = bench.inputs()

    def test_blind_jobs_preserve_physical_candidates_and_match_arm_order(self):
        batches = list(bench.requests(self.data))
        self.assertEqual(len(batches), 57)
        self.assertEqual(len({digest for _, digest, _ in batches}), 57)
        for (_, pid, method), _, (prompt, fields) in batches:
            obj = json.loads(prompt.split("\n")[-1])
            self.assertEqual(set(fields), self.data[pid]["candidates"].keys())
            self.assertEqual(list(fields), list(obj["candidates"]))
            self.assertFalse(set(obj) & {"doi", "measured", "entry", "source_locator"})
            self.assertEqual("goal" in obj, "stereo" in method)
        p = self.data["p661b68aa"]
        self.assertEqual(len({x["recipe"] for x in p["candidates"].values()}), 1)
        self.assertEqual(len(panels.jobs(p)["process_yield"][1]), 6)
        equal = panels.jobs(p, 2, controls=True)
        self.assertEqual(equal["process_yield"][0].split("\n")[-1], equal["direct_yield"][0].split("\n")[-1])
        p = copy.deepcopy(p)
        next(iter(p["candidates"].values()))["yield_pct"] = 78
        with self.assertRaises(ValueError):
            panels.jobs(p)

    def test_portfolio_changes_a_near_tie_but_obeys_budget_and_yield_window(self):
        ops = {c: {"operations": {"time_min": v}} for c, v in zip("abcd", [10, 12, 80, 100])}
        y = dict(zip("abcd", [75, 74, 65, 40]))
        self.assertEqual(panels.process_portfolio(ops, y, 2), ["a", "c"])
        self.assertEqual(panels.process_portfolio(ops, y, 1), ["a"])
        self.assertCountEqual(panels.process_portfolio(ops, y, 8), y)
        self.assertEqual(panels.process_portfolio({c: {"operations": {}} for c in y}, y), ["a", "b", "c"])

    def test_explicit_target_and_abstention_are_respected(self):
        estimates = {"x": {"assessable": 0, "target_pct": 0}, "y": {"assessable": 100, "target_pct": 95}}
        yields = {"x": 80, "y": 30}
        self.assertEqual(panels.stereo_decision(yields, estimates, 95)["condition_id"], "y")
        self.assertIsNone(panels.stereo_decision(yields, estimates, 99)["condition_id"])
        self.assertEqual(panels.stereo_decision(yields, estimates, 0)["predicted_eligible"], ["y"])
        p = copy.deepcopy(self.data["pe7250d"])
        p["goal"]["kind"] = "ee"
        with self.assertRaises(ValueError):
            panels.jobs(p)

    def test_target_fraction_keeps_censoring_unknown_and_er_dr_separate(self):
        for value, threshold, answer in [(">99", 99, "pass"), (">99", 100, "unknown"),
                                         ("<=95", 95, "unknown"), ("<95", 95, "fail"),
                                         ("90..98", 95, "unknown"), ("31", 95, "fail"),
                                         ("", 95, "unknown"), ("trace", 95, "unknown")]:
            self.assertEqual(scoring.ratio_status(value, threshold), answer)
        data = copy.deepcopy(self.data)
        data["pe7250d"]["goal"]["kind"] = "dr"
        with self.assertRaises(ValueError):
            scoring.measured(data)

    def test_only_measured_comparisons_score_and_unrestricted_unknowns_are_visible(self):
        ranks = {"rankings": {"95": {"a": ["unknown", "low", "high"], "b": [], "c": ["high"]}}}
        truth = {"low": (80, "42"), "high": (30, ">99"), "unknown": (70, "")}
        rows = {r["method"]: r for r in scoring.stereo_rows(ranks, truth, 95)}
        self.assertEqual(rows["a"]["unrestricted_status"], "unknown")
        self.assertEqual(rows["a"]["score"], 0)
        self.assertEqual(rows["b"]["verified_status"], "abstain")
        self.assertEqual(rows["c"]["score"], 100)
        self.assertEqual(rows["random"]["score"], 50)
        truth["low"] = (80, "")
        self.assertTrue(all(r["score"] is None for r in scoring.stereo_rows(ranks, truth, 95)))


    def test_released_responses_rebuild_the_exact_offline_forecast_and_scores(self):
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory)
            with patch("builtins.print"):
                bench.forecast(bench.REPORT / "responses.zip", work / "predictions.zip")
                scoring.score(work / "predictions.zip", work)
            for name in ("predictions.zip", "scores.json"):
                self.assertEqual((work / name).read_bytes(), (bench.REPORT / name).read_bytes())

    def test_skill_entry_point_routes_stereo_requests_without_yield_only_choices(self):
        p = self.data["pe7250d"]
        def answer(job, cache):
            return {cid: ({"yield_pct": 65} if fields == ["yield_pct"] else {"assessable": 0, "target_pct": 0})
                    for cid, fields in job[1].items()}
        with tempfile.TemporaryDirectory() as directory:
            inp, out = (Path(directory) / name for name in ("in.json", "out.json"))
            inp.write_text(json.dumps({"screen": p}))
            with patch("sys.argv", ["panels", "--inputs", str(inp), "--output", str(out)]), patch.object(panels.astra, "fetch", side_effect=answer):
                panels.main()
            result = json.loads(out.read_bytes())["screen"]
        self.assertEqual(result["goal"], p["goal"])
        self.assertEqual(result["stereo_decision"]["status"], "abstain")
        self.assertNotIn("process_choices", result)
        self.assertTrue(all(v is None for v in result["target_predictions_pct"].values()))


if __name__ == "__main__":
    unittest.main()

import csv
import gzip
import json
import unittest
from io import StringIO
from itertools import combinations
from statistics import fmean
from zipfile import ZipFile

from benchmark import temporal_isolated as isolated
from benchmark.temporal_literature import REPORT, percentiles, random_best, response


class TemporalLiteratureTests(unittest.TestCase):
    def test_midranks_and_random_expectation_with_ties_and_single_well(self):
        ranks = percentiles(dict(zip("abcd", (0.1, 0.3, 0.3, 1.2))))
        self.assertEqual(list(ranks.values()), [0, 50, 50, 100])
        for k in (1, 2, 3, 4):
            expected = fmean(max(v) for v in combinations(ranks.values(), k))
            self.assertAlmostEqual(random_best(ranks.values(), k), expected)
        self.assertEqual(percentiles({"x": 1921.6656}), {"x": 50.0})
        self.assertIsNone(response(None))
        self.assertEqual(response("0"), 0)
        self.assertEqual(response("7.5"), 7.5)

    def test_released_ranks_have_complete_eligible_prefixes(self):
        with ZipFile(REPORT / "bms-results.zip") as z:
            steps = list(csv.DictReader(StringIO(z.read("steps.csv").decode())))
            pairs = list(csv.DictReader(StringIO(z.read("pairs.csv").decode())))
            report = json.loads(z.read("summary.json"))
        self.assertEqual((report["source_wells"], report["screen_pairs"], report["source_yield_values"]), (3120, 34, 0))
        for pair in pairs:
            k = int(pair["budget"])
            prefix = [s for s in steps if (s["pair_id"], s["strategy"]) == (pair["pair_id"], pair["strategy"])
                      and int(s["step"]) <= k]
            self.assertEqual(len({s["well"] for s in prefix}), k)
            self.assertEqual(float(pair["best_percentile"]), max(float(s["percentile"]) for s in prefix))
        third = [r for r in pairs if r["strategy"] == "astra" and r["budget"] == "3"]
        self.assertEqual(len(third), 33)

    def test_isolated_yield_replay_reveals_only_the_chosen_well(self):
        inputs = json.loads((isolated.PANEL / "inputs.json").read_bytes())
        answers = {p: {} for p in inputs}
        with (isolated.PANEL / "measured.csv").open() as f:
            for row in csv.DictReader(f):
                answers[row["pair_id"]][row["condition_id"]] = float(row["isolated_yield_pct"])
        saved = json.loads(gzip.decompress((REPORT / "isolated-responses.json.gz").read_bytes()))
        lookup = {(r["pair_id"], r["step"]): r for r in saved}
        histories = {p: {} for p in inputs}

        def verify(pair, step, job):
            shown = json.loads(job[0].removeprefix(isolated.PROMPT))
            self.assertEqual(shown["completed_yields_pct"], histories[pair])
            self.assertEqual(set(job[1][pair]), set(answers[pair]) - histories[pair].keys())
            self.assertNotIn("doi", str(shown).lower())
            record = lookup[pair, step]
            choice = record["chosen"]
            histories[pair][choice] = answers[pair][choice]
            return record["predictions"], {}

        _, summary = isolated.run(inputs, answers, verify)
        self.assertEqual(summary, json.loads((REPORT / "isolated-summary.json").read_bytes()))

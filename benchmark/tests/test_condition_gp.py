import math
import unittest
from collections import defaultdict
from importlib.util import find_spec

from benchmark.dataset import Case
from benchmark.closed_loop import replay, rollout

HAS_NUMPY = find_spec("numpy") is not None
if HAS_NUMPY:
    import numpy as np
    from benchmark.condition_gp import ConditionGP, expected_improvement
    from benchmark.closed_loop_study import diagnostics


@unittest.skipUnless(HAS_NUMPY, "此项贝叶斯对照需安装 NumPy")
class GPTests(unittest.TestCase):
    def test_covariance_on_incomplete_profiles_and_unknown_conditions(self):
        gp = ConditionGP({"p": {"a": 0, "b": 0}, "q": {"a": 20, "b": 40, "c": 11},
                          "r": {"d": 12}}, 0.5, 100)
        self.assertAlmostEqual(gp.covariance("a", "a"), 200)
        self.assertAlmostEqual(gp.covariance("b", "b"), 800)
        self.assertAlmostEqual(gp.covariance("a", "b"), 200)
        self.assertAlmostEqual(gp.covariance("c", "c"), 500)
        self.assertAlmostEqual(gp.covariance("d", "a"), 0)
        self.assertAlmostEqual(gp.covariance("new", "new"), 500)
        self.assertEqual(gp.covariance("new", "another"), 0)
        self.assertGreaterEqual(np.linalg.eigvalsh(gp.cov).min(), -1e-10)
        forecasts = {r.condition: r for r in gp.forecasts({"a": 40, "b": 50, "new": 10}, {"a": 55})}
        self.assertAlmostEqual(forecasts["b"].mean, 60)
        self.assertAlmostEqual(forecasts["b"].sd ** 2, 800 - 200 ** 2 / 300)
        self.assertEqual(forecasts["new"].mean, 10)

    def test_joint_update_and_observation_order(self):
        gp = ConditionGP({"p": {"a": 0, "b": 0, "c": 3}, "q": {"a": 10, "b": 7, "c": 2},
                          "r": {"a": 5, "b": 14, "c": 5}}, 0.1, 100)
        prior = {"a": 60, "b": 58, "c": 55}
        first, = gp.forecasts(prior, {"b": 61, "a": 55})
        second, = gp.forecasts(prior, {"a": 55, "b": 61})
        self.assertEqual(first, second)
        K = gp.cov[:2, :2] + 100 * np.eye(2)
        cross = gp.cov[2, :2]
        self.assertAlmostEqual(first.mean, 55 + cross @ np.linalg.solve(K, [-5, 3]))
        self.assertAlmostEqual(first.sd ** 2, gp.cov[2, 2] - cross @ np.linalg.solve(K, cross))

    def test_ei_uses_uncertainty_and_observes_one_result_per_choice(self):
        self.assertAlmostEqual(expected_improvement(65, 20, 65), 20 / math.sqrt(2 * math.pi))
        self.assertEqual(expected_improvement(80, 0, 60), 20)
        self.assertEqual(expected_improvement(60, 0, 80), 0)
        errors = {"p": {"a": 0, "b": 0, "c": -35}, "q": {"a": 0, "b": 0, "c": 35}}
        gp = ConditionGP(errors, 0.1, 100)
        prior = {"a": 80, "b": 72, "c": 69}
        self.assertEqual(gp.mean_choice(prior, {}), gp.ei_choice(prior, {}))
        self.assertEqual(gp.mean_choice(prior, {"a": 75}), "b")
        self.assertEqual(gp.ei_choice(prior, {"a": 75}), "c")
        for hidden_yield in (0, 100):
            reads = []
            def reveal(c):
                reads.append(c)
                return 75 if c == "a" else hidden_yield
            self.assertEqual(list(rollout(prior, gp.ei_choice, reveal, 2)), ["a", "c"])
            self.assertEqual(reads, ["a", "c"])

    def test_rankings_keep_v1_and_thresholds_weight_pairs_not_random_seeds(self):
        def case(p, c, y):
            return Case(p + c, p, "amine" + p, "acid" + p, c, "recipe", y, ())
        training = [case("t1", c, y) for c, y in zip("abc", (1, 40, 90))]
        held = [case("q1", c, y) for c, y in zip("abcd", (30, 80, 75, 10))] + [case("q2", "a", 60)]
        prior = {r.case_id: 50 for r in held}
        gp = ConditionGP({"t1": {"a": 0, "b": 0}, "t2": {"a": 5, "c": 15}}, 0.5, 100)
        args = (training, held, prior, range(4))
        old = replay(*args)
        new = replay(*args, extra_pickers={"gp_mean": gp.mean_choice, "gp_ei": gp.ei_choice})
        for previous, extended in zip(old, new):
            self.assertEqual(previous, [r for r in extended if not r.strategy.startswith("gp_")])
        cfg = {"high_yield_pct": 70, "near_best_pp": 5,
               "uncertainty": {"draws": 100, "seed": 42, "interval": [.025, .975]}}
        metrics, changes = diagnostics(held, *new, cfg)
        first = next(r for r in metrics if r.strategy == "fixed" and r.budget == 1)
        self.assertEqual((first.eligible_pairs, first.attainable_70_pairs, first.hit_70_pct), (2, 1, 0))
        third = next(r for r in metrics if r.strategy == "fixed" and r.budget == 3)
        self.assertEqual((third.eligible_pairs, third.attainable_70_pairs, third.hit_70_pct), (1, 1, 100))
        null = next(r for r in changes if r.strategy == "gp_ei" and r.comparator == "fixed" and r.budget == 1)
        self.assertEqual((null.delta_pp, null.low95_pp, null.high95_pp, null.wins, null.ties, null.losses),
                         (0, 0, 0, 0, 2, 0))
        self.assertFalse(any(r.budget == 5 for r in metrics))


if __name__ == "__main__":
    unittest.main()

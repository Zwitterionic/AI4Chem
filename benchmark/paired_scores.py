"""Matched model comparisons using the same amine/acid bootstrap draws for every arm."""

import numpy as np

from .closed_loop_study import cluster_weights
from .scoring import RANKING_POINTS, YIELD_POINTS, evaluate, median_predictions, points, score_summary


BOOTSTRAP = {"draws": 10000, "seed": 42}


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

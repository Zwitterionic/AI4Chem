"""A finite Gaussian prior over condition-specific errors of frozen yield forecasts."""

from collections import defaultdict
from collections.abc import Mapping
from math import erfc, exp, pi, sqrt
from typing import NamedTuple

import numpy as np

from .closed_loop import Scores, ranked_choice


class Forecast(NamedTuple):
    condition: str
    mean: float
    sd: float
    ei: float


def expected_improvement(mean: float, sd: float, best: float) -> float:
    gain = mean - best
    if sd == 0:
        return max(0.0, gain)
    z = gain / sd
    return max(0.0, gain * erfc(-z / sqrt(2)) / 2 + sd * exp(-z * z / 2) / sqrt(2 * pi))


class ConditionGP:
    def __init__(self, errors: Mapping[str, Scores], shrinkage: float, noise: float):
        if not errors or not 0 <= shrinkage <= 1 or noise <= 0:
            raise ValueError("Invalid residual data, covariance shrinkage or noise variance.")
        columns = defaultdict(list)
        for i, pair in enumerate(sorted(errors)):
            for condition, value in errors[pair].items():
                columns[condition].append((i, value))
        conditions = sorted(columns)
        self.index = {c: j for j, c in enumerate(conditions)}
        centered = np.zeros((len(errors), len(conditions)))
        sparse = []
        for j, condition in enumerate(conditions):
            entries = columns[condition]
            if len(entries) < 2:
                sparse.append(j)
                continue
            rows, values = zip(*entries)
            values = np.asarray(values, dtype=float)
            centered[list(rows), j] = (values - values.mean()) / sqrt(len(values) - 1)
        # Missing entries have zero centered error. The Gram matrix is positive semidefinite.
        cov = centered.T @ centered
        variances = np.diag(cov).copy()
        positive = variances[variances > 0]
        self.fallback = float(np.median(positive)) if len(positive) else noise
        variances[sparse] = self.fallback
        self.cov = (1 - shrinkage) * cov
        np.fill_diagonal(self.cov, variances)
        self.noise = noise

    def covariance(self, a: str, b: str) -> float:
        if a in self.index and b in self.index:
            return self.cov[self.index[a], self.index[b]]
        return self.fallback if a == b else 0.0

    def forecasts(self, prior: Scores, observed: Scores) -> list[Forecast]:
        """Condition on the revealed residuals. The posterior variance is for latent yield."""
        remaining = sorted(prior.keys() - observed.keys())
        if not remaining or not observed:
            raise ValueError("Posterior acquisition requires observations and remaining conditions.")
        sources = sorted(observed)
        block = np.array([[self.covariance(a, b) for b in sources] for a in sources])
        cross = np.array([[self.covariance(a, b) for a in remaining] for b in sources])
        lower = np.linalg.cholesky(block + self.noise * np.eye(len(sources)))
        scaled = np.linalg.solve(lower, cross)
        residual = np.array([observed[s] - prior[s] for s in sources])
        mean = np.array([prior[c] for c in remaining]) + scaled.T @ np.linalg.solve(lower, residual)
        variance = np.array([self.covariance(c, c) for c in remaining]) - (scaled * scaled).sum(axis=0)
        best = max(observed.values())
        return [Forecast(c, float(m), float(sd), expected_improvement(float(m), float(sd), best))
                for c, m, sd in zip(remaining, mean, np.sqrt(np.maximum(0, variance)))]

    def best_forecast(self, prior: Scores, observed: Scores, field: str) -> Forecast:
        # forecasts() is sorted by condition ID, including exact acquisition ties.
        return max(self.forecasts(prior, observed), key=lambda row: getattr(row, field))

    def _choose(self, prior: Scores, observed: Scores, field: str) -> str:
        if not observed:
            return ranked_choice(prior, observed)
        return self.best_forecast(prior, observed, field).condition

    def ei_choice(self, prior: Scores, observed: Scores) -> str:
        return self._choose(prior, observed, "ei")

    def mean_choice(self, prior: Scores, observed: Scores) -> str:
        return self._choose(prior, observed, "mean")

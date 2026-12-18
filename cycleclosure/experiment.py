"""Check uncertainty calibration under correlated edge errors."""

import json

import numpy as np

from .model import design, fit


def gls(x, y, cov):
    factor = np.linalg.cholesky(cov)
    return fit(np.linalg.solve(factor, x), np.linalg.solve(factor, y), np.ones(len(x)))


def experiment():
    edges = [[a, b, 0, 0.1] for a, b in ["AB", "AC", "BC", "BD", "CD", "AD"]]
    _, x, _, s = design({"anchor": "A", "edges": edges})
    cov = np.diag(s * s) + 0.15**2 * (x @ x.T)
    rng = np.random.default_rng(63)
    truth = np.array([1.0, 0.2, 0.7])
    samples = rng.multivariate_normal(x @ truth, cov, size=2000)
    out = {}
    for name, c in [("diagonal", np.diag(np.diag(cov))), ("correlated", cov)]:
        _, uncertainty = gls(x, samples[0], c)
        errors = np.array([gls(x, y, c)[0] - truth for y in samples])
        se = np.sqrt(np.diag(uncertainty))
        out[name] = {
            "nominal_sd": se.tolist(),
            "empirical_sd": errors.std(axis=0).tolist(),
            "coverage": (np.abs(errors) <= 1.96 * se).mean(axis=0).tolist(),
        }
    return out


if __name__ == "__main__":
    print(json.dumps(experiment(), sort_keys=True, allow_nan=False, indent=2))

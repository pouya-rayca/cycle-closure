"""Matched contamination experiments on redundant and untestable graph cuts."""

import numpy as np

from .inference import fit_network

NODES = "ABCDEFG"
POTENTIAL = np.array([0.0, -0.8, 0.5, -1.2, 0.7, 1.1, 0.2])
# A-D form a complete graph, E has two neighbors, F-G are a dangling path.
LINKS = ("AB", "AC", "AD", "BC", "BD", "CD", "AE", "DE", "DF", "FG")
SIGMA = 0.15
SCENARIOS = {"clean": None, "redundant": "AB", "two_paths": "AE", "bridge": "DF"}


def pairwise_rmse(estimate, truth):
    """Score all unordered contrasts, independent of the numerical reference."""
    error = estimate - truth
    difference = error[:, None] - error[None, :]
    return float(np.sqrt(np.mean(difference[np.triu_indices(len(error), 1)] ** 2)))


def instance(noise, shift, link):
    observations = []
    for i, (a, b) in enumerate(LINKS):
        delta = POTENTIAL[NODES.index(b)] - POTENTIAL[NODES.index(a)]
        y = delta + SIGMA * (noise[i] + (shift if link == a + b else 0))
        observations.append([a, b, float(y), SIGMA])
    return {"anchor": "A", "edges": observations}


def trial(noise, shift, link, df):
    fit = fit_network(instance(noise, shift, link), df=df)
    assert fit.names == list(NODES[1:])
    ordinary = pairwise_rmse(np.r_[0.0, fit.ordinary], POTENTIAL)
    # Marginalize over equal-loss solutions without letting roundoff or
    # access to the true potentials choose a favorable mode.
    errors = [pairwise_rmse(np.r_[0.0, m.potential], POTENTIAL) for m in fit.tied]
    robust = np.mean(errors)
    row = {
        "ordinary": ordinary,
        "student": robust,
        "delta": robust - ordinary,
        "tied": len(errors) > 1,
        "min_rmse": min(errors),
        "max_rmse": max(errors),
        "multimodal": len(fit.modes) > 1,
        "unresolved": bool(fit.rejected),
    }
    if link:
        index = LINKS.index(link)
        weights = np.array([mode.weights[index] for mode in fit.tied])
        row.update(
            leverage=fit.leverage[index],
            weight=weights.mean(),
            downweighted=np.mean(weights < 0.5),
        )
    return row


def summarize(rows):
    sample = {key: np.asarray([row[key] for row in rows]) for key in rows[0]}
    out = {key: float(values.mean()) for key, values in sample.items()}
    out["delta_mcse"] = float(sample["delta"].std(ddof=1) / np.sqrt(len(rows)))
    out["student_win_fraction"] = float(np.mean(sample["delta"] < 0))
    return out


def experiment(*, seed=827, repeats=120, df=4.0, shift=10.0):
    if type(repeats) is not int or repeats < 2:
        raise ValueError("use at least two repeats")
    if not np.isfinite(shift) or shift <= 0:
        raise ValueError("positive contamination required")
    generator = np.random.default_rng(seed)
    rows = {name: [] for name in SCENARIOS}
    for _ in range(repeats):
        noise = generator.standard_normal(len(LINKS))
        signed = generator.choice([-1, 1]) * shift
        for name, link in SCENARIOS.items():
            rows[name].append(trial(noise, signed, link, df))
    return {
        "seed": seed,
        "repeats": repeats,
        "df": df,
        "shift": shift,
        "sigma": SIGMA,
        "scenarios": SCENARIOS,
        "links": LINKS,
        "truth": POTENTIAL.tolist(),
        "results": {name: summarize(sample) for name, sample in rows.items()},
    }

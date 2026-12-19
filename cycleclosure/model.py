"""Gauge-fixed inference for pairwise free-energy observations."""

import numpy as np


def design(data):
    edges = data["edges"]
    anchor = data["anchor"]
    names = sorted({v for a, b, _, _ in edges for v in (a, b)})
    if (
        anchor not in names
        or len(names) < 2
        or any(not isinstance(n, str) or not n for n in names)
    ):
        raise ValueError("invalid nodes or reference")
    names.remove(anchor)
    index = {name: i for i, name in enumerate(names)}
    matrix = np.zeros((len(edges), len(names)))
    values = np.empty(len(edges))
    sd = np.empty_like(values)
    for i, (a, b, delta, error) in enumerate(edges):
        if a == b:
            raise ValueError("self edge")
        if a != anchor:
            matrix[i, index[a]] = -1
        if b != anchor:
            matrix[i, index[b]] = 1
        values[i] = delta
        sd[i] = error
    if np.any(sd <= 0) or not np.isfinite(sd).all() or not np.isfinite(values).all():
        raise ValueError("check edge observations and errors")
    return names, matrix, values, sd


def fit(x, y, s):
    a = x / s[:, None]
    if len(a) < a.shape[1]:
        raise ValueError("disconnected graph")
    u, d, vt = np.linalg.svd(a, full_matrices=False)
    if d[-1] <= np.finfo(float).eps * max(a.shape) * d[0]:
        raise ValueError("disconnected or ill-conditioned graph")
    factor = vt.T / d
    return factor @ (u.T @ (y / s)), factor @ factor.T


def analyze(data):
    names, x, y, s = design(data)
    v, cov = fit(x, y, s)
    z = (y - x @ v) / s
    estimates = {data["anchor"]: {"value": 0.0, "se": 0.0}}
    for i, name in enumerate(names):
        estimates[name] = {"value": float(v[i]), "se": float(np.sqrt(cov[i, i]))}
    return {
        "nodes": estimates,
        "chi_square": float(z @ z),
        "degrees_of_freedom": len(y) - len(v),
        "residual": (y - x @ v).tolist(),
        "covariance_order": names,
        "covariance": cov.tolist(),
    }

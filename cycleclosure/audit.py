"""Remove each edge in turn and predict it from the remaining network. Combine predictive and measurement variances before standardizing. A bridge has no independent check. Large discrepancies implicate a cycle, and do not by themselves identify a faulty measurement."""

import numpy as np

from .model import design, fit


def audit(data, result):
    _, x, y, s = design(data)
    rows = []
    for i, row in enumerate(x):
        keep = np.arange(len(y)) != i
        if not keep.any() or np.linalg.matrix_rank(x[keep]) < x.shape[1]:
            rows.append({"edge": i, "status": "bridge"})
            continue
        v, cov = fit(x[keep], y[keep], s[keep])
        se = np.sqrt(s[i] ** 2 + row @ cov @ row)
        rows.append(
            {
                "edge": i,
                "status": "checked",
                "prediction": float(row @ v),
                "combined_se": float(se),
                "z": float((y[i] - row @ v) / se),
            }
        )
    return rows

"""Multi-start Student fits and differential sensitivity to edge perturbations."""

from dataclasses import dataclass

import numpy as np

from cycleclosure.model import design, fit


def bridge_mask(edges):
    """Check reachability without the given observation, preserving parallel edges."""
    adjacency = {}
    for i, (a, b, _, _) in enumerate(edges):
        adjacency.setdefault(a, []).append((i, b))
        adjacency.setdefault(b, []).append((i, a))
    result = []
    for excluded, (source, target, _, _) in enumerate(edges):
        seen = {source}
        pending = [source]
        while pending and target not in seen:
            for index, neighbor in adjacency[pending.pop()]:
                if index != excluded and neighbor not in seen:
                    seen.add(neighbor)
                    pending.append(neighbor)
        result.append(target not in seen)
    return np.asarray(result)


@dataclass(frozen=True)
class Mode:
    potential: np.ndarray
    loss: float
    iterations: int
    start: str
    minimum_curvature: float
    response: np.ndarray
    weights: np.ndarray


@dataclass(frozen=True)
class Solution:
    names: list[str]
    ordinary: np.ndarray
    leverage: np.ndarray
    bridges: np.ndarray
    modes: tuple[Mode, ...]
    rejected: tuple[str, ...]
    residuals: np.ndarray
    relative_weights: np.ndarray
    student_leverage: np.ndarray

    @property
    def tied(self):
        return tuple(m for m in self.modes if m.loss - self.best.loss <= 1e-8)

    @property
    def best(self):
        return self.modes[0]


def loss(r, df):
    """Negative log likelihood, dropping constants independent of the fit."""
    return float((df + 1) / 2 * np.log1p(r * r / df).sum())


def _iterate(a, b, scale, df, seed, label, max_steps, tol):
    # Work in orthonormal coordinates. Curvature relative to ordinary
    # least squares is then independent of edge units and anchor choice.
    q, upper = np.linalg.qr(a, mode="reduced")
    z = upper @ seed
    for step in range(1, max_steps + 1):
        r = b - q @ z
        weight = (df + 1) / (df + r * r)
        # Recenter the least-squares update for precision near convergence.
        root = np.sqrt(weight)
        increment, _, rank, _ = np.linalg.lstsq(root[:, None] * q, root * r, rcond=None)
        if rank != q.shape[1]:
            return None
        z += increment
        if np.max(np.abs(q @ increment)) > tol:
            continue
        r = b - q @ z
        # The IRLS weights are positive even at a saddle point. The observed
        # Hessian can be indefinite because the score has redescending tails.
        d = (df + 1) * (df - r * r) / (df + r * r) ** 2
        jac = q.T * d
        hessian = jac @ q
        smallest = np.linalg.eigvalsh(hessian)[0]
        if smallest <= 1e-10:
            return None
        response = np.linalg.solve(upper, np.linalg.solve(hessian, jac)) / scale
        return Mode(
            np.linalg.solve(upper, z),
            loss(r, df),
            step,
            label,
            float(smallest),
            response,
            df / (df + r * r),
        )
    return None


def fit_network(data, *, df=4.0, max_steps=500, tol=1e-9):
    """Search from ordinary and leave-one-out solutions for strict local minima.

    The Student likelihood is nonconvex. Retain competing solutions, including
    exact ties, and expose any starts that failed the local optimality test.
    """
    if isinstance(df, bool) or not np.isfinite(df) or df <= 0:
        raise ValueError("df must be positive and finite")
    if type(max_steps) is not int or max_steps < 1 or not 0 < tol < 1:
        raise ValueError("invalid iteration controls")
    names, x, y, scale = design(data)
    ordinary, cov = fit(x, y, scale)
    a = x / scale[:, None]
    b = y / scale
    leverage = np.einsum("ij,ij->i", a @ cov, a)
    bridges = bridge_mask(data["edges"])
    starts = [("ordinary", ordinary)]
    for i in np.flatnonzero(~bridges):
        keep = np.arange(len(y)) != i
        # Refitting avoids dividing by 1 - leverage on nearly singular cuts.
        theta, _ = fit(x[keep], y[keep], scale[keep])
        starts.append((f"omit-{i}", theta))
    candidates = []
    rejected = []
    for label, seed in starts:
        mode = _iterate(a, b, scale, df, seed, label, max_steps, tol)
        if mode is None:
            rejected.append(label)
        else:
            candidates.append(mode)
    if not candidates:
        raise RuntimeError("no converged minimum with positive curvature")
    modes = []
    for mode in sorted(candidates, key=lambda m: m.loss):
        if all(
            np.max(np.abs(a @ (mode.potential - other.potential))) > 100 * tol
            for other in modes
        ):
            modes.append(mode)
    best = modes[0]
    residuals = (y - x @ best.potential) / scale
    return Solution(
        names,
        ordinary,
        leverage,
        bridges,
        tuple(modes),
        tuple(rejected),
        residuals,
        df / (df + residuals**2),
        np.einsum("ij,ji->i", x, best.response),
    )


def analyze(data, *, df=4.0):
    """Return a JSON-ready diagnostic report using the original edge ordering."""
    result = fit_network(data, df=df)

    def potentials(v):
        return {data["anchor"]: 0.0, **dict(zip(result.names, v.tolist()))}

    modes = [
        {
            "potential": potentials(mode.potential),
            "loss": mode.loss,
            "relative_weights": mode.weights.tolist(),
            "gap": mode.loss - result.best.loss,
            "start": mode.start,
            "iterations": mode.iterations,
            "minimum_curvature": mode.minimum_curvature,
        }
        for mode in result.modes
    ]
    edges = []
    for i, (a, b, _, _) in enumerate(data["edges"]):
        impact = result.best.response[:, i]
        edges.append(
            {
                "index": i,
                "source": a,
                "target": b,
                "bridge": bool(result.bridges[i]),
                "ordinary_leverage": float(result.leverage[i]),
                "local_student_leverage": float(result.student_leverage[i]),
                "student_scaled_residual": float(result.residuals[i]),
                "relative_weight": float(result.relative_weights[i]),
                "potential_response": potentials(impact),
            }
        )
    return {
        "anchor": data["anchor"],
        "df": df,
        "ordinary": potentials(result.ordinary),
        "modes": modes,
        "tied_minima": len(result.tied),
        "unresolved_starts": list(result.rejected),
        "edges": edges,
    }

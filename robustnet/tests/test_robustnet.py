"""Independent calculations for topology, mode search, and derivatives."""

import json
from copy import deepcopy

import numpy as np
import pytest

from robustnet import analyze, fit_network
from robustnet.study import experiment, instance, pairwise_rmse, trial


@pytest.fixture
def graph():
    return {
        "anchor": "A",
        "edges": [
            ["A", "B", 1.0, 0.1],
            ["B", "C", 0.2, 0.2],
            ["A", "C", 1.3, 0.15],
            ["C", "D", 0.5, 0.1],
        ],
    }


def test_parallel_modes():
    # For equal-scale measurements at +a and -a the stationary points
    # satisfy x(x^2 + df - a^2) = 0. The central one is a maximum here.
    fit = fit_network(
        {"anchor": "A", "edges": [["A", "B", 5.0, 1.0], ["A", "B", -5.0, 1.0]]}
    )
    assert fit.rejected == ("ordinary",)
    assert len(fit.tied) == 2
    roots = sorted(m.potential[0] for m in fit.tied)
    np.testing.assert_allclose(roots, np.sqrt(21) * np.array([-1, 1]), atol=1e-8)
    np.testing.assert_allclose(fit.leverage, [0.5, 0.5])
    assert not fit.bridges.any()
    assert fit.student_leverage.min() < 0
    assert fit.student_leverage.max() > 1


def test_cycle_projection(graph):
    fit = fit_network(graph)
    # Triangle closure projects the discrepancy in proportion to variance.
    v = np.square([0.1, 0.2, 0.15])
    corrections = 0.1 * v / v.sum()
    np.testing.assert_allclose(
        fit.ordinary, [1 + corrections[0], 1.3 - corrections[2], 1.8 - corrections[2]]
    )
    np.testing.assert_allclose(fit.leverage[:3], 1 - v / v.sum())
    assert fit.bridges.tolist() == [False] * 3 + [True]
    np.testing.assert_allclose(fit.best.response[:, 3], [0, 0, 1], atol=1e-10)


def test_unit_and_anchor_invariance(graph):
    base = analyze(graph)
    scaled = {
        "anchor": "D",
        "edges": [[b, a, -4.184 * y, 4.184 * s] for a, b, y, s in graph["edges"]],
    }
    convert = analyze(scaled)
    potentials = base["modes"][0]["potential"]
    for node, value in convert["modes"][0]["potential"].items():
        assert value == pytest.approx(4.184 * (potentials[node] - potentials["D"]))
    assert base["modes"][0]["loss"] == pytest.approx(convert["modes"][0]["loss"])
    json.dumps(convert, allow_nan=False)


def test_refit_jacobian(graph):
    original = fit_network(graph)
    for i in range(len(graph["edges"])):
        perturbed = deepcopy(graph)
        h = 1e-5
        perturbed["edges"][i][2] += h
        plus = fit_network(perturbed)
        perturbed["edges"][i][2] -= 2 * h
        minus = fit_network(perturbed)
        np.testing.assert_allclose(
            (plus.best.potential - minus.best.potential) / (2 * h),
            original.best.response[:, i],
            atol=1e-6,
        )
    assert original.student_leverage.sum() == pytest.approx(3.0)


def test_gaussian_limit(graph):
    result = fit_network(graph, df=1e9)
    np.testing.assert_allclose(result.ordinary, result.best.potential)
    np.testing.assert_allclose(result.leverage, result.student_leverage)


@pytest.mark.parametrize("bad", [0.0, -1.0, np.inf, np.nan, True])
def test_bad_df(graph, bad):
    with pytest.raises(ValueError):
        fit_network(graph, df=bad)


def test_disconnected(graph):
    graph["edges"].append(["G", "H", 1.0, 1.0])
    with pytest.raises(ValueError, match="disconnected"):
        fit_network(graph)


def test_convergence_guard(graph):
    with pytest.raises(RuntimeError, match="converged"):
        fit_network(graph, max_steps=1)


def test_translation_invariant_contrasts():
    truth = np.array([1.0, 2.0, 3.0])
    assert pairwise_rmse(truth + 8, truth) == 0.0
    assert pairwise_rmse(truth + [0, 1, 1], truth) == pytest.approx(np.sqrt(2 / 3))


def test_unidentifiable_bridge():
    fit = fit_network(instance(np.zeros(10), 10.0, "DF"))
    assert fit.bridges[-2:].all()
    np.testing.assert_allclose(fit.best.potential[-2:], [2.6, 1.7])
    np.testing.assert_allclose(fit.relative_weights, 1.0)


def test_equal_loss_decision():
    row = trial(np.zeros(10), 10.0, "AE", 4.0)
    assert row["tied"]
    assert row["downweighted"] == 0.5
    assert row["min_rmse"] < row["max_rmse"]
    assert row["student"] == pytest.approx((row["min_rmse"] + row["max_rmse"]) / 2)


def test_synthetic_study():
    out = experiment(repeats=3)
    json.dumps(out, allow_nan=False)
    assert out["results"]["redundant"]["delta"] < 0
    assert out["results"]["bridge"]["downweighted"] == 0
    assert out["results"]["two_paths"]["tied"] == 1


@pytest.mark.parametrize("bad", [{"shift": 0}, {"repeats": 1}])
def test_invalid_protocol(bad):
    with pytest.raises(ValueError):
        experiment(**bad)

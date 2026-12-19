import numpy as np

from cycleclosure.experiment import experiment, gls
from cycleclosure.model import fit


def test_diagonal_reduction():
    x = np.array([[1.0], [2.0]])
    y = np.array([3.0, 2.0])
    s = np.array([0.3, 0.7])
    for a, b in zip(gls(x, y, np.diag(s * s)), fit(x, y, s)):
        assert np.allclose(a, b)


def test_known_covariance():
    r = experiment()
    assert np.allclose(r["correlated"]["coverage"], 0.95, atol=0.025)

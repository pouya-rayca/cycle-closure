import pytest

from cycleclosure.audit import audit


def test_bridge():
    d = {"anchor": "a", "edges": [["a", "b", 1, 1]]}
    assert audit(d, {}) == [{"edge": 0, "status": "bridge"}]


def test_parallel():
    d = {"anchor": "a", "edges": [["a", "b", 1, 3], ["b", "a", 4, 4], ["b", "c", 0, 1]]}
    r = audit(d, {})
    assert r[0]["z"] == pytest.approx(1)
    assert r[0]["prediction"] == pytest.approx(-4)
    assert r[2]["status"] == "bridge"

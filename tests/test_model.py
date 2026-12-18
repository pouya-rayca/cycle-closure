import pytest

from cycleclosure.model import analyze

edges = [["a", "b", 1, 1], ["b", "c", 1, 1], ["a", "c", 3, 1]]


def test_triangle():
    r = analyze({"anchor": "a", "edges": edges})
    assert r["chi_square"] == pytest.approx(1 / 3)
    assert r["nodes"]["b"]["value"] == pytest.approx(4 / 3)
    assert r["degrees_of_freedom"] == 1


def test_gauge():
    for name in "abc":
        assert analyze({"anchor": name, "edges": edges})["chi_square"] == pytest.approx(
            1 / 3
        )


def test_tree():
    r = analyze({"anchor": "a", "edges": edges[:2]})
    assert r["nodes"]["c"]["se"] == pytest.approx(2**0.5)
    assert r["degrees_of_freedom"] == 0


@pytest.mark.parametrize(
    "bad",
    [[["a", "a", 1, 1]], [["a", "b", 1, 0]], [["a", "b", 1, 1], ["c", "d", 2, 3]]],
)
def test_invalid(bad):
    with pytest.raises(ValueError):
        analyze({"anchor": "a", "edges": bad})

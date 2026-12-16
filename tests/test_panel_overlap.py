"""Check pressure field matching and controlled exchanges of modal frequencies."""
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest


@pytest.fixture
def study(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "tools"))
    import panel_overlap

    return panel_overlap


def test_common_cells(study):
    points = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, -1]])
    left = SimpleNamespace(points=points, cells=np.array([[0, 1, 2, 3], [0, 1, 2, 4]]))
    right = SimpleNamespace(points=points[::-1], cells=np.array([[0, 2, 3, 4]]))
    a, b = study.shared(left, right)
    np.testing.assert_array_equal(np.sort(a), [[4, 5, 6, 7]])
    np.testing.assert_array_equal(left.points[left.cells.ravel()[a]],
                                  right.points[right.cells.ravel()[b]])

    def model(mesh):
        volumes = np.ones(len(mesh.cells)) / 6
        blocks = volumes[:, None, None] * (1 + np.eye(4)) / 20
        return SimpleNamespace(mesh=mesh, volume=volumes, mass_blocks=blocks)

    f = np.arange(8.)[:, None]
    g = -f[4:][::-1]
    cross, x, y, volume, gram = study.overlap(model(left), model(right), f, g, 1)
    assert volume == 1 / 6
    np.testing.assert_allclose(x, y)
    np.testing.assert_allclose(cross[0], -x)
    np.testing.assert_allclose(gram[0], y)
    right.points = points + 10
    with pytest.raises(ValueError, match="No common"):
        study.shared(left, right)


def test_swapped_modes_and_ambiguous_subspace(study):
    cross = np.array([[0., -1., 0.], [1., 0., 0.], [0., 0., .4]])
    mass = np.array([1., 1., .4])
    j, scores, keep = study.match(cross, mass, mass)
    np.testing.assert_array_equal(j, [1, 0, 2])
    np.testing.assert_allclose(scores, 1.)
    np.testing.assert_array_equal(keep, [True, True, False])
    rotation = np.array([[1., 1.], [-1., 1.]]) / np.sqrt(2)
    assert not study.match(rotation, np.ones(2), np.ones(2))[2].any()
    assert study.fraction(rotation[0], 1., rotation.T @ rotation) == pytest.approx(1.)
    assert study.fraction(rotation[0, :1], 1., np.eye(1)) == pytest.approx(.5)
    assert study.fraction(np.ones(2), 1., np.ones((2, 2))) == pytest.approx(1.)
    assert study.fraction(np.empty(0), 1., np.empty((0, 0))) == 0.
    assert not study.match(np.zeros((1, 1)), np.zeros(1), np.ones(1))[2].any()


def test_exchange_preserves_damping_and_unmatched_frequencies(study):
    original = np.arange(36).reshape(6, 6)
    other = -original
    expected = original.copy()
    expected[4, 1] = other[5, 2]
    result = study.exchange(original, other, np.array([1]), np.array([2]))
    np.testing.assert_array_equal(result, expected)
    np.testing.assert_array_equal(original, -other)

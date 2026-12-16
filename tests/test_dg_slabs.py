"""Check packed probe lookup against the original dense and sparse cell scans."""
import numpy as np
import pytest

from auralis.engine.dg import AcousticDG, Mesh
from benchmarks.validation.mesh.dg_ports import dense


def separated_cells(n, stride):
    """Build disjoint tetrahedra with optional overlap of their physical coordinates."""
    xyz = np.array([[0., 0, 0], [1., 0, 0], [0., 1, 0], [0., 0, 1]])
    points = xyz + np.arange(n)[:, None, None] * np.array([stride, 0., 0.])
    cells = np.arange(4 * n).reshape(n, 4)
    faces = {tuple(np.delete(cell, i)): 0 for cell in cells for i in range(4)}
    return AcousticDG(Mesh(points.reshape(-1, 3), cells, faces))


def assert_identical(ref, got):
    assert ref.shape == got.shape
    for name in ("data", "indices", "indptr"):
        a, b = getattr(ref, name), getattr(got, name)
        assert a.dtype == b.dtype and a.tobytes() == b.tobytes()


def test_index_lifetime_and_order():
    model = separated_cells(19, 2.)
    rng = np.random.default_rng(42)
    points = rng.permutation(np.tile(model.mesh.points, (8, 1)))
    model.taps(points[:31])
    assert "_probe_slabs" not in vars(model)
    for count in (32, 257, len(points)):
        got = model.taps(points[:count])
        assert "_probe_slabs" in vars(model)
        assert_identical(dense(model, points[:count]), got)
    assert model._probe_slabs[1].shape == (3, 16, 3)
    for continuous in (False, True):
        # The degrees of freedom of this fixture already have nodal ordering.
        expected = dense(model, np.unique(points, axis=0)).T.toarray()
        assert model._loads(points, continuous).tobytes() == expected.tobytes()


def test_closed_slab_edges_and_first_missing_point():
    model = separated_cells(1, 0.)
    cuts = model._probe_slabs[0][0]
    x = cuts[(cuts > 0) & (cuts < 1)]
    x = np.concatenate((x, np.nextafter(x, 0.), np.nextafter(x, 1.)))
    points = np.column_stack((x, np.zeros((len(x), 2))))
    assert_identical(dense(model, points), model.taps(points))
    points[2] = [8., 8., 8.]
    points[4] = [-8., -8., -8.]
    with pytest.raises(ValueError) as first:
        model._scan_taps(points)
    with pytest.raises(ValueError) as second:
        model.taps(points)
    assert str(first.value) == str(second.value)


def test_overlapping_masks_and_duplicate_traces():
    # More than 32768 nonempty bytes force a split before expanding the packed masks.
    model = separated_cells(1031, 0.)
    points = np.tile([[.25, .25, .25], [0., .5, .5]], (128, 1))
    assert_identical(model._scan_taps(points), model.taps(points))

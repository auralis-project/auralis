"""Geometry and stability checks for crease alignment and tip refinement."""
import numpy as np
import pytest

from auralis.engine.dg import AcousticDG, DGOptions
from auralis.engine.dg_cut import _quality, _ridges, cut_mesh
from auralis.engine.geometry import add_box, make_shoebox
from benchmarks.validation.mesh.tip_check import open_area


def test_box_ridges():
    scene = make_shoebox((3, 2, 1.5))
    scene.tri_verts[::2] = scene.tri_verts[::2, ::-1].copy()
    _, segments = _ridges(scene)
    assert sum(map(len, segments.values())) == 12


def test_alignment_preserves_topology_and_quality():
    scene = make_shoebox((3, 2, 1.5))
    limit = .5**3 / 6
    args = scene, limit, [1, 1, .8], 20000
    ref = cut_mesh(*args, edge_layers=True)
    mesh = cut_mesh(*args, edge_layers=True, snap_creases=True)
    np.testing.assert_array_equal(mesh.cells, ref.cells)
    assert mesh.materials == ref.materials
    det, shape = _quality(mesh.points[mesh.cells])
    before, initial = _quality(ref.points[ref.cells])
    assert np.min(det / before) >= .25 and np.min(shape / initial) >= .5
    solver = AcousticDG(mesh)
    assert solver.volume.max() <= limit * (1 + 1e-10)
    assert AcousticDG(ref).boundary_area.sum() < solver.boundary_area.sum() <= 27.00001
    np.testing.assert_allclose(solver.stiffness @ np.ones(solver.ndof), 0., atol=1e-11)


def test_open_section():
    # The midplane cuts out a unit right triangle. The tip removes a similar triangle.
    tet = np.array([[[1., 2, 0], [3, 2, 0], [3, 4, 0], [3, 2, 2]]])
    assert open_area(tet) == pytest.approx((1 - .6**2) / 2)


def test_partition_tip():
    scene = add_box(make_shoebox((4, 3, 2)), (.02, 2.4, 2), (1.99, 0, 0), "concrete")
    args = scene, .48**3 / 6, [1, 1, 1], 12000
    ref = cut_mesh(*args, split_walls=True, edge_layers=True)
    mesh = cut_mesh(*args, split_walls=True, edge_layers=True, tip_passes=2)
    assert len(ref.cells) < len(mesh.cells) < 1.1 * len(ref.cells)
    assert open_area(mesh.points[mesh.cells]) < open_area(ref.points[ref.cells]) / 2
    assert np.all(AcousticDG(mesh).volume > 0)


def test_crease_options():
    scene = make_shoebox((3, 2, 1.5))
    with pytest.raises(ValueError, match="snap_creases"):
        DGOptions(.1, snap_creases=True).solve(scene, 343.)
    with pytest.raises(ValueError, match="split_walls"):
        DGOptions(.1, cut_cells=True, tip_passes=1).solve(scene, 343.)
    for passes in (-1, 4, True, .5):
        with pytest.raises(ValueError, match="tip_passes"):
            cut_mesh(scene, .1, [1, 1, .8], 20000, split_walls=True, tip_passes=passes)

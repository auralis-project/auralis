"""Check selective bisection at creases around narrow wall patches."""
import numpy as np
import pytest

from auralis.engine.dg import AcousticDG, CellLimitError, DGOptions
from auralis.engine.dg_cut import cut_mesh
from auralis.engine.geometry import add_box, make_shoebox
from benchmarks.validation.mesh.tip_check import open_area


def test_rim_limits_and_wide_walls():
    scene = make_shoebox((3., 2., 1.5))
    args = scene, .5**3 / 6, [1., 1., .8], 20000
    with pytest.raises(ValueError, match="requires cut cells"):
        DGOptions(.1, rim_passes=1).solve(scene, 343.)
    for passes in (-1, 7, True, 1.5):
        with pytest.raises(ValueError, match="rim_passes"):
            cut_mesh(*args, rim_passes=passes)
    with pytest.raises(ValueError, match="positive rim_passes"):
        cut_mesh(*args, local_rim_radius=True)
    with pytest.raises(ValueError, match="boolean"):
        cut_mesh(*args, rim_passes=1, local_rim_radius=1)
    base = cut_mesh(*args, project_walls=True)
    for passes in (0, 3):
        mesh = cut_mesh(*args, project_walls=True, rim_passes=passes)
        assert base.materials == mesh.materials
        np.testing.assert_array_equal(base.points, mesh.points)
        np.testing.assert_array_equal(base.cells, mesh.cells)
        np.testing.assert_equal(base.patches, mesh.patches)


def test_rim_refinement_partial_partition():
    scene = add_box(make_shoebox((4, 3, 2)), (.02, 2.4, 2), (1.99, 0, 0), "concrete")
    limit, seed = .48**3 / 6, [1., 1., 1.]
    settings = dict(edge_layers=True, split_walls=True)
    original = cut_mesh(scene, limit, seed, 20000, **settings)
    options = DGOptions(limit, modes=3, cut_cells=True, continuous=True, blend_mass=True,
                        refinements=0, rim_passes=3, **settings)
    solver, (values, _) = options.solve(scene, 343., seed=seed)
    assert len(original.cells) < len(solver.volume) < 20000
    assert 0 < solver.volume.min() <= solver.volume.max() <= limit * (1 + 1e-10)
    assert open_area(solver.mesh.points[solver.mesh.cells]) < open_area(
        original.points[original.cells])
    initial = AcousticDG(original, blend_mass=True).basis(3, continuous=True)[0]
    hz = 343. * np.sqrt([values[1], initial[1]]) / (2 * np.pi)
    assert abs(hz[0] - 21.56) < abs(hz[1] - 21.56)
    with pytest.raises(CellLimitError):
        cut_mesh(scene, limit, seed, len(original.cells), rim_passes=3, **settings)


def test_local_radius_thin_partition():
    scene = add_box(make_shoebox((4, 3, 2)), (.02, 2.4, 2), (1.99, 0, 0), "concrete")
    limit, seed = .48**3 / 6, [1., 1., 1.]
    settings = dict(edge_layers=True, split_walls=True, rim_passes=3)
    args = scene, limit, seed, 20000
    before = cut_mesh(*args, **settings)
    same = cut_mesh(*args, local_rim_radius=False, **settings)
    assert before.materials == same.materials
    np.testing.assert_array_equal(before.points, same.points)
    np.testing.assert_array_equal(before.cells, same.cells)
    np.testing.assert_equal(before.patches, same.patches)
    options = DGOptions(limit, modes=3, cut_cells=True, continuous=True, blend_mass=True,
                        refinements=0, local_rim_radius=True, **settings)
    solver, _ = options.solve(scene, 343., seed=seed)
    assert len(solver.volume) < len(before.cells)
    assert 0 < solver.volume.min() <= solver.volume.max() <= limit * (1 + 1e-10)
    assert open_area(solver.mesh.points[solver.mesh.cells]) < 1e-10
    with pytest.raises(CellLimitError):
        cut_mesh(scene, limit, seed, len(solver.volume) - 1, local_rim_radius=True, **settings)

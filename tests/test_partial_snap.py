"""Partial crease projection preserves full moves, cell orientation and volume limits."""
from pathlib import Path

import numpy as np
import pytest

from auralis.engine.dg import AcousticDG, DGOptions
from auralis.engine.dg_cut import _quality, cut_mesh
from auralis.engine.geometry import make_shoebox


def test_partial_snap_requires_projection():
    scene = make_shoebox((3., 2., 1.5))
    with pytest.raises(ValueError, match="requires snap_creases"):
        cut_mesh(scene, .1, [1, 1, .8], 5000, partial_snap=True)
    with pytest.raises(ValueError, match="requires snap_creases"):
        DGOptions(.1, cut_cells=True, partial_snap=True).solve(scene, 343.)
    with pytest.raises(ValueError, match="requires match_wall_planes"):
        cut_mesh(scene, .1, [1, 1, .8], 5000, wall_report={})


def test_wall_report_conserves_area_without_changing_projection():
    scene = make_shoebox((3., 2., 1.5))
    args = scene, .5**3 / 6, [1., 1., .8], 20000
    opts = {"project_walls": True, "match_wall_planes": True, "snap_creases": True}
    original = cut_mesh(*args, **opts)
    report = {}
    mesh = cut_mesh(*args, wall_report=report, **opts)
    assert mesh.materials == original.materials
    for a, b in zip((original.points, original.cells, *original.patches),
                    (mesh.points, mesh.cells, *mesh.patches)):
        np.testing.assert_array_equal(a, b)
    expected = np.bincount(scene.tri_mat, scene.triangle_areas())
    np.testing.assert_allclose(sum(report.values()), expected, rtol=1e-12)
    _, tags, weights = mesh.patches
    mapped = report["matched"] + report["distant_plane"] + report["no_plane"]
    np.testing.assert_allclose(mapped, np.bincount(tags, weights), rtol=1e-12)


@pytest.mark.parametrize("passes", [0, 3])
def test_partial_snap_on_prism(monkeypatch, passes):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "tools"))
    from wedge_check import prism

    scene, rotation = prism(17)
    seed = [.3, .48, .42] @ rotation
    limit = .5**3 / 6
    args = scene, limit, seed, 5000
    opts = {"edge_layers": True, "crease_passes": passes, "project_walls": True,
            "match_wall_planes": True}
    original = cut_mesh(*args, **opts)
    full = cut_mesh(*args, snap_creases=True, **opts)
    off = cut_mesh(*args, snap_creases=True, partial_snap=False, **opts)
    for x, y in zip((full.points, full.cells, *full.patches),
                    (off.points, off.cells, *off.patches)):
        np.testing.assert_array_equal(x, y)
    assert full.materials == off.materials

    config = DGOptions(limit, modes=7, refinements=0, max_cells=5000, continuous=True,
                       cut_cells=True, snap_creases=True, partial_snap=True, **opts)
    model, (values, _) = config.solve(scene, 343., seed=seed)
    assert np.all(values[1:] > 0)
    mesh = model.mesh
    np.testing.assert_array_equal(mesh.cells, original.cells)
    assert mesh.materials == original.materials
    fixed = np.any(original.points != full.points, axis=1)
    np.testing.assert_array_equal(mesh.points[fixed], full.points[fixed])
    assert np.any(mesh.points[~fixed] != full.points[~fixed])
    volume, quality = _quality(original.points[original.cells])
    det, shape = _quality(mesh.points[mesh.cells])
    assert np.min(det / volume) >= .25 and np.min(shape / quality) >= .5
    assert model.volume.max() <= limit * (1 + 1e-10)
    assert abs(model.volume.sum() - 9) < abs(AcousticDG(full).volume.sum() - 9)
    np.testing.assert_allclose(model.wall_area.sum(), full.patches[2].sum(), rtol=1e-12)

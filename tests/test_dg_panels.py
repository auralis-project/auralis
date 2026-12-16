"""Check panel refinement on a rotated prism with a known rigid spectrum."""
from pathlib import Path

import numpy as np
import pytest

from auralis.engine.dg import AcousticDG, CellLimitError, DGOptions
from auralis.engine.dg_cut import cut_mesh
from auralis.engine.geometry import make_shoebox


def test_panel_limits():
    scene = make_shoebox((3., 2., 1.5))
    with pytest.raises(ValueError, match="requires cut cells"):
        DGOptions(.1, panel_passes=1).solve(scene, 343.)
    for invalid in (-1, 4, .5, True):
        with pytest.raises(ValueError, match="panel_passes"):
            cut_mesh(scene, .1, [1., 1., .8], 20000, panel_passes=invalid)
    with pytest.raises(CellLimitError):
        cut_mesh(scene, .5**3 / 6, [1., 1., .8], 100, panel_passes=1)


def test_panel_projection_and_rigid_modes(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "tools"))
    from wedge_check import C, prism, target

    scene, rotation = prism(17)
    seed = [.3, .48, .42] @ rotation
    limit = .5**3 / 6
    base = {"edge_layers": True, "snap_creases": True, "project_walls": True,
            "match_wall_planes": True}
    old = cut_mesh(scene, limit, seed, 5000, **base)
    off = cut_mesh(scene, limit, seed, 5000, panel_passes=0, **base)
    assert old.materials == off.materials
    for a, b in zip((old.points, old.cells, *old.patches), (off.points, off.cells, *off.patches)):
        np.testing.assert_array_equal(a, b)

    options = DGOptions(limit, modes=7, refinements=0, max_cells=5000, cut_cells=True,
                        continuous=True, blend_mass=True, panel_passes=3, **base)
    refined, (values, _) = options.solve(scene, C, seed=seed)
    assert len(old.cells) < len(refined.volume) < 5000
    assert 0 < refined.volume.min() <= refined.volume.max() <= limit * (1 + 1e-10)
    before = AcousticDG(old, blend_mass=True).basis(7, continuous=True)[0]
    reference = target()
    errors = [np.mean(abs(C * np.sqrt(v[1:]) / (2 * np.pi * reference) - 1))
              for v in (before, values)]
    assert errors[1] < errors[0]
    with pytest.raises(CellLimitError):
        cut_mesh(scene, limit, seed, len(old.cells), panel_passes=3, **base)

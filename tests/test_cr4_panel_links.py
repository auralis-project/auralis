"""Check the area and transmission of unresolved seat openings."""
from pathlib import Path
import sys

import numpy as np
import pytest

from auralis.engine import fdtd as wave

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from cr4_panel_grid import gap_links
from cr4_panel_links import channels, intervals, make_links, raster
from cr4_tablets import GAP


@pytest.mark.parametrize("centre", [-2.5, -.8, 0., .5, 5.2])
@pytest.mark.parametrize("width", [.1, 1., 1.5, 3.2])
def test_intersections_conserve_width(centre, width):
    parts = dict(intervals(centre, width))
    assert all(0 < value <= 1 for value in parts.values())
    assert sum(parts.values()) == pytest.approx(width)


@pytest.mark.parametrize("dy", [-.997, 1.])
def test_raster_conserves_physical_area(dy):
    slit = np.array([3., 1., .7]), np.array([np.sqrt(1-dy**2), dy, .01]), .5
    for dx in (.036, .072):
        parts = raster([slit], np.eye(3), dx, np.array([.01, .02, -.1]))
        assert sum(area for *_, area in parts)*dx**2 == pytest.approx(.5*GAP)


def test_open_and_closed_midpoints():
    solid = np.zeros((9, 9, 9), bool)
    solid[4] = True
    args = (solid, np.zeros(3), .05, np.array([.21, .2, .2]), *np.eye(3)[:2])
    assert gap_links(*args) == 0
    solid[4, 4, 4] = False
    assert gap_links(*args) == 1


def test_separate_terminals_and_admissible_conductance(capsys):
    air = np.ones((9, 9, 9), bool)
    air[3:5] = False
    a, b, area, length = channels(air, [(3, 2, 1, .6), (7, 2, 1, .1)])
    assert "Skipping 1" in capsys.readouterr().out
    assert (a.item(), b.item()) == (2*81+19, 5*81+19)
    assert length.item() == 3 and area.item() == .6
    with pytest.raises(ValueError, match="share"):
        channels(air, [(3, 2, 1, .6), (4, 2, 1, .6)])
    with pytest.raises(ValueError, match="conductance"):
        make_links(air, [(3, 2, 1, 3.)], True)
    with pytest.raises(ValueError, match="blocked"):
        channels(air, [(7, 2, 1, .1)])
    with pytest.raises(ValueError, match="positive area"):
        channels(air, [(3, 2, 1, np.nan)])
    air[0] = False
    with pytest.raises(ValueError, match="boundary"):
        channels(air, [(0, 2, 1, .3)])


def test_transmission_at_fixed_stencil():
    solid = np.ones((17, 11, 11), bool)
    solid[1:-1, 1:-1, 1:-1] = False
    solid[8] = True
    vox = wave.VoxelGrid(solid=solid, mat=np.where(solid, 0, -1).astype(np.int32),
                         origin=np.zeros(3), dx=1.)
    vox.air = ~solid

    def solve(enabled):
        links = make_links(vox.air, [(8, 5, 5, .6)], enabled)
        grid = wave.FdtdGrid(vox, np.zeros(1), 1., order=4, wall_order4=True,
                             extra_links=links)
        assert grid.n_links == 2
        np.testing.assert_array_equal(grid.l_cell, grid.l_nb[::-1])
        np.testing.assert_allclose(grid.l_k, float(enabled)*.3*grid.lam**2)
        pulse = wave.source_pulse(grid.dt, .08, 200)
        result = wave.run_grid_python(grid, pulse, grid.taps((4., 5., 5.)),
                                      [grid.taps((12., 5., 5.))], 200)
        return grid.i2, result

    zero, shut = solve(False)
    active, signal = solve(True)
    np.testing.assert_array_equal(zero, active)
    assert len(active) == 2
    assert not np.any(shut)
    assert np.isfinite(signal).all() and np.max(abs(signal)) > 1e-5

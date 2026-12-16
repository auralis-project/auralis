"""Check the nine RS5 pairs, floor extent and graph reading without local BRAS data."""
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from rs5_curves import FC, FS, GRID, HEIGHTS, MICS, MODES, edge, setup
from rs5_scores import F, X, charts, load, metrics, read_lines, spectrum


def test_setup():
    assert MICS == (1, 3, 4)
    for source in (1, 2, 3):
        for mode in MODES:
            scene, src, receivers, options = setup(source, mode)
            np.testing.assert_array_equal(np.array(receivers)[:, 2], HEIGHTS)
            dz = 0 if mode == "reference" else -.044
            assert src[2] == pytest.approx(HEIGHTS[source-1] + dz)
            screen = scene.tri_verts[2:].reshape(-1, 3)
            if mode in ("mesh", "directional", "chamber") + GRID:
                np.testing.assert_allclose(screen.min(0), [5.48715, .610212, 0])
                np.testing.assert_allclose(screen.max(0), [5.51215, 5.36021, 2.07])
            if mode == "original":
                assert options == {}
                continue
            cells = 68 if mode == "chamber" else 43
            assert options["pml_cells"] == (69 if mode in GRID else cells)
            lo, hi = np.array(options["domain_box"])
            dx = edge.C_SCENE5 / (options.get("ppw", 9) * 1.5 * FC)
            margin = (options["pml_cells"] + 3) * dx
            floor = scene.tri_verts[:2].reshape(-1, 3)
            assert np.all(floor.min(0)[:2] < lo[:2] - margin)
            assert np.all(floor.max(0)[:2] > hi[:2] + margin)
            if mode == "infinite":
                assert screen[:, 1].min() < lo[1] - margin
                assert screen[:, 1].max() > hi[1] + margin
            else:
                assert np.ptp(screen[:, 1]) == pytest.approx(4.75, abs=1e-5)
    with pytest.raises(ValueError):
        setup(4, "wide")


def test_crossing_and_missing_curve():
    panel = np.full((120, 300, 3), 255, dtype=np.uint8)
    panel[15:18] = 0
    panel[15:18, 30:35] = 255
    panel[50:55] = [57, 189, 157]
    black, green, visible = read_lines(panel)
    np.testing.assert_allclose(black, 16)
    np.testing.assert_allclose(green, 52)
    assert np.flatnonzero(~visible).tolist() == list(range(30, 35))
    panel[50:55, 42] = 255
    with pytest.raises(ValueError, match="Missing"):
        read_lines(panel)


def test_scales_and_window():
    np.testing.assert_allclose(F[np.isin(X, [1578, 2431, 3284, 4137])], [125, 250, 500, 1000])
    x = np.zeros(round(.055*FS))
    x[800], x[920], x[1300] = 1, .2, .5
    a = spectrum(x, "origin")
    assert np.std(a - spectrum(x, .025)) > 1
    r, rms = metrics(a, a+10)
    assert r == pytest.approx(1)
    assert rms < 1e-12


def test_wrong_run(tmp_path):
    _, src, mics, _ = setup(1, "wide")
    path = tmp_path / "wide-1.npz"
    ir = np.ones((round(.055*FS), 3))
    np.savez(path, src=src, mics=mics, ir=ir, source=1, mode="mesh", fs=FS, fc=FC)
    with pytest.raises(ValueError, match="configuration"):
        load(tmp_path, 1, "wide")
    np.savez(path, src=src, mics=mics, ir=ir, source=1, mode="wide", fs=FS, fc=FC)
    np.testing.assert_array_equal(load(tmp_path, 1, "wide"), ir.T)


def test_chart_hash(tmp_path):
    pytest.importorskip("PIL")
    (tmp_path / "fig4.png").write_bytes(b"changed")
    with pytest.raises(ValueError, match="original"):
        list(charts(tmp_path))


def test_reject_axis_text_in_panel():
    panel = np.full((600, 300, 3), 255, dtype=np.uint8)
    panel[80:85] = [57, 189, 157]
    panel[120:130] = 0
    panel[560:575, 40:70] = [33, 41, 70]
    with pytest.raises(ValueError, match="Discontinuous"):
        read_lines(panel)


@pytest.mark.parametrize("source", [1, 2, 3])
def test_screen_grid(source):
    baseline, src, receivers, settings = setup(source, "chamber")
    for mode, phase in [("aligned", 0), ("shifted", .5)]:
        scene, speaker, mics, options = setup(source, mode)
        np.testing.assert_array_equal(scene.tri_verts, baseline.tri_verts)
        assert speaker == src and mics == receivers
        np.testing.assert_array_equal(options["src_first_order"], settings["src_first_order"])
        dx = edge.C_SCENE5 / (1.5 * FC * options["ppw"])
        assert dx == pytest.approx(.0125)
        lo, hi = options["domain_box"]
        assert lo[1:] == settings["domain_box"][0][1:] and hi == settings["domain_box"][1]
        x = (scene.tri_verts[2:, :, 0] - lo[0]) / dx
        assert np.ptp(x) == pytest.approx(2)
        np.testing.assert_allclose(x - phase, np.rint(x - phase), rtol=0, atol=1e-10)


def test_screen_spacing(tmp_path):
    _, src, mics, _ = setup(1, "aligned")
    ir = np.ones((round(.055*FS), 3))
    run = dict(src=src, mics=mics, ir=ir, source=1, mode="aligned", fs=FS, fc=FC)
    path = tmp_path / "aligned-1.npz"
    for extra in ({}, {"dx": .01}):
        np.savez(path, **run, **extra)
        with pytest.raises(ValueError, match="spacing"):
            load(tmp_path, 1, "aligned")
    np.savez(path, **run, dx=.0125)
    np.testing.assert_array_equal(load(tmp_path, 1, "aligned"), ir.T)

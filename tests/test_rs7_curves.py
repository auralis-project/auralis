"""Check RS7 geometry, SVG coordinates, time windows and source attribution."""
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
import rs7_scores as scores
from rs7_curves import FS, MICS, MODES, seats, setup


def test_positions_and_floor():
    for source in (1, 2):
        ref = setup(source, "reference")[0]
        for mode in MODES:
            src, mics, fc, floor, options = setup(source, mode)
            if mode != "rounded":
                np.testing.assert_array_equal(mics, MICS)
                distance = 0 if mode in ("exact", "reference") else .044
                assert np.linalg.norm(src - ref) == pytest.approx(distance)
            if mode == "original":
                assert options == {}
                continue
            lo, hi = np.array(options["domain_box"])
            dx = seats.C / (1.5 * fc * options.get("ppw", 9))
            margin = (options["pml_cells"] + 3) * dx
            assert np.all(np.array(floor)[::2] < lo[:2] - margin)
            assert np.all(np.array(floor)[1::2] > hi[:2] + margin)
            if mode == "pitch":
                x = seats.U7.X_FIRST + np.arange(15) * seats.U7.PITCH
                np.testing.assert_allclose((x-lo[0])/dx, np.rint((x-lo[0])/dx))
                assert dx == pytest.approx(.01)
    assert setup(1, "rounded")[0].tolist() == [3.19, 2.99, .18]
    assert setup(2, "wide")[0][0] < setup(2, "reference")[0][0]
    with pytest.raises(ValueError):
        setup(3, "wide")


def test_curve_uses_log_axis_and_skips_glow_and_legend():
    root = ET.fromstring("""<svg xmlns="http://www.w3.org/2000/svg">
        <path style="stroke: #abc;" d="M 75 82 L 94 82"/>
        <path style="stroke: #abc; stroke-opacity: 0.06;" clip-path="a" d="M 0 0 L 900 0"/>
        <path style="stroke: #abc;" clip-path="a" d="M 108 69.12 L 777.6 512.64"/>
        </svg>""")
    y = scores.curve(root, "#abc")
    np.testing.assert_allclose(y, 20 - 65 * np.log(scores.F/100) / np.log(14))
    with pytest.raises(ValueError):
        scores.curve(root, "#wrong")


def test_full_spectrum_and_windows():
    x = np.zeros(FS // 4)
    x[700], x[3200], x[3800] = 1, .2, .3
    np.testing.assert_allclose(scores.spectrum(x, "70"), 0, atol=1e-12)
    full = scores.spectrum(x, "full")
    np.testing.assert_allclose(scores.spectrum(x, "arrival"), full, atol=1e-12)
    assert np.std(scores.spectrum(x, "80") - full) > 1
    assert scores.metrics(full, full+20) == pytest.approx((1, 0), abs=1e-12)
    with pytest.raises(ValueError):
        scores.spectrum(x[:-1], "full")


def test_ls2_has_no_published_comparison(monkeypatch, tmp_path):
    recordings = {}
    x = np.zeros(FS // 4)
    x[800], x[1200] = 1., .3
    for s in (1, 2):
        src, mics, *_ = setup(s, "reference")
        for j, mic in enumerate(mics):
            recordings[f"LS{s}-MP{j+1}"] = (src, mic, x, FS)
    curves = np.tile(scores.spectrum(x, "full"), (4, 1))
    monkeypatch.setattr(scores, "charts", lambda folder: (curves, curves))
    monkeypatch.setattr(seats.R, "load_sofa5", lambda path: recordings)
    monkeypatch.setattr(scores, "MODES", ("wide",))
    monkeypatch.setattr(scores, "load", lambda *args: np.tile(x, (4, 1)))
    rows = list(scores.compare(tmp_path, tmp_path, tmp_path))
    assert len(rows) == 120
    for row in rows:
        if row["pair"].startswith("LS2"):
            assert row["reference"] != "plot"
            assert row["treble_db"] == row["treble_r"] == ""
        else:
            assert row["treble_db"] == pytest.approx(0)
    curves[0, 0] += 10
    with pytest.raises(ValueError, match="disagrees"):
        list(scores.compare(tmp_path, tmp_path, tmp_path))


def test_grid_shift_keeps_scene_positions():
    for source in (1, 2):
        baseline = setup(source, "pitch")
        shifted = setup(source, "shift")
        for a, b in zip(baseline[:4], shifted[:4]):
            np.testing.assert_array_equal(a, b)
        left = np.array(baseline[-1]["domain_box"])
        right = np.array(shifted[-1]["domain_box"])
        np.testing.assert_allclose(left-right, [[.005, 0, 0], [0, 0, 0]])
        assert baseline[-1]["ppw"] == shifted[-1]["ppw"]


def test_reject_swapped_microphones(tmp_path):
    src, mics, fc, *_ = setup(1, "pitch")
    ir = np.ones((round(.11*FS), 4))
    np.savez(tmp_path / "pitch-1.npz", ir=ir, src=src, mics=mics[::-1], fc=fc, fs=FS,
             mode="pitch", source=1)
    with pytest.raises(AssertionError):
        scores.load(tmp_path, 1, "pitch")

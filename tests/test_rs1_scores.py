"""Check the RS1 plot reader, pair enumeration, window choice and two-tier scoring."""
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from rs1_scores import FS, GRID, bench, candidates, chart, measurement, prediction, spectrum


def test_upper_panel():
    rgb = np.full((300, 360, 3), 255, np.uint8)
    rgb[39:42, :] = [0, 115, 185]
    rgb[70] = 0
    rgb[125:130] = [0, 115, 185]
    db = measurement(rgb, 240, 300, 50, 10)
    np.testing.assert_allclose(db, 10)
    rgb[:, 200] = 255
    with pytest.raises(ValueError, match="Missing"):
        measurement(rgb, 240, 300, 50, 10)


def test_wrong_figure(tmp_path):
    pytest.importorskip("PIL")
    (tmp_path / "fig6a.jpg").write_bytes(b"other")
    with pytest.raises(ValueError, match="original"):
        chart(tmp_path, "Absorbing")


def test_matched_and_crossed_positions():
    rigid = {"LS2-MP1": None, "LS2-MP4": None}
    other = {"LS2-MP1": None, "LS3-MP1": None}
    assert list(candidates(rigid, other)) == [
        ("LS2-MP1", "LS2-MP1"), ("LS2-MP4", "LS2-MP1"), ("LS2-MP4", "LS3-MP1")]
    pairs = list(candidates(rigid, rigid))
    assert pairs.count(("LS2-MP4", "LS2-MP4")) == 1


def test_spectrum_windows():
    ir = np.zeros(1984)
    ir[600], ir[1600] = 1, .6
    np.testing.assert_allclose(spectrum(ir, "origin"), 0, atol=1e-12)
    assert np.std(spectrum(ir, "arrival")) > 1
    with pytest.raises(ValueError, match="window"):
        spectrum(ir, "missing")


def test_two_tiers(tmp_path):
    src, mic = np.array([3., 3., 2.]), np.array([8., 3., 1.])
    pair = "LS2-MP4"
    woofer = bench.scene1_source_point(src, pair, bench.GENELEC_WOOFER_DZ)
    ir = np.zeros(1984)
    for prefix, fc in [("LF_", 1600), ("", 4000)]:
        ir[600] = fc / 1600
        np.savez(tmp_path / f"{prefix}Rigid_{pair}.npz", ir=ir, src=woofer, mic=mic,
                 fs=FS, fc=fc, win=.03, diffuse_phase="low")
    result = prediction(tmp_path, "Rigid", pair, (src, mic, None, FS), "arrival")
    np.testing.assert_allclose(result, np.where(GRID < 700, 0, 20*np.log10(2.5)), atol=1e-12)
    with pytest.raises(AssertionError):
        prediction(tmp_path, "Rigid", pair, (src, mic + 1, None, FS), "arrival")


def test_published_correlations():
    import csv

    root = Path(__file__).resolve().parents[1]
    with (root / "tools/data/rs1_scores.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    same = [r for r in rows if r["rigid_pair"] == r["other_pair"] and r["window"] == "arrival"]
    assert len(same) == 19
    scored = [r for r in same if r["auralis_sofa_r"]]
    assert len(scored) == 7
    for row in scored:
        name = f"diff_Rigid-{row['state']}_{row['rigid_pair']}.npz"
        with np.load(root / "BRAS/RS1/reference_run" / name) as data:
            np.testing.assert_array_equal(GRID, data["grid"])
            expected = bench.pearson(data["dsim"], data["dref"])
            assert float(row["auralis_sofa_r"]) == pytest.approx(expected, abs=1e-14)

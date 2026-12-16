"""Check RS1 labelled plots, source weights, missing data and published comparisons."""
import csv
from hashlib import sha256
from zipfile import ZipFile

import numpy as np
import pytest

from benchmarks.treble import DATA as TREBLE_DATA
from benchmarks.bras.objects import rs1_panels as panels
from benchmarks.bras.objects import rs1_polar as polar
from benchmarks.bras.objects import rs1_scores as runs


def test_strokes_ignore_ticks_and_legend():
    pixels = np.full((145, 330, 3), 255, np.uint8)
    pixels[29:32] = [0, 114, 189]
    pixels[60] = 0
    pixels[10:16, 200] = 0
    pixels[94:101, 200] = 0
    pixels[75:90, :160] = 0
    args = (240, 300, 160, (10, 100, 72))
    blue, black, seen = panels.strokes(pixels, *args)
    assert seen.all()
    np.testing.assert_allclose(blue, -5)
    np.testing.assert_allclose(black, -20)
    pixels[29:32, 240] = 255
    pixels[60, 260] = 255
    with pytest.warns(UserWarning, match="hidden blue"):
        blue, black, seen = panels.strokes(pixels, *args)
    assert not seen.all()
    np.testing.assert_allclose(blue, -5)
    pixels[29:32] = 255
    with pytest.raises(ValueError, match="blue"):
        panels.strokes(pixels, *args)


def test_wrong_plot(tmp_path):
    pytest.importorskip("PIL")
    (tmp_path / "fig3.jpg").write_bytes(b"modified")
    with pytest.raises(ValueError, match="original"):
        panels.panels(tmp_path)


def test_read_vertical_plane(tmp_path, monkeypatch):
    rows = [b"P000T000,1,0"]
    for i in range(1, 62):
        rows.extend([f"P000T{i:03d},2,0".encode(), f"P180T{i:03d},0,2".encode()])
    monkeypatch.setattr(polar, "POLAR_HASH", sha256(b"\n".join(rows)).hexdigest())
    data = b"\r\nP090T001,0,1\r\n".join(rows)
    path = tmp_path / "data.zip"
    with ZipFile(path, "w") as archive:
        archive.writestr("source/" + polar.IR_NAME, data)
    h = polar.read_polar(path)
    assert sorted(h) == list(range(-61, 62))
    np.testing.assert_allclose(polar.pattern(h, 0), 1)
    np.testing.assert_allclose(polar.pattern(h, .5), 1.5)
    np.testing.assert_allclose(polar.pattern(h, -61),
                               2*np.exp(-2j*np.pi*runs.GRID/runs.FS))
    with pytest.raises(ValueError, match="Angle"):
        polar.pattern(h, 62)
    csv_path = tmp_path / "wrong.csv"
    csv_path.write_bytes(b"P000T000,1,0")
    with pytest.raises(ValueError, match="vertical"):
        polar.read_polar(csv_path)


def test_relative_weights_and_woofer_phase():
    src = np.array([3., 3., 2.])
    mic = np.array([7., 3., 2.])
    h = {a: np.array([2.]) for a in range(-61, 62)}
    paths = polar.components(src, mic, "Rigid", "LS2-MP1", h)
    direct, nominal, ratio, *_ = paths
    field = direct + .05j
    levels = polar.models(field, paths)
    db = lambda x: 20 * np.log10(abs(x) + 1e-15)
    np.testing.assert_allclose(levels["flat"], db(field))
    np.testing.assert_allclose(levels["relative"], db(field))
    np.testing.assert_allclose(levels["magnitude"], db(2*field))
    np.testing.assert_allclose(levels["complex_relative"], db(nominal + ratio*.05j))
    np.testing.assert_allclose(levels["direct_only"], db(nominal + .05j))
    assert np.max(abs(nominal-direct)) > .01
    with pytest.raises(ValueError, match="plane"):
        polar.components(src, mic + 1, "Rigid", "LS2-MP1", h)


def read_table(name):
    with (TREBLE_DATA / f"rs1_{name}.csv").open() as stream:
        return list(csv.DictReader(stream))


def test_pairs_and_original_results():
    rows = read_table("pairs")
    for window in ("arrival", "origin"):
        matched = [r for r in rows if r["window"] == window and r["model"] == "flat"
                   and r["rigid_pair"] == r["other_pair"]]
        assert len({(r["state"], r["rigid_pair"]) for r in matched}) == len(matched) == 19
        for row in read_table("scores"):
            if row["window"] != window or row["rigid_pair"] != row["other_pair"]:
                continue
            result, = [r for r in matched if r["state"] == row["state"]
                       and r["rigid_pair"] == row["rigid_pair"]]
            assert result["plot_sofa_r"] == row["plot_sofa_r"]
            if row["auralis_sofa_r"]:
                for key in ("auralis_sofa_r", "auralis_plot_r"):
                    assert result[key] == row[key]


def test_all_panels_and_references():
    rows = read_table("panels")
    expected = {p[0] for p in panels.PANELS}
    assert len(expected) == 12
    assert len({p[1:3] for p in panels.PANELS}) == 11
    for model in ("flat", "magnitude", "complex"):
        for window in ("origin", "arrival"):
            for ref in ("plot", "sofa"):
                for subset in ("all", "resolved"):
                    group = [r for r in rows if r["model"] == model and r["window"] == window
                             and r["reference"] == ref and r["subset"] == subset]
                    assert {r["figure"] for r in group} == expected
                    assert len(group) == len(expected)
                    for r in group:
                        assert float(r["plot_sofa_r"]) > float(r["runner_up_r"])
                        assert 0 < int(r["count"]) <= len(runs.GRID)
    checks = read_table("attribution")
    assert len({(r["rigid_figure"], r["other_figure"]) for r in checks}) == 32


def test_full_domain_uses_matching_reference():
    rows = read_table("panels")
    keys = ("figure", "window", "subset", "reference", "model")
    key = lambda r: tuple(r[k] for k in keys)
    base = {key(r): r for r in rows}
    full = [r for r in rows if r["model"].startswith("full_")]
    assert {r["figure"] for r in full} == {"3", "5", "7a", "9a", "9b", "9c"}
    for row in full:
        original = base[key(dict(row, model=row["model"].removeprefix("full_")))]
        for field in ("count", "treble_r", "treble_db", "pair", "state"):
            assert original[field] == row[field]
    pairs = read_table("pairs")
    checks = [r for r in pairs if r["model"] == "full_magnitude"]
    assert len(checks) == 8
    for row in checks:
        assert row["state"] == "Diffuse"
        assert row["rigid_pair"] == row["other_pair"]


def test_difference_uses_same_domain_for_both_states(monkeypatch):
    x = np.arange(len(runs.GRID), dtype=float)
    monkeypatch.setattr(panels, "chart", lambda *args: x)
    monkeypatch.setattr(panels, "spectrum", lambda ir, *args: ir)
    monkeypatch.setattr(panels.bench, "direct_index", lambda *args: 0)
    records, simulations = {}, {}
    for state, pair, level in (("Rigid", "LS2-MP4", x), ("Absorbing", "LS2-MP1", -x),
                               ("Diffuse", "LS2-MP4", -x)):
        records[state] = {pair: (None, None, level, runs.FS)}
        fields = {"flat": -level}
        if state != "Absorbing":
            fields["full_flat"] = level
        simulations[state, pair] = {"origin": fields}
    rows = list(panels.pair_scores(None, records, simulations))
    full, = [r for r in rows if r["model"] == "full_flat"]
    assert full["rms_db"] == 0


def test_tiers_share_one_offset():
    target = np.linspace(-12, 0, len(runs.GRID))
    low = runs.GRID < 700
    mask = np.arange(len(target)) % 3 != 1
    levels = target + np.where(low, 3., -2.)
    _, total, first, second = panels.metrics(levels, target, mask)
    fraction = low[mask].mean()
    assert first == pytest.approx(5 * (1-fraction))
    assert second == pytest.approx(5 * fraction)
    assert total**2 == pytest.approx(fraction*first**2 + (1-fraction)*second**2)
    assert panels.metrics(levels, target, low)[3] is None


@pytest.mark.parametrize("window", ["origin", "arrival"])
def test_flat_model_preserves_original_arrays(tmp_path, window):
    pair = "LS2-MP1"
    src, mic = np.array([3., 3., 2.]), np.array([7., 3., 2.])
    record = (src, mic, None, runs.FS)
    woofer = runs.bench.scene1_source_point(src, pair, runs.bench.GENELEC_WOOFER_DZ)
    original = np.empty_like(runs.GRID)
    for prefix, fc, mask in (("LF_", 1600, runs.GRID < 700), ("", 4000, runs.GRID >= 700)):
        ir = np.zeros(1984)
        ir[[500, 930, 1600]] = [1., fc/5000, .1]
        np.savez(tmp_path / f"{prefix}Rigid_{pair}.npz", ir=ir, src=woofer, mic=mic,
                 fs=runs.FS, fc=fc, win=.03, diffuse_phase="low")
        if window == "origin":
            tf = np.fft.rfft(ir[:round(.03*runs.FS)], 1 << 17)
        else:
            index = runs.bench.direct_index(ir, runs.FS)
            _, tf = runs.bench.windowed_tf(ir, runs.FS, index, t_win=.03)
        original[mask] = (20 * np.log10(np.abs(tf[runs.BAND]) + 1e-15))[mask]
    h = {a: np.array([1.]) for a in range(-61, 62)}
    levels = dict(polar.predictions(tmp_path, pair, "Rigid", record, h))
    np.testing.assert_array_equal(levels[window]["flat"], original)
    baseline = runs.prediction(tmp_path, "Rigid", pair, record, window)
    np.testing.assert_array_equal(baseline, original)

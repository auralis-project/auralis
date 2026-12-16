"""Checks on spatial deviations and limits of comparisons from published room plots."""
import json

import numpy as np
import pytest

from benchmarks.bras.rooms import room_spread as rs
from benchmarks.bras.rooms import room_orders
from benchmarks.bras.rooms import room_apertures
from benchmarks.bras.rooms.donation_scores import cells, contrasts
from benchmarks.bras.rooms.room_donation import check_grid
from benchmarks.bras.rooms.room_curves import apply_positions, read_chart


def chart(path, shift=0.):
    """Write four artificial panels with a linear ordinate and log frequency grid."""
    x = 20 * np.log(rs.FREQ)
    body = ["<svg><!-- Treble mean Treble std BRAS std -->"]
    for key in ["EDT", "Ts", "C50", "D80"]:
        body.append(f'<g id="axes_{key}"><!-- {key} -->')
        for i in (0, 1):
            body.append(f'<g id="ytick_{i}"><!-- {i} --><path d="M 0 {100-i*10}"/></g>')
        for i, pixel in enumerate(x[1::3]):
            body.append(f'<g id="xtick_{i}"><path d="M {pixel} 0" clip-path="a"/></g>')
        for color in ("39bd9d", "18160f"):
            for distance in (0., -3., 3. + shift):
                style = "stroke-dasharray: 1,2;" if distance else "stroke-width: 2;"
                points = " ".join(f"L {a} {90 + distance}" for a in x)
                body.append(f'<path clip-path="a" d="{points}" style="stroke: #{color}; {style}"/>')
        body.append("</g>")
    path.write_text("".join(body) + "</svg>")
    return path


def test_read_spread(tmp_path):
    path = chart(tmp_path / "plot.svg")
    actual = read_chart(path, spread=True)
    assert list(actual) == ["EDT", "Ts", "C50"]
    for key, series in read_chart(path).items():
        for name, values in series.items():
            np.testing.assert_array_equal(actual[key][name], values)
            np.testing.assert_allclose(actual[key][name + "_sd"], .3)
    with pytest.raises(ValueError, match="Asymmetric"):
        read_chart(chart(path, .5), spread=True)


def test_pooled_bounds():
    rng = np.random.default_rng(42)
    x = rng.standard_normal((10, 17))
    y = 2 * x + 3.
    expected = rs.bounds(x.mean(0), x.std(0), y.mean(0), y.std(0))
    opposite = 2 * y.mean(0) - y
    for target, limit in zip((y, opposite), expected):
        assert np.sqrt(np.mean((x - target)**2)) == pytest.approx(limit)
    shuffled = np.sqrt(np.mean((x - y[::-1])**2))
    assert expected[0] < shuffled < expected[1]


def test_validate_protocol(tmp_path):
    plot = chart(tmp_path / "plot.svg")
    t = {"pairs": rs.PAIRS, "hz": rs.FREQ, "metrics": rs.KEYS + ["D50"],
         "auralis": np.ones((10, 17, 4)).tolist(), "measured": np.zeros((10, 17, 4)).tolist()}
    s = {"room": "CR2", "engine": {}, "fc": 710, "materials": "table"}
    a, b = tmp_path / "a.json", tmp_path / "b.json"
    a.write_text(json.dumps({"summary": s, "thirds": t}))
    s["engine"]["eyring_tail"] = True
    b.write_text(json.dumps({"summary": s, "thirds": t}))
    rows = list(rs.compare("CR2", plot, [a, b]))
    assert len(rows) == 108
    for row in rows:
        assert row[-2] == (1. if row[2] != "treble" and row[5] == "sofa" else "")
    with pytest.raises(ValueError, match="both tails"):
        list(rs.compare("CR2", plot, [a]))
    with pytest.raises(ValueError, match="Duplicate"):
        list(rs.compare("CR2", plot, [a, a]))
    s["positions"] = "sofa"
    b.write_text(json.dumps({"summary": s, "thirds": t}))
    with pytest.raises(ValueError, match="coordinates"):
        list(rs.compare("CR2", plot, [a, b]))
    del s["positions"]
    t["measured"][0][0][0] = 2.
    b.write_text(json.dumps({"summary": s, "thirds": t}))
    with pytest.raises(ValueError, match="measurement"):
        list(rs.compare("CR2", plot, [a, b]))


def test_plane_comparison(tmp_path, monkeypatch):
    plot = chart(tmp_path / "plot.svg")
    monkeypatch.setattr(rs, "chart_inputs", lambda room: (tmp_path, {}, {}))
    monkeypatch.setattr(rs, "plane_limit", lambda base, man: 300)
    paths = []
    t = {"pairs": rs.PAIRS, "hz": rs.FREQ, "metrics": rs.KEYS + ["D50"],
         "auralis": np.ones((10, 17, 4)).tolist(), "measured": np.zeros((10, 17, 4)).tolist()}
    for budget in ({}, {"max_planes": 300}):
        for enabled in (False, True):
            s = {"room": "CR2", "fc": 710, "materials": "table",
                 "engine": dict(budget, eyring_tail=enabled)}
            paths.append(tmp_path / f"{len(paths)}.json")
            paths[-1].write_text(json.dumps({"summary": s, "thirds": t}))
    old = list(rs.compare("CR2", plot, paths[:2]))
    rows = list(rs.compare("CR2", plot, paths, compare_planes=True))
    assert len(rows) == 180
    for mode in ("base", "all"):
        # Both budgets share a single copy of each published comparison.
        assert sorted(r[:3] + r[4:] for r in rows if r[3] in ("", mode)) == sorted(old)
    with pytest.raises(ValueError, match="protocol"):
        list(rs.compare("CR2", plot, paths))
    with pytest.raises(ValueError, match="both plane budgets"):
        list(rs.compare("CR2", plot, paths[:2], compare_planes=True))
    s["engine"]["max_planes"] -= 1
    paths[-1].write_text(json.dumps({"summary": s, "thirds": t}))
    with pytest.raises(ValueError, match="plane budget"):
        list(rs.compare("CR2", plot, paths, compare_planes=True))


def test_sofa_coordinates():
    class Field(np.ndarray):
        @property
        def attrs(self):
            return {"Type": b"cartesian", "Units": b"metre"}

    src = {"ListenerPosition": np.zeros((1, 3)), "SourcePosition": np.zeros((1, 3)),
           "ReceiverPosition": np.arange(15).reshape(5, 3, 1).view(Field),
           "EmitterPosition": np.arange(6).reshape(2, 3, 1).view(Field)}
    pair = {"label": "LS2-MP4"}
    apply_positions({"pairs": [pair]}, src)
    assert pair["source"] == [3, 4, 5] and pair["receiver"] == [9, 10, 11]
    src["ListenerPosition"][0, 0] = 1.
    with pytest.raises(ValueError, match="origin"):
        apply_positions({"pairs": [pair]}, src)


def test_order_sensitivity():
    delta = np.arange(17.) - 8
    expected = [np.delete(delta, np.s_[i:i + 3]).mean() for i in range(15)]
    assert room_orders.sensitivity(delta) == pytest.approx((0, min(expected), max(expected)))
    delta[3] = np.nan
    with pytest.raises(ValueError, match="finite"):
        room_orders.sensitivity(delta)


def test_smoothing_contrasts_and_volume_balance():
    result = contrasts([3., 1., 9., 5.])
    assert result["interaction"] == -2
    assert result["axis_share"] == 5
    assert result["stop_smoothing_share"] == 3
    phi = np.array([1., 1.5, 1.])
    stats = dict(factor=3, n_phi_capped=0, vol_donated_m3=.5,
                 excess_axis=(np.array([1]), np.array([[.25], [.25], [0.]])))
    assert check_grid(phi, np.ones((3, 6)), stats, True)["touched"] == 1
    stats["excess_axis"][1][0, 0] = 0.
    with pytest.raises(AssertionError):
        check_grid(phi, np.ones((3, 6)), stats, True)


def test_volume_study_requires_matched_runs(tmp_path, monkeypatch):
    plot = chart(tmp_path / "plot.svg")
    monkeypatch.setattr(rs, "chart_inputs", lambda room: (tmp_path, {}, {}))
    monkeypatch.setattr(rs, "plane_limit", lambda base, man: 300)
    paths = []
    for directional in (False, True):
        for sweeps in (0, 8):
            for enabled in (False, True):
                cfg = dict(max_planes=300, ism_order=3, eyring_tail=enabled)
                if directional:
                    cfg.update(fdtd_conformal_aniso=True, fdtd_wall_order4=False)
                info = dict(room="CR2", fc=710, materials="table", engine=cfg)
                if sweeps != (0 if directional else 8):
                    info["donation"] = dict(sweeps=sweeps, directional=directional)
                values = np.full((10, 17, 4), 2 + 2 * directional + sweeps / 8)
                thirds = dict(pairs=rs.PAIRS, hz=rs.FREQ, metrics=rs.KEYS + ["D50"],
                              measured=np.ones_like(values).tolist(), auralis=values.tolist())
                path = tmp_path / f"{len(paths)}.json"
                spectrum = dict.fromkeys(rs.PAIRS, values[0, 0, 0])
                path.write_text(json.dumps(dict(summary=info, thirds=thirds,
                                                spectrum_mae_db=spectrum)))
                paths.append(path)
    rows = list(cells("CR2", plot, paths))
    assert len(rows) == 56
    for row in rows:
        assert row["axis_share"] == pytest.approx(2)
        assert row["stop_smoothing_share"] == pytest.approx(-1)
    with pytest.raises(ValueError, match="smoothing override"):
        list(room_apertures.compare("CR2", plot, paths))
    with pytest.raises(ValueError, match="both aperture models"):
        list(cells("CR2", plot, paths[:-2]))
    for path in paths[6:]:
        data = json.loads(path.read_text())
        summary = data["summary"]
        del summary["donation"]
        del summary["engine"]["fdtd_conformal_aniso"]
        del summary["engine"]["fdtd_wall_order4"]
        summary["engine"]["fdtd_smooth_apertures"] = True
        path.write_text(json.dumps(data))
    assert list(cells("CR2", plot, paths)) == rows
    with pytest.raises(ValueError, match="smoothed apertures"):
        list(room_apertures.compare("CR2", plot, paths[2:4] + paths[6:]))
    for path in paths[2:4] + paths[6:]:
        data = json.loads(path.read_text())
        data["summary"]["engine"]["seed"] = 42
        path.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="matched smoothing"):
        list(cells("CR2", plot, paths))


def test_aperture_comparison(tmp_path, monkeypatch):
    plot = chart(tmp_path / "plot.svg")
    monkeypatch.setattr(rs, "chart_inputs", lambda room: (tmp_path, {}, {}))
    monkeypatch.setattr(rs, "plane_limit", lambda base, man: 300)
    paths = []
    for aniso in (False, True):
        for enabled in (False, True):
            cfg = dict(max_planes=300, ism_order=3, eyring_tail=enabled)
            if aniso:
                cfg.update(fdtd_conformal_aniso=True, fdtd_wall_order4=False)
            summary = dict(room="CR2", fc=710, materials="table", engine=cfg)
            values = np.ones((10, 17, 4))
            values[:5, :9] += 2 if aniso else 4
            thirds = dict(pairs=rs.PAIRS, hz=rs.FREQ, metrics=rs.KEYS + ["D50"],
                          measured=np.ones_like(values).tolist(), auralis=values.tolist())
            paths.append(tmp_path / f"{len(paths)}.json")
            paths[-1].write_text(json.dumps(dict(summary=summary, thirds=thirds)))
    rows = list(room_apertures.compare("CR2", plot, paths))
    assert len(rows) == 102
    assert rows[0]["low_pass"] == pytest.approx(1, abs=.001)
    assert abs(rows[-1]["low_pass"]) < .001
    scores = list(room_apertures.summary(rows))
    assert len(scores) == 36
    for row in scores:
        fraction = {"low": 1., "high": 0., "all": 9 / 17}[row["bands"]]
        assert row["base_mae"] == pytest.approx(2 * fraction, abs=1e-10)
        assert row["aniso_bias"] == pytest.approx(fraction, abs=1e-10)
        if row["bands"] == "all":
            assert row["vs_base_min"] == pytest.approx(6 / 14)
            assert row["vs_treble_max"] == pytest.approx(-6 / 14)
        else:
            assert row["vs_base_min"] == ""
        if row["reference"] == "sofa":
            assert row["aniso_rmse"] == pytest.approx(np.sqrt(2 * fraction))
        else:
            assert row["aniso_rmse"] == ""
    with pytest.raises(ValueError, match="both aperture models"):
        list(room_apertures.compare("CR2", plot, paths[:2]))
    for key, value, reason in (("ism_order", 2, "third-order"), ("max_planes", 48, "plane"),
                               ("fdtd_wall_order4", True, "aperture settings"),
                               ("fdtd_conformal_aniso", 1, "aperture settings")):
        bad = json.loads(paths[-1].read_text())
        bad["summary"]["engine"][key] = value
        path = tmp_path / "bad.json"
        path.write_text(json.dumps(bad))
        with pytest.raises(ValueError, match=reason):
            list(room_apertures.compare("CR2", plot, paths[:-1] + [path]))


def test_order_comparison(tmp_path, monkeypatch):
    plot = chart(tmp_path / "plot.svg")
    monkeypatch.setattr(rs, "chart_inputs", lambda room: (tmp_path, {}, {}))
    monkeypatch.setattr(rs, "plane_limit", lambda base, man: 300)
    paths = []
    for order in (2, 3):
        for enabled in (False, True):
            cfg = dict(max_planes=300, eyring_tail=enabled)
            if order == 3:
                cfg["ism_order"] = order
            summary = dict(room="CR2", fc=710, materials="table", engine=cfg)
            values = np.full((10, 17, 4), 4. - order)
            values[:5] += 1
            values[5:] -= 1
            thirds = dict(pairs=rs.PAIRS, hz=rs.FREQ, metrics=rs.KEYS + ["D50"],
                          measured=np.zeros_like(values).tolist(), auralis=values.tolist())
            paths.append(tmp_path / f"{len(paths)}.json")
            paths[-1].write_text(json.dumps(dict(summary=summary, thirds=thirds)))
    rows = list(room_orders.compare("CR2", plot, paths))
    assert len(rows) == 12
    for row in rows:
        assert row["vs_second"] == pytest.approx(1)
        assert row["vs_treble_min"] == pytest.approx(0)
        if row["reference"] == "sofa":
            assert row["third_paired_rmse"] == pytest.approx(np.sqrt(2))
        else:
            assert row["third_paired_rmse"] == ""
    with pytest.raises(ValueError, match="both image orders"):
        list(room_orders.compare("CR2", plot, paths[:2]))
    for key, value, reason in (("ism_order", 4, "image order"),
                               ("max_planes", 48, "plane budget"), ("n_rays", 30, "protocol")):
        bad = json.loads(paths[-1].read_text())
        bad["summary"]["engine"][key] = value
        path = tmp_path / "bad.json"
        path.write_text(json.dumps(bad))
        with pytest.raises(ValueError, match=reason):
            list(room_orders.compare("CR2", plot, paths[:-1] + [path]))

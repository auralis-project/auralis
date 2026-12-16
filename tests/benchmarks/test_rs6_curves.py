"""Check RS6 chart extraction, relative levels and source placement without measurements."""

import numpy as np
import pytest

from benchmarks.bras.objects.rs6_curves import FS, positions
from benchmarks.bras.objects.rs6_scores import F, X, chart, lines, load, metrics, spectrum


def test_two_lines_and_overlap():
    panel = np.full((151, len(X), 3), 255, dtype=np.uint8)
    panel[55:58] = [10, 30, 110]
    panel[76, :200] = 60
    panel[125, :70] = 0
    blue, grey, mask = lines(panel)
    np.testing.assert_allclose(blue, 56)
    np.testing.assert_allclose(grey[:200], 76)
    np.testing.assert_allclose(grey[200:], 56)
    np.testing.assert_array_equal(mask, np.arange(len(X)) < 200)
    panel[:, 30] = 255
    with pytest.raises(ValueError, match="Missing blue"):
        lines(panel)


def test_wrong_image(tmp_path):
    pytest.importorskip("PIL")
    path = tmp_path / "figure.jpg"
    path.write_bytes(b"other image")
    with pytest.raises(ValueError, match="original"):
        list(chart(path))


def test_relative_levels_and_window():
    x = np.zeros(round(.07*FS))
    x[800], x[950], x[1900] = 1, .4, .2
    a = spectrum(x, "origin")
    b = spectrum(x, .04)
    assert a.shape == F.shape
    assert np.max(abs(a-b)) > 1
    r, err = metrics(a, a+10)
    assert r == pytest.approx(1)
    assert err < 1e-12
    with pytest.raises(ValueError):
        metrics(a, np.ones_like(a))


def test_source_and_cache(tmp_path):
    src, mics, fc = positions("wide")
    assert src == pytest.approx([2.487, 2.985, .756])
    assert positions("wide_double") == (src, mics, fc)
    assert positions("wide_round")[0] == [2.49, 2.99, .8]
    assert positions("wide_ref")[0] == [2.487, 2.985, .8]
    assert positions("refined")[-1] == 3000
    with pytest.raises(ValueError):
        positions("other")
    ir = np.ones((3087, 2))
    np.savez(tmp_path / "wide.npz", ir=ir, src=src, mics=mics, fc=fc, fs=FS)
    np.testing.assert_array_equal(load(tmp_path, "wide"), ir.T)
    np.savez(tmp_path / "wide.npz", ir=ir, src=src, mics=mics[::-1], fc=fc, fs=FS)
    with pytest.raises(AssertionError):
        load(tmp_path, "wide")


def test_floor_extends_through_absorber(monkeypatch, tmp_path):
    from benchmarks.bras.objects import rs6_curves as runs

    class Stop(Exception):
        pass

    def inspect(scene, src, receivers, **options):
        lo, hi = np.array(options["domain_box"])
        dx = runs.body.C / (9 * 1.5 * options["f_cross"])
        assert options["pml_cells"] == 43
        margin = (options["pml_cells"] + 3) * dx
        floor = scene.tri_verts[:2].reshape(-1, 3)
        assert np.all(floor.min(0)[:2] < lo[:2] - margin)
        assert np.all(floor.max(0)[:2] > hi[:2] + margin)
        assert np.all(floor[:, 2] == 0)
        np.testing.assert_allclose(hi[2], .8 + runs.body.C / 160)
        raise Stop

    with monkeypatch.context() as patch:
        patch.setattr(runs, "run_low_band", inspect)
        patch.setattr(runs.os, "environ", dict(runs.os.environ))
        with pytest.raises(Stop):
            runs.simulate(tmp_path, "wide")


def test_body_grid(monkeypatch, tmp_path):
    from types import SimpleNamespace
    from benchmarks.bras.objects import rs6_curves as runs

    cases = []

    def inspect(scene, src, receivers, **options):
        assert runs.os.environ["RS6_DIRSRC"] == "1"
        dx = runs.body.C / (1.5 * options["f_cross"] * options.get("ppw", 9))
        cases.append((scene.tri_verts, src, receivers, options, dx))
        info = SimpleNamespace(engine="gpu", f_cross=options["f_cross"], dx=dx)
        return np.ones((3087, 2)), info

    monkeypatch.setattr(runs, "run_low_band", inspect)
    monkeypatch.setattr(runs.os, "environ", dict(runs.os.environ))
    for mode in ("wide_direct", "wide_aligned", "wide_shifted"):
        runs.simulate(tmp_path, mode)
        np.testing.assert_array_equal(load(tmp_path, mode), np.ones((2, 3087)))
    baseline = cases[0]
    for (vertices, src, receivers, options, dx), phase in zip(cases[1:], (0, .5)):
        for actual, expected in zip((vertices, src, receivers), baseline[:3]):
            np.testing.assert_array_equal(actual, expected)
        assert dx == pytest.approx(.01)
        assert options["pml_cells"] == 54
        lo, hi = options["domain_box"]
        assert lo[1:] == baseline[3]["domain_box"][0][1:] and hi == baseline[3]["domain_box"][1]
        for axis, offset in [(0, phase), (2, 0)]:
            cells = (vertices[2:, :, axis] - lo[axis]) / dx - offset
            assert np.ptp(cells) == pytest.approx(72)
            np.testing.assert_allclose(cells, np.rint(cells), rtol=0, atol=1e-10)


def test_body_spacing(tmp_path):
    src, mics, fc = positions("wide_aligned")
    run = dict(src=src, mics=mics, ir=np.ones((3087, 2)), fs=FS, fc=fc)
    path = tmp_path / "wide_aligned.npz"
    for extra in ({"dx": .01}, {"dx": .01, "mode": "wide_shifted"},
                  {"mode": "wide_aligned"}, {"mode": "wide_aligned", "dx": .0125}):
        np.savez(path, **run, **extra)
        with pytest.raises(ValueError):
            load(tmp_path, "wide_aligned")


def test_boundary_controls(monkeypatch, tmp_path):
    from types import SimpleNamespace
    from benchmarks.bras.objects import rs6_curves as runs

    dx = runs.body.C / (9 * 1.5 * 2000)
    monkeypatch.setattr(runs.os, "environ", dict(runs.os.environ))

    def inspect(scene, src, receivers, **options):
        lo, hi = np.array(options["domain_box"])
        floor = scene.tri_verts[:2].reshape(-1, 3)
        margin = (options["pml_cells"] + 3) * dx
        assert np.all(floor.min(0)[:2] < lo[:2] - margin)
        assert np.all(floor.max(0)[:2] > hi[:2] + margin)
        extra = 79 * dx if mode in ("wide_far", "wide_far_chamber") else 0
        if mode == "wide_outer_chamber":
            extra = 158 * dx
        assert src[0] - lo[0] == pytest.approx(1 + extra)
        assert hi[0] - receivers[0, 0] == pytest.approx(1 + extra)
        assert hi[1] - lo[1] == pytest.approx(runs.body.BODY_LY + 2 + 2*extra)
        lower = 160 if mode == "wide_far" else 100
        assert hi[2] == pytest.approx(.8 + runs.body.C / lower)
        assert options["pml_cells"] == (43 if lower == 160 else 68)
        assert ("src_first_order" in options) == (mode != "wide_chamber_omni")
        return np.ones((3087, 2)), SimpleNamespace(engine="gpu", f_cross=2000, dx=dx)

    monkeypatch.setattr(runs, "run_low_band", inspect)
    for mode in runs.BOUNDARY + ("wide_outer_chamber",):
        runs.simulate(tmp_path, mode)
        np.testing.assert_array_equal(load(tmp_path, mode), np.ones((2, 3087)))


def test_far_grid(monkeypatch, tmp_path):
    from types import SimpleNamespace
    from benchmarks.bras.objects import rs6_curves as runs

    def inspect(scene, src, receivers, **options):
        lo, hi = np.array(options["domain_box"])
        dx = runs.body.C / (1.5 * options["f_cross"] * options["ppw"])
        assert dx == pytest.approx(.012)
        assert options["pml_cells"] == 72
        assert hi[0] - receivers[0, 0] == pytest.approx(1 + 84*dx)
        assert hi[2] == pytest.approx(.8 + runs.body.C / 100)
        x = (scene.tri_verts[2:, :, 0] - lo[0]) / dx - offset
        assert np.ptp(x) == pytest.approx(60)
        np.testing.assert_allclose(x, np.rint(x), rtol=0, atol=1e-10)
        return np.ones((3087, 2)), SimpleNamespace(engine="gpu", f_cross=2000, dx=dx)

    monkeypatch.setattr(runs, "run_low_band", inspect)
    monkeypatch.setattr(runs.os, "environ", dict(runs.os.environ))
    for mode, offset in [("wide_far_chamber_aligned", 0), ("wide_far_chamber_shifted", .5)]:
        runs.simulate(tmp_path, mode)
        np.testing.assert_array_equal(load(tmp_path, mode), np.ones((2, 3087)))

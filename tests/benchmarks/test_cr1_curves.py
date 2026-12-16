"""Check surface overrides and coupled-room graph extraction without local measurements."""
from copy import deepcopy

import numpy as np
import pytest

from benchmarks import ROOT
from auralis import Room
from auralis.engine.project import build_scene
from benchmarks.bras.rooms.cr1_plots import FREQ, circle_centres, line_centres
from benchmarks.bras.rooms.cr1_scores import scores, thirds


@pytest.mark.parametrize("obj", [False, True])
def test_manifest_surface_override_matches_engine(tmp_path, obj):
    if obj:
        path = tmp_path / "panel.obj"
        path.write_text("v 0 0 0\nv 1 0 0\nv 1 1 0\nv 0 1 0\nusemtl wall\nf 1 2 3 4\n")
        geometry = {"obj": path.name}
    else:
        geometry = {"triangles": [[[0, 0, 0], [1, 0, 0], [1, 1, 0]],
                                  [[0, 0, 0], [1, 1, 0], [0, 1, 0]]]}
    man = {"geometry": geometry, "materials": {
        "wall": {"absorption": [.05]*7}, "door": {"absorption": [.1]*7}}}
    plain = Room.from_manifest(man, base_dir=str(tmp_path))
    np.testing.assert_array_equal(plain.face_layer, [0, 0])
    geometry["surface_materials"] = [{"material": "door", "triangles": [1]}]
    original = deepcopy(man)
    room = Room.from_manifest(man, base_dir=str(tmp_path))
    expected = build_scene(man, str(tmp_path))
    assert man == original
    np.testing.assert_array_equal(room.face_layer, [0, 1])
    np.testing.assert_array_equal(room.face_layer, expected.tri_mat)
    np.testing.assert_array_equal(room.triangles, expected.tri_verts)
    np.testing.assert_array_equal(room.triangles, plain.triangles)
    geometry["surface_materials"] *= 2
    with pytest.raises(ValueError, match="assigned twice"):
        Room.from_manifest(man, base_dir=str(tmp_path))


def test_plot_extraction():
    xs = np.linspace(20, 380, 19)
    ys = np.arange(10, 300, .5)
    y, x = np.indices((310, 400))
    target = np.arange(19) % 4 * 19 + 125
    red = np.exp(-((y - np.interp(x, xs, target))**2) / 3)
    blue = np.zeros_like(red)
    for i, j in zip(xs, target):
        blue += np.exp(-(np.hypot(x-i, y-j) - 6)**2)
    np.testing.assert_allclose(line_centres(red, xs, ys), target, atol=.75)
    np.testing.assert_allclose(circle_centres(blue, xs, ys), target, atol=.5)


def test_third_octave_decay_and_comparison():
    fs = 16000
    t = np.arange(3 * fs) / fs
    x = np.random.default_rng(23).standard_normal(len(t)) * 10**(-3*t)
    metrics = thirds(x, fs)
    assert metrics.shape == (len(FREQ), 4)
    assert np.median(metrics[:, 1]) == pytest.approx(1, abs=.08)
    values = np.ones((2, len(FREQ)))
    means = values.mean(axis=0)
    rows = list(scores(2*values, values, means, 3*means, .01))
    assert len(rows) == 6
    for row in rows:
        assert row["margin"] == 1
        assert row["paired"] == (1 if row["reference"] == "sofa" else "")
        assert row["margin_floor"] == (.85 if row["reference"] == "chart" else .95)


def test_identical_driver_energy():
    fs = 16000
    t = np.arange(fs) / fs
    x = np.random.default_rng(42).standard_normal(len(t)) * np.exp(-10*t)
    power = np.random.default_rng(14).uniform(size=(3, len(FREQ)))
    actual = thirds(np.tile(x, (3, 1)), fs, power / power.sum(axis=0))
    np.testing.assert_allclose(actual, thirds(x, fs), atol=1e-10, rtol=0)


def test_door_assignment():
    from benchmarks.bras.rooms.cr1_curves import inputs

    base, man, _ = inputs()
    room = Room.from_manifest(man, base_dir=str(base))
    counts = np.bincount(room.face_layer)
    assert counts[-2:].tolist() == [12, 11]
    for layer in room.layers[-2:]:
        assert man["materials"][layer]["absorption"] == [.16, .12, .10, .09, .09, .09, .09]


def test_coupled_protocol_requires_correct_opening(tmp_path):
    import json
    from benchmarks.bras.rooms.coupled_check import opening
    from benchmarks.bras.rooms.cr1_curves import PAIRS
    from benchmarks.bras.rooms.cr1_scores import pressure

    base = ROOT / "BRAS" / "CR1"
    engine = dict(seed=1234, fdtd_signed_wall_fit=False, fdtd_smooth_apertures=False,
                  infer_materials=False, ism_order=3, max_planes=332)
    data = {"summary": {"room": "CR1", "fc": 710, "engine": engine},
            "rows": [{"pair": p} for p in PAIRS]}
    path = tmp_path / "cr1-0-0-1234.json"
    for door in (None, 1, 3):
        if door:
            engine["coupled_tail"] = opening(base, door)
        path.write_text(json.dumps(data))
        if door != 3:
            with pytest.raises(ValueError, match="Unexpected protocol"):
                pressure(tmp_path, 0, 0, 1234, coupled=True)
        if door:
            with pytest.raises(ValueError, match="Unexpected protocol"):
                pressure(tmp_path, 0, 0, 1234)
    np.save(path.with_suffix(".npy"), np.zeros((4, 20)))
    with pytest.raises(ValueError, match="Invalid driver pressure"):
        pressure(tmp_path, 0, 0, 1234, coupled=True)


def test_exposed_leaf_area():
    from benchmarks.bras.rooms.cr1_curves import door_faces, inputs, leaf_shares

    base, man, _ = inputs()
    v = build_scene(man, str(base)).tri_verts.astype(float)
    ids = door_faces(v)
    area = np.linalg.norm(np.cross(v[:, 1] - v[:, 0], v[:, 2] - v[:, 0]), axis=1) / 2
    shares = leaf_shares(v)
    lab = sum(area[i] * a for i, a, b in shares)
    hidden = sum(area[i] * (1 - a - b) for i, a, b in shares)
    assert lab == pytest.approx(1.57 * 2.17, abs=1e-5)
    assert hidden == pytest.approx(1.43 * 2.14, abs=1e-5)
    assert area[ids].sum() - lab - hidden == pytest.approx(4.01244, abs=1e-5)
    v[317, 0, 0] += .01
    with pytest.raises(ValueError):
        leaf_shares(v)

"""Check reciprocal RS5 positions and loudspeaker synthesis without local BRAS data."""
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
import rs5_array as arr
from rs_source import source_filter


@pytest.mark.parametrize("mp", arr.MICS)
def test_reciprocal_probes(mp):
    for mode in arr.DOMAINS:
        scene, src, points, options = arr.geometry(mode, mp)
        assert "src_axis" not in options and "src_first_order" not in options
        assert points.shape == (90, 3)
        for ls, probes in enumerate(np.split(points, 3), 1):
            original, woofer, mics, _ = arr.setup(ls, "aligned")
            np.testing.assert_array_equal(src, mics[arr.MICS.index(mp)])
            np.testing.assert_array_equal(scene.tri_verts[2:], original.tri_verts[2:])
            np.testing.assert_array_equal(probes[0], woofer)
            np.testing.assert_allclose(probes[-2] - probes[-1], [2*arr.DX, 0., 0.])
        floor = scene.tri_verts[:2].reshape(-1, 3)
        lo, hi = np.array(options["domain_box"])
        pad = (options["pml_cells"] + 3)*arr.DX
        assert np.all(floor.min(0)[:2] < lo[:2] - pad)
        assert np.all(floor.max(0)[:2] > hi[:2] + pad)
        if mode == "far":
            box = np.array(arr.geometry("aligned", mp)[3]["domain_box"])
            np.testing.assert_allclose([lo, hi] - box, [[-1., -1., 0.], [1., 1., 0.]])


def test_front_pole():
    angles = np.array([[0, 0], [0, 90], [90, 90], [180, 90]])
    np.testing.assert_allclose(arr.directions(angles),
                               [[1, 0, 0], [0, 0, 1], [0, 1, 0], [0, 0, -1]], atol=1e-14)


def test_unused_rings_do_not_change_source():
    angles = np.array([[0, 0], [90, 3], [0, 6], [180, 9], [90, 12]])
    unit = arr.directions(angles)
    train = angles[:, 1] % 6 == 0
    freq = np.array([100., 500., 1500.])
    response = arr.propagation(unit, freq)[:, :, 0].copy()
    weights, errors = arr.solve(unit, train, freq, response)
    np.testing.assert_allclose(weights[:, 0], 1., atol=1e-10)
    np.testing.assert_allclose(weights[:, 1:], 0., atol=1e-10)
    np.testing.assert_allclose(errors, 0., atol=1e-10)
    response[:, ~train] *= 2
    new, errors = arr.solve(unit, train, freq, response)
    np.testing.assert_array_equal(new, weights)
    assert np.all(errors > .9)
    with pytest.raises(ValueError, match="validation"):
        arr.solve(unit, np.ones_like(train), freq, response)


def test_linear_convolution_preserves_axis_and_delay():
    angles = np.array([[0, 0], [15, 3], [30, 6]])
    ir = np.zeros((3, arr.N))
    ir[:, [129, 300, 4000]] = [2., .7, .3]
    kernels, axis, checks = arr.filters(angles, ir)
    assert np.isfinite(checks).all()
    pressure = np.zeros((30, 5000))
    pressure[0, [100, 4950]] = [1., -.5]
    mixed = arr.combine(pressure, kernels, axis)
    expected = source_filter(ir[0], "measured")(pressure[0])
    np.testing.assert_allclose(mixed["omni"], expected, atol=1e-14)
    assert expected[3971] == pytest.approx(.15)
    assert set(mixed) == set(arr.MODELS)
    with pytest.raises(ValueError, match="on-axis"):
        arr.filters(angles, np.zeros_like(ir))


def test_cache_requires_all_positions(tmp_path):
    _, src, probes, options = arr.geometry("aligned", 1)
    ir = np.ones((round(arr.DURATION * arr.FS), len(probes)))
    path = tmp_path / "array-aligned-1.npz"

    def save():
        np.savez(path, mode="aligned", fs=arr.FS, fc=arr.FC, mp=1, dx=arr.DX, src=src,
                 probes=probes, box=options["domain_box"], pml=options["pml_cells"], ir=ir)

    save()
    assert arr.load(tmp_path, "aligned", 1)[2].shape == (30, len(ir))
    ir[:, 0] = 0.
    save()
    with pytest.raises(ValueError, match="probe"):
        arr.load(tmp_path, "aligned", 1)
    probes[0, 2] += .001
    save()
    with pytest.raises(AssertionError):
        arr.load(tmp_path, "aligned", 1)


def test_reject_modified_pattern(tmp_path):
    path = tmp_path / "source.csv"
    path.write_text("P000T000,1,2,3\n")
    with pytest.raises(ValueError, match="original"):
        arr.read_cone(path)


def test_cone_reader_uses_same_directions_in_zip_and_csv(tmp_path, monkeypatch):
    from hashlib import sha256
    from zipfile import ZipFile

    raw = b"P000T000,1,2\r\nP000T001,2,3\r\nP015T003,3,4\r\nP000T061,4,5\r\n"
    digest = sha256(b"P000T000,1,2\nP015T003,3,4").hexdigest()
    monkeypatch.setattr(arr, "CONE_HASH", digest)
    csv_path = tmp_path / arr.IR_NAME
    csv_path.write_bytes(raw)
    zip_path = tmp_path / "source.zip"
    with ZipFile(zip_path, "w") as archive:
        archive.writestr("source/" + arr.IR_NAME, raw)
    for path in (csv_path, zip_path):
        angles, ir = arr.read_cone(path)
        np.testing.assert_array_equal(angles, [[0, 0], [15, 3]])
        np.testing.assert_array_equal(ir, [[1., 2.], [3., 4.]])

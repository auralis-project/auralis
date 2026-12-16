"""Check delayed panel loading against direct sums, reciprocity and the mass controls."""
import csv
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from rs5_loading import RHO0, max_load, patch_kernel, radiation_steps


def test_integral_and_first_moment():
    dy, dz = .05, .04
    fs, c, mass = 44100, 343., 18.
    kernel = patch_kernel((5, 3), (dy, dz), fs, c, mass)
    gain = RHO0/(np.pi*mass)
    total = kernel.sum(axis=-1)
    assert total[0, 0] == pytest.approx(2*gain*(dy*np.arcsinh(dz/dy)+dz*np.arcsinh(dy/dz)))
    from scipy.integrate import dblquad
    expected, _ = dblquad(lambda y, x: 1/np.hypot(x, y), 2.5*dy, 3.5*dy, 3.5*dz, 4.5*dz)
    assert total[3, 4] == pytest.approx(gain*expected, rel=1e-12)
    for count in (2, 4, 8):
        fine = patch_kernel((5, 3), (dy, dz), fs, c, mass, count)
        np.testing.assert_allclose(fine.sum(-1), total, rtol=1e-12)
        np.testing.assert_allclose(fine @ np.arange(fine.shape[-1]), gain*dy*dz*fs/c)
    np.testing.assert_allclose(kernel @ np.arange(kernel.shape[-1]), gain*dy*dz*fs/c)
    with pytest.raises(ValueError):
        patch_kernel((4, 3), (dy, dz), mass=0.)


def direct(x, kernel):
    """Sum the probes and their images explicitly with linear convolution."""
    sources, ny, nz, n = x.shape
    result = np.zeros_like(x)
    for s, i, j in np.ndindex(sources, ny, nz):
        for a, b in np.ndindex(ny, nz):
            k = kernel[abs(i-a), abs(j-b)]+kernel[abs(i-a), j+b+1]
            result[s, i, j] -= np.convolve(k, x[s, a, b])[:n]
    return result


@pytest.mark.parametrize("ny,nz,n", [(1, 1, 9), (2, 4, 26), (3, 2, 85)])
def test_fft_matches_linear_convolution_on_each_pass(ny, nz, n):
    kernel = patch_kernel((ny, nz), (.05, .04))
    x = np.random.default_rng(42).standard_normal((2, ny, nz, n))
    expected = x
    for actual in radiation_steps(x, kernel, 3):
        expected = direct(expected, kernel)
        np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-14)


def test_causal_sign_and_reciprocity():
    kernel = patch_kernel((3, 4), (.05, .04))
    x = np.zeros((2, 3, 4, 57))
    x[0, 0, 2, 3] = 1.
    x[1, 2, 0, 3] = 1.
    first, second = radiation_steps(x, kernel, 2)
    assert first.max() < 1e-14 and first.min() < 0
    assert second.min() > -1e-14 and second.max() > 0
    for y in (first, second):
        np.testing.assert_allclose(y[0, 2, 0], y[1, 0, 2], atol=1e-14)
        np.testing.assert_allclose(y[..., :4], 0., atol=1e-14)
    x.fill(0.)
    x[..., -1] = 1.
    np.testing.assert_allclose(next(radiation_steps(x, kernel, 1)), 0., atol=1e-14)
    with pytest.raises(ValueError):
        next(radiation_steps(x, kernel[:2], 1))


def test_operator_norm_and_iteration_guard():
    kernel = patch_kernel((3, 4), (.05, .04), divisions=4)
    x = np.ones((1, 3, 4, kernel.shape[-1]))
    assert max_load(kernel) == pytest.approx(abs(direct(x, kernel)).max(), rel=1e-13)
    with pytest.raises(ValueError):
        next(radiation_steps(x, kernel*(2/max_load(kernel)), 1))
    with pytest.raises(ValueError):
        patch_kernel((3, 4), (.05, .04), divisions=0)


def read(name):
    folder = Path(__file__).resolve().parents[1] / "tools" / "data"
    with (folder / (name+".csv")).open(newline="") as stream:
        return list(csv.DictReader(stream))


@pytest.mark.parametrize("suffix,control", [("", "rs5_sheet"), ("_calibration", "rs5_calibration")])
def test_original_mass_control_is_exact(suffix, control):
    rows = read("rs5_loading"+suffix)
    original = [r for r in read(control) if r.get("mode", "complex_mass") == "complex_mass"]
    modes = ("mass", "q1-step8", "q4-step8", "q8-step1", "q8-step3", "q8-step8")
    assert len(rows) == len(original)*len(modes)
    for mode in modes:
        actual = [r for r in rows if r["mode"] == mode]
        assert len(actual) == len(original)
        for previous, current in zip(original, actual):
            for key, value in previous.items():
                if key != "mode" and (mode == "mass" or not key.startswith("auralis_")):
                    assert current[key] == value


def test_sensor_and_calibration_sensitivity():
    rows = read("rs5_loading_calibration")
    selected = [r for r in rows if r["mode"] == "q8-step8"]
    assert len(selected) == 162
    for r in selected:
        assert float(r["auralis_r"]) > float(r["treble_r"])
        if r["reference"] == "plot" or r["pair"] != "LS1-MP1":
            assert float(r["auralis_db"]) < float(r["treble_db"])
    sensitive = [float(r["treble_db"])-float(r["auralis_db"]) for r in selected
                 if r["reference"] == "sofa" and r["pair"] == "LS1-MP1"]
    assert min(sensitive) < 0 < max(sensitive)

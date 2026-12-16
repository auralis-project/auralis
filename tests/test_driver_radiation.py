"""Check the driver radiation experiments against synthetic sources and the reference runs."""
import csv
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from driver_covariance import covariance, envelopes, intensity, spectral_sum
from driver_grid import spectrum
from driver_patterns import polar_table
from room_curves import FREQ

from auralis.engine.directivity import Directivity


def test_polar_power_independent_of_gain_and_phase():
    theta = np.r_[0, np.repeat(np.arange(1, 180), 2), 180]
    freqs = np.array([*FREQ, 5000, 6300, 8000, 10000])
    pressure = (1 + np.cos(np.deg2rad(theta))[:, None]) * np.ones(len(freqs))
    pressure[2:-1:2] *= -1
    polar = polar_table(theta, pressure, freqs)
    np.testing.assert_allclose(Directivity(polar).mean_q(), 1, atol=1e-14, rtol=0)
    np.testing.assert_allclose(polar[:, 0], 4*polar[:, 90])
    np.testing.assert_allclose(polar_table(theta, pressure*3j, freqs), polar)
    with pytest.raises(ValueError, match="angles"):
        polar_table(theta[:-1], pressure[:-1], freqs)
    with pytest.raises(ValueError, match="sampling"):
        polar_table(np.delete(theta, 2), np.delete(pressure, 2, axis=0), freqs)
    with pytest.raises(ValueError, match="power"):
        polar_table(theta, 0*pressure, freqs)


def test_complex_power_matches_explicit_directional_sum():
    rng = np.random.default_rng(42)
    theta = [0, 30, 60, 90, 120, 150, 180]
    u = rng.normal(size=(3, len(theta), 2)) + 1j*rng.normal(size=(3, len(theta), 2))
    u[0] = u[0, 0]
    c = covariance(theta, u[1], u[2], u[0, 0])
    z = rng.normal(size=(3, 10)) + 1j*rng.normal(size=(3, 10))
    w = np.sin(np.deg2rad(theta))
    for k in range(2):
        fields = u[:, :, k].T @ z
        power = np.sum(abs(u[:, :, k])**2, axis=0)
        expected = (w @ abs(fields)**2) / (w @ power)
        np.testing.assert_allclose(intensity(z, c[k]), expected, rtol=1e-13)
        assert np.min(np.linalg.eigvalsh(c[k])) >= -1e-12
    with pytest.raises(ValueError, match="source power"):
        covariance(theta, 0*u[1], 0*u[2], 0*u[0, 0])


def test_relative_phase_and_cancellation():
    c = covariance([90], [[1j]], [[0]], [1])[0]
    z = np.array([[1, 1], [1j, -1j], [0, 0]])
    np.testing.assert_allclose(intensity(z, c), [0, 2], atol=1e-12)
    with pytest.raises(ValueError, match="Negative"):
        intensity(z, -c)


def test_diagonal_crossover_restores_independent_transfer():
    rng = np.random.default_rng(17)
    pressure = rng.standard_normal((3, 2, 3000))
    power = rng.uniform(size=(3, len(FREQ)))
    c = np.array([np.diag(p/p.sum()) for p in power.T])
    for quarter in (False, True):
        previous = spectrum(pressure, FREQ, power, quarter, fs=2000)
        result = spectral_sum(pressure, FREQ, c, quarter, fs=2000)
        np.testing.assert_allclose(result, previous, atol=1e-12, rtol=0)


def test_no_cross_terms_for_diagonal_input():
    fs = 16000
    rng = np.random.default_rng(44)
    pressure = rng.standard_normal((3, 1, fs))*np.exp(-10*np.arange(fs)/fs)
    c = np.tile(np.eye(3)[None]/3, (len(FREQ), 1, 1))
    independent, full = envelopes(pressure, FREQ, c, fs)
    np.testing.assert_allclose(independent, full, atol=1e-12, rtol=0)


def test_baseline_against_all_archived_seeds():
    data = Path(__file__).resolve().parents[1] / "tools" / "data"

    def read(name):
        with (data / name).open(newline="") as stream:
            return list(csv.DictReader(stream))

    for suffix in (".csv", "_transfer.csv"):
        before = read("driver_resonance" + suffix)
        after = read("driver_radiation" + suffix)
        base = [r for r in before if r["grid"] in ("", "treble", "rot9")]
        rows = [r for r in after if r["radiation"] in ("", "omni")]
        fields = sorted(set(before[0]) & set(after[0]))
        assert len(rows) == len(base) > 0
        assert [[r[k] for k in fields] for r in rows] == [[r[k] for k in fields] for r in base]
        n = len([r for r in rows if r["radiation"] == "omni"])
        variants = ["polar", "covariance"]
        if suffix == ".csv":
            variants.append("envelope")
        for model in variants:
            assert len([r for r in after if r["radiation"] == model]) == n

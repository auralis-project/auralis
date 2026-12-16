"""Check driver phase, onset controls and the complete two-room pressure comparison."""
import csv
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from driver_phase import (MODES, adjoint, causal_factor, padded_edt, plus, preceding,
                          source_grid, transfer_check, trial)
from driver_crossover import filters
from room_curves import FREQ


def test_lag_projection_recovers_hermitian_spectrum():
    rng = np.random.default_rng(42)
    a = rng.normal(size=(129, 3, 3)) + 1j*rng.normal(size=(129, 3, 3))
    a[[0, -1]] = a[[0, -1]].real
    c = a @ adjoint(a)
    out = plus(c)
    np.testing.assert_allclose(out + adjoint(out), c, atol=1e-13)
    np.testing.assert_allclose(np.fft.irfft(out, axis=0)[129:], 0, atol=1e-14)


def test_diagonal_minimum_phase_response():
    x = np.zeros((256, 3, 3))
    x[0] = np.diag([1e-4, 1, 2])
    x[1] = np.diag([4e-5, -.6, 1])
    h = np.fft.rfft(x, axis=0)
    actual = causal_factor(h @ adjoint(h))
    np.testing.assert_allclose(actual, h, atol=1e-13)
    assert np.max(preceding(actual)) < 1e-25


def test_correlated_source_conserves_pressure_power():
    rng = np.random.default_rng(84)
    x = np.zeros((512, 3, 3))
    x[0] = np.eye(3)
    x[1:4] = rng.normal(size=(3, 3, 3))*.055
    h = np.fft.rfft(x, axis=0)
    c = h @ adjoint(h)
    result = causal_factor(c)
    z = rng.normal(size=(3, 257)) + 1j*rng.normal(size=(3, 257))
    fields = np.einsum("if,fij->jf", z, result)
    expected = np.einsum("if,fij,jf->f", z, c, z.conj())
    np.testing.assert_allclose((abs(fields)**2).sum(0), expected, atol=1e-9, rtol=1e-10)
    assert np.max(preceding(result)) < 1e-20
    with pytest.raises(RuntimeError, match="converge"):
        causal_factor(c, iterations=1)
    with pytest.raises(ValueError, match="positive definite"):
        causal_factor(c*0)
    c[0, 0, 1] = 1j
    with pytest.raises(ValueError, match="real endpoints"):
        causal_factor(c)


def test_interpolation_preserves_passband_and_real_endpoints():
    c = np.tile(np.eye(3, dtype=complex), (2, 1, 1))
    c[:, 0, 1] = .5j
    c[:, 1, 0] = -.5j
    out = source_grid(1000, 1000, [100, 400], c)
    assert np.min(np.linalg.eigvalsh(out)) >= .5-1e-12
    np.testing.assert_array_equal(out[[0, -1]], c.real)
    np.testing.assert_array_equal(out[[100, 400]], c)
    np.testing.assert_allclose(out[[50, 450], 0, 1], .25j)
    with pytest.raises(ValueError, match="even FFT"):
        source_grid(999, 1000, [100, 400], c)


def test_padded_decay_is_invariant_to_leading_silence():
    fs = 8000
    size = 2*fs
    n = 4*fs
    hz = np.fft.rfftfreq(n, 1/fs)
    pulse = np.fft.irfft(np.exp(-((hz-125)/8)**2), n)
    energy = pulse**2
    edt = padded_edt(energy, size, fs)
    shifted = padded_edt(np.roll(energy, 700), size, fs)
    assert shifted == pytest.approx(edt, abs=1e-12)
    with pytest.raises(ValueError, match="space"):
        padded_edt(energy, n, fs)


def test_phase_control_isolates_timing_changes():
    fs = 16000
    rng = np.random.default_rng(23)
    x = rng.normal(size=(3, 1, fs))*np.exp(-7*np.arange(fs)/fs)
    power = np.ones((3, len(FREQ)))
    c = np.tile(np.eye(3)/3, (len(FREQ), 1, 1))
    bank = filters(fs, fs, FREQ, power, c)
    result, shifts = trial(x, bank, bank[5])
    np.testing.assert_array_equal(result[::2], result[1::2])
    np.testing.assert_array_equal(result[:2, ..., 0], result[2:4, ..., 0])
    np.testing.assert_array_equal(result[:2, ..., 1:], result[4:, ..., 1:])
    np.testing.assert_array_equal(shifts, 0)


def read(name):
    folder = Path(__file__).resolve().parents[1] / "tools" / "data"
    with (folder / (name+".csv")).open(newline="") as stream:
        return list(csv.DictReader(stream))


def test_all_matrix_seeds_match_the_original_analysis():
    base = read("driver_crossover")
    rows = read("driver_phase")
    old = [r for r in base if r["mix"] == "matrix" and r["grid"] == "rot9"
           and r["seed"].isdigit() and r["layout"].split("-")[0] in ("source", "raised")]
    new = [r for r in rows if r["mix"] == "matrix" and r["seed"].isdigit()]
    assert len(new) == len(old) == 28*7*4
    keys = sorted(set(new[0])-{"layout"})
    assert sorted(tuple(r[k] for k in keys) for r in new) == sorted(
        tuple(r[k] for k in keys) for r in old)
    assert len(rows) == (31*len(MODES)+2)*7*4
    assert len(read("driver_phase_bands")) == 17*7*len(MODES)


def test_transfer_at_both_spacings():
    c = np.tile(np.eye(3, dtype=complex)/3, (2, 1, 1))
    factor = np.tile(np.eye(3)/np.sqrt(3), (641, 1, 1))
    x = np.random.default_rng(815).normal(size=(3, 1, 88200))
    errors = transfer_check(x, [40, 200], c, factor)
    assert max(errors) < 1e-10
    factor[1, 0, 0] *= .5
    with pytest.raises(AssertionError):
        transfer_check(x, [40, 200], c, factor)


def test_pooled_spread_and_timing_controls():
    from statistics import fmean

    rows = read("driver_phase")
    bands = read("driver_phase_bands")
    for room, metrics, expected in (("CR2", ["EDT", "Ts", "C50"], ["EDT"]),
                                    ("CR4", ["EDT", "Ts", "C50", "D50"], ["Ts"])):
        chart = [r for r in rows if r["room"] == room and r["reference"] == "chart"
                 and r["ddof"] == "0"]
        for mode in MODES:
            losses = []
            for metric in metrics:
                series = [r for r in chart if r["mix"] == mode and r["metric"] == metric
                          and r["seed"].isdigit()]
                assert len(series) == 28
                by_band = [r for r in bands if r["room"] == room and r["mix"] == mode
                           and r["metric"] == metric]
                assert [int(r["hz"]) for r in by_band] == FREQ
                for field in ("mean_mae", "sd_mae"):
                    error = fmean(float(r[field]) for r in series)
                    if field == "sd_mae":
                        assert error == pytest.approx(fmean(float(r[field]) for r in by_band),
                                                      abs=1e-12)
                    target, = [float(r[field]) for r in chart if not r["mix"]
                               and r["metric"] == metric]
                    if error >= target:
                        losses.append(metric)
            assert losses == expected

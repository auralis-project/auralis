"""Check source interpolation without room targets and verify both comparison tables."""
from statistics import fmean

import numpy as np
import pytest

from benchmarks.treble import DATA
from benchmarks.bras.sources.driver_coherence import coherence_grid, omitted
from benchmarks.bras.sources.driver_covariance import spectral_sum
from benchmarks.bras.sources.driver_crossover import interpolate
from benchmarks.bras.sources.driver_phase import causal_factor, source_grid
from benchmarks.bras.grids.offset_summary import read, room_errors, transfer_margins
from benchmarks.bras.grids.spacing_summary import MATCHED, SEEDS


def fixture():
    centers = np.array([100., 200., 400.])
    # Straight lines in decibels with a common, nonzero coherence.
    amplitude = np.array([[1., 4., 1.], [2., 2., 1.], [4., 1., 1.]])
    amplitude /= np.linalg.norm(amplitude, axis=1, keepdims=True)
    corr = np.array([[1., .3j, .1], [-.3j, 1., 0.], [.1, 0., 1.]])
    return centers, corr*amplitude[:, :, None]*amplitude[:, None, :]


def test_driver_interpolation_holds_endpoints_and_recovers_decibel_slopes():
    f, matrix = fixture()
    x = coherence_grid([0., 100., 200., 400., 800.], f[::2], matrix[::2])
    np.testing.assert_allclose(x, matrix[[0, 0, 1, 2, 2]], atol=1e-14)
    linear, log = list(omitted(f, matrix))
    assert linear[2] > .1 and log[2] < 1e-14
    assert linear[3] == pytest.approx(np.sqrt(6)/36) and log[3] < 1e-14
    # Multiplying all three driver powers at a centre by one gain cannot affect ratios.
    np.testing.assert_allclose(x[1:-1], coherence_grid(f, f, matrix*f[:, None, None]))


def test_interpolate_coherence_as_complex_correlation():
    f, c = fixture()
    c[2] = c[2].conj()
    result = coherence_grid([200.], f[::2], c[::2])[0]
    np.testing.assert_allclose(result, c[1].real, atol=1e-14)
    for value in (0., -1., np.nan, 1j):
        bad = c.copy()
        bad[1, 2, 2] = value
        with pytest.raises(ValueError):
            coherence_grid([200.], f, bad)


def test_same_spectral_matrix_for_time_and_transfer_domains():
    f, c = fixture()
    n, fs = 4096, 1024
    a = source_grid(n, fs, f, c, method=coherence_grid)
    np.testing.assert_allclose(a.trace(axis1=1, axis2=2), 1., atol=1e-14)
    assert np.linalg.eigvalsh(a).min() > 0
    assert not np.any(a[[0, -1]].imag)
    h = causal_factor(a)
    x = np.random.default_rng(42).standard_normal((3, 2, 370))
    z = np.fft.rfft(x, n)
    energy = np.sum(abs(np.einsum("irf,fij->rjf", z, h))**2, axis=1)
    for quarter in (False, True):
        # The transfer calculation holds the complex low endpoint. Compare above 100 Hz.
        result = spectral_sum(x, f, c, quarter, fs, method=coherence_grid)
        step = 1 if quarter else 4
        expected = 10*np.log10(energy[:, 400:801:step])
        selected = result[:, -expected.shape[1]:]
        np.testing.assert_allclose(np.diff(selected), np.diff(expected), atol=1e-9, rtol=0)
        np.testing.assert_array_equal(spectral_sum(x, f, c, quarter, fs),
                                      spectral_sum(x, f, c, quarter, fs, method=interpolate))
    np.testing.assert_array_equal(source_grid(n, fs, f, c),
                                  source_grid(n, fs, f, c, method=interpolate))


def test_source_score_uses_every_interior_band():
    rows = read(DATA, "_source", "driver_coherence")
    assert len(rows) == 58
    a, b = rows[::2], rows[1::2]
    assert [r["hz"] for r in a] == [r["hz"] for r in b]
    assert len(set(r["hz"] for r in a)) == 29
    assert all(0 <= float(r["diagonal"]) <= float(r["frobenius"]) for r in rows)


def test_coherence_room_and_transfer_controls():
    rows = read(DATA, study="driver_coherence")
    bands = read(DATA, "_bands", "driver_coherence")
    limits = read(DATA, "_limits", "driver_coherence")
    assert len(bands) == 17*7
    assert len(rows) == 7*4*(1+len(SEEDS))
    assert len(limits) == 7*2*2*3
    for suffix in ("", "_transfer"):
        def controls(study):
            return [r for r in read(DATA, suffix, study)
                    if r["origin"] in ("", "treble")]

        assert controls("driver_coherence") == controls("wave_spacing")
    for room, grid in MATCHED.items():
        metrics = ["EDT", "Ts", "C50"] + (["D50"] if room == "CR4" else [])
        for ref in ("chart", "sofa"):
            results = dict(room_errors(rows, room, ref, "0", SEEDS))
            target, = results["treble"]
            for i, series in enumerate(zip(*results[grid])):
                stat = "mean" if i < len(metrics) else "spread"
                limit, = [r for r in limits if r["room"] == room and r["origin"] == grid
                          and r["metric"] == metrics[i % len(metrics)] and r["stat"] == stat
                          and r["reference"] == ref and r["series"] == "all"]
                assert target[i]-fmean(series) == pytest.approx(float(limit["margin"]), abs=1e-12)
    transfer = read(DATA, "_transfer", "driver_coherence")
    (name, margins, wins), = transfer_margins(transfer, SEEDS)
    assert name == MATCHED["CR2"] and np.isfinite(margins).all() and wins <= len(SEEDS)

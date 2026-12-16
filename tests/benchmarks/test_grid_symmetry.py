"""Verify grid anchor geometry, the integration weights and the room score controls."""
import csv
from statistics import fmean

import numpy as np
import pytest

from benchmarks.treble import DATA as TREBLE_DATA
from benchmarks.bras.grids.grid_symmetry import MODES, TRIALS, evaluate_pair, positions, predictions
from benchmarks.bras.grids.offset_summary import room_errors, transfer_margins
from benchmarks.bras.rooms.room_curves import FREQ
from benchmarks.bras.grids.room_offsets import displacement
from benchmarks.bras.grids.third_octave_grid import FS, analyse, masks


def test_opposite_anchors_match_the_same_domain():
    dx = np.array([[.25], [.5]])
    lo = np.array([[-1.42, 4., 0.], [0., -3.2, 1.4]])
    hi = np.array([[7., 8., 2.], [5., 8.5, 6.]])
    span = hi-lo
    lower, centre, upper = positions(span, dx)
    np.testing.assert_array_equal(lower, np.zeros_like(upper))
    np.testing.assert_allclose(centre, displacement(None, span, dx)*dx, atol=1e-14)
    np.testing.assert_allclose(upper, displacement("upper", span, dx)*dx, atol=1e-14)
    count = np.ceil(span/dx)
    np.testing.assert_allclose(lo-upper+count*dx, hi, atol=1e-14)
    np.testing.assert_allclose(lo-centre+count*dx/2, (lo+hi)/2, atol=1e-14)
    with pytest.raises(ValueError):
        positions(span, 0)
    with pytest.raises(ValueError):
        displacement("invalid", span, dx)


def test_symmetry_and_quadrature_on_polynomials():
    t = np.array([0., .5, 1.])
    samples = np.stack([t**i for i in range(4)], axis=1)
    x = predictions(np.concatenate([samples, 2*samples]))
    y = predictions(np.concatenate([samples[::-1], 2*samples[::-1]]))
    for start in (0, 5):
        np.testing.assert_array_equal(x[start+3:start+5], y[start+3:start+5])
    np.testing.assert_allclose(x[3, :2], [1., .5])
    np.testing.assert_allclose(x[4], [1., .5, 1/3, .25])
    np.testing.assert_array_equal(x[5:], 2*x[:5])
    with pytest.raises(ValueError):
        predictions(samples)


def test_cached_wave_differences_match_direct_pressure_analysis():
    rng = np.random.default_rng(814)
    base = rng.normal(size=(2, 3, FS))*np.exp(-7*np.arange(FS)/FS)
    delta = rng.normal(size=(6, 3, FS))*np.exp(-9*np.arange(FS)/FS)
    n = 1 << (FS*2-1).bit_length()
    bank = masks("nominal", n, FS)
    factor = np.broadcast_to(np.eye(3), (n//2+1, 3, 3))
    weights = [1., 2., 3.]
    observed = evaluate_pair(base, delta, n, factor, bank, weights)
    for result, x in zip(observed, base):
        direct = analyse((x+delta).transpose(1, 0, 2), n, [bank], factor, weights)[0]
        np.testing.assert_allclose(result, predictions(direct), rtol=0, atol=1e-12)


def read(name):
    path = TREBLE_DATA / (name+".csv")
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def test_original_and_centred_controls_are_exact():
    data = read("grid_symmetry")
    assert len(data) == 7*4*(1+len(MODES)*len(TRIALS))
    keys = sorted(set(data[0])-{"origin"})
    for source, mapping in [
            ("wall_grids", {"": "", "second-000": "second-lower", "fourth-000": "fourth-lower"}),
            ("room_offsets", {"centred": "second-centred"})]:
        expected = [(mapping[r["origin"]], *(r[k] for k in keys)) for r in read(source)
                    if r["origin"] in mapping and (not r["seed"] or r["seed"].isdigit())]
        actual = [(r["origin"], *(r[k] for k in keys)) for r in data
                  if r["origin"] in mapping.values()]
        assert sorted(actual) == sorted(expected)


def test_all_placements_have_the_same_positions_bands_and_seeds():
    data = read("grid_symmetry")
    by_band = read("grid_symmetry_bands")
    assert len(by_band) == len(MODES)*7*len(FREQ)
    for room, metrics in [("CR2", ("EDT", "Ts", "C50")), ("CR4", ("EDT", "Ts", "C50", "D50"))]:
        for ref in ("chart", "sofa"):
            for ddof in ("0", "1"):
                results = dict(room_errors(data, room, ref, ddof))
                assert set(results) == {"treble", *MODES}
                if ddof != "0":
                    continue
                for mode in MODES:
                    for i, metric in enumerate(metrics):
                        bands = [r for r in by_band if r["room"] == room and r["origin"] == mode
                                 and r["metric"] == metric]
                        assert [int(r["hz"]) for r in bands] == FREQ
                        for j, field in enumerate(("mean", "sd")):
                            s = fmean(x[i+j*len(metrics)] for x in results[mode])
                            error = fmean(float(r[f"{ref}_{field}_mae"]) for r in bands)
                            assert s == pytest.approx(error, abs=1e-12)


def test_both_published_pairs_at_both_frequency_steps():
    rows = read("grid_symmetry_transfer")
    assert len(rows) == 8+26*len(MODES)*len(TRIALS)
    margins = {name: (gains, count) for name, gains, count in transfer_margins(rows)}
    assert set(margins) == set(MODES)
    for name in ("fourth-lower", "fourth-ends", "fourth-simpson"):
        gains, count = margins[name]
        assert min(gains) > 0 and count == len(TRIALS)
    for name in ("second-upper", "fourth-upper"):
        assert margins[name][0][2] < 0

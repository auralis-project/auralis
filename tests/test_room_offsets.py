"""Verify the room grid displacements, pressure sums and archived controls."""
import csv
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from driver_covariance import parameters, spectral_sum
from offset_scores import AXES, FS, MODES, TRIALS, analyse, spectra
from room_offsets import centring, shifted
from offset_summary import room_errors, transfer_margins

from auralis.engine.rirmetrics import _onset


def test_displacement_retains_probe_padding_and_scene_bounds():
    scene = SimpleNamespace(tri_verts=[[0, 0, 0], [8, 8, 8], [4, 1, 0]])
    calls = []

    def voxelize(scene, dx, src_pos, margin_cells, box):
        np.testing.assert_array_equal(box, [[-1.25, 0, -.25], [8, 8, 9]])
        return SimpleNamespace(origin=box[0]-margin_cells*dx, shape=(22, 21, 22))

    run = shifted(voxelize, np.array([.5, 0, .5]), calls)
    run(scene, .5, [3, 3, 3], include_points=[[2, 4, 6]])
    np.testing.assert_array_equal(calls[0], [.5, -1, 0, 0, 8, 8, 9, -2.25, -1, -1.25, 22, 21, 22])
    with pytest.raises(ValueError, match="closed"):
        run(scene, .5, [3, 3, 3], box=([0]*3, [8]*3))


def test_grid_endpoints_are_equidistant_from_the_bounds():
    extent = np.array([3., 4.25, 4.75])
    shift = centring(extent, .5)
    np.testing.assert_array_equal(shift, [0, .25, .25])
    np.testing.assert_array_equal(extent + 2*.5*shift, [3, 4.5, 5])


def test_pressure_and_energy_match_direct_filtering():
    rng = np.random.default_rng(42)
    size, n = FS, 65536
    wave = rng.normal(size=(9, 3, size))*np.exp(-7*np.arange(size)/FS)
    weights = np.array([1., 2., 3.])
    factor = np.broadcast_to(np.eye(3), (n//2+1, 3, 3))
    mask = np.linspace(1., .1, n//2+1)
    result = analyse(wave[:1], wave-wave[0], n, factor, [mask], weights)[0, :, 0]

    def energy(x):
        broad = np.average(x*x, axis=0, weights=weights)
        y = np.fft.irfft(np.fft.rfft(x, n)*mask, n)[:, :size]
        return np.stack([broad, np.sum(y*y, axis=0)])

    expected = [energy(x) for x in wave]
    for count in (2, 8):
        expected.append(energy(wave[:count].mean(axis=0)))
        expected.append(np.mean([energy(x) for x in wave[:count]], axis=0))
    metrics = [parameters(e, _onset(np.sqrt(b), FS), FS) for b, e in expected]
    metrics.extend([np.mean(metrics[:count], axis=0) for count in (2, 8)])
    np.testing.assert_allclose(result, metrics, rtol=0, atol=1e-11)


def test_energy_transfer_averages_linear_power_before_centring():
    rng = np.random.default_rng(35)
    x = rng.normal(size=(9, 3, 1, 3*FS+1))
    centers = [40, 200]
    matrices = np.stack([np.eye(3), np.eye(3)])
    levels = spectra(x[0], x-x[0], centers, matrices)
    for quarter, result in levels.items():
        step = 1 if quarter else 4
        for count, label in [(2, "pair"), (8, "eight")]:
            p = spectral_sum(x[:count].mean(0), centers, matrices, quarter)
            z = np.fft.rfft(x[:count], 4*FS)[..., 160:801:step]
            db = 10*np.log10((abs(z)**2).sum(axis=1).mean(axis=0))
            np.testing.assert_allclose(result[MODES.index(label+"-pressure")], p, atol=1e-12)
            np.testing.assert_allclose(result[MODES.index(label+"-energy")],
                                       db-db.mean(axis=1, keepdims=True), atol=1e-12)


def read(name):
    folder = Path(__file__).resolve().parents[1] / "tools" / "data"
    with (folder / (name+".csv")).open(newline="") as stream:
        return list(csv.DictReader(stream))


def test_all_origins_use_the_same_protocol_and_unshifted_predictions():
    old = [r for r in read("driver_phase") if r["mix"] in ("", "causal")]
    rows = read("room_offsets")
    assert set(AXES) == {format(i, "03b") for i in range(8)}
    assert len(rows) == 7*4*(len(MODES)*(len(TRIALS)+3)+1)
    keys = sorted(set(old[0])-{"mix"})
    control = [r for r in rows if r["origin"] in ("", "000")]
    assert sorted(tuple(r[k] for k in keys) for r in old) == sorted(
        tuple(r[k] for k in keys) for r in control)
    protocol = ("room", "layout", "grid", "seed", "metric", "reference", "ddof")
    for mode in MODES:
        actual = [r for r in rows if r["origin"] == mode]
        assert [tuple(r[k] for k in protocol) for r in actual] == [
            tuple(r[k] for k in protocol) for r in old if r["model"] == "auralis"]


def test_both_transfer_spacings_reproduce_the_source_matrix_control():
    old = [r for r in read("driver_crossover_transfer") if r["grid"] == "treble" or
           (r["layout"] in ("source", "source-check") and r["mix"] == "matrix"
            and r["grid"] == "rot9")]
    rows = read("room_offsets_transfer")
    keys = ("seed", "step_hz", "pair", "reference", "mae_db", "rmse_db", "correlation")
    assert len(rows) == 8 + len(MODES)*len(TRIALS)*26
    control = [r for r in rows if r["origin"] in ("000", "treble")]
    assert sorted(tuple(r[k] for k in keys) for r in control) == sorted(
        tuple(r[k] for k in keys) for r in old)


def test_energy_averages_improve_all_eight_other_recordings():
    rows = read("room_offsets_transfer")
    margins = {name: (gains, count) for name, gains, count in transfer_margins(rows)}

    def other(mode):
        return {(r["pair"], r["step_hz"], r["seed"]):
                (float(r["mae_db"]), float(r["rmse_db"]), -float(r["correlation"]))
                for r in rows if r["origin"] == mode and r["reference"] == "sofa"
                and r["pair"] not in ("LS1-MP4", "LS2-MP5")}

    original = other("000")
    assert len(original) == 8*2*len(TRIALS)
    for mode in ("pair-energy", "eight-energy"):
        gains, count = margins[mode]
        assert count == len(TRIALS) and min(gains) > 0
        assert gains[2] > margins["000"][0][2]
        current = other(mode)
        assert current.keys() == original.keys()
        for key in current:
            assert all(a < b for a, b in zip(current[key], original[key]))
    with pytest.raises(ValueError, match="Duplicate"):
        list(transfer_margins(rows+[next(r for r in rows if r["reference"] == "plot")]))


def test_summary_keeps_two_seed_series_and_both_deviation_conventions():
    rows = read("room_offsets")
    for room, n in [("CR2", 6), ("CR4", 8)]:
        for reference in ("chart", "sofa"):
            for ddof in ("0", "1"):
                results = dict(room_errors(rows, room, reference, ddof))
                assert np.shape(results.pop("treble")) == (1, n)
                assert set(results) == set(MODES)
                assert all(np.shape(x) == (28, n) for x in results.values())
    with pytest.raises(ValueError, match="Incomplete"):
        list(room_errors(rows[1:], "CR2", "chart", "0"))


@pytest.mark.parametrize("reference", ["chart", "sofa"])
def test_two_prediction_average_across_rooms_and_seed_subsets(reference):
    rows = read("room_offsets")
    for room, losses in [("CR2", [5]), ("CR4", [])]:
        results = dict(room_errors(rows, room, reference, "0"))
        values = np.asarray(results["pair-prediction"])
        target = np.asarray(results["treble"][0])
        cases = [values, values[:14], values[14:]]
        cases.extend(np.delete(values, i, axis=0) for i in range(len(values)))
        for series in cases:
            assert np.flatnonzero(series.mean(axis=0) >= target).tolist() == losses
    sample_wins = 0
    for room in ("CR2", "CR4"):
        sample = dict(room_errors(rows, room, reference, "1"))
        sample_wins += np.sum(np.mean(sample["pair-prediction"], axis=0) < sample["treble"][0])
    assert sample_wins == (10 if reference == "chart" else 11)

"""Check reciprocal RS1 probes, independent polar data and the two complete grids."""
import csv
from pathlib import Path
import sys

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import rs1_scatter as wave
from rs1_panels import PANELS


def pair_records():
    mic = np.array([7.621, 2.985, 2.361])
    return {f"LS{i}-MP2": (np.array([x, 2.985, z]), mic, None, wave.FS)
            for i, x, z in ((1, 2.902, 1.74), (2, 3.379, 2.361))}


def test_mode_changes():
    base, box, pml = wave.setup("clear")
    short, small, thin = wave.setup("short")
    tube, wide, thick = wave.setup("tube")
    shift, moved, other = wave.setup("shift")
    for example in (short, tube, shift):
        np.testing.assert_array_equal(example.tri_verts, base.tri_verts)
        np.testing.assert_array_equal(example.absorption, base.absorption)
    assert not hasattr(base, "mat_alpha_full")
    np.testing.assert_array_equal(tube.mat_alpha_full[1], shift.mat_alpha_full[1])
    assert pml == thick == other > thin
    assert box == wide and small[1][2] + wave.C/160 == wide[1][2]
    assert moved[0][0] == pytest.approx(wide[0][0]-wave.DX/2)
    assert moved[1] == wide[1]
    for surface in ("rigid", "absorbing"):
        assert wave.setup(surface)[1:] == (wide, thick)
        assert wave.setup(surface+"_shift")[1:] == (moved, thick)
    with pytest.raises(ValueError, match="domain"):
        wave.setup("unknown")


def test_probe_order_and_cache(tmp_path, monkeypatch):
    records = pair_records()
    pairs, source, points = wave.probes(records, 2)
    assert pairs == ["LS1-MP2", "LS2-MP2"]
    np.testing.assert_array_equal(source, records[pairs[0]][1])
    assert points.shape == (20, 3)
    for offset, pair in zip((0, 10), pairs):
        src = records[pair][0]
        np.testing.assert_array_equal(points[offset+5], src)
        np.testing.assert_allclose(np.linalg.norm(points[offset]-src), .044)
        assert points[offset, 2] < src[2] and points[offset, 0] < src[0]
    with pytest.raises(ValueError, match="microphone"):
        wave.probes(records, 4)
    ir = np.ones((round(wave.DURATION*wave.FS), len(points))) * np.arange(1, len(points)+1)
    monkeypatch.setattr(wave, "solve", lambda *args: ir)
    wave.simulate(tmp_path, "tube", 2, records)
    actual = wave.load(tmp_path, "tube", 2, records)
    np.testing.assert_array_equal(actual[pairs[1]], ir.T[10:])
    path = tmp_path / "tube-2.npz"
    with np.load(path, allow_pickle=False) as archive:
        data = dict(archive)
    np.savez(path, **dict(data, mode="clear"))
    with pytest.raises(ValueError, match="settings"):
        wave.load(tmp_path, "tube", 2, records)
    np.savez(path, **dict(data, probes=points[::-1]))
    with pytest.raises(AssertionError):
        wave.load(tmp_path, "tube", 2, records)
    np.savez(path, **dict(data, ir=ir[:, :-1]))
    with pytest.raises(ValueError, match="probe"):
        wave.load(tmp_path, "tube", 2, records)


def test_radial_phase_and_held_out_angles(monkeypatch):
    grid = np.array([160., 700., 2000.])
    monkeypatch.setattr(wave, "GRID", grid)
    angles = np.arange(-61, 62)
    h = wave.propagation(angles, grid)
    np.testing.assert_allclose(h[:, :, 5], 1)
    # A probe below the reference is further away for positive elevations.
    assert h[0, -1, 0].imag < 0 and h[0, 0, 0].imag > 0
    polar = {angle: h[:, i, 0].copy() for i, angle in enumerate(angles)}
    monkeypatch.setattr(wave, "pattern", lambda responses, angle: responses[angle])
    weights, error = wave.equivalent_sources(polar)
    assert weights.shape == (3, 10, 2)
    assert np.max(error) < .01
    for angle in angles[angles % 2 != 0]:
        polar[angle] *= 2.
    other, perturbed = wave.equivalent_sources(polar)
    np.testing.assert_array_equal(other, weights)
    assert np.min(perturbed) > .9


def read(name):
    with (ROOT / "tools" / "data" / f"rs1_{name}.csv").open() as stream:
        return list(csv.DictReader(stream))


def test_same_references_for_every_model():
    keys = ("figure", "window", "subset", "reference")
    original = {tuple(r[k] for k in keys): r for r in read("panels") if r["model"] == "flat"}
    rows = read("scatter")
    models = {"magnitude", "flat", "complex", "array_magnitude", "array_complex"}
    for mode in ("tube", "shift", "clear", "short"):
        figures = {f for f, state, *_ in PANELS if f != "8a"
                   and (mode in ("tube", "shift") or state == "Diffuse")}
        selected = [r for r in rows if r["mode"] == mode]
        assert len(selected) == len(figures) * len(models) * 8
        seen = set()
        for row in selected:
            key = tuple(row[k] for k in keys)
            assert row["model"] in models and row["figure"] in figures
            for field in ("pair", "state", "treble_r", "treble_db"):
                assert row[field] == original[key][field]
            seen.add((row["model"], key))
        assert len(seen) == len(selected)


def test_shared_positions_and_differences():
    rows = read("scatter_sofa")
    pairs = read("scatter_pairs")
    for suffix, mode in (("", "tube"), ("_shift", "shift")):
        modes = {"rigid"+suffix, "absorbing"+suffix, mode}
        for window in ("origin", "arrival"):
            group = [r for r in rows if r["mode"] in modes and r["model"] == "magnitude"
                     and r["window"] == window]
            assert len({(r["state"], r["pair"]) for r in group}) == len(group) == 29
            assert all(r["original_db"] and r["original_r"] for r in group)
            shared = [r for r in pairs if r["mode"] == mode and r["model"] == "magnitude"
                      and r["window"] == window and r["rigid_pair"] == r["other_pair"]]
            assert len({(r["state"], r["rigid_pair"]) for r in shared}) == len(shared) == 19

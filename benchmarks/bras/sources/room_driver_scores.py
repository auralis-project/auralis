"""Compare the mid driver and the dominant driver per third octave in the BRAS rooms."""
import argparse
import csv
import json
from itertools import product
from pathlib import Path

import numpy as np

from benchmarks.bras.sources.room_driver import GRIDS, HEIGHTS, UNITS
from benchmarks.bras.rooms.room_orders import sensitivity
from benchmarks.bras.rooms.room_curves import thirds
from benchmarks.bras.rooms.room_spread import (
    FC, FREQ, KEYS, PAIRS, chart_inputs, plane_limit, read_chart,
)


def power_table(theta, mid, high, low):
    """Return angular mean power by driver and frequency, with polar angles in degrees."""
    theta = np.asarray(theta, float)
    mid, high, low = map(np.asarray, (mid, high, low))
    if (theta.ndim != 1 or low.ndim != 1 or mid.shape != (len(theta), len(low))
            or high.shape != mid.shape or np.any((theta < 0) | (theta > 180))):
        raise ValueError("Invalid source polar grid")
    weights = np.sin(np.deg2rad(theta))
    if not np.any((theta > 0) & (theta < 180)):
        raise ValueError("Missing off-axis directions")
    power = np.stack([abs(low)**2, np.average(abs(mid)**2, axis=0, weights=weights),
                      np.average(abs(high)**2, axis=0, weights=weights)])
    if not np.isfinite(power).all() or np.any(power.max(axis=0) <= 0):
        raise ValueError("Missing driver power")
    return power


def source_power():
    """Read the three BRAS source spectra independently of the room responses."""
    from BRAS.bras_dodeca_check import F3, unit_spectra
    return np.asarray(F3), power_table(*unit_spectra())


def response_weights(centers, power, n, fs):
    """Interpolate complementary pressure gains in log frequency, holding the endpoints."""
    centers, power = np.asarray(centers), np.asarray(power)
    if (centers.ndim != 1 or len(centers) < 2 or np.any(np.diff(centers) <= 0)
            or not np.isfinite(centers).all() or centers[0] <= 0
            or power.shape != (3, len(centers)) or not np.isfinite(power).all()
            or np.any(power < 0) or np.any(power.sum(axis=0) == 0)):
        raise ValueError("Invalid driver spectra")
    amplitude = np.sqrt(power)
    amplitude /= amplitude.sum(axis=0)
    freq = np.maximum(centers[0], np.fft.rfftfreq(n, 1 / fs))
    return np.stack([np.interp(np.log(freq), np.log(centers), a) for a in amplitude])


def combine(pressure, centers, power, fs=44100):
    """Mix driver pressures with zero phase, retaining propagation delays and length."""
    if pressure.ndim != 3 or pressure.shape[0] != 3 or not np.isfinite(pressure).all():
        raise ValueError("Expected finite driver by pair by time array")
    size = pressure.shape[-1]
    n = 1 << (size + fs - 1).bit_length()
    weights = response_weights(centers, power, n, fs)
    spectrum = sum(np.fft.rfft(x, n) * w for x, w in zip(pressure, weights))
    return np.fft.irfft(spectrum, n)[:, :size]


def energy_bands(pressure, centers, power, fs=44100, *, include_d80=False):
    """Sum uncorrelated driver energies per band before extracting any room parameters."""
    from auralis.engine.rirmetrics import _onset, _rt_from_edc, schroeder_db

    # A common broadband onset preserves the travel time differences between heights.
    indices = [list(centers).index(f) for f in FREQ]
    weights = power[:, indices] / power[:, indices].sum(axis=0)
    size = pressure.shape[-1]
    n = 1 << (size + fs - 1).bit_length()
    f = np.fft.rfftfreq(n, 1 / fs)
    result = []
    for pair in pressure.transpose(1, 0, 2):
        k = _onset(np.sqrt(np.average(pair**2, axis=0, weights=weights.mean(axis=1))), fs)
        spectrum = np.fft.rfft(pair, n)
        metrics = []
        for fc, gains in zip(FREQ, weights.T):
            lo, hi = fc * 2 ** (-1 / 6), fc * 2 ** (1 / 6)
            d = np.minimum(f / lo - 1, 1 - f / hi)
            mask = np.sin(np.pi / 4 * (1 + np.clip(d / .06, -1, 1)))
            x = np.fft.irfft(spectrum * mask, n)[:, :size]
            energy = np.sum(gains[:, None] * x**2, axis=0)
            e = energy[k:]
            early = e[:round(.05 * fs)].sum()
            total = e.sum()
            edt = _rt_from_edc(schroeder_db(np.sqrt(energy)), fs, -.5, -10)
            metrics.append([edt, 1000 * (np.arange(len(e)) * e).sum() / (fs * total),
                            10 * np.log10(early / (total - early)), early / total])
            if include_d80:
                metrics[-1].append(e[:round(.08 * fs)].sum() / total)
        result.append(metrics)
    return np.asarray(result, float)


def mixed_bands(folder, room, seed, centers, power, values):
    """Verify all stored single-driver metrics before computing the mixed metrics."""
    pressure = []
    for unit, check in zip(UNITS, values):
        ir = np.load(folder / f"{room}-{seed}-{unit}.npy", allow_pickle=False)
        if ir.ndim != 2 or len(ir) != len(PAIRS):
            raise ValueError("Unexpected pressure shape")
        np.testing.assert_allclose([thirds(x, 44100) for x in ir], check, atol=1e-8, rtol=1e-8)
        pressure.append(ir)
    mask = (centers >= 63) & (centers <= 8000)
    mixed = combine(np.stack(pressure), centers[mask], power[:, mask])
    return {"combined": np.stack([thirds(x, 44100) for x in mixed]),
            "energy": energy_bands(np.stack(pressure), centers, power)}


def load(room, paths, seeds=(1234, 2234, 3234), *, eyring_match=False, grid="base9",
         subgrid_cap=450_000_000, resonance=False, sofa_xy=False, polar=False,
         seat_rows=None, cr2_mesh=None):
    """Require the same protocol, positions and measurements for each source height."""
    if seat_rows is not None:
        from benchmarks.bras.seating.cr4_rows import OPTIONS
        if room != "CR4" or seat_rows not in OPTIONS:
            raise ValueError("Invalid CR4 row protocol")
    if len(seeds) < 3 or len(set(seeds)) != len(seeds):
        raise ValueError("Need at least three distinct seeds")
    base, man, _ = chart_inputs(room)
    fingerprint = None
    if cr2_mesh is not None:
        from benchmarks.bras.rooms.cr2_geometry import use_mesh
        fingerprint = use_mesh(room, man, cr2_mesh)
    expected = {"max_planes": plane_limit(base, man), "ism_order": 3, "eyring_tail": True,
                "fdtd_signed_wall_fit": True, "fdtd_smooth_apertures": True}
    expected.update(GRIDS[grid])
    if resonance:
        expected["fdtd_resonant_wall_fit"] = True
    if eyring_match:
        expected["eyring_match"] = True
    runs, raw = {}, None
    for path in paths:
        data = json.loads(path.read_text())
        s, t = data["summary"], data["thirds"]
        cfg = s["engine"].copy()
        seed = cfg.pop("seed")
        unit = s.get("positions", "mid")
        if (s.get("subgrid_cap", 450_000_000) != subgrid_cap or unit not in UNITS
                or s.get("cr2_mesh_sha256") != fingerprint
                or s.get("seat_rows") != seat_rows
                or s.get("polar", False) is not (polar and unit != "low")
                or s.get("sofa_xy", False) is not sofa_xy
                or s.get("height_m", HEIGHTS[room][1]) !=
                HEIGHTS[room][UNITS.index(unit)] or cfg != expected or type(seed) is not int
                or s["room"] != room or s["fc"] != FC[room] or s["materials"] != "table"
                or "donation" in s or t["pairs"] != PAIRS or t["hz"] != FREQ
                or t["metrics"] != KEYS + ["D50"] or (seed, unit) in runs):
            raise ValueError(f"Unexpected protocol or duplicate in {path}")
        sim, measured = (np.asarray(t[k], float) for k in ("auralis", "measured"))
        if any(x.shape != (10, 17, 4) or not np.isfinite(x).all() for x in (sim, measured)):
            raise ValueError(f"Invalid third octaves in {path}")
        if raw is not None and not np.array_equal(raw, measured):
            raise ValueError(f"Different measurement in {path}")
        runs[seed, unit], raw = sim, measured
    if set(runs) != set(product(seeds, UNITS)):
        raise ValueError("Need all requested seeds at each driver height")
    return runs, raw


def select(values, units):
    """Gather predictions by band without changing pair order or averaging metrics."""
    if len(units) != len(FREQ) or not np.isin(units, [0, 1, 2]).all():
        raise ValueError("Expected one driver index per third octave")
    return np.stack([values[u][:, j, :] for j, u in enumerate(units)], axis=1)


def compare(room, chart, paths, centers, power, folder=None, seeds=(1234, 2234, 3234),
            *, eyring_match=False):
    """Score both source layouts against each reference and retain the paired SOFA error."""
    units = np.argmax(power, axis=0)[[list(centers).index(f) for f in FREQ]]
    runs, raw = load(room, paths, seeds, eyring_match=eyring_match)
    curves = read_chart(chart, spread=True)
    if list(curves) != KEYS + (["D50"] if room == "CR4" else []):
        raise ValueError("Unexpected chart panels")
    trials = {}
    for seed in seeds:
        values = [runs[seed, u] for u in UNITS]
        layouts = {"mid": values[1], "dominant": select(values, units)}
        if folder is not None:
            layouts.update(mixed_bands(folder, room, seed, centers, power, values))
        trials[str(seed)] = layouts
    # Compare the mean prediction with each single trial and every leave-one-out mean.
    for omit in (None, *seeds):
        selected = [trials[str(seed)] for seed in seeds if seed != omit]
        label = "ensemble" if omit is None else f"omit-{omit}"
        trials[label] = {key: np.mean([trial[key] for trial in selected], axis=0)
                         for key in selected[0]}
    for seed, layouts in trials.items():
        for name, sim in layouts.items():
            if eyring_match:
                name += "_matched"
            if not np.isfinite(sim).all():
                raise ValueError(f"Invalid room parameters for {name}")
            for i, (metric, panel) in enumerate(curves.items()):
                x, y = sim[:, :, i], raw[:, :, i]
                for ref, target in (("chart", panel["bras"]), ("sofa", y.mean(axis=0))):
                    error = abs(x.mean(axis=0) - target)
                    treble = abs(panel["treble"] - target)
                    _, lo, hi = sensitivity(treble - error)
                    yield {"room": room, "seed": seed, "layout": name, "metric": metric,
                           "reference": ref, "treble": treble.mean(), "auralis": error.mean(),
                           "low": error[units == 0].mean(), "high": error[units == 2].mean(),
                           "paired_rmse": np.sqrt(np.mean((x-y)**2)) if ref == "sofa" else "",
                           "margin_min": lo, "margin_max": hi}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("room", choices=list(HEIGHTS))
    parser.add_argument("chart", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("paths", type=Path, nargs="+")
    parser.add_argument("--pressure", type=Path)
    parser.add_argument("--seeds", nargs="+", type=int, default=[1234, 2234, 3234])
    parser.add_argument("--eyring-match", action="store_true")
    args = parser.parse_args()
    rows = list(compare(args.room, args.chart, args.paths, *source_power(), args.pressure,
                        args.seeds, eyring_match=args.eyring_match))
    with args.output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

"""Score CR1 third octaves against both the plotted means and the original recordings."""
import argparse
import csv
from itertools import product
import json
from pathlib import Path

import numpy as np

from benchmarks.bras.rooms.cr1_curves import PAIRS, inputs, leaf_shares
from auralis.engine.project import build_scene
from benchmarks.bras.rooms.coupled_check import opening
from benchmarks import ROOT
from benchmarks.bras.sources.room_driver_scores import combine, source_power
from benchmarks.bras.rooms.cr1_plots import FREQ, PANELS, read
from auralis.engine.ir_synthesis import _n_samples
from auralis.engine.rirmetrics import _onset, _rt_from_edc, schroeder_db


def thirds(ir, fs, weights=None):
    """Return EDT and T30 in seconds, Ts in milliseconds and C80 in dB."""
    if weights is None:
        k = _onset(ir, fs)
    else:
        ir = ir.T
        k = _onset(np.sqrt(np.average(ir**2, axis=1, weights=weights.mean(axis=1))), fs)
    n = 1 << (len(ir) + fs - 1).bit_length()
    f = np.fft.rfftfreq(n, 1 / fs)
    spectrum = np.fft.rfft(ir.T, n)
    result = []
    for j, fc in enumerate(FREQ):
        lo, hi = fc * 2 ** (-1 / 6), fc * 2 ** (1 / 6)
        d = np.minimum(f / lo - 1, 1 - f / hi)
        mask = np.sin(np.pi / 4 * (1 + np.clip(d / .06, -1, 1)))
        x = np.fft.irfft(spectrum * mask, n)[..., :len(ir)]
        if weights is not None:
            x = np.sqrt(np.sum(weights[:, j, None] * x**2, axis=0))
        e = x[k:] ** 2
        e80 = e[:round(.08 * fs)].sum()
        decay = schroeder_db(x)
        result.append([_rt_from_edc(decay, fs, -.5, -10),
                       _rt_from_edc(decay, fs, -5, -35),
                       1000 * (np.arange(len(e)) * e).sum() / (fs * e.sum()),
                       10 * np.log10(e80 / (e.sum() - e80))])
    values = np.asarray(result, float)
    if not np.isfinite(values).all():
        raise ValueError("Invalid decay or energy")
    return values


def measured(sofa):
    """Require the wide door recording and the two laboratory microphones."""
    import h5py
    if "DoorAngle3_Dodecahedron" not in sofa.name:
        raise ValueError("Expected the wide door dodecahedron SOFA file")
    with h5py.File(sofa) as src:
        np.testing.assert_allclose(src["EmitterPosition"][:, :, 0],
                                   [[1.5, -2.225, .773], [-1.77, -2.28, .723]], atol=1e-5)
        np.testing.assert_allclose(src["ReceiverPosition"][:, :, 0],
                                   [[-1.205, .68, 1.235], [-4.35, .695, 1.235]], atol=1e-5)
        ir = src["Data.IR"]
        if ir.shape != (1, 2, 2, 198450) or src["Data.SamplingRate"][0] != 44100:
            raise ValueError("Unexpected SOFA dimensions or sampling rate")
        return np.array([[thirds(ir[0, r, s].astype(float), 44100) for r in range(2)]
                         for s in range(2)])


def pressure(folder, smooth, signed, seed, *, coupled=False, shares=None):
    """Require all four source and receiver pairs and the fixed solver settings."""
    path = folder / f"cr1-{smooth}-{signed}-{seed}.json"
    data = json.loads(path.read_text())
    summary = data["summary"]
    cfg = {"seed": seed, "fdtd_signed_wall_fit": bool(signed),
           "fdtd_smooth_apertures": bool(smooth), "infer_materials": False,
           "ism_order": 3, "max_planes": 332}
    if coupled or shares is not None:
        cfg["coupled_tail"] = opening(ROOT / "BRAS" / "CR1", 3)
    if shares is not None:
        cfg["coupled_tail"]["surface_shares"] = shares
    if (summary["room"] != "CR1" or summary["fc"] != 710 or summary["engine"] != cfg
            or sorted({r["pair"] for r in data["rows"]}) != PAIRS):
        raise ValueError(f"Unexpected protocol in {path}")
    ir = np.load(path.with_suffix(".npy"), allow_pickle=False)
    if ir.shape != (4, _n_samples(9000, .001, 44100)) or not np.isfinite(ir).all():
        raise ValueError("Invalid driver pressure")
    return ir


def predictions(folder, heights, smooth, signed, seed, spectra, *, coupled=False, shares=None):
    """Reuse the mid signal for both comparisons with the three source heights."""
    mid = pressure(folder, smooth, signed, seed, coupled=coupled, shares=shares)
    shape = (2, 2, len(FREQ), len(PANELS))
    yield "mid", np.array([thirds(x, 44100) for x in mid]).reshape(shape)
    if heights is None or smooth != signed:
        return
    low, high = [pressure(heights / u, smooth, signed, seed, coupled=coupled, shares=shares)
                 for u in ("low", "high")]
    if any(np.array_equal(a, b) for a, b in ((low, mid), (high, mid), (low, high))):
        raise ValueError("Identical pressure at different heights")
    centres, power = spectra
    stack = np.stack([low, mid, high])
    mask = (centres >= 63) & (centres <= 8000)
    wave = combine(stack, centres[mask], power[:, mask])
    yield "combined", np.array([thirds(x, 44100) for x in wave]).reshape(shape)
    weights = power[:, [list(centres).index(f) for f in FREQ]]
    weights /= weights.sum(axis=0)
    metrics = [thirds(pair, 44100, weights) for pair in stack.transpose(1, 0, 2)]
    yield "energy", np.array(metrics).reshape(shape)


def scores(x, y, chart, treble, pixel, *, clarity=False):
    """Compare source means and retain position errors without assigning Treble pairs."""
    for ref, target in (("chart", chart), ("sofa", y.mean(axis=0))):
        for band, keep in (("all", slice(None)), ("low", slice(0, 11)),
                           ("high", slice(11, None))):
            a = abs(x.mean(axis=0) - target)[keep]
            b = abs(treble - target)[keep]
            # Each error can change by the movement of both its endpoints.
            margin = (b-a).mean()
            def headline(curve):
                delta = (curve-target)[keep]
                return delta.mean() if clarity else 100 * np.mean(abs(delta/target[keep]))

            yield {"auralis_summary": headline(x.mean(axis=0)),
                   "treble_summary": headline(treble), "reference": ref, "band": band,
                   "treble": b.mean(), "auralis": a.mean(),
                   "analysis_gap": abs(chart-y.mean(axis=0))[keep].mean(),
                   "paired": abs(x-y)[:, keep].mean() if ref == "sofa" else "",
                   "pixel": pixel, "margin": margin,
                   "margin_floor": margin - (3 if ref == "chart" else 1) * 5 * pixel}


def compare(folder, plots, sofa, heights=None, *, coupled=False, leaf=False,
            seeds=(1234, 2234, 3234), standard_only=False):
    """Return one row per reference, region, metric, source, seed and wall configuration."""
    charts = {(k, s): (a, t, p) for k, s, a, t, p in read(plots)}
    spectra = source_power() if heights is not None else None
    raw = measured(sofa)
    shares = None
    if leaf:
        base, man, _ = inputs()
        shares = leaf_shares(build_scene(man, str(base)).tri_verts)
    options = (0,) if standard_only else (0, 1)
    for smooth, signed, seed in product(options, options, seeds):
        runs = predictions(folder, heights, smooth, signed, seed, spectra,
                           coupled=coupled, shares=shares)
        for layout, sim in runs:
            for i, key in enumerate(PANELS):
                for source in (1, 2, "pooled"):
                    if source == "pooled":
                        x = sim[:, :, :, i].reshape(4, -1)
                        y = raw[:, :, :, i].reshape(4, -1)
                        values = np.mean([charts[key, s][:2] for s in (1, 2)], axis=0)
                        chart, treble = values
                        pixel = np.mean([charts[key, s][2] for s in (1, 2)])
                    else:
                        chart, treble, pixel = charts[key, source]
                        x, y = sim[source-1, :, :, i], raw[source-1, :, :, i]
                    for row in scores(x, y, chart, treble, pixel, clarity=key == "C80"):
                        yield {"smooth": smooth, "signed": signed, "seed": seed,
                               "layout": layout, "metric": key, "source": source, **row}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("plots", type=Path)
    parser.add_argument("sofa", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--heights", type=Path)
    parser.add_argument("--coupled", action="store_true")
    parser.add_argument("--leaf", action="store_true", help="Coupled tail with exposed panels")
    parser.add_argument("--seeds", nargs="+", type=int, default=[1234, 2234, 3234])
    parser.add_argument("--standard-only", action="store_true")
    args = parser.parse_args()
    if len(set(args.seeds)) != len(args.seeds):
        parser.error("Seeds must be distinct")
    rows = list(compare(args.folder, args.plots, args.sofa, args.heights,
                        coupled=args.coupled, leaf=args.leaf, seeds=args.seeds,
                        standard_only=args.standard_only))
    if args.coupled or args.leaf:
        for row in rows:
            row["tail"] = "leaf" if args.leaf else "coupled"
    with args.output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

"""Attribute the BRAS late IACC peak to time intervals at a common interaural lag."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from benchmarks.validation.rendering.spatial_check import bench, reflection_options


def contributions(x, fs, cuts):
    """Split late IACC by left-ear sample index, with cuts in samples from late onset."""
    left, right = x.T
    norm = np.sqrt(np.sum(left**2) * np.sum(right**2))
    if not np.isfinite(norm) or norm <= 0 or len(x) <= cuts[-1]:
        raise ValueError("Invalid, silent or short late response")
    n = 1 << (2 * len(x) - 1).bit_length()
    up = 4
    spectrum = np.fft.rfft(right, n)
    cross = np.fft.rfft(left, n) * spectrum.conj()
    corr = np.fft.irfft(cross, up * n) * up
    limit = round(.001 * fs * up)
    lags = np.r_[0:limit + 1, -limit:0]
    peak = lags[np.argmax(abs(corr[lags]))]
    lag = peak / up
    # Match the benchmark's doubled Nyquist term under spectral padding.
    spectrum[-1] *= 2
    shifted = np.fft.irfft(spectrum * np.exp(-2j * np.pi * lag * np.fft.rfftfreq(n)))
    products = left * shifted[:len(x)] * np.sign(corr[peak]) / norm
    energy = np.sum(x**2, axis=1)
    parts = np.add.reduceat(products, [0, *cuts])
    shares = np.add.reduceat(energy, [0, *cuts]) / energy.sum()
    score = abs(corr[peak]) / norm
    np.testing.assert_allclose([parts.sum(), shares.sum()], [score, 1], atol=1e-12, rtol=0)
    return [score, lag * 1e6 / fs, *parts, *shares]


def analyse(data, fs):
    """Return late scores by source and octave with boundaries at 200 and 500 ms."""
    start = int(bench.EARLY_S * fs)
    cuts = [int(t * fs) - start for t in (.2, .5)]
    scores = {}
    for name, response in sorted(data.items()):
        ears = response[:, :2]
        onset = bench.LT.onset(ears, fs)
        bands = [bench.rm.octave_split(ear, fs, bench.OCT) for ear in ears.T]
        for hz, band in zip(bench.OCT, np.stack(bands, axis=-1)):
            scores[name, hz] = contributions(band[onset + start:], fs, cuts)
    return scores


def replay(room, control, split, seeds, third_order=False):
    """Check cached simulations against the original late IACC errors before reporting."""
    measured, sources, _, fs = bench.measured(room)
    eq = bench.LT.on_axis_fir(bench.LT.qsc(), fs)
    reference = analyse(measured, fs)
    for key, scores in reference.items():
        yield [room, "measured", "", *key, *scores]
    base = reflection_options(room, 2)
    labels = ("second", "third") if third_order else ("shared", "separate")
    for label, folder in zip(labels, (control, split)):
        reports = json.loads((folder / f"{room}.json").read_text())
        for seed in seeds:
            options = dict(base, seed=seed)
            if label == "separate":
                options["octave_scattering"] = True
            elif label == "third":
                options["ism_order"] = 3
            report, = [r for r in reports if r["room"] == room and r["options"] == options]
            tag = "".join(f"_{key}{v}" for key, v in sorted(options.items()))
            raw = {}
            for name in sources:
                wav, rate = bench.read_wav(str(folder / f"{room}_{name}{tag}_sim.wav"))
                if rate != fs:
                    raise ValueError("Sample rates differ")
                raw[name] = wav.astype(float)
            sim, _, _ = bench.prepare(raw, measured, fs, eq)
            rendered = analyse(sim, fs)
            error = np.mean([abs(rendered[k][0] - reference[k][0]) for k in reference])
            np.testing.assert_allclose(error, report["errors"]["iacc_l"], rtol=0, atol=1e-10)
            for key, scores in rendered.items():
                yield [room, label, seed, *key, *scores]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("room", choices=list(bench.ROOMS))
    parser.add_argument("control", type=Path)
    parser.add_argument("split", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--scenes")
    parser.add_argument("--third-order", action="store_true",
                        help="compare reflection orders two and three with shared rays")
    parser.add_argument("--seeds", type=int, nargs="+", default=[1234, 1235, 1236])
    args = parser.parse_args()
    if args.scenes:
        bench.SCENES = args.scenes
    rows = list(replay(args.room, args.control, args.split, args.seeds, args.third_order))
    with args.output.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow("room variant seed source hz iacc lag_us part80 part200 part500 "
                        "share80 share200 share500".split())
        writer.writerows(rows)

"""Audit the two time limits on the fourth CR2 panel against the original BRAS responses."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path

import numpy as np

from benchmarks.bras.sources.driver_grid import REPEAT, SEEDS, checked_energy, recordings
from benchmarks.bras.rooms.room_curves import FREQ, read_chart, thirds
from benchmarks.bras.sources.room_driver_scores import load, source_power


def definition(clarity):
    """Fraction of early energy implied by clarity in dB at the same time limit."""
    return 1 / (1 + 10**(-np.asarray(clarity)/10))


def residual(clarity, spread, fraction):
    """Excess over the bound on the difference between mean D50 and D50 of mean C50."""
    # The second derivative of the logistic function is bounded by 1/(6 sqrt(3)).
    bound = (np.log(10)/10)**2 * np.asarray(spread)**2 / (12*np.sqrt(3))
    return np.maximum(0., abs(definition(clarity) - fraction) - bound)


def check(values):
    """Check time ordering and the C50 identity separately at each microphone."""
    if values.shape != (10, len(FREQ), 5) or not np.isfinite(values).all():
        raise ValueError("Incomplete definition data")
    d50, d80 = values[:, :, 3], values[:, :, 4]
    if np.any((d50 < 0) | (d80 < d50) | (d80 > 1)):
        raise ValueError("Unexpected definition order")
    np.testing.assert_allclose(d50, definition(values[:, :, 2]), atol=1e-12, rtol=0)


def summary(chart, raw, sim, seed):
    """Score each interpretation against both references with both variance conventions."""
    check(raw)
    check(sim)
    panel = chart["D80"]
    for i, metric in enumerate(("D50", "D80"), 3):
        x, y = sim[:, :, i], raw[:, :, i]
        for ddof in (0, 1):
            scale = np.sqrt((len(x)-ddof)/len(x))
            mean = panel["bras"]
            sd = panel["bras_sd"]*scale
            for reference, mu, sigma in (("chart", mean, sd),
                                         ("sofa", y.mean(0), y.std(0))):
                yield dict(seed=seed, metric=metric, reference=reference, ddof=ddof,
                           analysis_gap=np.mean(abs(y.mean(0)-mean)),
                           spread_gap=np.mean(abs(y.std(0)-sd)),
                           auralis_mean=np.mean(abs(x.mean(0)-mu)),
                           treble_mean=np.mean(abs(panel["treble"]-mu)),
                           auralis_sd=np.mean(abs(x.std(0)-sigma)),
                           treble_sd=np.mean(abs(panel["treble_sd"]*scale-sigma)))


def compare(folder, chart, sofa, workers):
    """Reanalyse all fourteen seeds with identical pressure samples for both cutoffs."""
    curves = read_chart(chart, spread=True, include_d80=True)
    if list(curves) != ["EDT", "Ts", "C50", "D80"]:
        raise ValueError("Unexpected chart panels")
    for name in ("bras", "treble"):
        c, d = curves["C50"], curves["D80"]
        excess = residual(c[name], c[name+"_sd"], d[name])
        print(f"{name} maximum excess over the D50 bound {excess.max():.6f}")
    ir, fs = recordings(sofa)
    raw = np.stack([thirds(x, fs, include_d80=True) for x in ir])
    check(raw)
    for i in (3, 4):
        gap = abs(raw[:, :, i].mean(0)-curves["D80"]["bras"])
        print(f"Mean absolute difference at {['50', '80'][i-3]} ms {gap.mean():.6f}")
    centers, power = source_power()
    seeds = SEEDS + REPEAT
    paths = sorted(folder.glob("CR2-*.json"))
    runs, measured = load("CR2", paths, seeds, grid="rot9", eyring_match=True, resonance=True)
    np.testing.assert_allclose(measured, raw[:, :, :4], atol=1e-10, rtol=0)

    def evaluate(seed):
        _, sim = checked_energy(folder, "CR2", seed, runs, centers, power, include_d80=True)
        return list(summary(curves, raw, sim, seed))

    with ThreadPoolExecutor(max_workers=workers) as pool:
        return [row for batch in pool.map(evaluate, seeds) for row in batch]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("folder", "chart", "sofa", "output"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    rows = compare(args.folder, args.chart, args.sofa, args.workers)
    with args.output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

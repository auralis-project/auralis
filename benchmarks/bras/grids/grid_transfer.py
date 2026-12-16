"""Test the two CR2 transfer rankings on shifted frequency grids and with one interval out."""
import argparse
import csv
from pathlib import Path

import numpy as np

from benchmarks.bras.sources.driver_covariance import covariance, spectral_sum
from benchmarks.bras.sources.driver_grid import references
from benchmarks.bras.grids.grid_resolution import MODES, PAIRS, UNITS, cases, grids
from benchmarks.bras.grids.offset_scores import TRIALS

COLUMNS = ("mae_db", "rmse_db", "correlation")
PAIRED = ("LS1-MP4", "LS2-MP5")


def selections():
    """Select bins from 40 to 200 Hz at quarter Hz spacing, with aligned and shifted starts."""
    ticks = np.arange(641)
    yield "quarter", ticks
    for start in range(4):
        yield f"phase-{start}", ticks[start::4]
    # The last interval includes the upper endpoint at 200 Hz.
    for step, name in ((1, "quarter"), (4, "integer")):
        subset = ticks[::step]
        for i in range(8):
            yield f"{name}-omit-{40+i*20}", subset[np.minimum(subset//80, 7) != i]


def evaluate(x, y):
    """Remove each retained spectrum's own mean and compare shape along the last axis."""
    a = x-x.mean(axis=-1, keepdims=True)
    b = y-y.mean(axis=-1, keepdims=True)
    norm = np.sqrt((a*a).sum(axis=-1)*(b*b).sum(axis=-1))
    if not np.all(np.isfinite(norm) & (norm > 0)):
        raise ValueError("Invalid or constant spectrum")
    e = a-b
    return np.stack([np.mean(abs(e), axis=-1), np.sqrt(np.mean(e**2, axis=-1)),
                     (a*b).sum(axis=-1)/norm], axis=-1)


def pressures(directory, seed):
    """Read the three units for the two published pairs in the same order as the plots."""
    indices = [PAIRS.index(pair) for pair in PAIRED]
    return np.stack([np.load(directory / f"CR2-{seed}-{unit}.npy", mmap_mode="r")[indices]
                     for unit in UNITS])


def audit(levels, reference, control, source):
    """Check all full-grid scores first, then report margins and complete wins per subset."""
    recorded, panels = reference
    for j, pair in enumerate(PAIRED):
        chart = panels[pair]
        for ref, target in (("plot", chart["bras"]), ("sofa", recorded[PAIRS.index(pair)])):
            for name, take in selections():
                truth = target[take]
                t = evaluate(chart["treble"][take], truth)
                scores = evaluate(levels[:, :, j][:, :, take], truth)
                if source == "matrix" and name in ("quarter", "phase-0"):
                    step = "0.25" if name == "quarter" else "1.0"
                    np.testing.assert_allclose(t, control["treble", "", step, pair, ref],
                                               atol=1e-10, rtol=0)
                    expected = [[control[m, str(s), step, pair, ref] for s in TRIALS]
                                for m in MODES]
                    np.testing.assert_allclose(scores, expected, atol=1e-10, rtol=0)
                for mode, series in zip(MODES, scores):
                    margins = (t-series)*[1., 1., -1.]
                    wins = (margins > 0).all(axis=1).sum()
                    yield [mode, source, pair, ref, name, len(take), *margins.mean(axis=0), wins]


def run(mesh, checks, walls, captures, sofa, mp4, mp5, output):
    """Compare equal-weight forecasts on identical frequency subsets for both references."""
    from BRAS.bras_dodeca_check import F3, unit_spectra
    matrices = covariance(*unit_spectra())
    _, refs = references(sofa, mp4, mp5)
    with (output / "grid_resolution_transfer.csv").open(newline="") as stream:
        control = {(r["origin"], r["seed"], r["step_hz"], r["pair"], r["reference"]):
                   [float(r[k]) for k in COLUMNS] for r in csv.DictReader(stream)}
    size = pressures(mesh / "source", TRIALS[0]).shape[-1]
    delta = grids("CR2", walls, None, captures, size)[:, :, [PAIRS.index(p) for p in PAIRED]]
    models = {"matrix": matrices, "diagonal": matrices*np.eye(3)}
    levels = {name: [] for name in models}
    for i, seed in enumerate(TRIALS):
        base = pressures(mesh / "source" if i < 14 else checks / "check2", seed)
        for source, table in models.items():
            levels[source].append(cases([spectral_sum(base+d, F3, table, True) for d in delta]))
    rows = []
    for source, forecasts in levels.items():
        rows.extend(audit(np.stack(forecasts, axis=1), refs[True], control, source))
    with (output / "grid_resolution_checks.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["origin", "source", "pair", "reference", "selection", "bins",
                         "mae_gain_db", "rmse_gain_db", "correlation_gain", "wins"])
        writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("mesh", "checks", "walls", "captures", "sofa", "mp4", "mp5", "output"):
        parser.add_argument(name, type=Path)
    run(**vars(parser.parse_args()))

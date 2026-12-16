"""Score independent changes of CR2 vertex coordinates, mesh export and source layout."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from benchmarks.bras.rooms.cr2_geometry import audit, mesh
from benchmarks.bras.sources.driver_grid import (
    REPEAT, ROOM_COLUMNS, SEEDS, SPECTRUM_COLUMNS, checked_energy, references, transfer_rows,
)

from benchmarks.bras.rooms.room_curves import FREQ, KEYS, read_chart
from benchmarks.bras.sources.room_driver_scores import load, source_power
from benchmarks.bras.rooms.room_protocol import FC
from benchmarks.bras.rooms.room_spread import scores


def check_control(export, control):
    """Require the original faces and material assignments on the new coordinates."""
    with TemporaryDirectory() as folder:
        expected = Path(folder) / "expected.obj"
        audit(export, expected)
        a, f, labels, _ = mesh(expected)
    b, g, names, _ = mesh(control)
    if not np.array_equal(a, b) or not np.array_equal(f, g) or names != labels:
        raise ValueError("Invalid vertex-only control")


def grid_seeds(grid):
    """Use the seeds from the archived runs at each wave resolution."""
    return {"rot9": SEEDS + REPEAT, "rot18": SEEDS}[grid]


def room_rows(layout, sim, raw, curves, grid="rot9"):
    """Keep both chart conventions, every seed and predictions averaged at each position."""
    low = np.asarray(FREQ) < FC["CR2"]
    seeds = grid_seeds(grid)
    if sim.shape != (len(seeds), 10, len(FREQ), 4) or not np.isfinite(sim).all():
        raise ValueError("Missing or invalid room predictions")
    cases = list(zip(seeds, sim))
    cases.append(("first", sim[:len(SEEDS)].mean(0)))
    if grid == "rot9":
        cases.extend([("repeat", sim[len(SEEDS):].mean(0)), ("ensemble", sim.mean(0))])
    for seed, x in cases:
        for band, mask in (("all", slice(None)), ("below", low), ("above", ~low)):
            for model, row in scores(x, raw, curves, mask):
                if model == "treble":
                    if grid == "rot9" and layout == "original" and seed == SEEDS[0]:
                        yield [band, "", "", "", model, *row]
                else:
                    yield [band, layout, grid, seed, model, *row]


def omissions(grid, layout, sim, raw, curves):
    """Report how many single band omissions preserve a smaller average error than Treble."""
    for ref in ("chart", "sofa"):
        for i, (metric, curve) in enumerate(curves.items()):
            counts = []
            for reduce, suffix in ((np.mean, ""), (np.std, "_sd")):
                target = curve["bras"+suffix] if ref == "chart" else reduce(raw[:, :, i], axis=0)
                treble = abs(curve["treble"+suffix] - target)
                errors = abs(reduce(sim[:, :, :, i], axis=1) - target)
                margin = treble - errors.mean(axis=0)
                counts.append(int(np.count_nonzero(margin.sum() - margin > 0)))
            yield grid, layout, ref, metric, *counts


def compare(original, fine, positions, folder, chart, sofa, mp4, mp5, workers=1):
    """Rebuild the four layout combinations and one geometry control on two references."""
    export, control = folder / "source.obj", folder / "vertices.obj"
    check_control(export, control)
    measured, refs = references(sofa, mp4, mp5)
    curves = read_chart(chart, spread=True)
    if list(curves) != KEYS:
        raise ValueError("Unexpected CR2 room chart")
    centers, power = source_power()
    variants = [("rot9", "original", original, None, False),
                ("rot9", "vertices", folder / "vertices", control, False),
                ("rot9", "source", folder / "source", export, False),
                ("rot9", "positions", positions, None, True),
                ("rot9", "sofa", folder / "sofa", export, True),
                ("rot18", "original", fine, None, False),
                ("rot18", "source", folder / "fine", export, False)]
    rooms, spectra = [], []
    for grid, label, root, path, xy in variants:
        seeds = grid_seeds(grid)
        paths = sorted(root.glob("CR2-*.json"))
        runs, raw = load("CR2", paths, seeds, grid=grid, eyring_match=True, resonance=True,
                         sofa_xy=xy, cr2_mesh=path)
        np.testing.assert_allclose(measured, raw, atol=1e-10, rtol=0)

        def evaluate(seed):
            pressure, sim = checked_energy(root, "CR2", seed, runs, centers, power)
            baseline = "rot9" if label == "original" else None
            rows = transfer_rows(grid, seed, pressure, centers, power, refs,
                                 reference_grid=baseline)
            return sim, [["" if r[0] == "treble" else label, *r] for r in rows]

        predictions = []
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for sim, rows in pool.map(evaluate, seeds):
                predictions.append(sim)
                spectra.extend(rows)
        sim = np.stack(predictions)
        rooms.extend(room_rows(label, sim, raw, curves, grid))
        for row in omissions(grid, label, sim, raw, curves):
            print("Band omissions (mean, spread)", *row)
    return rooms, spectra


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("original", "fine", "positions", "folder", "chart", "sofa", "mp4", "mp5"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    rooms, spectra = compare(**vars(args))
    columns = ["band", "layout", *ROOM_COLUMNS]
    transfer = ["layout", *SPECTRUM_COLUMNS]
    for suffix, header, rows in [("", columns, rooms), ("_transfer", transfer, spectra)]:
        path = args.folder / f"cr2_mesh{suffix}.csv"
        with path.open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(header)
            writer.writerows(rows)

"""Compare angular radiation and driver coherence on the fixed room experiments."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import filecmp
from pathlib import Path

import numpy as np

from benchmarks.bras.sources.driver_covariance import covariance, envelopes, spectral_sum
from benchmarks.bras.sources.driver_grid import (
    REPEAT, ROOM_COLUMNS, SEEDS, SPECTRUM_COLUMNS, checked_energy, recordings, references, spectrum,
    transfer_rows,
)

from benchmarks.bras.rooms.room_curves import FREQ, KEYS, read_chart, thirds
from benchmarks.bras.sources.room_driver_scores import load, power_table
from benchmarks.bras.rooms.room_protocol import FC
from benchmarks.bras.rooms.room_spread import scores


def trial(job):
    """Test radiation and phase separately. Shared measurements and baselines occur once."""
    room, seed, root, runs, raw, curves, centers, power, matrices, refs, polar = job
    pressure, sim = checked_energy(root, room, seed, runs, centers, power)
    if polar:
        cases = [("polar", sim)]
    else:
        diagonal, full = envelopes(pressure, centers, matrices)
        cases = [("omni", sim), ("envelope", diagonal), ("covariance", full)]
    rows, spectra = [], []
    low = np.asarray(FREQ) < FC[room]
    for name, simulated in cases:
        for model, row in scores(simulated, raw, curves, slice(None)):
            if model == "treble" and (name != "omni" or seed != SEEDS[0]):
                continue
            metric, reference, ddof = row[:3]
            i = (KEYS + ["D50"]).index(metric)
            scale = np.sqrt((len(raw)-ddof)/len(raw))
            chart = curves[metric]
            target = chart["bras_sd"]*scale if reference == "chart" else raw[:, :, i].std(0)
            if model == "treble":
                sd = chart["treble_sd"]*scale
                prefix = ["", "", "", model]
            else:
                sd = simulated[:, :, i].std(0)
                prefix = [name, "rot9", seed, model]
            delta = abs(sd-target)
            rows.append([room, *prefix, *row, delta[low].mean(), delta[~low].mean()])
        if room == "CR2" and name != "envelope":
            coherent = name == "covariance"
            for record in transfer_rows("rot9", seed, pressure, centers,
                                        matrices if coherent else power, refs,
                                        transform=spectral_sum if coherent else spectrum,
                                        reference_grid="rot9" if name == "omni" else None):
                spectra.append(["" if record[0] == "treble" else name, *record])
    return rows, spectra


def compare(original, polar, chart2, chart4, sofa2, sofa4, mp4, mp5, workers=1):
    """Check all seeds, driver protocols and reference arrays before scoring."""
    from BRAS.bras_dodeca_check import F3, unit_spectra
    source = unit_spectra()
    power = power_table(*source)
    matrices = covariance(*source)
    np.testing.assert_allclose(matrices.diagonal(axis1=1, axis2=2).real.T,
                               power / power.sum(axis=0), atol=1e-12, rtol=0)
    measured2, refs = references(sofa2, mp4, mp5)
    ir, fs = recordings(sofa4)
    measured4 = np.stack([thirds(x, fs) for x in ir])
    seeds = SEEDS + REPEAT
    jobs = []
    for room, chart, measured in (("CR2", chart2, measured2), ("CR4", chart4, measured4)):
        curves = read_chart(chart, spread=True)
        if list(curves) != KEYS + (["D50"] if room == "CR4" else []):
            raise ValueError("Unexpected chart panels")
        for folder, directional in ((original, False), (polar, True)):
            root = folder / (room[-1] + "rot9")
            paths = sorted(root.glob(f"{room}-*.json"))
            runs, raw = load(room, paths, seeds, grid="rot9", eyring_match=True,
                             resonance=True, polar=directional)
            np.testing.assert_allclose(measured, raw, atol=1e-10, rtol=0)
            for seed in seeds:
                if directional:
                    path = root / f"{room}-{seed}-low.npy"
                    other = original / root.name / path.name
                    if not filecmp.cmp(path, other, shallow=False):
                        raise ValueError(f"Different low driver pressure in {path}")
                jobs.append((room, seed, root, runs, raw, curves, F3, power, matrices, refs,
                             directional))
    rooms, spectra = [], []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for rows, transfers in pool.map(trial, jobs):
            rooms.extend(rows)
            spectra.extend(transfers)
    return rooms, spectra


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("original", "polar", "chart2", "chart4", "sofa2", "sofa4", "mp4", "mp5"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    rooms, spectra = compare(**vars(args))
    columns = ["room", "radiation", *ROOM_COLUMNS, "low_sd_mae", "high_sd_mae"]
    transfer = ["radiation", *SPECTRUM_COLUMNS]
    for suffix, header, rows in [("", columns, rooms), ("_transfer", transfer, spectra)]:
        path = args.polar / f"driver_radiation{suffix}.csv"
        with path.open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(header)
            writer.writerows(rows)

"""Check the two public CR2 spectra using simulated responses at three heights."""
import argparse
import csv
from pathlib import Path

import numpy as np

from benchmarks.bras.rooms.room_curves import low_spectrum
from benchmarks.bras.sources.room_driver_scores import PAIRS, UNITS, combine, source_power
from benchmarks.bras.rooms.transfer_check import HZ, metrics, read_plot


def spectra(pressure, centers, power, fs=44100):
    """Mean-free levels in dB at integer Hz, with the original absolute driver gains."""
    mask = (centers >= 63) & (centers <= 8000)
    coherent = combine(pressure, centers[mask], power[:, mask], fs)
    n = fs * int(np.ceil(pressure.shape[-1] / fs))
    mag = abs(np.fft.rfft(pressure, n)[:, :, HZ * (n // fs)])
    weights = np.stack([np.interp(np.log(HZ), np.log(centers), p)
                        for p in power / power.sum(axis=0)])
    energy = np.sqrt(np.sum(weights[:, None, :] * mag**2, axis=0))
    dominant = mag[np.argmax(weights, axis=0), :, np.arange(len(HZ))].T

    def levels(values):
        db = 20 * np.log10(np.maximum(values, 1e-20))
        return db - db.mean(axis=1, keepdims=True)

    return {"mid": levels(mag[1]), "combined": np.stack([low_spectrum(x, fs) for x in coherent]),
            "dominant": levels(dominant), "energy": levels(energy)}


def compare(folder, mp4, mp5, seeds=(1234, 2234, 3234)):
    """Retain both interpretations of the second plot's source label."""
    centers, power = source_power()
    first, a = read_plot(mp4)
    second, b = read_plot(mp5)
    if first != "LS1-MP4" or second != "LS1-MP5":
        raise ValueError("Unexpected transfer plot labels")
    if len(set(seeds)) != len(seeds):
        raise ValueError("Duplicate seed")
    for seed in seeds:
        pressure = np.stack([np.load(folder / f"CR2-{seed}-{unit}.npy", allow_pickle=False)
                             for unit in UNITS])
        if pressure.shape[:2] != (3, len(PAIRS)) or not np.isfinite(pressure).all():
            raise ValueError("Invalid driver pressures")
        predictions = spectra(pressure, centers, power)
        for pair, panel in ((first, a), ("LS2-MP5", b), (second, b)):
            for name, db in predictions.items():
                values = metrics(db[PAIRS.index(pair)], panel["bras"])
                reference = metrics(panel["treble"], panel["bras"])
                yield {"pair": pair, "seed": seed, "layout": name,
                       "mae": values[0], "rmse": values[1], "correlation": values[2],
                       "treble_mae": reference[0], "treble_rmse": reference[1],
                       "treble_correlation": reference[2]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("mp4", type=Path)
    parser.add_argument("mp5", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--seeds", nargs="+", type=int, default=[1234, 2234, 3234])
    args = parser.parse_args()
    rows = list(compare(args.folder, args.mp4, args.mp5, args.seeds))
    with args.output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

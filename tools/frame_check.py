"""Measure sensitivity of binaural octave levels to arrival time within a synthesis hop."""
import argparse
import copy
import csv
from pathlib import Path

import numpy as np

from auralis.engine.bands import CENTERS, band_masks
from auralis.engine.diffuse import render
from auralis.engine.hrtf_sofa import load_hrtf
from auralis.engine.late_field import moment_coefficients
from auralis.engine.stochastic import moments4


def level(power):
    """Return left minus right level in dB."""
    return 10 * np.log10(power[0] / power[1])


def check(path):
    """Hold out both lateral directions and sweep 24 one-millisecond arrival bins."""
    head = copy.copy(load_hrtf(str(path), 44100))
    indices = [head.units[:, 1].argmax(), head.units[:, 1].argmin()]
    directions = head.units[indices]
    target = np.abs(np.fft.rfft(head.ir[indices], 2048))**2
    masks = band_masks(np.fft.rfftfreq(2048, 1 / head.fs), head.fs)
    for attr in ("ir", "units", "delay"):
        setattr(head, attr, np.delete(getattr(head, attr), indices, axis=0))
    basis = np.array([[1., 0, 0], [0, 0, 1], [0, -1, 0]])
    for side, (direction, spectrum) in enumerate(zip(directions, target)):
        for b in range(2, 7):
            reference = level(spectrum @ masks[b]**2)
            for k in range(46, 70):
                hist = np.zeros((7, 110))
                hist[b, k] = 1.
                dirs = np.zeros((110, 3))
                dirs[k] = direction
                coef = moment_coefficients(hist, dirs, moments4(dirs))
                levels = []
                for weighted in (False, True):
                    power = np.zeros(2)
                    for seed in range(8):
                        signal = render(hist, coef, basis, head, .001, 4851,
                                        np.random.default_rng(seed), None,
                                        entropy=True, frame_energy=weighted)
                        power += np.sum(signal**2, axis=1)
                    levels.append(level(power))
                yield ["LR"[side], int(CENTERS[b]), k, *np.round([reference, *levels], 7)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("head", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with args.output.open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["side", "hz", "bin", "reference_db", "center_db", "weighted_db"])
        writer.writerows(check(args.head))

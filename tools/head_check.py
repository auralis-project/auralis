"""Cross-check directional interpolation against withheld measurements and a head turn."""
import argparse
import copy
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auralis.engine.hrtf_sofa import load_hrtf  # noqa: E402


def ild(filters, fs):
    """Octave level difference in dB from 500 Hz to 8 kHz."""
    f = np.fft.rfftfreq(1024, 1 / fs)
    power = abs(np.asarray(filters)) ** 2
    values = []
    for fc in (500, 1000, 2000, 4000, 8000):
        energy = power[..., (f >= fc / np.sqrt(2)) & (f < fc * np.sqrt(2))].sum(axis=-1)
        db = 10 * np.log10(np.maximum(energy, 1e-20))
        values.append(db[:, 0] - db[:, 1])
    return np.array(values)


def evaluate(path):
    head = copy.copy(load_hrtf(path, 44100))
    idx = np.random.default_rng(42).permutation(len(head.units))
    test, train = np.split(idx, [len(idx) // 5])
    sub = copy.copy(head)
    sub.ir, sub.units, sub.delay = head.ir[train], head.units[train], head.delay[train]
    ref = ild(np.fft.rfft(head.ir[test], 1024), head.fs)
    angles = np.radians(np.arange(0, 360, .1))
    turn = np.column_stack((np.cos(angles), np.sin(angles), 0 * angles))
    for smooth in (False, True):
        head.smooth = sub.smooth = smooth
        fir, delay = zip(*(sub._interp(v, 1024) for v in head.units[test]))
        error = abs(ild(fir, head.fs) - ref)
        itd = abs(np.diff(delay, axis=1) - np.diff(head.delay[test], axis=1)) * 1e6 / head.fs
        fir, delay = zip(*(head._interp(v, 1024) for v in turn))
        curve = ild(fir, head.fs)
        jump = abs(curve - np.roll(curve, 1, axis=1))
        print(json.dumps(dict(smooth=smooth, count=len(test), ild_db=error.mean(),
                              itd_us=itd.mean(), p99_db=np.percentile(jump, 99),
                              max_db=jump.max())))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path")
    evaluate(parser.parse_args().path)

"""Time the empty reference grid and require identical CPU and CUDA Wiener filters."""
import argparse
import json
import os
import time

import numpy as np

from auralis.engine.fdtd import _LAMBDA4, free_field_calibration, source_pulse, wave_dx


def check(ppw):
    c = 343.
    fc = 100.
    dx = wave_dx(fc, c, ppw)
    dt = _LAMBDA4 * dx / c
    steps = int(np.ceil(3.5 / dt))
    pulse = source_pulse(dt, 1.5 * fc / 3.2, steps)
    times, filters = {}, []
    for backend in ("cpu", "cuda"):
        os.environ["AURALIS_CALIBRATION_BACKEND"] = backend
        start = time.perf_counter()
        filters.append(free_field_calibration(dx, c, pulse, steps, order=4))
        times[backend] = time.perf_counter() - start
    for a, b in zip(*filters):
        np.testing.assert_array_equal(a, b)
    print(json.dumps(dict(ppw=ppw, seconds=times, exact=True)), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("resolution", type=float, nargs="*", default=[9., 13.5])
    for resolution in parser.parse_args().resolution:
        check(resolution)

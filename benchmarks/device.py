"""Measure isolated device error, wall time and peak host memory in fresh processes."""

import argparse
import json
from multiprocessing import get_context
from time import perf_counter

import numpy as np

from auralis import Device

from .rigid_sphere import directions, sphere


def measure(job):
    """Report one solver's error against the exact sphere, including phase."""
    import resource
    import sys

    solver, engine, dx, limit = job
    device = Device(sphere(2))
    options = {
        "directions": directions(48),
        "sample_rate": 16000,
        "taps": 128,
        "max_hz": limit,
        "distance": 0.30,
        "speed_of_sound": 344.0,
    }
    for sign, name in ((1, "left"), (-1, "right")):
        device.add_microphone(name, [0, sign * 0.13, 0])
    reference = device.compute_drtf(**options)
    start = perf_counter()
    result = device.compute_drtf(**options, engine=engine, solver=solver, dx=dx)
    seconds = perf_counter() - start
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    host = peak / (1024**2 if sys.platform == "darwin" else 1024)
    error = np.linalg.norm(result.ir - reference.ir) / np.linalg.norm(reference.ir)
    return {
        "solver": solver,
        "engine": engine,
        "dx_mm": None if dx is None else 1000 * dx,
        "max_hz": limit,
        "relative_l2": float(error),
        "seconds": seconds,
        "peak_host_mib": host,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--engine", choices=("native", "gpu"), default="native")
    parser.add_argument("--dx-mm", type=float, default=9.0)
    parser.add_argument("--max-hz", type=float, default=2250.0)
    args = parser.parse_args()
    jobs = [("sphere", "native", None, args.max_hz), ("bem", args.engine, None, args.max_hz)]
    jobs += [(name, args.engine, args.dx_mm / 1000, args.max_hz) for name in ("local", "fdtd")]
    with get_context("spawn").Pool(1, maxtasksperchild=1) as pool:
        for report in pool.imap(measure, jobs):
            print(json.dumps(report), flush=True)


if __name__ == "__main__":
    main()

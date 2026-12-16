"""Compare two CPU libraries on 64 simultaneous pressure probes, checking every sample."""
import argparse
import csv
from pathlib import Path
from time import perf_counter

import numpy as np

from auralis.engine import fdtd, native


def check(previous):
    """Time 1,000 steps in seconds after grid construction and one serial reference run."""
    libraries = native.load_library(str(previous.resolve())), native.load_library()
    solid = np.ones((52, 42, 34), bool)
    solid[1:-1, 1:-1, 1:-1] = False
    for order, filtered in ((2, False), (2, True), (4, True)):
        vox = fdtd.VoxelGrid(solid=solid, mat=np.where(solid, 0, -1).astype(np.int32),
                             origin=np.full(3, -.1), dx=.1)
        vox.air = ~solid
        gi = np.array([.02])
        filt = (gi, np.array([[.05, .02]]), np.array([[.02, .2]])) if filtered else None
        grid = fdtd.FdtdGrid(vox, gi, 343., filt_mat=filt, order=order, wall_order4=order == 4)
        rng = np.random.default_rng(42)
        receivers = [grid.taps(x) for x in rng.uniform(.5, 2.5, (64, 3))]
        pulse = fdtd.source_pulse(grid.dt, 100., 1000)
        args = grid, pulse, grid.taps((1., 1., 1.)), receivers, 1000
        ref = fdtd.run_grid_native(*args, libraries[0], 1)
        if not np.isfinite(ref).all() or not np.any(ref):
            raise ValueError("Invalid reference pressure")
        for threads in (1, 4, 24):
            for trial in range(3):
                times = [0., 0.]
                for index in (trial % 2, 1 - trial % 2):
                    start = perf_counter()
                    out = fdtd.run_grid_native(*args, libraries[index], threads)
                    times[index] = perf_counter() - start
                    if out.tobytes() != ref.tobytes():
                        raise ValueError(f"Different pressure at order {order}, {threads} threads")
                yield [order, int(filtered), grid.n_air, len(receivers), 1000, threads,
                       trial + 1, *times]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("previous", type=Path, help="CPU library before worker reuse")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with args.output.open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["order", "filtered", "cells", "receivers", "steps", "threads", "trial",
                         "old_s", "new_s"])
        writer.writerows(check(args.previous))

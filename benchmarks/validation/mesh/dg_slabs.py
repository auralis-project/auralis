"""Compare packed and full bounds scans for batches of pressure probes."""
import argparse
import csv
from pathlib import Path

import numpy as np

from benchmarks.validation.mesh.dg_ports import measure, setup
from auralis.engine.dg import AcousticDG


class Scan(AcousticDG):
    """Use one full bounds scan per point, including in the modal solve."""

    def taps(self, points):
        return self._scan_taps(np.atleast_2d(np.asarray(points, float)))


def scan(room, repeats):
    """Compare sparse arrays and report median wall times in seconds."""
    mesh, points, _ = setup(room)
    old, new = Scan(mesh), AcousticDG(mesh)
    for count in (7, 32, 128, 512):
        probes = points[:count]

        def cold(model, probes=probes):
            model.__dict__.pop("_probe_bounds", None)
            model.__dict__.pop("_probe_slabs", None)
            return model.taps(probes)

        ref, before = measure(lambda: cold(old), repeats)
        got, after = measure(lambda: cold(new), repeats)
        _, warm = measure(lambda probes=probes: old.taps(probes), repeats)
        again, indexed = measure(lambda probes=probes: new.taps(probes), repeats)
        for key in ("indptr", "indices", "data"):
            a = getattr(ref, key)
            for result in (got, again):
                b = getattr(result, key)
                assert a.dtype == b.dtype and a.tobytes() == b.tobytes()
        size = sum(x.nbytes for x in new.__dict__.get("_probe_slabs", ()))
        yield [room, len(mesh.cells), count, got.nnz, size, before, after, warm, indexed]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("room", choices=("CR2", "CR3", "CR4"))
    parser.add_argument("output", type=Path)
    parser.add_argument("--repeats", type=int, default=7)
    args = parser.parse_args()
    with args.output.open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["room", "cells", "ports", "nonzeros", "index_bytes", "scan_cold_s",
                         "slab_cold_s", "scan_warm_s", "slab_warm_s"])
        writer.writerows(scan(args.room, args.repeats))

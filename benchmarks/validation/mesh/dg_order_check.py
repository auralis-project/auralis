"""Measure sparse DG factorization and pressure with simultaneous static port loads."""
import argparse
import csv
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

import numpy as np
from scipy.sparse.linalg import splu

from benchmarks.validation.mesh.dg_ports import setup
from auralis.engine.dg import AcousticDG


def check(room, trial=1):
    """Compare two orderings on a common mesh using eight sources and 64 receivers."""
    mesh, points, beta = setup(room)
    sources, receivers = points[:8], points[8:72]
    results = {}
    pressure = {}

    def factor(*args, **kwargs):
        start = perf_counter()
        lu = splu(*args, **kwargs)
        info["factor_s"] = round(perf_counter() - start, 6)
        info["lu_nnz"] = lu.nnz
        return lu

    first = (room == "CR3") != (trial % 2 == 0)
    for nested in (first, not first):
        model = AcousticDG(mesh, beta)
        info = {"room": room, "trial": trial, "cells": len(mesh.cells), "nested": int(nested)}
        with patch("scipy.sparse.linalg.splu", factor):
            start = perf_counter()
            basis = model.basis(12, points[:72], nested_dissection=nested)
            info["basis_s"] = round(perf_counter() - start, 6)
        info["modes"] = len(basis[0])
        pressure[nested] = model.impulse(sources, receivers, 8000, .25, basis)
        results[nested] = info
    scale = np.linalg.norm(pressure[False], axis=1)
    delta = np.linalg.norm(pressure[True] - pressure[False], axis=1)
    if not np.all(scale > 0) or not np.all(delta <= 1e-6 * scale):
        raise ValueError("Invalid or inconsistent port response")
    for nested in (False, True):
        yield dict(results[nested], max_relative_pressure=np.max(delta / scale))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("room", choices=("CR2", "CR3", "CR4"))
    parser.add_argument("output", type=Path)
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("--repeats must be positive")
    with args.output.open("w") as stream:
        for trial in range(1, args.repeats + 1):
            rows = list(check(args.room, trial))
            if trial == 1:
                writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
                writer.writeheader()
            writer.writerows(rows)
            stream.flush()

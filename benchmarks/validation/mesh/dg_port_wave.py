"""Measure multi-source pressure responses on the CR2 cut mesh with both load assemblers."""
import argparse
import csv
from pathlib import Path

import numpy as np

from benchmarks.validation.mesh.dg_ports import Reference, measure, setup
from auralis.engine.dg import AcousticDG


def solve(cls, mesh, beta, sources, receivers, residual, fs, seconds, cuda=False):
    """Solve on the prepared mesh and render pressure for the duration in seconds."""
    model = cls(mesh, beta, blend_mass=True)
    ports = np.vstack((sources, receivers)) if residual else None
    basis = model.basis(42, ports, continuous=True, cuda_modes=cuda)
    return model.impulse(sources, receivers, fs, seconds, basis, cuda=cuda)


def check(repeats, full_rate, scan=False, cuda=False, array=False):
    """Check all pressure samples for a microphone array and larger synthetic batches."""
    mesh, points, beta = setup("CR2")
    reference = Reference
    if scan:
        from benchmarks.validation.mesh.dg_slabs import Scan
        reference = Scan
    fs, seconds = (48000, 1.) if full_rate else (8000, .1)
    batches = [(2, 5, False), (2, 5, True), (8, 56, True)]
    batches.append((2, 254, False) if full_rate else (8, 504, False))
    if array:
        if full_rate or not scan:
            raise ValueError("The large array requires --scan at the short rate")
        # Sample additional microphones by air volume, keeping the smaller batch intact.
        rng = np.random.default_rng(43)
        volume = AcousticDG(mesh).volume
        cells = rng.choice(mesh.cells, size=4096 - 504, p=volume / volume.sum())
        weights = rng.dirichlet(np.ones(4), len(cells))
        points = np.vstack((points, np.einsum("ij,ijk->ik", weights, mesh.points[cells])))
        batches = [(8, 4096, False)]
    for ns, nr, residual in batches:
        sources = np.vstack((points[:2], points[7:7 + ns - 2]))
        receivers = np.vstack((points[2:7], points[7 + ns - 2:ns + nr]))
        args = mesh, beta, sources, receivers, residual, fs, seconds, cuda
        ref, before = measure(lambda args=args: solve(reference, *args), repeats)
        got, after = measure(lambda args=args: solve(AcousticDG, *args), repeats)
        assert got.shape == ref.shape == (ns, round(fs * seconds), nr)
        assert np.isfinite(got).all() and got.tobytes() == ref.tobytes()
        yield [fs, ns, nr, int(residual), got.size, before, after]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--full-rate", action="store_true")
    parser.add_argument("--scan", action="store_true", help="compare with sparse bounds scans")
    parser.add_argument("--cuda", action="store_true", help="use CUDA in both pressure solves")
    parser.add_argument("--array", action="store_true", help="use 4096 pressure receivers")
    args = parser.parse_args()
    with args.output.open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        labels = ["scan_s", "slab_s"] if args.scan else ["dense_s", "sparse_s"]
        writer.writerow(["fs", "sources", "receivers", "residual", "samples", *labels])
        for row in check(args.repeats, args.full_rate, args.scan, args.cuda, args.array):
            writer.writerow(row)
            stream.flush()

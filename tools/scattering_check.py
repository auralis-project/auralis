"""Check receiver energy against specular and Lambertian reflection from one floor."""
import argparse
import csv
import json
from statistics import mean
from pathlib import Path

import numpy as np

from auralis.engine.bands import CENTERS
from auralis.engine.geometry import make_shoebox
from auralis.engine.native import NativeEngine, find_gpu_library, gpu_available
from auralis.engine.stochastic import trace_octaves


def reference(radius, order=128):
    """Return specular sphere energy and diffuse point energy in inverse square metres."""
    # The receiver sphere subtends a cone at the image source, 8 m² away in squared range.
    specular = 2 * (1 - np.sqrt(1 - radius**2 / 8)) / radius**2
    # Each endpoint is one metre above the floor, so both incidence cosines are 1/r.
    nodes, weights = np.polynomial.legendre.leggauss(order)
    x, y = 4 * nodes[:, None], 4 * nodes[None, :]
    incoming = 1 + (x + 1)**2 + y**2
    outgoing = 1 + (x - 1)**2 + y**2
    diffuse = 16 / np.pi * weights @ (incoming * outgoing)**(-1.5) @ weights
    return specular, diffuse


def check(rays, cuda):
    """Compare the two scattering schemes with identical wall data and random seeds."""
    scene = make_shoebox((8., 8., 4.))
    scene.absorption[:] = 1.
    scene.absorption[0] = 0.
    scene.transmission[:] = 0.
    scatter = np.linspace(0, 1, len(CENTERS))
    scene.scattering[:] = scatter
    if cuda and not gpu_available():
        raise RuntimeError("CUDA tracer unavailable")
    engine = NativeEngine(scene, lib_path=find_gpu_library() if cuda else None)
    radius = .3
    spec, diffuse = reference(radius)
    np.testing.assert_allclose(reference(radius, 192), (spec, diffuse), rtol=1e-10)
    expected = (1 - scatter) * spec + scatter * diffuse
    args = (np.array([3., 4., 1.]), np.array([5., 4., 1.]), rays, 2, .05, .00025, 200,
            343., np.zeros_like(scatter))
    limited = (*args[:2], rays // len(CENTERS), *args[3:])
    for seed in range(1234, 1237):
        kw = dict(spec_exclude_order=0, seed=seed, rcv_radius=radius, n_threads=4)
        shared = engine.trace(*args, **kw)[0].sum(axis=1)
        separate = trace_octaves(engine.trace, *args, **kw)[0].sum(axis=1)
        equal = trace_octaves(engine.trace, *limited, **kw)[0].sum(axis=1)
        for i, freq in enumerate(CENTERS):
            yield (seed, int(freq), round(scatter[i], 8), expected[i], shared[i],
                   separate[i], equal[i])


def room_scores(paths):
    """Summarise matched room runs over four octaves from 500 Hz to 4 kHz."""
    bands = {"500", "1k", "2k", "4k"}
    metrics = ["T30", "EDT", "Ts", "C50", "C80", "D50"]
    runs = {}
    for path in paths:
        data = json.loads(path.read_text())
        info = data["summary"]
        room = info["room"]
        mode = int(info["engine"].get("octave_scattering", False))
        rows = [r for r in data["rows"] if r["band"] in bands]
        pairs = {r["pair"] for r in rows}
        keys = {(r["pair"], r["band"]) for r in rows}
        if not pairs or len(keys) != len(rows) or len(keys) != len(pairs) * len(bands):
            raise ValueError(f"Incomplete or duplicate octave scores in {path}")
        if (room, mode) in runs:
            raise ValueError(f"Duplicate scattering run in {path}")
        refs = {(r["pair"], r["band"]): [r[k + "_ref"] for k in metrics] for r in rows}
        errors = [[r[k] - r[k + "_ref"] for r in rows] for k in metrics]
        bias = [mean(e) for e in errors[:2]]
        mae = [mean(map(abs, e)) for e in errors]
        values = [round(x, 6) for x in (info["seconds"], *bias, *mae)]
        runs[room, mode] = refs, [room, mode, len(pairs), *values]
    for room, mode in sorted(runs):
        refs, row = runs[room, mode]
        if (room, 1 - mode) not in runs or runs[room, 1 - mode][0] != refs:
            raise ValueError(f"Missing or mismatched comparison for {room}")
        yield row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--rays", type=int, default=2000000)
    parser.add_argument("--cuda", action="store_true")
    parser.add_argument("--rooms", nargs="+", type=Path, help="paired room result JSON files")
    args = parser.parse_args()
    if args.rooms:
        rows = list(room_scores(args.rooms))
        with args.output.open("w") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(["room", "octave_scattering", "pairs", "seconds", "T30_bias_s",
                             "EDT_bias_s", "T30_mae_s", "EDT_mae_s", "Ts_mae_ms", "C50_mae_db",
                             "C80_mae_db", "D50_mae"])
            writer.writerows(rows)
        raise SystemExit
    if args.rays < len(CENTERS):
        parser.error("Pass at least one ray per octave")
    with args.output.open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["seed", "hz", "scattering", "reference", "shared", "separate",
                         "equal_paths"])
        writer.writerows(check(args.rays, args.cuda))

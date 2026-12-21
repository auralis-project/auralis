"""Compare wave, geometric and hybrid sound around a rigid sphere and a square screen."""

import argparse
import csv
from itertools import product
from time import perf_counter

import numpy as np
from scipy.spatial import ConvexHull

from auralis import rigid_sphere_response
from auralis.engine import BakeConfig, ReceiverDef, SourceDef, extract_edges
from auralis.engine.geometry import SceneData
from auralis.engine.pipeline import PairResources, bake_pair, config_speed_of_sound
from auralis.engine.wave.crossover import fuse_low_high
from auralis.engine.wave.fdtd import run_low_band

RADIUS = 0.0875
MIC = np.array([0.13, 0.0, 0.0])
FS = 24000
TIME = 0.010
C = config_speed_of_sound(BakeConfig())
BANDS = (250, 1250, 2500, 5000, 7750)


def sphere(level):
    """Subdivide an icosahedron on the unit sphere, keeping outward normals."""
    phi = (1 + np.sqrt(5)) / 2
    v = np.array([np.roll([0, i, j * phi], k) for i, j, k in product((-1, 1), (-1, 1), range(3))])
    v /= np.linalg.norm(v, axis=1, keepdims=True)
    t = v[ConvexHull(v).simplices]
    inward = np.linalg.det(t) < 0
    t[inward] = t[inward, ::-1]
    for _ in range(level):
        mid = t + np.roll(t, -1, axis=1)
        mid /= np.linalg.norm(mid, axis=2, keepdims=True)
        corners = np.stack([t, mid, np.roll(mid, 1, axis=1)], axis=2)
        t = np.concatenate([corners.reshape(-1, 3, 3), mid])
    return t * RADIUS


def scene_for(shape):
    if shape == "screen":
        a, b, c, d = [[0, y, z] for y, z in ((1, 1), (-1, 1), (-1, -1), (1, -1))]
        triangles = RADIUS * np.array([[a, b, c], [c, d, a]])
    else:
        triangles = sphere(int(shape))
    rigid = {key: np.zeros(7) for key in ("absorption", "scattering", "transmission")}
    return SceneData.from_materials(
        triangles, np.zeros(len(triangles), np.int32), [rigid], ["rigid"]
    )


def directions(count):
    # Reciprocal solve for a microphone on the x axis.
    x = 1 - (np.arange(count) + 0.5) * 2 / count
    angle = np.arange(count) * np.pi * (3 - np.sqrt(5))
    r = np.sqrt(1 - x * x)
    return 0.30 * np.column_stack([x, r * np.cos(angle), r * np.sin(angle)])


def shadow(points, screen):
    delta = points - MIC
    if screen:
        t = -MIC[0] / delta[:, 0].clip(max=-1e-12)
        return (t <= 1) & (np.abs(delta[:, 1:] * t[:, None]) <= RADIUS).all(axis=1)
    t = np.clip(-(delta @ MIC) / (delta**2).sum(axis=1), 0, 1)
    return np.linalg.norm(MIC + t[:, None] * delta, axis=1) < RADIUS


def geometric(scene, points, diffraction):
    cfg = BakeConfig(
        fs=FS,
        max_time=TIME,
        engine="native",
        n_threads=1,
        ambisonic_order=1,
        normalize=False,
        n_rays=2000,
        ism_order=1,
        diffraction=diffraction,
        max_edges=64,
        rcv_radius=0.01,
        output_layout="stereo",
    )
    resources = PairResources()
    try:
        src = SourceDef("mic", MIC)
        result = [
            bake_pair(scene, src, ReceiverDef(str(i), p), cfg, resources=resources).ambi[:, 0]
            for i, p in enumerate(points)
        ]
        return np.stack(result, axis=1)
    finally:
        resources.close()


def runs(shape, points, steps, transitions, engine):
    scene = scene_for(shape)
    edges = len(extract_edges(scene))
    used = len(extract_edges(scene, max_edges=64))
    geo = {}
    for utd in (False, True):
        start = perf_counter()
        g = geometric(scene, points, utd)
        geo[utd] = g, perf_counter() - start
    # Hold the pulse bandwidth fixed even when moving the crossover.
    fc = max(transitions)
    for dx in steps:
        w, info = run_low_band(
            scene, MIC, points, FS, TIME, fc, C, ppw=C / (1.5 * fc * dx), engine=engine
        )
        if not info.is_open or info.missing or info.engine != engine:
            raise RuntimeError(f"Unexpected wave run: {info}")
        for utd, (g, elapsed) in geo.items():
            low = np.pad(w, ((0, len(g) - len(w)), (0, 0)))
            for cross in transitions:
                hybrid = fuse_low_high(g, low, cross, FS)
                meta = {
                    "shape": shape,
                    "triangles": len(scene.tri_verts),
                    "edges": edges,
                    "edges_used": used if utd else 0,
                    "utd": utd,
                    "dx_mm": info.dx * 1000,
                    "wave_hz": fc,
                    "cross_hz": cross,
                    "cells": info.n_cells,
                    "wave_s": info.runtime_s,
                    "geo_s": elapsed,
                }
                yield meta, low, g, hybrid


def scores(points, meta, wave, geo, hybrid):
    """Report energy relative to free field and complex error without a dB floor."""
    screen = meta["shape"] == "screen"
    shade = shadow(points, screen)
    f = np.arange(250, 7750, 50)
    dist = np.linalg.norm(points - MIC, axis=1)
    free = np.exp(-2j * np.pi * f * dist[:, None] / C) / dist[:, None]
    if not screen:
        angles = np.arccos(points[:, 0] / np.linalg.norm(points, axis=1))
        ref = rigid_sphere_response(f, angles, RADIUS, 0.30, MIC[0], C)
    for name, ir in (("wave", wave), ("geo", geo), ("hybrid", hybrid)):
        spectrum = np.fft.rfft(ir.T, n=FS // 50)[:, f // 50]
        for zone, mask in (("lit", ~shade), ("shadow", shade)):
            if not mask.any():
                continue
            for lo, hi in zip(BANDS, BANDS[1:]):
                sel = np.ix_(mask, (f >= lo) & (f < hi))
                norm = np.linalg.norm
                level = norm(spectrum[sel]) / norm(free[sel])
                error = None if screen else norm(spectrum[sel] - ref[sel]) / norm(ref[sel])
                yield dict(
                    **meta,
                    solver=name,
                    zone=zone,
                    count=mask.sum(),
                    lo_hz=lo,
                    hi_hz=hi,
                    level_db=20 * np.log10(level) if level else -np.inf,
                    relative_error=error,
                    silent=np.sum(~ir[:, mask].any(axis=0)),
                )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    parser.add_argument("--engine", choices=("native", "gpu"), default="native")
    shapes = ("2", "screen", "1", "3")
    parser.add_argument("--shape", choices=shapes, nargs="+", default=shapes)
    parser.add_argument("--dx-mm", type=float, nargs="+", default=[12, 9])
    parser.add_argument("--cross-hz", type=float, nargs="+", default=[1700, 2300])
    args = parser.parse_args()
    if not all(0 < fc < FS / 3 for fc in args.cross_hz):
        parser.error("The grid band (1.5 times the crossover) must stay below Nyquist")
    if not all(np.isfinite(dx) and dx > 0 for dx in args.dx_mm):
        parser.error("Use positive grid spacing in millimetres")
    steps = [dx / 1000 for dx in args.dx_mm]
    points = directions(48)
    with open(args.output, "w", newline="") as stream:
        writer = None
        for shape in args.shape:
            for run in runs(shape, points, steps, args.cross_hz, args.engine):
                for row in scores(points, *run):
                    if writer is None:
                        writer = csv.DictWriter(stream, fieldnames=row)
                        writer.writeheader()
                    writer.writerow(row)
                stream.flush()


if __name__ == "__main__":
    main()

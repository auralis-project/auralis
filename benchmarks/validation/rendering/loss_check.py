"""Measure how often late energy reaches the seating in a room."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from benchmarks.bras.rooms.room_curves import chart_inputs
from benchmarks.bras.rooms.room_protocol import BANDS, room_inputs
from auralis.engine.air import air_attenuation_db_per_m, config_speed_of_sound
from auralis.engine.geometry import surface_dims
from auralis.engine.native import NativeEngine, find_gpu_library, gpu_available
from auralis.engine.pipeline import BakeConfig
from auralis.engine.project import build_scene
from auralis.engine.rirmetrics import _rt_from_edc, schroeder_db

DT = .001
STEP = .002


def encounters(energy, first, second, step=STEP):
    """Energy-weighted reflection count from two small log-reflectance reductions."""
    # A path with n contacts retains exp(-n * step) of its previous energy.
    if min(energy, first, second) <= 0:
        raise ValueError("Empty late energy window")
    return (np.log(second / energy) - 4 * np.log(first / energy)) / (2 * step)


def probe(scene, pairs, config, rays, seed, lib, air, duration, target, mfp):
    """Return matched echograms for the actual walls, two probes per group and controls."""
    engine = NativeEngine(scene, lib_path=lib)
    speed = config_speed_of_sound(config)
    dims = surface_dims(scene)
    bins = int(np.ceil(duration / DT))
    baseline = scene.absorption.copy()
    scattering = scene.scattering.copy()
    area = np.bincount(scene.tri_mat, scene.triangle_areas())
    avg = np.average(baseline, axis=0, weights=area)
    # Keep one unused band lossless to disable Russian roulette on every replay.
    air = air.copy()
    air[-1] = 0.
    stats = {}

    def replay(alpha, diffuse=False):
        scene.absorption[:] = alpha
        scene.absorption[:, -1] = 0.
        scene.scattering[:] = 1. if diffuse else scattering
        result = []
        for i, pair in enumerate(pairs):
            hist, _, counts = engine.trace(
                pair["source"], pair["receiver"], rays, 1024, duration, DT, bins, speed,
                air, seed=seed + i, rbs=dims, n_threads=1, spec_exclude_order=0)
            if counts != stats.setdefault((diffuse, i), counts):
                raise RuntimeError("The material probes did not follow the same paths")
            result.append(hist)
        return np.array(result)

    try:
        runs = [replay(baseline)]
        for mask in (np.arange(scene.n_mats) == target, np.ones(scene.n_mats, bool)):
            for step in (STEP, 2 * STEP):
                alpha = baseline.astype(float)
                alpha[mask] = 1 - (1 - alpha[mask]) * np.exp(-step)
                runs.append(replay(alpha))
        runs.extend([replay(avg), replay(baseline, True), replay(avg, True)])
        # Move the Eyring wall loss to the air as a distance-only control.
        air[:-1] -= 10 * np.log10(1 - avg[:-1]) / mfp
        runs.append(replay(0.))
        return np.array(runs)
    finally:
        scene.absorption[:] = baseline
        scene.scattering[:] = scattering
        engine.close()


def check(room, materials, args):
    """Compare the decay of the same room with and without localised absorption."""
    base, man, _ = (chart_inputs if materials == "chart" else room_inputs)(room)
    if materials == "initial":
        path = base / f"{room.lower()}_dodecahedron_initial31_dir.json"
        man["materials"] = json.loads(path.read_text())["materials"]
    scene = build_scene(man, str(base))
    if scene.transmission.any():
        raise ValueError("Expected opaque walls")
    for i, name in enumerate(scene.mat_names):
        spec = man["materials"][name]
        for key in ("absorption", "scattering"):
            np.testing.assert_array_equal(getattr(scene, key)[i], np.float32(spec[key]))
    target = scene.mat_names.index(f"mat_{room}_seating")
    area = np.bincount(scene.tri_mat, scene.triangle_areas())
    vertices = scene.tri_verts.astype(float)
    volume = abs(np.sum(vertices[:, 0] * np.cross(vertices[:, 1], vertices[:, 2]))) / 6
    mfp = 4 * volume / area.sum()
    cfg = BakeConfig(temperature_c=man["engine"]["temperature_c"],
                     humidity_percent=man["engine"]["humidity_percent"])
    c = config_speed_of_sound(cfg)
    air = air_attenuation_db_per_m(temperature_c=cfg.temperature_c,
                                    humidity_percent=cfg.humidity_percent)
    avg = np.average(scene.absorption, axis=0, weights=area)
    eyring = 60 / (c * (air - 10 * np.log10(1 - avg) / mfp))
    lib = find_gpu_library() if args.cuda else None
    for seed in args.seeds:
        data = probe(scene, man["pairs"], cfg, args.rays, seed, lib, air,
                     man["duration"], target, mfp)
        for i in range(2, 6):
            start, end = np.rint(eyring[i] * np.array([15, 35]) / (60 * DT)).astype(int)
            if start < 1 or end > data.shape[-1]:
                raise ValueError("Incomplete late energy window")
            e = data[:, :, i, start:end].sum(axis=-1)
            seats = encounters_per_pair(e[0], e[1], e[2])
            total = encounters_per_pair(e[0], e[3], e[4])
            arrival = (np.arange(start, end) + .5) * DT
            distance = c * (data[0, :, i, start:end] @ arrival) / e[0]
            spacing = np.mean(distance / (total + 1))

            def decay(hist):
                times = [_rt_from_edc(schroeder_db(np.sqrt(h)), 1 / DT, -5, -35) for h in hist]
                if None in times:
                    raise ValueError("Missing decay slope")
                return np.mean(times)

            times = [decay(data[j, :, i]) for j in (0, 5, 6, 7, 8)]
            share = area[target] / area.sum()
            values = [share, share * scene.absorption[target, i] / avg[i],
                      np.mean(seats / total), np.mean(total), mfp, spacing, eyring[i], *times]
            yield [room, materials, seed, BANDS[i], *np.round(values, 6)]


def encounters_per_pair(*values):
    """Compute one reflection count per source and receiver pair."""
    return np.array([encounters(*row) for row in zip(*values)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--room", choices=["CR3", "CR4"], required=True)
    parser.add_argument("--materials", choices=["manifest", "chart", "initial"], required=True)
    parser.add_argument("--seeds", nargs="+", type=int, default=[1234, 2234, 3234])
    parser.add_argument("--rays", type=int, default=30000)
    parser.add_argument("--cuda", action="store_true")
    args = parser.parse_args()
    if args.cuda and not gpu_available():
        parser.error("CUDA tracer unavailable")
    if args.room == "CR3" and args.materials == "chart":
        parser.error("No CR3 chart table")
    with args.output.open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["room", "materials", "seed", "band", "seat_area", "seat_absorption",
                         "seat_hits", "hits", "chord_m", "spacing_m", "eyring_s",
                         "actual_s", "uniform_s",
                         "diffuse_s", "uniform_diffuse_s", "distance_s"])
        writer.writerows(check(args.room, args.materials, args))

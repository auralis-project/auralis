"""Compare native trace output and warm timing with and without octave moments."""
import argparse
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from auralis.engine import native
from auralis.engine.geometry import make_shoebox


def compare(previous, library, rays, repeats, paired=False, room=None):
    """Check exact agreement on a fixed scene and time each variant in seconds."""
    if rays < 1 or repeats < 1:
        raise ValueError("Both rays and repeats must be positive")
    if (previous / library.name).samefile(library):
        raise ValueError("Supply two different library files")
    if room:
        from auralis.engine.air import air_attenuation_db_per_m
        from auralis.engine.pipeline import config_speed_of_sound, effective_max_bounces
        from auralis.engine.project import build_config, build_scene

        base = Path(__file__).resolve().parents[1] / "BRAS" / room
        manifest = json.loads((base / f"{room.lower()}_dodecahedron_fitted31_dir_omni.json")
                              .read_text())
        scene = build_scene(manifest, str(base))
        cfg = build_config(manifest)
        c = config_speed_of_sound(cfg)
        air = air_attenuation_db_per_m(temperature_c=cfg.temperature_c,
                                       humidity_percent=cfg.humidity_percent,
                                       pressure_kpa=cfg.pressure_kpa)
        cap = effective_max_bounces(scene, cfg, cfg.max_time, c)
        bins = int(np.ceil(cfg.max_time / cfg.bin_dt))
        settings = (cap, cfg.max_time, cfg.bin_dt, bins, c, air)
        pairs = manifest["pairs"]
    else:
        scene = make_shoebox((6., 5., 4.))
        settings = (40, .8, .002, 400, 343., np.geomspace(.001, .1, 7))
        pairs = [dict(label="box", source=[1., 2., 1.], receiver=[4., 2., 1.])]
    old = native.NativeEngine(scene, lib_path=str(previous / library.name))
    new = native.NativeEngine(scene, lib_path=str(library))
    for pair in pairs:
        args = (np.array(pair["source"]), np.array(pair["receiver"]), rays, *settings)
        timings = measure(old, new, args, repeats, paired)
        print(json.dumps(dict(library=library.name, previous=old.version, current=new.version,
                              room=room, pair=pair["label"], rays=rays,
                              median_s={k: np.median(v) for k, v in timings.items()},
                              samples_s=timings)), flush=True)


def measure(old, new, args, repeats, paired):
    """Rotate trace order and compare the raw array bits after every call."""
    buffers = np.zeros((args[6], 15)), np.zeros((args[6], 7, 18))
    timings = {key: [] for key in ("previous", "current", "octaves")}
    if paired:
        timings["previous_octaves"] = []
    band_reference = None
    for iteration in range(repeats + 1):
        keys = list(timings)
        for key in keys[iteration % len(keys):] + keys[:iteration % len(keys)]:
            engine = old if key.startswith("previous") else new
            d4, bands = buffers
            d4.fill(0)
            bands.fill(0)
            start = perf_counter()
            hist, dirs, stats = engine.trace(
                *args, n_threads=1, dirs4=d4,
                octave_moments=bands if key.endswith("octaves") else None)
            elapsed = perf_counter() - start
            if iteration:
                timings[key].append(elapsed)
            elif key == "previous":
                reference = (hist, dirs, d4.copy()), stats
            np.testing.assert_equal(stats, reference[1])
            for actual, expected in zip((hist, dirs, d4), reference[0]):
                np.testing.assert_array_equal(actual.view(np.uint64), expected.view(np.uint64))
            if paired and key.endswith("octaves"):
                if band_reference is None:
                    band_reference = bands.copy()
                np.testing.assert_array_equal(bands.view(np.uint64), band_reference.view(np.uint64))
    return timings


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("previous", type=Path)
    parser.add_argument("library", type=Path)
    parser.add_argument("--rays", type=int, default=100000)
    parser.add_argument("--repeats", type=int, default=9)
    parser.add_argument("--paired", action="store_true", help="both libraries have aur_trace4")
    parser.add_argument("--room", choices=("CR2", "CR3", "CR4"), help="ten omni traces")
    args = parser.parse_args()
    compare(args.previous, args.library.resolve(), args.rays, args.repeats, args.paired, args.room)

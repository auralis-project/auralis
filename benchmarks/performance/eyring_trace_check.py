"""Time the ray and diffuse parts of room responses on a warm native engine."""
import argparse
from dataclasses import replace
from statistics import median
from time import perf_counter

import numpy as np

from benchmarks.bras.rooms.room_protocol import room_inputs
from auralis.engine.air import air_attenuation_db_per_m, config_speed_of_sound
from auralis.engine.geometry import surface_dims
from auralis.engine.native import NativeEngine, find_gpu_library, gpu_available
from auralis.engine.pipeline import effective_max_bounces
from auralis.engine.project import build_config, build_scene
from auralis.engine.stochastic import bind_trace


def measure(room, cuda, repeats):
    """Rotate the trace order, measuring all pairs in seconds after one warm-up."""
    base, man, _ = room_inputs(room)
    scene = build_scene(man, str(base))
    cfg = build_config(man)
    c = config_speed_of_sound(cfg)
    air = air_attenuation_db_per_m(temperature_c=cfg.temperature_c,
                                   humidity_percent=cfg.humidity_percent)
    n = int(np.ceil(cfg.max_time / cfg.bin_dt))
    cap = effective_max_bounces(scene, cfg, cfg.max_time, c)
    dims = surface_dims(scene)
    engine = NativeEngine(scene, lib_path=find_gpu_library() if cuda else None)
    pairs = [(p["source"], p["receiver"]) for p in man["pairs"]]
    modes = {"eyring_tail=False": cfg, "eyring_tail=True": replace(cfg, eyring_tail=True)}
    if room == "CR1":
        from benchmarks.bras.rooms.coupled_check import opening
        door = opening(base, 3)
        modes["coupled"] = replace(cfg, coupled_tail=door)
        modes["directional"] = replace(cfg, coupled_tail={**door, "trace_directions": True})
    times = {key: [] for key in modes}
    try:
        for iteration in range(repeats + 1):
            order = list(modes)
            first = (iteration + 1) % len(order)
            for key in order[first:] + order[:first]:
                start = perf_counter()
                trace = bind_trace(scene, engine, modes[key])
                for src, rcv in pairs:
                    hist, _dirs, stats = trace(
                        src, rcv, cfg.n_rays, cap, cfg.max_time, cfg.bin_dt, n, c, air,
                        spec_exclude_order=cfg.ism_order, rbs=dims, dirs4=np.zeros((n, 15)))
                    if stats["rays"] != cfg.n_rays or not np.isfinite(hist).all():
                        raise RuntimeError("Incomplete trace")
                elapsed = perf_counter() - start
                if iteration:
                    times[key].append(elapsed)
    finally:
        engine.close()
    print(room, len(pairs), "pairs at", cfg.n_rays, "rays per pair")
    for mode, samples in times.items():
        print(f"{mode} median {median(samples):.4f} s", samples)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("room", choices=("CR1", "CR2", "CR3", "CR4"))
    parser.add_argument("--cuda", action="store_true")
    parser.add_argument("--repeats", type=int, default=5)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("Use at least one timed run")
    if args.cuda and not gpu_available():
        parser.error("CUDA tracer unavailable")
    measure(args.room, args.cuda, args.repeats)

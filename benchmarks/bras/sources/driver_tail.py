"""Compare stochastic and analytical octave energies during the Eyring fade."""
import argparse

import numpy as np

from benchmarks.bras.rooms.room_curves import chart_inputs
from auralis.engine.air import air_attenuation_db_per_m, config_speed_of_sound
from auralis.engine.bands import CENTERS
from auralis.engine.diffuse import mixing_window
from auralis.engine.eyring import enclosure, energy
from auralis.engine.geometry import surface_dims
from auralis.engine.native import NativeEngine, find_gpu_library, gpu_available
from auralis.engine.pipeline import effective_max_bounces
from auralis.engine.project import build_config, build_scene
from auralis.engine.stochastic import bind_trace


def measure(room, cuda):
    """Return delay and fade in seconds and linear energy ratios at the middle height."""
    base, man, _ = chart_inputs(room)
    scene = build_scene(man, str(base))
    cfg = build_config(man)
    c = config_speed_of_sound(cfg)
    air = air_attenuation_db_per_m(temperature_c=cfg.temperature_c,
                                   humidity_percent=cfg.humidity_percent)
    n = int(np.ceil(cfg.max_time / cfg.bin_dt))
    cap = effective_max_bounces(scene, cfg, cfg.max_time, c)
    dims = surface_dims(scene)
    volume, loss = enclosure(scene)
    times = (np.arange(n) + .5) * cfg.bin_dt
    predicted = energy(volume, loss + np.log(10.) / 10 * air, c, cfg.bin_dt, n)
    delay, fade = mixing_window(scene, 0., c)
    ratios = []
    engine = NativeEngine(scene, lib_path=find_gpu_library() if cuda else None)
    try:
        trace = bind_trace(scene, engine, cfg)
        for pair in man["pairs"]:
            src, rcv = pair["source"], pair["receiver"]
            start = delay + np.linalg.norm(np.subtract(src, rcv)) / c
            hist, _, stats = trace(
                src, rcv, cfg.n_rays, cap, start + fade, cfg.bin_dt, n, c, air,
                spec_exclude_order=3, rbs=dims, dirs4=np.zeros((n, 15)))
            mask = (times >= start) & (times < start + fade)
            observed = hist[:, mask].sum(axis=1)
            model = predicted[:, mask].sum(axis=1)
            if stats["rays"] != cfg.n_rays or not (np.all(observed > 0) and np.all(model > 0)):
                raise RuntimeError("Incomplete trace or missing overlap energy")
            ratios.append(observed / model)
    finally:
        engine.close()
    return delay, fade, np.stack(ratios)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("room", choices=("CR2", "CR4"))
    parser.add_argument("--cuda", action="store_true")
    args = parser.parse_args()
    if args.cuda and not gpu_available():
        parser.error("CUDA tracer unavailable")
    delay, fade, ratios = measure(args.room, args.cuda)
    print(f"Delay {delay * 1000:.2f} ms, fade {fade * 1000:.2f} ms")
    for band, ratio in zip(CENTERS, ratios.T):
        print(f"{band:g} Hz mean ratio {10*np.log10(ratio.mean()):+.2f} dB")

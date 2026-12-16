"""Measure the contribution of omitted first reflections to late binaural correlation."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from benchmarks.validation.rendering.spatial_check import bench, reflection_options
from auralis.engine.air import config_speed_of_sound
from auralis.engine.geometry import extract_planes
from auralis.engine.ism import compute_image_sources
from auralis.engine.native import NativeEngine


def arrivals(room, emitters, head, order=1):
    """Return additional paths of the given order at least 80 ms after direct sound."""
    _, base, filename = bench.ROOMS[room]
    manifest = json.loads((Path(base) / filename).read_text())
    scene = bench.build_scene(manifest, base)
    cfg = bench.build_config(manifest)
    c = config_speed_of_sound(cfg)
    planes, ids = extract_planes(scene, scene.n_tris)
    tracer = NativeEngine(scene)
    paths = {}
    try:
        for name, pos in emitters.items():
            direct = np.linalg.norm(pos - head) / c
            # This check asks only about visibility and time of flight.
            events = compute_image_sources(scene, planes, ids, tracer, pos, head, order,
                                           np.zeros(7), c, min_amp=0.)
            paths[name] = [("/".join(map(str, e.planes)), e.time - direct) for e in events
                           if e.order == order and max(e.planes) >= cfg.max_planes
                           and e.time - direct >= bench.EARLY_S]
    finally:
        tracer.close()
    return paths


def nyquist_bound(x):
    """Bound the IACC change from splitting the Nyquist bin in the legacy interpolation."""
    # Padding a real spectrum turns the Nyquist bin into a conjugate pair.
    # The extra cosine has this amplitude before maximizing over lag.
    nfft = 1 << (2 * len(x) - 1).bit_length()
    nyquist = x[::2].sum(axis=0) - x[1::2].sum(axis=0)
    return abs(np.prod(nyquist)) / (nfft * np.prod(np.linalg.norm(x, axis=0)))


def metrics(octave, fs, onset, delay):
    """Return late IACC, 80 to 200 ms IACC and late energy fraction near the path."""
    start = onset + int(bench.EARLY_S * fs)
    stop = onset + int(.2 * fs)
    late = octave[start:]
    energy = np.sum(late**2)
    if stop > len(octave) or energy <= 0 or not np.isfinite(energy):
        raise ValueError("Invalid or short binaural response")
    share = None
    if delay is not None:
        a = max(start, onset + round((delay - .0025) * fs))
        b = onset + round((delay + .0025) * fs)
        if b > len(octave):
            raise ValueError("Path exceeds the response duration")
        share = np.sum(octave[a:b]**2) / energy
    result = [bench.iacc(late, fs), bench.iacc(octave[start:stop], fs)]
    if not np.isfinite(result).all():
        raise ValueError("Silent ear or time window")
    bound = max(nyquist_bound(late), nyquist_bound(octave[start:stop]))
    return [*result, share, bound]


def analyse(data, fs, paths):
    """Split both ears into the benchmark octaves, using the onset of each response."""
    result = {}
    for name in sorted(data):
        ears = data[name][:, :2]
        onset = bench.LT.onset(ears, fs)
        bands = np.stack([bench.rm.octave_split(ear, fs, bench.OCT) for ear in ears.T], axis=-1)
        # Keep one window per response, selected from the model before reading the waveform.
        plane, delay = min(paths[name], key=lambda p: p[1], default=(None, None))
        for hz, band in zip(bench.OCT, bands):
            result[name, hz] = [plane, delay, *metrics(band, fs, onset, delay)]
    return result


def compare(room, control, expanded, seeds, order=1):
    """Replay cached float32 simulations and verify both aggregate IACC scores."""
    measured, sources, head, fs = bench.measured(room)
    paths = arrivals(room, sources, head, order)
    eq = bench.LT.on_axis_fir(bench.LT.qsc(), fs)
    reference = analyse(measured, fs, paths)
    variants = [reflection_options(room, level) for level in (order - 1, order)]
    for seed in seeds:
        for full, folder in enumerate((Path(str(control).format(seed=seed)), expanded)):
            options = dict(seed=seed, **variants[full])
            records = json.loads((folder / f"{room}.json").read_text())
            rec, = [r for r in records if r["room"] == room and r["options"] == options]
            tag = "".join(f"_{key}{v}" for key, v in sorted(options.items()))
            raw = {}
            for name in sources:
                wav, rate = bench.read_wav(str(folder / f"{room}_{name}{tag}_sim.wav"))
                if rate != fs:
                    raise ValueError("Sample rates differ")
                raw[name] = wav.astype(float)
            sim, _, _ = bench.prepare(raw, measured, fs, eq)
            rendered = analyse(sim, fs, paths)
            errors = np.array([np.subtract(rendered[k][2:4], reference[k][2:4])
                               for k in reference])
            expected = rec["errors"]
            np.testing.assert_allclose(np.mean(abs(errors), axis=0),
                                       [expected["iacc_l"], expected["iacc_windows"][0]],
                                       rtol=0, atol=1e-10)
            for key, (plane, delay, *target) in reference.items():
                timing = None if delay is None else round(delay * 1000, 5)
                scores = [None if v is None else round(v, 8) for v in target + rendered[key][2:]]
                yield [room, seed, full, *key, len(paths[key[0]]), plane, timing, *scores]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("room", choices=list(bench.ROOMS))
    parser.add_argument("control", help="previous order or --frames, optionally with {seed}")
    parser.add_argument("expanded", type=Path, help="folder with the requested reflection order")
    parser.add_argument("--order", type=int, choices=(1, 2), default=1)
    parser.add_argument("output", type=Path)
    parser.add_argument("--scenes")
    parser.add_argument("--seeds", nargs="+", type=int, default=[1234, 1235, 1236])
    args = parser.parse_args()
    if args.scenes:
        bench.SCENES = args.scenes
    with args.output.open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        flag = "all_first" if args.order == 1 else "all_second"
        writer.writerow(["room", "seed", flag, "source", "hz", "extra_late_paths",
                         "first_plane", "delay_ms", "ref_iacc", "ref_80_200", "ref_share",
                         "ref_bound", "sim_iacc", "sim_80_200", "sim_share", "sim_bound"])
        writer.writerows(compare(args.room, args.control, args.expanded, args.seeds, args.order))

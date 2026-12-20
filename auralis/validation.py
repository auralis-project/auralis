"""Small acoustic checks and comparisons with saved validation runs."""

import json
import sys
from contextlib import redirect_stdout
from pathlib import Path


def _check_engine(requested, actual):
    expected = "cuda" if requested == "gpu" else "native"
    if actual != expected:
        raise RuntimeError(f"Expected {expected} backend, received {actual}")


def _room_paths(args, reverse=False):
    import numpy as np

    from .engine.geometrical.ism import compute_direct, compute_image_sources
    from .engine.geometry import extract_planes, make_shoebox
    from .engine.pipeline import _select_engine

    dims = np.array([4.0, 3.0, 2.8])
    scene = make_shoebox(dims)
    for attr in ("absorption", "scattering", "transmission"):
        getattr(scene, attr).fill(0)
    s, r = np.array([0.8, 1.1, 1.4]), np.array([2.4, 1.6, 1.1])
    if reverse:
        s, r = r, s
    backend, engine, tracer = _select_engine(scene, args.engine)
    try:
        _check_engine(args.engine, backend)
        air = np.zeros(7)
        direct = compute_direct(scene, tracer, s, r, air, 343.0)
        events = compute_image_sources(scene, *extract_planes(scene), tracer, s, r, 1, air, 343.0)
    finally:
        if engine is not None:
            engine.close()
    images = [s]
    for axis in range(3):
        for wall in (0.0, dims[axis]):
            image = s.copy()
            image[axis] = 2 * wall - image[axis]
            images.append(image)
    return [direct, *sorted(events, key=lambda e: e.time)], np.sort(
        np.linalg.norm(np.asarray(images) - r, axis=1)
    )


def _free(args):
    import numpy as np

    events, distances = _room_paths(args)
    direct, d = events[0], distances[0]
    delay = direct.time - d / 343.0
    return {
        "level_db": abs(20 * np.log10(d * direct.amps[0])),
        "delay_us": abs(delay) * 1e6,
        "phase_1khz_deg": abs(delay) * 360000,
    }


def _shoebox(args):
    import numpy as np

    events, distances = _room_paths(args)
    if len(events) != 7:
        raise ValueError("Expected direct sound and six first-order reflections")
    dt = np.array([e.time for e in events[1:]]) - distances[1:] / 343.0
    gain = np.stack([e.amps for e in events[1:]]) * distances[1:, None]
    return {"max_delay_us": 1e6 * abs(dt).max(), "max_level_db": abs(20 * np.log10(gain)).max()}


def _reciprocity(args):
    import numpy as np

    def transfer(reverse):
        events, _ = _room_paths(args, reverse)
        f = np.arange(250, 8001, 250)
        return sum(e.amps[0] * np.exp(-2j * np.pi * f * e.time) for e in events)

    a, b = transfer(False), transfer(True)
    return {"relative_l2": np.linalg.norm(a - b) / np.linalg.norm(a)}


def _sphere(args):
    import numpy as np

    from .engine.acoustics.radiator import sphere_scene
    from .engine.wave.exterior import rigid_mesh_response
    from .sphere import rigid_sphere_response

    angles = np.linspace(0, np.pi, 17)
    sources = 0.30 * np.stack([np.cos(angles), np.sin(angles), np.zeros_like(angles)], axis=1)
    frequencies = np.array([250.0, 750.0, 1250.0, 1750.0])
    triangles = sphere_scene(0.0875, 0, subdivisions=2).tri_verts.astype(float)
    ref = rigid_sphere_response(frequencies, angles, 0.0875, 0.30, 0.13)
    observed = rigid_mesh_response(
        triangles,
        sources,
        np.array([[0.13, 0, 0]]),
        np.array([-1]),
        frequencies,
        engine=args.engine,
    )[:, 0]
    return {"relative_l2": np.linalg.norm(observed - ref) / np.linalg.norm(ref)}


def _cylinder(args):
    """Check infinite rigid cylinder scattering against a separate line-source solution."""
    import numpy as np
    from scipy.special import h2vp, hankel2, jvp

    # Unit radius, ka=2. Plane wave exp(-ikx), outgoing H(2).
    theta = np.arange(64) * (2 * np.pi / 64)
    wall = np.column_stack([np.cos(theta), np.sin(theta)])
    sources = 0.6 * wall
    delta = wall[:, None] - sources
    d = np.linalg.norm(delta, axis=-1)
    normal = np.sum(delta * wall[:, None], axis=-1) / d
    rhs = 2j * wall[:, 0] * np.exp(-2j * wall[:, 0])
    strength = np.linalg.solve(-2 * hankel2(1, 2 * d) * normal, rhs)
    probes = 1.5 * wall
    distance = np.linalg.norm(probes[:, None] - sources, axis=-1)
    scattered = hankel2(0, 2 * distance) @ strength
    n = np.arange(24)
    modes = -((-1j) ** n) * jvp(n, 2.0) / h2vp(n, 2.0) * hankel2(n, 3.0)
    modes[1:] *= 2
    exact = np.cos(theta[:, None] * n) @ modes
    return {"relative_l2": np.linalg.norm(scattered - exact) / np.linalg.norm(exact)}


def _wedge(args):
    import numpy as np

    from .engine.geometrical.diffraction import utd_coefficient

    # At the shadow boundary the UTD jump must cancel the lost geometrical ray.
    k = 2 * np.pi * np.array([250.0, 1000.0, 4000.0]) / 343
    boundary = 0.7 + np.pi

    def pressure(angle):
        return utd_coefficient(angle, 0.7, 1.5, k, 12 / 7) / np.sqrt(84.0)

    jump = pressure(boundary + 1e-6) - pressure(boundary - 1e-6)
    return {"jump_error": abs(abs(jump) * 7 - 1).max()}


def _piston(args):
    from types import SimpleNamespace

    import numpy as np
    from scipy.special import j1

    from .engine.acoustics.radiator import disc_cover

    solid = np.zeros((2, 45, 45), bool)
    solid[0] = True
    vox = SimpleNamespace(
        air=~solid, solid=solid, shape=solid.shape, dx=0.005, origin=[-0.0025, -0.11, -0.11]
    )
    grid = SimpleNamespace(vox=vox, cell_index=np.arange(solid.size).reshape(solid.shape))
    cells, weights = disc_cover(grid, 0.0, 0.0, 0.1)
    y = (np.unravel_index(cells, solid.shape)[1] - 22) * vox.dx
    x = 5 * np.sin(np.linspace(0.01, np.pi / 2, 64))
    far = np.exp(-1j * x[:, None] * y / 0.1) @ weights / weights.sum()
    return {"max_amplitude_error": abs(far - 2 * j1(x) / x).max()}


def _doppler(args):
    import numpy as np

    from .engine import (
        BakeConfig,
        MotionConfig,
        MovingSource,
        ReceiverDef,
        SceneData,
        Trajectory,
        render_moving,
    )
    from .engine.pipeline import config_speed_of_sound

    plane = np.array([[[-500.0, -500.0, -200.0], [500.0, -500.0, -200.0], [0.0, 500.0, -200.0]]])
    scene = SceneData(
        plane,
        np.zeros(1, np.int32),
        np.ones((1, 7), np.float32),
        np.zeros((1, 7), np.float32),
        np.zeros((1, 7), np.float32),
    )
    cfg = BakeConfig(
        n_rays=64, engine=args.engine, max_time=0.25, fs=24000, ism_order=0, diffraction=False
    )
    c = config_speed_of_sound(cfg)
    source = MovingSource("moving", Trajectory([0.0, 2.0], [[70.0, 0.0, 0.0], [10.0, 0.0, 0.0]]))
    receiver = ReceiverDef("fixed", np.zeros(3), forward=np.array([1.0, 0.0, 0.0]))
    dry = np.sin(2 * np.pi * 1000 * np.arange(2 * cfg.fs) / cfg.fs)
    signal, info = render_moving(scene, source, receiver, dry, MotionConfig(base=cfg))
    _check_engine(args.engine, info["engine_used"])
    middle = signal[cfg.fs // 2 : 3 * cfg.fs // 2].mean(axis=1)
    peak = np.argmax(abs(np.fft.rfft(middle * np.hanning(cfg.fs))))
    return {"pitch_error_hz": abs(peak - 1000 * c / (c - 30))}


def _hutubs(args):
    import numpy as np
    from scipy.spatial import cKDTree

    from .device import Device
    from .drtf import DRTF

    measured = DRTF.load(args.hutubs)
    if measured.ir.shape[1] != 2:
        raise ValueError("Use a two-ear HUTUBS SOFA file")
    if args.prediction:
        model = DRTF.load(args.prediction)
        distance = cKDTree(model.directions).query(measured.directions)[0]
        angle = np.degrees(2 * np.arcsin(np.minimum(distance.max() / 2, 1)))
        if angle > 0.01:
            raise ValueError(f"SOFA prediction misses a measured direction by {angle:.3f} degrees")
        if not np.isclose(model.distance, measured.distance, atol=1e-5):
            raise ValueError("Measured and predicted SOFA source distances differ")
    else:
        model = Device.sphere(0.0875)
        model.add_microphone("left", [0.0, 0.0875, 0.0])
        model.add_microphone("right", [0.0, -0.0875, 0.0])
        model = model.compute_drtf(
            measured.directions,
            measured.sample_rate,
            distance=measured.distance,
            taps=measured.ir.shape[-1],
        )
    return model.compare(measured)


def _bras_room(args):
    """Render a manifest and compare each pair to the measured octave columns."""
    import csv

    import numpy as np

    from .simulation import Simulation

    manifest, report = args.bras_room
    with report.open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    bands = ("125", "250", "500", "1k", "2k", "4k", "8k")
    labels = [
        ("T30", "T30_ref", "t30_s"),
        ("C50", "C50_ref", "c50_db"),
        ("Ts_ms", "Ts_ref", "ts_ms"),
        ("EDT", "EDT_ref", "edt_s"),
    ]
    measured = {(row["paire"], row["bande"]): row for row in rows}
    if not measured or len(measured) != len(rows):
        raise ValueError("Expected distinct BRAS pair and octave rows")
    sim = Simulation.from_manifest(manifest)
    sim.engine_overrides["engine"] = args.engine
    expected = {(f"{s.name}-{r.name}", b) for s, r in sim._pairs() for b in bands}
    if set(measured) != expected:
        raise ValueError("The BRAS report and manifest must cover the same pairs and octaves")
    results = sim.run(progress=False)
    if results.meta["wave_failed"]:
        raise RuntimeError("The BRAS wave solve did not complete")
    error = {metric: [] for _, _, metric in labels}
    for pair in results:
        _check_engine(args.engine, pair.engine_used)
        for i, band in enumerate(bands):
            row = measured[f"{pair.source}-{pair.receiver}", band]
            for key, column, metric in labels:
                target = float(row[column])
                prediction = pair[key][i]
                if not np.isfinite(target) or prediction is None:
                    raise ValueError(f"Missing {key} for {row['paire']} at {band} Hz")
                error[metric].append(abs(prediction - target))
    return {key: np.mean(values) for key, values in error.items()}


def _bras(args):
    if args.bras_room:
        return _bras_room(args)
    import numpy as np

    from .results import parameters

    measured, predicted = [parameters(str(path), channel=0) for path in args.bras]
    metrics = {}
    for key, name in (("T30", "t30_s"), ("C80", "c80_db"), ("EDT", "edt_s")):
        d = np.array(measured[key], float) - np.array(predicted[key], float)
        if np.isfinite(d).any():
            metrics[name] = np.mean(abs(d[np.isfinite(d)]))
    if not metrics:
        raise ValueError("No matching decay or clarity bands in the BRAS pair")
    return metrics


_CASES = {
    "free": _free,
    "sphere": _sphere,
    "cylinder": _cylinder,
    "wedge": _wedge,
    "shoebox": _shoebox,
    "piston": _piston,
    "doppler": _doppler,
    "reciprocity": _reciprocity,
    "hutubs": _hutubs,
    "bras": _bras,
}


def add_parser(sub):
    """Add the validation command without importing solver dependencies."""
    p = sub.add_parser("validate", help="compare physical checks with a previous run")
    p.add_argument("--suite", choices=["all", *_CASES], default="all")
    p.add_argument(
        "--engine",
        choices=["native", "gpu"],
        default="native",
        help="backend for ray tracing, motion and sphere mesh scattering",
    )
    p.add_argument("--hutubs", type=Path, help="measured two-ear SOFA")
    p.add_argument("--prediction", type=Path, help="simulated SOFA, default rigid sphere")
    bras = p.add_mutually_exclusive_group()
    bras.add_argument(
        "--bras-room",
        type=Path,
        nargs=2,
        metavar=("MANIFEST", "REPORT"),
        help="render a room and compare with BRAS measured octave data",
    )
    bras.add_argument(
        "--bras",
        type=Path,
        nargs=2,
        metavar=("MEASURED", "SIMULATED"),
        help="matching BRAS WAV pair, channel zero",
    )
    p.add_argument("--previous", type=Path, help="earlier JSON report")
    p.add_argument("-o", "--output", type=Path, help="save JSON report")


def command(args):
    """Write numerical errors and signed changes. Return nonzero for failed checks."""
    import math
    import os

    from . import __version__

    if args.prediction and not args.hutubs:
        raise ValueError("--prediction needs --hutubs")
    previous = json.loads(args.previous.read_text())["cases"] if args.previous else {}
    cases = {}
    for name, run in _CASES.items():
        if args.suite not in ("all", name):
            continue
        if (
            name == "bras"
            and not (args.bras or args.bras_room)
            or name == "hutubs"
            and not args.hutubs
        ):
            cases[name] = {"status": "skipped", "reason": f"Supply --{name} data"}
            continue
        backend = (
            args.engine
            if name in ("free", "sphere", "shoebox", "doppler", "reciprocity")
            else "cpu"
        )
        if name == "bras" and args.bras_room:
            backend = args.engine
        try:
            if backend == "gpu" and os.environ.get("AURALIS_GPU") == "0":
                raise RuntimeError("GPU validation is disabled by AURALIS_GPU=0")
            with redirect_stdout(sys.stderr):
                metrics = {k: float(v) for k, v in run(args).items()}
            if not all(map(math.isfinite, metrics.values())):
                raise ValueError("Non-finite error")
            entry = {"status": "measured", "backend": backend, "errors": metrics}
            if args.previous:
                old = previous.get(name, {}).get("errors", {})
                entry["delta"] = {k: v - old[k] for k, v in metrics.items() if k in old}
            cases[name] = entry
        except (ValueError, RuntimeError, OSError, ImportError, ArithmeticError, KeyError) as exc:
            cases[name] = {"status": "failed", "reason": str(exc)}
    report = {"version": __version__, "engine": args.engine, "cases": cases}
    text = json.dumps(report, indent=2, allow_nan=False)
    if args.output:
        args.output.write_text(text + "\n")
    print(text)
    return int(any(case["status"] == "failed" for case in cases.values()))

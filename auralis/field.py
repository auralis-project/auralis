"""Bake and interpolate directional room responses on two grids."""

from dataclasses import replace
from itertools import product

import numpy as np
from scipy.signal import fftconvolve
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

from .engine.rendering.ir_synthesis import sh_sn3d
from .engine.rendering.motion import _shift_rows


def _grid(points):
    grid = np.atleast_2d(np.asarray(points, float))
    if grid.ndim != 2 or grid.shape[1] != 3 or not len(grid) or not np.isfinite(grid).all():
        raise ValueError("Expected finite positions in metres, shape (count, 3)")
    return grid


def _weights(tree, point):
    distances, indices = tree.query(point, k=list(range(1, min(tree.n, 4) + 1)))
    if distances[0] == 0:
        return [(indices[0], 1.0)]
    w = distances[0] / distances
    return list(zip(indices, w / w.sum()))


def _rotate(response, quat, order):
    from .engine.rendering.ambidecode import virtual_layout

    dirs = virtual_layout(max(64, 3 * response.shape[1]))
    local = Rotation.from_quat(quat).apply(dirs, inverse=True)
    matrix = np.linalg.lstsq(sh_sn3d(dirs, order), sh_sn3d(local, order), rcond=None)[0]
    return response @ matrix


class AcousticField:
    """World-frame ACN/SN3D responses and direct and first-order path filters."""

    def __init__(
        self,
        source_grid,
        receiver_grid,
        responses,
        sample_rate,
        speed,
        planes,
        paths,
        error_map=None,
    ):
        self.source_grid = _grid(source_grid)
        self.receiver_grid = _grid(receiver_grid)
        self._trees = (cKDTree(self.source_grid), cKDTree(self.receiver_grid))
        self.responses = responses
        self.ir = responses[..., 0]
        self.sample_rate = int(sample_rate)
        self.speed = float(speed)
        self.order = int(np.sqrt(responses.shape[-1])) - 1
        self.planes = planes
        self._paths = paths
        self.error_map = np.asarray([] if error_map is None else error_map).reshape(-1, 8)

    @property
    def direct_samples(self):
        """Geometric delays in samples, including blocked paths."""
        delta = self.source_grid[:, None] - self.receiver_grid[None, :]
        return np.linalg.norm(delta, axis=-1) * (self.sample_rate / self.speed)

    def save(self, path):
        """Write a compressed NumPy archive with all path filters and validation errors."""
        with open(path, "wb") as stream:
            np.savez_compressed(
                stream,
                source_grid=self.source_grid,
                receiver_grid=self.receiver_grid,
                responses=self.responses,
                sample_rate=self.sample_rate,
                speed=self.speed,
                planes=self.planes,
                error_map=self.error_map,
                **self._paths,
            )

    @classmethod
    def load(cls, path):
        """Load a field saved by save()."""
        with np.load(path, allow_pickle=False) as archive:
            arrays = dict(archive)
        paths = {k: arrays.pop(k) for k in ("keys", "offsets", "samples")}
        return cls(**arrays, paths=paths)

    def _direction(self, source, receiver, index):
        n = self.planes[index, :3]
        image = source + 2 * (self.planes[index, 3] - source @ n) * n
        delta = image - receiver
        distance = np.linalg.norm(delta)
        if distance < 1e-6:
            raise ValueError("The source or its image coincides with the receiver")
        return delta / distance, distance

    def _interpolate(self, source, receiver):
        s, r = (np.asarray(p, float) for p in (source, receiver))
        sw, rw = (_weights(t, p) for t, p in zip(self._trees, (s, r)))
        out = np.zeros(self.responses.shape[2:])
        masks = []
        keys = self._paths["keys"]
        for (i, a), (j, b) in product(sw, rw):
            w = a * b
            out += w * self.responses[i, j]
            active = np.flatnonzero((keys[:, 0] == i) & (keys[:, 1] == j))
            masks.append(set(keys[active, 2]))
            if w == 1:
                continue
            for k in active:
                plane, start, first, last = keys[k, 2:]
                part = out[:, first:last]
                old, length = self._direction(self.source_grid[i], self.receiver_grid[j], plane)
                new, target = self._direction(s, r, plane)
                lo, hi = self._paths["offsets"][k : k + 2]
                pulse = self._paths["samples"][lo:hi]
                # Subtract each original path separately, even for simultaneous arrivals.
                old_sh = sh_sn3d(old, self.order)[:, first:last]
                part[start : start + len(pulse)] -= w * pulse[:, None] * old_sh
                delay = (target - length) / self.speed
                if abs(delay) * self.sample_rate >= len(out):
                    continue
                buffer = np.zeros(len(out))
                buffer[start : start + len(pulse)] = pulse
                moved = _shift_rows(buffer, [delay], self.sample_rate)[0]
                new_sh = sh_sn3d(new, self.order)[:, first:last]
                part += w * (length / target) * moved[:, None] * new_sh
        return out, any(m != masks[0] for m in masks), masks[0]

    def response(self, source, receiver, orientation=None):
        """Return (samples, channels) for two positions in m and a local-to-world xyzw pose."""
        result = self._interpolate(source, receiver)[0]
        return result if orientation is None else _rotate(result, orientation, self.order)

    def visibility_change(self, source, receiver):
        """True if contributing nodes disagree on direct or first reflection visibility."""
        return self._interpolate(source, receiver)[1]

    def render(self, sources, receivers, signals, orientations=None):
        """Convolve mono signals (sources, samples), returning (receivers, samples, channels)."""
        sources, receivers = _grid(sources), _grid(receivers)
        x = np.atleast_2d(np.asarray(signals, float))
        if x.ndim != 2 or len(x) != len(sources) or not x.shape[1]:
            raise ValueError("Provide one nonempty mono signal per source")
        poses = [None] * len(receivers) if orientations is None else np.atleast_2d(orientations)
        if len(poses) != len(receivers):
            raise ValueError("Provide one xyzw quaternion per receiver")
        return np.stack(
            [
                sum(
                    fftconvolve(dry[:, None], self.response(s, r, q), axes=0)
                    for dry, s in zip(x, sources)
                )
                for r, q in zip(receivers, poses)
            ]
        )


def _assemble(sources, receivers, sample, cfg, speed, planes):
    keys, pulses, offsets = [], [], [0]
    responses = []
    for i, s in enumerate(sources):
        row = []
        for j, r in enumerate(receivers):
            response, paths = sample(s, r)
            row.append(response)
            for index, start, first, last, pulse in paths:
                keys.append((i, j, index, start, first, last))
                pulses.append(pulse)
                offsets.append(offsets[-1] + len(pulse))
        responses.append(row)
    paths = {
        "keys": np.array(keys, int).reshape(-1, 6),
        "offsets": np.array(offsets),
        "samples": np.concatenate(pulses) if pulses else np.empty(0),
    }
    return AcousticField(sources, receivers, np.array(responses), cfg.fs, speed, planes, paths)


def _midpoints(grid):
    if len(grid) < 2:
        return []
    neighbours = cKDTree(grid).query(grid, k=min(5, len(grid)))[1]
    existing = set(map(tuple, grid))
    points = {
        tuple((grid[i] + grid[j]) / 2) for i, indices in enumerate(neighbours) for j in indices[1:]
    }
    return sorted(points - existing)


def _check(field, sample, tolerance):
    grids = [field.source_grid, field.receiver_grid]
    additions = [[], []]
    errors = []
    for axis, grid in enumerate(grids):
        for mid in _midpoints(grid):
            add = False
            for other in grids[1 - axis]:
                s, r = (other, mid) if axis else (mid, other)
                ref, paths = sample(s, r)
                estimate, change, visible = field._interpolate(s, r)
                error = np.linalg.norm(ref - estimate) / max(np.linalg.norm(ref), 1e-12)
                change = change or visible != {path[0] for path in paths}
                errors.append([*s, *r, error, int(change)])
                add |= error > tolerance or change
            if add:
                additions[axis].append(mid)
    field.error_map = np.asarray(errors).reshape(-1, 8)
    return additions


def bake_field(
    simulation,
    source_grid,
    receiver_grid,
    ambisonic_order=2,
    *,
    refine_steps=0,
    tolerance=0.2,
    validate=False,
):
    """Sample a simulation using its first source and receiver as templates.

    Coordinates are in metres. Refinement tests neighbouring midpoints against
    the solver and adds rows or columns above the relative L2 error tolerance.
    """
    from .engine.acoustics.reflection import build_admittance_table
    from .engine.pipeline import (
        PairResources,
        bake_pair,
        config_speed_of_sound,
        ensemble_low_bands,
        synthesis_air_model,
        synthesis_seed,
    )
    from .engine.presets import receiver_radii
    from .engine.project import build_scene
    from .engine.rendering.ir_synthesis import MAX_AMBI_ORDER, synthesize_mono
    from .engine.wave.crossover import design_crossover
    from .simulation import _choose_engine

    if ambisonic_order not in range(1, MAX_AMBI_ORDER + 1):
        raise ValueError(f"Choose an Ambisonic order from 1 to {MAX_AMBI_ORDER}")
    if not isinstance(refine_steps, int) or refine_steps < 0 or not 0 <= tolerance < np.inf:
        raise ValueError("Use a nonnegative refinement count and finite nonnegative tolerance")
    grids = [_grid(source_grid), _grid(receiver_grid)]
    for grid in grids:
        if len(np.unique(grid, axis=0)) != len(grid):
            raise ValueError("Field grids must have distinct nodes")
    manifest = simulation.manifest()
    scene = build_scene(manifest, "")
    cfg = simulation._config_of(manifest)
    _choose_engine(cfg)
    cfg.normalize = False
    # Match the simulation noise stream before selecting the saved channels.
    channels = (ambisonic_order + 1) ** 2
    cfg.ambisonic_order = max(ambisonic_order, min(cfg.ambisonic_order, 2))
    if cfg.wave_ambi_order > ambisonic_order:
        raise ValueError("Wave order exceeds requested field order")
    speed = config_speed_of_sound(cfg)
    air = synthesis_air_model(cfg, speed)
    table = None
    if cfg.complex_reflection:
        table = build_admittance_table(scene.absorption, getattr(scene, "mat_phys", None))
    src = simulation.sources[0].engine_def()
    rec = simulation.receivers[0].engine_def()
    offset = None if src.position_low is None else src.position_low - src.position
    cache = {}
    resources = PairResources()

    radii = {}

    def prepare(sources, receivers):
        sources = [s for s in sources if any((*s, *r) not in cache for r in receivers)]
        receivers = [r for r in receivers if any((*s, *r) not in cache for s in sources)]
        if not len(sources) or not len(receivers):
            return
        listeners = [
            replace(rec, name=f"R{j}", position=np.asarray(r)) for j, r in enumerate(receivers)
        ]
        values = receiver_radii(listeners, scene.tri_verts, cfg.rcv_radius)
        radii.update({tuple(r.position): values[r.name] for r in listeners})
        if cfg.fdtd:
            emitters = [
                replace(
                    src,
                    name=f"S{i}",
                    position=np.asarray(s),
                    position_low=None if offset is None else s + offset,
                )
                for i, s in enumerate(sources)
            ]
            bands = ensemble_low_bands(scene, emitters, listeners, cfg)
            for emitter, s in zip(emitters, sources):
                low, _ = bands[emitter.name]
                for listener, r in zip(listeners, receivers):
                    sample(s, r, low.get(listener.name))

    def sample(s, r, low=None):
        key = (*s, *r)
        if key in cache:
            return cache[key]
        src.position, rec.position = np.asarray(s), np.asarray(r)
        if offset is not None:
            src.position_low = src.position + offset
        result = bake_pair(
            scene,
            src,
            rec,
            cfg,
            low={rec.name: low},
            rcv_radius=radii[tuple(r)],
            resources=resources,
        )
        paths = []
        cutoff = result.stats.get("fdtd_fc")
        seed = synthesis_seed(cfg, src.position, rec.position)
        for ev in result.events:
            if cfg.wave_only or not np.any(ev.amps):
                continue
            if ev.kind == "direct":
                index = 0
            elif ev.kind == "specular" and ev.order == 1:
                index = ev.planes[0] + 1
            else:
                continue
            pulse = synthesize_mono(
                [ev],
                np.zeros_like(result.hist),
                cfg.bin_dt,
                cfg.fs,
                seed=seed,
                adm_table=table,
                air_model=air,
            )
            # Wave probes replace the lowest channels below the crossover.
            width = (cfg.wave_ambi_order + 1) ** 2 if cutoff else 0
            components = [(width, channels, pulse)]
            if cutoff:
                _, hp, delay = design_crossover(cutoff, cfg.fs)
                high = np.convolve(pulse, hp)[delay : delay + len(pulse)]
                components.append((0, width, high))
            for first, last, component in components:
                nz = np.flatnonzero(component)
                if len(nz) and first < last:
                    taps = component[nz[0] : nz[-1] + 1].copy()
                    paths.append((index, nz[0], first, last, taps))
        cache[key] = (result.ambi[:, :channels], paths)
        return cache[key]

    try:
        resources.select(scene, cfg.engine)
        planes = np.array(
            [[0.0] * 4] + [[*p.normal, p.d] for p in resources.patches(cfg.max_planes)[0]]
        )
        prepare(*grids)
        for step in range(refine_steps + 1):
            field = _assemble(*grids, sample, cfg, speed, planes)
            if step == refine_steps and not validate:
                return field
            prepare(_midpoints(grids[0]), grids[1])
            prepare(grids[0], _midpoints(grids[1]))
            additions = _check(field, sample, tolerance)
            if step == refine_steps or not any(additions):
                return field
            prepare(*additions)
            grids = [
                np.vstack([grid, extra]) if extra else grid for grid, extra in zip(grids, additions)
            ]
    finally:
        resources.close()

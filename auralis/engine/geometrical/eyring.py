"""Diffuse energy after mixing in a closed room with Eyring absorption data."""

import numpy as np

from ..rendering.diffuse import mixing_window
from ..acoustics.directivity import Directivity
from .stochastic import MOMENT4_EXPONENTS


def enclosure(scene):
    """Return volume in m³ and octave energy loss in nepers per metre."""
    if scene.transmission.any():
        raise ValueError("The Eyring tail needs opaque walls")
    v = scene.tri_verts.astype(float)
    v -= v.mean(axis=(0, 1))
    normal = .5 * np.cross(v[:, 1] - v[:, 0], v[:, 2] - v[:, 0])
    area = np.linalg.norm(normal, axis=1)
    # Each projection gives the enclosed volume by the divergence theorem.
    # The median limits the effect of small gaps in an imported mesh.
    projections = (v.mean(axis=1) * normal).sum(axis=0)
    volume = abs(np.median(projections))
    if (volume <= 0 or np.ptp(projections) > .05 * volume
            or np.linalg.norm(normal.sum(axis=0)) > .01 * area.sum()):
        raise ValueError("The Eyring tail needs a closed room with consistent face winding")
    alpha = np.average(scene.absorption[scene.tri_mat], weights=area, axis=0)
    if np.any((alpha < 0) | (alpha > 1)):
        raise ValueError("Eyring absorption must be between zero and one")
    with np.errstate(divide="ignore"):
        loss = -np.log1p(-alpha) * area.sum() / (4 * volume)
    return volume, loss


def energy(volume, loss, c, dt, bins, power=1.):
    """Integrate diffuse energy per time bin in inverse square metres, including air."""
    rate = np.asarray(loss) * c
    width = np.full_like(rate, dt, dtype=float)
    np.divide(-np.expm1(-rate * dt), rate, out=width, where=rate > 0)
    # One direct ray at distance r has energy 1/r². A uniform field then has
    # energy density 4 pi c / V per second, integrated over all directions.
    level = 4 * np.pi * c / volume * power * width
    finite = np.where(np.isfinite(rate), rate, 0.)
    return level[:, None] * np.exp(-finite[:, None] * (np.arange(bins) * dt))


def _isotropic():
    """Fourth moments of a uniform arrival direction on the unit sphere."""
    even = (MOMENT4_EXPONENTS % 2 == 0).all(axis=1)
    return np.where(MOMENT4_EXPONENTS.max(axis=1) == 4, .2, even / 15.)


def _keep_directions(hist, mixed, dirs, dirs4, octaves):
    """Scale traced angular distributions to the new energy and count empty bins."""
    if octaves is None:
        before = hist.sum(axis=0)
        after = mixed.sum(axis=0)
    else:
        before, after = hist.T, mixed.T
    scale = np.divide(after, before, where=before > 0, out=np.zeros_like(after))
    missing = (before == 0) & (after > 0)
    if octaves is None:
        dirs *= scale[:, None]
        if dirs4 is not None:
            dirs4 *= scale[:, None]
            dirs4[missing] = after[missing, None] * _isotropic()
    else:
        octaves *= scale[:, :, None]
        octaves[missing, 3:] = after[missing, None] * _isotropic()
        total = octaves.sum(axis=1)
        dirs[:] = total[:, :3]
        dirs4[:] = total[:, 3:]
    return np.count_nonzero(missing)


def match_energy(hist, diffuse, times, start, fade):
    """Match octave energy over the fade in seconds. Keep silent or unsampled bands unchanged."""
    overlap = (times >= start) & (times < start + fade)
    traced = hist[:, overlap].sum(axis=1)
    target = diffuse[:, overlap].sum(axis=1)
    active = (traced > 0) & (target > 0)
    if np.any(~active & diffuse.any(axis=1)):
        print("[Auralis] WARNING: no overlap energy for some bands, "
              "keeping the Eyring level there", flush=True)
    scale = np.divide(traced, target, out=np.ones_like(target), where=active)
    return diffuse * scale[:, None]


def bind_tail(scene, trace, tracer, coupled=None, *, match=False):
    """Share the enclosure calculation across receivers of the same trace."""
    from ..pipeline import is_open_scene

    directional = False
    if coupled is None:
        volume, loss = enclosure(scene)
    else:
        from .coupled import exchange, partition
        params = dict(coupled)
        directional = params.pop("trace_directions", False)
        if not isinstance(directional, bool):
            raise ValueError("trace_directions must be a boolean")
        rooms = partition(scene, **params)
    checked = set()
    windows = {}
    warned = False

    def run(src, rcv, n_rays, max_bounces, max_time, bin_dt, n_bins, speed_of_sound,
            air_db_per_m, *, dirs4=None, octave_moments=None, **options):
        nonlocal warned
        c = speed_of_sound
        origin = tuple(src)
        if origin not in checked:
            if is_open_scene(scene, tracer, src):
                raise ValueError("The Eyring tail needs a closed room")
            checked.add(origin)
        if c not in windows:
            windows[c] = mixing_window(scene, 0., c)
        delay, fade = windows[c]
        start = np.linalg.norm(np.subtract(src, rcv)) / c + delay
        end = max_time if directional else min(max_time, start + fade)
        hist, dirs, stats = trace(
            src, rcv, n_rays, max_bounces, end, bin_dt, n_bins, c, air_db_per_m,
            dirs4=dirs4, octave_moments=octave_moments, **options)
        if max_time <= start:
            return hist, dirs, stats
        table = options.get("dir_table")
        power = Directivity(table).mean_q() if table is not None else 1.
        air = np.log(10.) / 10 * np.asarray(air_db_per_m)
        times = (np.arange(n_bins) + .5) * bin_dt
        weight = np.sin(.5 * np.pi * np.clip((times - start) / fade, 0., 1.))**2
        if coupled is None:
            diffuse = energy(volume, loss + air, c, bin_dt, n_bins, power)
            if match:
                diffuse = match_energy(hist, diffuse, times, start, fade)
            tail = diffuse * weight
        else:
            tail = exchange(rooms, src, rcv, air, c, bin_dt, n_bins, power) * weight
        if directional:
            mixed = hist * (1 - weight) + tail
            missing = _keep_directions(hist, mixed, dirs, dirs4, octave_moments)
            if missing and not warned:
                print(f"[Auralis] WARNING: no traced directions in {missing} coupled tail bins, "
                      "using isotropic energy there", flush=True)
                warned = True
            return mixed, dirs, stats
        hist *= 1 - weight
        hist += tail
        dirs *= (1 - weight)[:, None]
        if dirs4 is not None:
            isotropic = _isotropic()
            dirs4 *= (1 - weight)[:, None]
            dirs4 += tail.sum(axis=0)[:, None] * isotropic
            if octave_moments is not None:
                octave_moments *= (1 - weight)[:, None, None]
                octave_moments[:, :, 3:] += tail.T[:, :, None] * isotropic
        return hist, dirs, stats

    return run

"""Bake pipeline: scene in, impulse response and metrics out."""

from __future__ import annotations

import hashlib
import time as _time
from collections import OrderedDict
from dataclasses import replace
from typing import Callable, List, Optional

import numpy as np

from .propagation.air import air_attenuation_db_per_m, config_speed_of_sound
from .geometrical.diffraction import (
    compute_diffraction, compute_double_diffraction, edge_pairs, extract_edges,
)
from .acoustics.directivity import Directivity, as_directivity
from .acoustics.bands import CENTERS, LABELS, N_BANDS
from .geometry import NumpyRaycaster, SceneData, extract_planes
from .rendering.ir_synthesis import EventFilters, synthesize_binaural, synthesize_stereo
from .acoustics.level import level_stats
from .gpu.memory import WaveMemoryError
from .geometrical.ism import AcousticEvent, MirrorCache, compute_direct, compute_image_sources
from .acoustics.metrics import compute_metrics, events_to_hist
from .geometrical.stochastic import bind_trace
from .config import SourceDef, ReceiverDef, BakeConfig, BakeResult
from .acoustics.hybrid import wave_bands, wave_omni_lp, wave_only_metrics, hybrid_level_shift_db
from .rendering.probes import (
    wave_ear_half, HEAD_PROBES, _wave_head_on, wave_head_probes, head_probe_spacing, _head_order,
    _HEAD_DECODERS, wave_head_ambi, wave_head_decode, _omni_low, _fuse_ambi_w, wave_source_pattern,
    wave_source_gains_db, _wave_spectrum, _probe_spectrum, wave_probes, _decode_probes, _ear_probes,
)

try:
    from . import native as _native
except Exception:                                    # pragma: no cover
    _native = None


def effective_max_bounces(scene: SceneData, cfg, max_time: float, c: float) -> int:
    """The tracer's bounce cap for an IR of max_time.

    Never below cfg.max_bounces, and at least twice the reflections a ray meets in max_time
    (mean free path 4V/S, bounded to 20000). energy_cap's roulette already ends rays without
    bias. A cap that binds before max_time cuts the tail of a reverberant room."""
    tv = np.asarray(scene.tri_verts, dtype=np.float64).reshape(-1, 3, 3)
    area = float(0.5 * np.linalg.norm(np.cross(tv[:, 1] - tv[:, 0], tv[:, 2] - tv[:, 0]),
                                      axis=1).sum())
    base = int(cfg.max_bounces)
    if area <= 0.0 or max_time <= 0.0:
        return base
    mfp = max(4.0 * _scene_volume_hint(scene) / area, 0.05)
    need = int(np.ceil(2.0 * c * float(max_time) / mfp))
    return max(base, min(need, 20000))


def warn_bounce_cap(stats: dict, cap: int, label: str = "") -> None:
    """Warn when the rays met the bounce cap on average: late energy is then missing."""
    if float(stats.get("mean_bounces", 0.0)) >= 0.95 * cap:
        print("[Auralis] WARNING: %sthe rays met the bounce cap (%d, mean %.0f) before the end "
              "of the IR: the late tail is truncated; raise BakeConfig.max_bounces."
              % (label + ": " if label else "", cap, float(stats["mean_bounces"])), flush=True)


def _scene_volume_hint(scene: SceneData) -> float:
    """Approximate volume (m^3): bounding box x 0.85."""
    tv = np.asarray(scene.tri_verts, dtype=np.float64).reshape(-1, 3)
    ext = tv.max(axis=0) - tv.min(axis=0)
    return float(max(np.prod(np.maximum(ext, 0.1)) * 0.85, 1.0))


def eyring_time_hint(scene: SceneData, speed_c: float) -> float:
    """1.5 x the Eyring RT at 500 Hz - 1 kHz plus the bbox diagonal's flight time, clamped to
    [0.5, 8] s: the reverberation hint of the automatic transition (Schroeder frequency)."""
    lo, hi = scene.bbox()
    V = float(np.prod(np.maximum(hi - lo, 1e-3)))
    S = float(scene.triangle_areas().sum())
    if S <= 0:
        return 1.0
    areas = scene.triangle_areas()
    a_mid = scene.absorption[:, 2:4].mean(axis=1)     # 500 Hz - 1 kHz
    abar = float((areas * a_mid[scene.tri_mat]).sum() / areas.sum())
    abar = float(np.clip(abar, 0.01, 0.99))
    t_ey = 0.161 * V / (-S * np.log(1.0 - abar)) * (343.0 / speed_c)
    diag = float(np.linalg.norm(hi - lo))
    return float(np.clip(1.5 * t_ey + diag / speed_c, 0.5, 8.0))


def estimate_max_time(scene: SceneData, speed_c: float) -> float:
    """Automatic IR length (s): eyring_time_hint, but never below 1 s.

    Eyring assumes a diffuse field. A small room with its absorption on the floor and the
    ceiling can decay twice as slowly, and a shorter response would leave its T30
    unmeasurable."""
    return max(eyring_time_hint(scene, speed_c), 1.0)


def _select_engine(scene: SceneData, mode: str):
    """Returns (name, engine_or_None, tracer) for mode auto | gpu |
    native | python; auto falls back GPU -> native CPU -> Python."""
    if mode in ("auto", "gpu") and _native is not None:
        gp = _native.find_gpu_library() if _native.gpu_available() else None
        if gp is not None:
            try:
                eng = _native.NativeEngine(scene, lib_path=gp)
                return "cuda", eng, eng
            except Exception as exc:
                if mode == "gpu":
                    raise
                print("[Auralis] GPU unavailable (%s): falling back to "
                      "the native CPU engine" % exc)
        elif mode == "gpu":
            raise OSError("engine 'gpu' requested but libauralis_cuda "
                          "is missing or no GPU is present (see "
                          "native/build_cuda.sh)")
    if mode in ("auto", "native") and _native is not None:
        try:
            eng = _native.NativeEngine(scene)
            return "native", eng, eng
        except Exception:
            if mode == "native":
                raise
    return "python", None, NumpyRaycaster(scene)


_SCENE_CACHE: "OrderedDict" = OrderedDict()
_SCENE_CACHE_SIZE = 8


_OPEN_TOLD = set()


def resolve_spherical(scene: SceneData, cfg, tracer, src) -> bool:
    """BakeConfig.spherical_reflection resolved. None turns it on when more than 5 % of 256
    test rays from the source escape the model (an open scene), and says so once."""
    v = getattr(cfg, "spherical_reflection", None)
    if v is not None:
        return bool(v)
    out, n = _escaping_rays(scene, tracer, src)
    on = out > 0.05 * n
    key = (id(scene), on)
    if on and key not in _OPEN_TOLD:
        _OPEN_TOLD.add(key)
        print("[Auralis] open scene (%d of %d test rays escape): spherical-wave reflections and "
              "ground paths around edges are on" % (out, n), flush=True)
    return on


def is_open_scene(scene: SceneData, tracer, src) -> bool:
    """More than 5 % of 256 test rays from the source escape the model."""
    out, n = _escaping_rays(scene, tracer, src)
    return out > 0.05 * n


def _escaping_rays(scene: SceneData, tracer, src):
    """Test rays from the source on a Fibonacci sphere that leave the model: (count, total)."""
    src = np.asarray(src, dtype=np.float64)
    tv = np.asarray(scene.tri_verts, dtype=np.float64).reshape(-1, 3)
    reach = 4.0 * float(np.linalg.norm(tv.max(axis=0) - tv.min(axis=0))) + 1.0
    n = 256
    i = np.arange(n) + 0.5
    z = 1.0 - 2.0 * i / n
    ph = np.pi * (1.0 + 5.0 ** 0.5) * i
    r = np.sqrt(1.0 - z * z)
    dirs = np.stack([r * np.cos(ph), r * np.sin(ph), z], axis=1)
    out = sum(1 for d in dirs if tracer.cast(src, d, reach)[0] < 0)
    return out, n


_WEATHER_TOLD = set()


def apply_weather(events, scene: SceneData, cfg, tracer, adm_table, tri_plane, src, rcv, air,
                  c: float, sph: bool, stats: dict):
    """BakeConfig.weather on the deterministic events of one pair (refraction.apply), in an
    open scene only."""
    if getattr(cfg, "weather", None) is None:
        return events
    open_scene = sph if getattr(cfg, "spherical_reflection", None) is None else \
        is_open_scene(scene, tracer, src)
    if not open_scene:
        if ("closed", id(scene)) not in _WEATHER_TOLD:
            _WEATHER_TOLD.add(("closed", id(scene)))
            print("[Auralis] weather IGNORED: closed room (the test rays do not escape); "
                  "refraction is an outdoor effect", flush=True)
        return events
    if not sph:
        raise ValueError("weather refraction needs the spherical-wave reflections: "
                         "spherical_reflection=False contradicts it")
    if cfg.fdtd and ("fdtd",) not in _WEATHER_TOLD:
        _WEATHER_TOLD.add(("fdtd",))
        print("[Auralis] weather: the wave band runs in still air; refraction acts above its "
              "transition only", flush=True)
    from .propagation import refraction
    return refraction.apply(events, scene, tracer, adm_table, tri_plane, src, rcv, air, c, cfg,
                            stats)


def resolve_turbulence(cfg, sph: bool, c: float):
    """BakeConfig.turbulence parsed, or None when unset or in a closed room (with a message)."""
    spec = getattr(cfg, "turbulence", None)
    if spec is None:
        return None
    if not sph:
        if "closed" not in _WEATHER_TOLD:
            _WEATHER_TOLD.add("closed")
            print("[Auralis] turbulence IGNORED: closed room or plane-wave reflections; it acts "
                  "on the spherical-wave paths of an open scene", flush=True)
        return None
    from .propagation.turbulence import parse
    return parse(spec, float(cfg.temperature_c), c)


def resolve_order2(cfg, sph: bool) -> bool:
    """BakeConfig.diffraction_order2 resolved: None follows the open-scene paths (sph)."""
    v = getattr(cfg, "diffraction_order2", None)
    return bool(sph) if v is None else bool(v)


def scene_cached(scene: SceneData, fn: Callable, **kw):
    """fn(scene, **kw) for a function of the triangles and their materials only.

    Used for extract_edges, edge_pairs and surface_dims, memoized on the content of tri_verts and
    tri_mat. The cached value is shared: callers must not modify it."""
    h = hashlib.blake2b(digest_size=16)
    for a in (scene.tri_verts, scene.tri_mat):
        a = np.ascontiguousarray(a)
        h.update(("%s%s" % (a.dtype.str, a.shape)).encode())
        h.update(a.tobytes())
    key = (fn.__module__, fn.__qualname__, h.hexdigest(), tuple(sorted(kw.items())))
    from .cachestats import count
    count("scene", key in _SCENE_CACHE)
    if key in _SCENE_CACHE:
        _SCENE_CACHE.move_to_end(key)
        return _SCENE_CACHE[key]
    value = fn(scene, **kw)
    _SCENE_CACHE[key] = value
    while len(_SCENE_CACHE) > _SCENE_CACHE_SIZE:
        _SCENE_CACHE.popitem(last=False)
    return value


TAIL_SEEDS = ("fixed", "position")
TAIL_MATCHES = ("window", "expected")


def synthesis_seed(cfg, src, rcv) -> int:
    """Seed of the synthesis noise. With tail_seed 'position' it also hashes the source
    and receiver positions to the millimetre: the same pair gives the same response, and
    two positions give independent ones."""
    base = int(cfg.seed) ^ 0x5DEECE66D
    mode = getattr(cfg, "tail_seed", "fixed")
    if mode not in TAIL_SEEDS:
        raise ValueError("tail_seed must be one of %s, not %r" % (TAIL_SEEDS, mode))
    if mode == "fixed":
        return base
    mm = np.round(np.concatenate([np.asarray(src, dtype=np.float64).ravel(),
                                  np.asarray(rcv, dtype=np.float64).ravel()]) * 1000.0)
    words = [base] + [int(v) + (1 << 40) for v in mm.astype(np.int64)]
    return int(np.random.SeedSequence(words).generate_state(1, np.uint32)[0])


def synthesis_air_model(cfg, c: float):
    """The air model of the synthesis (air.air_subbands, air.event_air_db_per_s), or None.

    air_in_band corrects the whole late noise per twelfth octave; air_above_8k only the
    frequencies above the top band centre, plus the events. air_in_band includes the tail part
    of air_above_8k: with both, the tail is corrected in every band and the events above 8 kHz."""
    in_band = bool(getattr(cfg, "air_in_band", False))
    above = bool(getattr(cfg, "air_above_8k", False))
    if not (in_band or above):
        return None
    model = dict(temperature_c=cfg.temperature_c, humidity_percent=cfg.humidity_percent,
                 pressure_kpa=cfg.pressure_kpa, speed_of_sound=c)
    if above:
        model["events_above_hz"] = float(CENTERS[-1])
        if not in_band:
            model["tail_from_hz"] = float(CENTERS[-1])
    return model


def tail_match_mode(cfg) -> str:
    """The tail_match option, checked."""
    mode = getattr(cfg, "tail_match", "window")
    if mode not in TAIL_MATCHES:
        raise ValueError("tail_match must be one of %s, not %r" % (TAIL_MATCHES, mode))
    return mode


class PairResources:
    """One immutable scene per worker, with lazy native geometry reused across listeners."""

    def __init__(self):
        self.scene = self.mode = self.selected = None
        self.planes = {}
        self.mirrors = MirrorCache()

    def select(self, scene, mode):
        if self.scene is not scene or self.mode != mode:
            self.close()
            self.selected = _select_engine(scene, mode)
            self.scene, self.mode = scene, mode
        return self.selected

    def patches(self, limit):
        if limit not in self.planes:
            self.planes[limit] = extract_planes(self.scene, limit)
        return self.planes[limit]

    def close(self):
        if self.selected is not None and self.selected[1] is not None:
            self.selected[1].close()
        self.scene = self.mode = self.selected = None
        self.planes.clear()
        self.mirrors = MirrorCache()


def bake(scene: SceneData, source: SourceDef, receiver: ReceiverDef,
         config: BakeConfig = None,
         progress: Optional[Callable[[float, str], Optional[bool]]] = None,
         low_band=None, resources=None) -> BakeResult:
    """Simulate one source and receiver pair. Return False from progress to cancel."""
    cfg = config or BakeConfig()
    timings = {}

    def tick(frac, stage):
        if progress is not None and progress(frac, stage) is False:
            raise KeyboardInterrupt("bake cancelled")

    t0 = _time.time()
    air = air_attenuation_db_per_m(temperature_c=cfg.temperature_c,
                                   humidity_percent=cfg.humidity_percent,
                                   pressure_kpa=cfg.pressure_kpa)
    c = config_speed_of_sound(cfg)
    max_time = cfg.max_time or estimate_max_time(scene, c)
    n_bins = max(8, int(np.ceil(max_time / cfg.bin_dt)))

    select = resources.select if resources is not None else _select_engine
    engine_name, engine, tracer = select(scene, cfg.engine)
    timings["setup_s"] = _time.time() - t0
    tick(0.02, "geometry")

    # Early part: direct sound, image sources, diffraction.
    t0 = _time.time()
    src = np.asarray(source.position, dtype=np.float64)
    rcv = np.asarray(receiver.position, dtype=np.float64)
    dirv = as_directivity(source.directivity)
    sfwd = np.asarray(source.forward, dtype=np.float64)
    nf = float(np.linalg.norm(sfwd))
    sfwd = sfwd / nf if nf > 1e-9 else np.array([0.0, 0.0, -1.0])
    adm_table = None
    if cfg.complex_reflection:
        from .acoustics.reflection import build_admittance_table
        adm_table = build_admittance_table(
            scene.absorption,
            getattr(scene, 'mat_phys', None))
    sph = resolve_spherical(scene, cfg, tracer, src)
    events: List[AcousticEvent] = [
        compute_direct(scene, tracer, src, rcv, air, c)]
    # the direct sound interferes with the spherical-wave reflections: same precision
    events[0].exact = bool(sph and adm_table is not None)
    planes, tri_plane = (resources.patches(cfg.max_planes) if resources is not None
                         else extract_planes(scene, cfg.max_planes))
    if cfg.ism_order > 0:
        events += compute_image_sources(scene, planes, tri_plane, tracer,
                                        src, rcv, cfg.ism_order, air, c,
                                        adm_table=adm_table,
                                        spherical=sph,
                                        all_first_order=cfg.all_first_order,
                                        mirror_cache=resources.mirrors if resources else None)
    n_edges = 0
    if cfg.diffraction:
        edges = list(scene_cached(scene, extract_edges, max_edges=cfg.max_edges))
        n_edges = len(edges)
        if edges:
            events += compute_diffraction(
                scene, tracer, edges, src, rcv, air, c,
                refl_amp=np.sqrt(scene.reflectance()),
                planes=planes if sph else None, tri_plane=tri_plane,
                adm_table=adm_table, spherical=sph)
            if resolve_order2(cfg, sph):
                events += compute_double_diffraction(
                    scene, tracer, edges, src, rcv, air, c,
                    refl_amp=np.sqrt(scene.reflectance()),
                    planes=planes if sph else None, tri_plane=tri_plane,
                    adm_table=adm_table, spherical=sph,
                    pairs=scene_cached(scene, edge_pairs, max_edges=cfg.max_edges))
    weather_stats = {}
    if cfg.weather is not None:
        events = apply_weather(events, scene, cfg, tracer, adm_table, tri_plane, src, rcv,
                               air, c, sph, weather_stats)
    rbs_dims = None
    if cfg.rbs_scattering:
        from .geometrical import rbs as _rbs
        from .acoustics.bands import CENTERS as _BC
        from .geometry import surface_dims
        rbs_dims = scene_cached(scene, surface_dims)
        _rbs.weight_image_sources(events, scene, rbs_dims, _BC, c, src, rcv)
    turb = resolve_turbulence(cfg, sph, c)
    if turb is not None:
        from .propagation import turbulence as _turbulence
        _turbulence.apply_coherence(events, turb, src, rcv, c)
    events = [ev for ev in events if ev.time < max_time]
    if dirv is not None:
        apply_source_directivity(events, dirv, sfwd)
    timings["ism_s"] = _time.time() - t0
    tick(0.10, "early: %d events (%d edges)" % (len(events),
                                                n_edges))

    # Late part: stochastic tracer.
    t0 = _time.time()
    hist = np.zeros((N_BANDS, n_bins), dtype=np.float64)
    dirs = np.zeros((n_bins, 3), dtype=np.float64)
    dirs4 = None
    if cfg.late_anisotropy:
        if engine_name in ("native", "cuda") and not getattr(engine, "has_moments", False):
            print("[Auralis] WARNING: late_anisotropy needs the native library with aur_trace3 "
                  "(libauralis 2.9, CUDA 2.11), not %s: the late field keeps its mean direction "
                  "only. Rebuild native/ and the CUDA libs." % engine.version)
        else:
            dirs4 = np.zeros((n_bins, 15), dtype=np.float64)
    octaves = None
    if cfg.hrtf_octave_moments:
        if dirs4 is None or cfg.output_layout == "stereo" or not cfg.hrtf_path:
            raise ValueError("hrtf_octave_moments requires binaural output, HRTF and moments")
        if turb is not None and turb.shadow_floor:
            raise ValueError("Shadow floor energy has no octave moments")
        octaves = np.zeros((n_bins, N_BANDS, 18))
    stats = {"rays": 0.0, "mean_bounces": 0.0, "escaped": 0.0,
             "deposits": 0.0, "diff_edges": float(n_edges),
             "diff_events": float(sum(1 for ev in events
                                      if ev.kind == "diffracted"))}

    n_bounce = effective_max_bounces(scene, cfg, max_time, c)
    trace = bind_trace(scene, engine if engine_name in ("native", "cuda") else None, cfg)
    if engine_name in ("native", "cuda"):
        chunks = (1 if engine_name == "cuda"
                  else int(np.clip(cfg.n_rays // 25_000, 1, 16)))
        per = int(np.ceil(cfg.n_rays / chunks))
        done = 0
        for i in range(chunks):
            nr = min(per, cfg.n_rays - done)
            if nr <= 0:
                break
            d4 = None if dirs4 is None else np.zeros_like(dirs4)
            part = None if octaves is None else np.zeros_like(octaves)
            h, dd, st = trace(
                src, rcv, nr, n_bounce, max_time, cfg.bin_dt, n_bins,
                c, air, spec_exclude_order=cfg.ism_order,
                energy_cap=cfg.energy_cap, seed=cfg.seed + 7919 * i,
                rcv_radius=cfg.rcv_radius,
                src_forward=(sfwd if dirv is not None else None),
                dir_table=(dirv.table if dirv is not None else None),
                rbs=rbs_dims, dirs4=d4, octave_moments=part)
            w = nr / cfg.n_rays
            hist += h * w
            dirs += dd * w
            if d4 is not None:
                dirs4 += d4 * w
            if part is not None:
                octaves += part * w
            stats["mean_bounces"] += st["mean_bounces"] * w
            stats["escaped"] += st["escaped"]
            stats["deposits"] += st["deposits"]
            done += nr
            stats["rays"] = float(done * (N_BANDS if cfg.octave_scattering else 1))
            tick(0.10 + 0.60 * done / cfg.n_rays,
                 "trace %s %d / %d rays"
                 % (engine_name, done, cfg.n_rays))
    else:
        def cb(done, total):
            tick(0.10 + 0.60 * done / total,
                 "trace Python %d / %d rays" % (done, total))
            return True
        hist, dirs, stats = trace(
            src, rcv, cfg.n_rays, n_bounce, max_time,
            cfg.bin_dt, n_bins, c, air,
            spec_exclude_order=cfg.ism_order, energy_cap=cfg.energy_cap,
            seed=cfg.seed, progress=cb, rcv_radius=cfg.rcv_radius,
            src_forward=(sfwd if dirv is not None else None),
            dir_table=(dirv.table if dirv is not None else None),
            rbs=rbs_dims, dirs4=dirs4, octave_moments=octaves)
    timings["trace_s"] = _time.time() - t0
    stats["max_bounces"] = float(n_bounce)
    stats.update(weather_stats)
    if turb is not None and turb.shadow_floor:
        stats.update(_turbulence.add_shadow_floor(events, scene, tracer, turb, src, rcv, air, c,
                                                  weather_stats, hist, dirs, cfg.bin_dt))
    warn_bounce_cap(stats, n_bounce)

    # Stop at the stage that made a NaN: one NaN in the IR spreads to the whole mix
    # through the FFT.
    if not np.isfinite(dirs).all():
        raise RuntimeError("NaN/Inf in the tracer directions "
                           "(engine %s)" % engine_name)
    if not np.isfinite(hist).all():
        raise RuntimeError("NaN/Inf in the tracer histogram (engine "
                           "%s) - degenerate geometry or instability; "
                           "please report this error."
                           % engine_name)
    for _ev in events:
        if not np.isfinite(np.asarray(_ev.amps)).all():
            raise RuntimeError("NaN/Inf in a %s event (order %s)"
                               % (getattr(_ev, "kind", "?"),
                                  getattr(_ev, "order", "?")))

    # Normalize each octave before source and receiver gains change its energy.
    octave_coef = None
    if octaves is not None:
        from .rendering.late_field import moment_coefficients
        if not np.isfinite(octaves).all():
            raise RuntimeError("NaN/Inf in octave moments")
        octave_coef = np.stack([
            moment_coefficients(hist[b:b + 1], octaves[:, b, :3], octaves[:, b, 3:])
            for b in range(N_BANDS)])

    # Source gain and synthesis.
    g = 10.0 ** (source.gain_db / 20.0)
    if g != 1.0:
        hist *= g * g
        dirs *= g * g
        if dirs4 is not None:
            dirs4 *= g * g
        for ev in events:
            ev.amps = ev.amps * g
            if getattr(ev, "turbulent", None) is not None:
                ev.turbulent = ev.turbulent * (g * g)
    wh_gains = None
    if cfg.waterhouse and not cfg.fdtd:
        from .geometrical import waterhouse as _wh
        wh_gains = _wh.receiver_gains(scene, planes, tri_plane, tracer, src, rcv, c)
        if wh_gains is not None:
            _wh.apply(hist, dirs, wh_gains)

    late_coef = None
    if dirs4 is not None:
        if not np.isfinite(dirs4).all():
            raise RuntimeError("NaN/Inf in the tracer's directional moments (engine %s)"
                               % engine_name)
        from .rendering.late_field import moment_coefficients
        late_coef = moment_coefficients(hist, dirs, dirs4)
    t0 = _time.time()
    syn_seed = synthesis_seed(cfg, src, rcv)
    match = tail_match_mode(cfg)
    air_model = synthesis_air_model(cfg, c)
    window = None
    if type(cfg.hrtf_sector_scale) is not int or cfg.hrtf_sector_scale not in (1, 2, 4):
        raise ValueError("hrtf_sector_scale must be 1, 2 or 4")
    covariance = (cfg.hrtf_covariance or cfg.hrtf_covariance_mixed
                  or cfg.hrtf_perceptual_mixing or cfg.hrtf_entropy or cfg.hrtf_octave_moments
                  or cfg.hrtf_frame_energy or cfg.hrtf_sector_scale != 1)
    if covariance:
        if cfg.output_layout == "stereo" or not cfg.hrtf_path or late_coef is None:
            raise ValueError("hrtf_covariance requires binaural output, measured HRTF and moments")
        if cfg.hrtf_late_power or cfg.hrtf_spectral_coherence:
            raise ValueError("hrtf_covariance already includes late power and coherence")
        if cfg.hrtf_perceptual_mixing:
            if cfg.hrtf_covariance_mixed:
                raise ValueError("Choose one binaural mixing model")
            from .rendering.diffuse import mixing_window
            if is_open_scene(scene, tracer, src):
                raise ValueError("Perceptual mixing needs a closed room")
            window = mixing_window(scene, np.linalg.norm(src - rcv), c)
    if cfg.hrtf_smooth or cfg.hrtf_late_power or cfg.hrtf_spectral_coherence:
        if cfg.output_layout == "stereo" or not cfg.hrtf_path:
            print("[Auralis] WARNING: HRTF options require binaural audio and a measured head")
        elif cfg.hrtf_late_power and late_coef is None:
            print("[Auralis] WARNING: hrtf_late_power requires late directional moments")
    filters = EventFilters() if int(cfg.ambisonic_order) > 0 else None
    if cfg.output_layout == "stereo":
        tick(0.72, "stereo loudspeaker synthesis")
        ir, info = synthesize_stereo(
            events, hist, dirs, cfg.bin_dt, cfg.fs, c,
            forward=receiver.forward, up=receiver.up,
            seed=syn_seed,
            normalize=False, adm_table=adm_table,
            base_deg=cfg.stereo_base_deg, match=match, air_model=air_model,
            _filters=filters)
    else:
        hset = None
        if cfg.hrtf_path:
            try:
                from .rendering.hrtf_sofa import load_hrtf
                hset = load_hrtf(cfg.hrtf_path, cfg.fs, cfg.hrtf_smooth)
            except Exception as exc:
                print("[Auralis] HRTF ignored (%s), parametric model"
                      % exc)
        tick(0.72, "binaural synthesis"
             + (" (HRTF %s)" % hset.name if hset is not None else ""))
        ir, info = synthesize_binaural(
            events, hist, dirs, cfg.bin_dt, cfg.fs, c,
            forward=receiver.forward, up=receiver.up,
            seed=syn_seed,
            # normalized once, below
            normalize=False, adm_table=adm_table, hrtf_set=hset, match=match,
            air_model=air_model, late_coef=late_coef,
            hrtf_late_power=cfg.hrtf_late_power,
            hrtf_spectral_coherence=cfg.hrtf_spectral_coherence,
            _filters=filters, hrtf_covariance=covariance, mixing_window=window,
            hrtf_entropy=cfg.hrtf_entropy, octave_coef=octave_coef,
            hrtf_frame_energy=cfg.hrtf_frame_energy,
            hrtf_sector_scale=cfg.hrtf_sector_scale,
            mixing_volume=_scene_volume_hint(scene) if cfg.hrtf_covariance_mixed else None)
    ambi = None
    omni_parts = None
    if int(cfg.ambisonic_order) > 0:
        from .rendering.ir_synthesis import synthesize_ambisonic
        ambi = synthesize_ambisonic(events, hist, dirs, cfg.bin_dt, cfg.fs,
                                    order=int(cfg.ambisonic_order),
                                    seed=syn_seed,
                                    adm_table=adm_table, match=match, air_model=air_model,
                                    late_coef=late_coef, _filters=filters)
    del filters
    timings["synthesis_s"] = _time.time() - t0
    if not np.isfinite(ir).all():
        raise RuntimeError("NaN/Inf in the SYNTHESIS (events and "
                           "histogram healthy on input) - please "
                           "report with the scene.")

    wave_omni, wave_fc = None, 0.0
    if getattr(source, "surface", "") and not cfg.wave_only:
        raise ValueError("source '%s' is a vibrating surface: it radiates in the wave band only "
                         "(BakeConfig.wave_only)" % source.name)
    if cfg.wave_only:
        if not cfg.fdtd:
            raise ValueError("wave_only needs the wave solver (fdtd=True)")
        # fused with silence, the IR keeps the low-passed wave band alone
        ir = np.zeros_like(ir)
        ambi = None if ambi is None else np.zeros_like(ambi)
    if cfg.fdtd:
        from .wave.crossover import auto_crossover, fuse_low_high
        from .wave.fdtd import run_low_band
        dur_ir = len(ir) / cfg.fs
        # the source gain scales the wave band as it scales the echogram and the events
        if low_band is not None:
            # Precomputed low band (one grid per source), padded to the IR length.
            ir_low, finfo, fc = low_band
            ir_low = np.asarray(ir_low, dtype=np.float64)
            n_ir = len(ir)
            if ir_low.shape[0] < n_ir:
                pad = [(0, n_ir - ir_low.shape[0])] + \
                    [(0, 0)] * (ir_low.ndim - 1)
                ir_low = np.pad(ir_low, pad)
            if g != 1.0:
                ir_low = ir_low * g
            tick(0.80, "low-frequency FDTD (crossover %.0f Hz, "
                 "precomputed)" % fc)
            t0 = _time.time()
            if ambi is not None:
                omni_parts = {"geo": ambi[:, 0].copy(),
                              "wave": _omni_low(ir_low, ambi.shape[0]), "fc": float(fc)}
                ambi = _fuse_ambi_w(ambi, ir_low, fc, cfg.fs)
            wave_omni = _omni_low(ir_low, len(ir))     # centre probe, else the ears
            wave_fc = fc
            if ir_low.ndim == 2 and ir_low.shape[1] >= 3:
                ir_low = ir_low[:, :2]           # centre probe: W only
            ir = fuse_low_high(ir, ir_low, fc, cfg.fs)
            stats.update({"fdtd_fc": fc, "fdtd_cells": float(finfo.n_air),
                          "fdtd_dx": finfo.dx,
                          "fdtd_open": 1.0 if finfo.is_open else 0.0,
                          "fdtd_order": float(finfo.order),
                          "fdtd_fc_budget": 0.0,
                          "fdtd_precomputed": 1.0,
                          "fdtd_conformal": 1.0 if getattr(
                              finfo, "conformal", False) else 0.0,
                          "fdtd_ears": 1.0 if ir_low.ndim == 2 else 0.0})
            stats["fdtd_engine"] = {"python": 0.0, "native": 1.0,
                                    "gpu": 2., "dg": 3., "fem": 4.}.get(finfo.engine, 0.)
            timings["fdtd_s"] = _time.time() - t0
        else:
            vol = _scene_volume_hint(scene)
            rt_e = eyring_time_hint(scene, c) / 1.5
            f_sch = 2000.0 * np.sqrt(max(rt_e, 0.05) / vol)
            fc = float(cfg.fdtd_fcross)
            fc_budget = 0.0
            if fc <= 0.0:
                fc, fc_budget = auto_crossover(
                    vol, dur_ir, c, f_sch, order=int(cfg.fdtd_order),
                    budget_gcell=float(cfg.fdtd_budget_gcell),
                    fcross_max=float(cfg.fdtd_fcross_max))
            else:
                fc = float(np.clip(fc, 60.0,
                                   max(float(cfg.fdtd_fcross_max), 60.0)))
            for _attempt in (0, 1):
                tick(0.80, "low-frequency FDTD (crossover %.0f Hz)" % fc)
                t0 = _time.time()
                wave_axis, wave_a = wave_source_pattern(source, cfg, fc)
                layout = str(getattr(cfg, "output_layout", "binaural")).lower()
                rcv_arg = receiver.position
                if layout != "stereo":
                    fwd = np.asarray(receiver.forward, dtype=np.float64)
                    upv = np.asarray(receiver.up, dtype=np.float64)
                    r = np.cross(fwd, upv)
                    nr = np.linalg.norm(r)
                    if nr > 1e-9:
                        r = r / nr
                        pos = np.asarray(receiver.position, dtype=np.float64)
                        h = wave_ear_half(cfg)
                        rcv_arg = [pos - h * r, pos + h * r]
                        if ambi is not None:           # centre probe for W
                            rcv_arg.append(pos)
                        if _wave_head_on(cfg):
                            rcv_arg = wave_head_probes(pos, fwd, upv, fc, c, _head_order(cfg))
                if cfg.wave_ambi_order:
                    rcv_arg = wave_probes(receiver, cfg, fc, c)
                try:
                    try:
                        ir_low, finfo = run_low_band(
                            scene,
                            (source.position_low
                             if source.position_low is not None
                             else source.position), rcv_arg, fs=cfg.fs,
                            duration=dur_ir, f_cross=fc, speed_of_sound=c,
                            engine=cfg.engine, max_cells=cfg.fdtd_max_cells,
                            order=int(cfg.fdtd_order),
                            boundary_absorber=cfg.fdtd_absorber,
                            conformal=bool(cfg.fdtd_conformal),
                            conformal_aniso=bool(cfg.fdtd_conformal_aniso),
                            signed_wall_fit=cfg.fdtd_signed_wall_fit,
                            resonant_wall_fit=cfg.fdtd_resonant_wall_fit,
                            smooth_apertures=cfg.fdtd_smooth_apertures,
                            wall_frame=cfg.fdtd_wall_frame,
                            refine_openings=cfg.fdtd_refine_openings,
                            refine_max_cells=cfg.fdtd_refine_max_cells,
                            align_grid=bool(cfg.fdtd_align), domain_box=cfg.fdtd_box,
                            ppw=float(cfg.fdtd_ppw), wall_order4=cfg.fdtd_wall_order4,
                            src_axis=wave_axis, src_first_order=wave_a,
                            src_surface=source.surface or None)
                    except ValueError as exc:
                        if isinstance(rcv_arg, list) and not isinstance(exc, WaveMemoryError):
                            print("[Auralis] in-grid ears impossible (%s): "
                                  "mono fallback" % exc)
                            ir_low, finfo = run_low_band(
                                scene, source.position, receiver.position,
                                fs=cfg.fs, duration=dur_ir, f_cross=fc,
                                speed_of_sound=c, engine=cfg.engine,
                                max_cells=cfg.fdtd_max_cells,
                                order=int(cfg.fdtd_order),
                                boundary_absorber=cfg.fdtd_absorber,
                                conformal=bool(cfg.fdtd_conformal),
                                conformal_aniso=bool(cfg.fdtd_conformal_aniso),
                                signed_wall_fit=cfg.fdtd_signed_wall_fit,
                                resonant_wall_fit=cfg.fdtd_resonant_wall_fit,
                                smooth_apertures=cfg.fdtd_smooth_apertures,
                                wall_frame=cfg.fdtd_wall_frame,
                                refine_openings=cfg.fdtd_refine_openings,
                                refine_max_cells=cfg.fdtd_refine_max_cells,
                                align_grid=bool(cfg.fdtd_align), domain_box=cfg.fdtd_box,
                                ppw=float(cfg.fdtd_ppw), wall_order4=cfg.fdtd_wall_order4,
                                src_axis=wave_axis, src_first_order=wave_a,
                                src_surface=source.surface or None)
                        else:
                            raise
                    ir_low = _probe_spectrum(ir_low, source, cfg, fc)
                    ir_low = _decode_probes(ir_low, cfg, fc, c)
                    if g != 1.0:
                        ir_low = ir_low * g
                    if not np.isfinite(ir_low).all():
                        raise RuntimeError(
                            "NaN/Inf in the FDTD band (engine %s, crossover "
                            "%.0f Hz, %s cells) - wave solver instability: "
                            "leaky room, source/mic outside the air volume, "
                            "or pathological geometry."
                            % (getattr(finfo, "engine", "?"), fc,
                               getattr(finfo, "n_air", "?")))
                    if ambi is not None:
                        omni_parts = {"geo": ambi[:, 0].copy(),
                                      "wave": _omni_low(ir_low, ambi.shape[0]), "fc": float(fc)}
                        ambi = _fuse_ambi_w(ambi, ir_low, fc, cfg.fs)
                    ir = fuse_low_high(ir, ir_low, fc, cfg.fs)
                    wave_omni = _omni_low(ir_low, len(ir))
                    wave_fc = fc
                    stats.update({"fdtd_fc": fc,
                                  "fdtd_cells": float(finfo.n_air),
                                  "fdtd_dx": finfo.dx,
                                  "fdtd_open": 1.0 if finfo.is_open else 0.0,
                                  "fdtd_order": float(finfo.order),
                                  "fdtd_fc_budget": float(fc_budget),
                                  "fdtd_conformal": 1.0 if getattr(
                                      finfo, "conformal", False) else 0.0,
                                  "fdtd_ears": 1.0 if (isinstance(rcv_arg, list)
                                                       and np.asarray(ir_low).ndim
                                                       == 2) else 0.0})
                    stats["fdtd_engine"] = {"python": 0.0, "native": 1.0,
                                            "gpu": 2., "dg": 3., "fem": 4.}.get(finfo.engine, 0.)
                except ValueError as exc:
                    fc_fit = float(getattr(exc, "fc_fit", 0.0))
                    if (_attempt == 0 and float(cfg.fdtd_fcross) <= 0.0
                            and 60.0 <= fc_fit < fc):
                        # automatic crossover: retry at the largest one the memory holds
                        print("[Auralis] WAVE BAND REDUCED: automatic crossover %.0f -> "
                              "%.0f Hz, the grid at %.0f Hz does not fit this machine"
                              % (fc, fc_fit, fc))
                        stats["fdtd_fc_reduced_from"] = float(fc)
                        fc = fc_fit
                        continue
                    print("[Auralis] FDTD skipped: %s" % exc)
                    stats["fdtd_fc"] = 0.0
                break
            timings["fdtd_s"] = _time.time() - t0

    # Optional peak normalization. The un-normalized IR is in the absolute "pressure re 1 m"
    # convention: IR_absolute = IR_rendered / scale. The levels below come from the
    # echogram, which is never rescaled.
    scale = 1.0
    if cfg.normalize:
        pk = float(np.abs(ir).max())
        if pk > 0.0:
            scale = 0.985 / pk
            ir *= scale
    stats["norm_gain_db"] = float(20.0 * np.log10(scale))

    t0 = _time.time()
    hist_total = hist + events_to_hist(events, n_bins, cfg.bin_dt, N_BANDS)
    if cfg.wave_only and wave_omni is None:
        raise RuntimeError("wave-only output: the wave band did not run (%s)"
                           % ("crossover below 125 Hz" if cfg.fdtd else "fdtd off"))
    level_shift = (None if wave_omni is None else
                   hybrid_level_shift_db(wave_omni, hist_total, cfg.fs, wave_fc,
                                         geometrical=not cfg.wave_only))
    lv = level_stats(hist_total, spl_1m=float(source.spl_1m), shift_db=level_shift)
    stats.update({"spl_db": lv["spl_db"], "spl_dba": lv["spl_dba"],
                  "g_mid": lv["g_mid"],
                  "complex_refl": 1.0 if adm_table is not None else 0.0,
                  "stereo": 1.0 if cfg.output_layout == "stereo" else 0.0})
    metrics = compute_metrics(hist_total, dirs, events, cfg.bin_dt)
    metrics["spl_bands"] = lv["spl_bands"]
    metrics["g_bands"] = lv["g_bands"]
    metrics["spl_db"] = lv["spl_db"]
    metrics["spl_dba"] = lv["spl_dba"]
    metrics["g_mid"] = lv["g_mid"]
    metrics["wave_level_shift_db"] = (None if level_shift is None
                                      else [float(x) for x in level_shift])
    metrics["waterhouse_db"] = (None if wh_gains is None
                                else [float(x) for x in 10.0 * np.log10(wh_gains)])
    metrics["max_time_s"] = max_time
    metrics["speed_of_sound"] = c
    if cfg.wave_only:
        metrics.update(wave_only_metrics(_omni_low(wave_omni_lp(wave_omni, wave_fc, cfg.fs),
                                                   len(ir)), cfg.fs, wave_fc, metrics))
    timings["metrics_s"] = _time.time() - t0

    if resources is None and engine is not None:
        engine.close()
    tick(1.0, "done")
    if not np.isfinite(ir).all():
        raise RuntimeError("NaN/Inf after FUSION (synthesis and FDTD "
                           "both healthy on their own) - fusion bug; "
                           "please report.")
    if ambi is not None:
        ambi = ambi * scale
    if omni_parts is not None:
        omni_parts = dict(omni_parts, geo=omni_parts["geo"] * scale,
                          wave=omni_parts["wave"] * scale)
    return BakeResult(ir=ir, fs=cfg.fs, hist=hist, hist_total=hist_total,
                      dirs=dirs, events=events, metrics=metrics, stats=stats,
                      engine_used=engine_name, timings=timings, config=cfg,
                      ir_scale=scale, ambi=ambi, omni_parts=omni_parts, dirs4=dirs4)


def low_band_setup(scene: SceneData, cfg: BakeConfig):
    """(speed of sound, duration, crossover) of the wave band, as bake() uses them."""
    from .wave.crossover import auto_crossover
    from .rendering.ir_synthesis import _n_samples
    c = config_speed_of_sound(cfg)
    # Exactly the IR length bake() will synthesize. Another duration changes the FFT size
    # of the deconvolution, and the modal tails then differ point by point (15 % for a
    # 0.24 % change in duration).
    max_time = float(cfg.max_time or estimate_max_time(scene, c))
    n_bins = max(8, int(np.ceil(max_time / cfg.bin_dt)))
    duration = _n_samples(n_bins, cfg.bin_dt, cfg.fs) / float(cfg.fs)
    vol = _scene_volume_hint(scene)
    rt_e = eyring_time_hint(scene, c) / 1.5
    f_sch = 2000.0 * np.sqrt(max(rt_e, 0.05) / vol)
    fc = float(cfg.fdtd_fcross)
    if fc <= 0.0:
        fc, _ = auto_crossover(vol, duration, c, f_sch,
                               order=int(cfg.fdtd_order),
                               budget_gcell=float(cfg.fdtd_budget_gcell),
                               fcross_max=float(cfg.fdtd_fcross_max))
    else:
        fc = float(np.clip(fc, 60.0, max(float(cfg.fdtd_fcross_max), 60.0)))
    return c, duration, fc


def precompute_low_bands(scene: SceneData, source: SourceDef,
                         receivers: List[ReceiverDef],
                         config: BakeConfig = None) -> dict:
    """Compute wave responses by receiver name. Omit receivers that fail."""
    from .wave.fdtd import run_low_band
    cfg = config or BakeConfig()
    if not cfg.fdtd or not receivers:
        return {}
    c, duration, fc = low_band_setup(scene, cfg)

    def probes_of(rcv):
        return wave_probes(rcv, cfg, fc, c)

    axis, a_bands = wave_source_pattern(source, cfg, fc)
    if axis is not None:
        print("[Auralis] wave band: directional source '%s', first-order pattern "
              "a = %s (125 Hz-1 kHz), 2 FDTD runs"
              % (source.name, np.round(a_bands[:4], 2).tolist()))

    def run_probes(plist, n_rcv=1):
        p_lo = (source.position_low if source.position_low is not None
                else source.position)
        ir_p, info_p = run_low_band(scene, p_lo, plist, fs=cfg.fs,
                                    duration=duration, f_cross=fc,
                                    speed_of_sound=c, engine=cfg.engine,
                                    max_cells=cfg.fdtd_max_cells,
                                    order=int(cfg.fdtd_order),
                                    boundary_absorber=cfg.fdtd_absorber,
                                    conformal=bool(cfg.fdtd_conformal),
                                    conformal_aniso=bool(cfg.fdtd_conformal_aniso),
                                    signed_wall_fit=cfg.fdtd_signed_wall_fit,
                                    resonant_wall_fit=cfg.fdtd_resonant_wall_fit,
                                    smooth_apertures=cfg.fdtd_smooth_apertures,
                                    wall_frame=cfg.fdtd_wall_frame,
                                    refine_openings=cfg.fdtd_refine_openings,
                                    refine_max_cells=cfg.fdtd_refine_max_cells,
                                    align_grid=bool(cfg.fdtd_align), domain_box=cfg.fdtd_box,
                                    ppw=float(cfg.fdtd_ppw), wall_order4=cfg.fdtd_wall_order4,
                                    src_axis=axis, src_first_order=a_bands,
                                    src_surface=source.surface or None)
        return _probe_spectrum(ir_p, source, cfg, fc, n_rcv), info_p

    t0 = _time.time()
    plan = [(r, probes_of(r)) for r in receivers]
    flat = [p for _, ps in plan for p in ps]
    out = {}
    try:
        ir_all, finfo = run_probes(flat, len(plan))
        ir_all = np.atleast_2d(np.asarray(ir_all, dtype=np.float64))
        if ir_all.shape[0] == len(flat) and ir_all.shape[1] != len(flat):
            ir_all = ir_all.T
        off = 0
        for rcv, ps in plan:
            cols = ir_all[:, off:off + len(ps)]
            off += len(ps)
            cols = _decode_probes(cols, cfg, fc, c)
            out[rcv.name] = (cols if len(ps) > 1 else cols[:, 0],
                             finfo, fc)
        print("[Auralis] low band precomputed: source '%s', "
              "%d receivers (%d probes) in ONE grid [%s, %d cells, "
              "crossover %.0f Hz, %.1f s]"
              % (source.name, len(receivers), len(flat), finfo.engine,
                 finfo.n_air, fc, _time.time() - t0))
        return out
    except WaveMemoryError as exc:
        # the per-receiver grids are the same size: no fallback through them
        if float(cfg.fdtd_fcross) <= 0.0 and 60.0 <= exc.fc_fit < fc:
            print("[Auralis] WAVE BAND REDUCED: source '%s', automatic crossover %.0f -> "
                  "%.0f Hz, the grid at %.0f Hz does not fit this machine"
                  % (source.name, fc, exc.fc_fit, fc))
            return precompute_low_bands(scene, source, receivers,
                                        replace(cfg, fdtd_fcross=exc.fc_fit))
        print("[Auralis] WAVE BAND SKIPPED for source '%s': %s" % (source.name, exc))
        return {}
    except ValueError as exc:
        print("[Auralis] grouped precompute impossible (%s): "
              "per-receiver fallback" % exc)
    for rcv, ps in plan:
        try:
            ir_low, finfo = run_probes(ps)
            ir_low = _decode_probes(ir_low, cfg, fc, c)
            out[rcv.name] = (ir_low, finfo, fc)
        except ValueError as exc:
            try:
                ir_low, finfo = run_probes([np.asarray(rcv.position,
                                                       dtype=np.float64)])
                out[rcv.name] = (np.asarray(ir_low)[:, 0], finfo, fc)
                print("[Auralis] receiver '%s': in-grid ears "
                      "impossible (%s), MONO low band" % (rcv.name, exc))
            except ValueError as exc2:
                print("[Auralis] receiver '%s': precomputed low band "
                      "IMPOSSIBLE (%s) - bake() will run its own pass"
                      % (rcv.name, exc2))
    if out:
        print("[Auralis] low band precomputed (fallback): source '%s', "
              "%d/%d receivers, %.1f s"
              % (source.name, len(out), len(receivers), _time.time() - t0))
    return out


def source_low_bands(scene: SceneData, source: SourceDef,
                     receivers: List[ReceiverDef], config: BakeConfig = None,
                     fallback: bool = False):
    """Wave band of one source for all its receivers (one FDTD grid, see
    precompute_low_bands). Returns (low, error). With `fallback`, an unstable
    wave band (the watchdog's RuntimeError) gives ({}, message) and that
    source's pairs stay geometrical; without it the error propagates (a
    validation bench must stop)."""
    try:
        return precompute_low_bands(scene, source, receivers, config), None
    except RuntimeError as exc:
        if not fallback:
            raise
        return {}, str(exc)


def _source_wave_runs(source: SourceDef, cfg: BakeConfig, fc: float) -> int:
    """Direct wave runs of a source: 2 for a first-order pattern (monopole and dipole), else 1."""
    return 1 if wave_source_pattern(source, cfg, fc)[0] is None else 2


def wave_plan(scene: SceneData, sources: List[SourceDef], receivers: List[ReceiverDef],
              config: BakeConfig = None) -> dict:
    """Wave runs of an ensemble both ways, and the path ensemble_low_bands takes.

    direct: one run per source, two for a directional one. reciprocal: one run per probe of
    every receiver (2 ears, 3 with the ambisonic centre, 7 or 19 for an 'hrtf' head), plus the
    direct runs of vibrating surfaces, which have no reciprocal here. cfg.wave_reciprocal None
    takes the path with fewer runs, the direct one on a tie."""
    cfg = config or BakeConfig()
    c, _duration, fc = low_band_setup(scene, cfg)
    direct = sum(_source_wave_runs(s, cfg, fc) for s in sources)
    points = [s for s in sources if not s.surface]
    n_probes = sum(len(wave_probes(r, cfg, fc, c)) for r in receivers)
    reciprocal = ((n_probes if points else 0)
                  + sum(_source_wave_runs(s, cfg, fc) for s in sources if s.surface))
    mode = getattr(cfg, "wave_reciprocal", None)
    use = bool(mode) if mode is not None else reciprocal < direct
    return {"direct": direct, "reciprocal": reciprocal, "fc": fc,
            "path": "reciprocal" if (use and points and receivers and cfg.fdtd) else "direct"}


def reciprocal_low_bands(scene: SceneData, sources: List[SourceDef],
                         receivers: List[ReceiverDef], config: BakeConfig = None,
                         domain_sources: Optional[List[SourceDef]] = None,
                         progress: Optional[Callable[[int, int], None]] = None) -> dict:
    """Run each receiver probe as a source and group the responses by source name."""
    from .wave.voxelization import keep_grids
    from .wave.fdtd import run_low_band
    cfg = config or BakeConfig()
    if not cfg.fdtd or not receivers or not sources:
        return {}
    if any(s.surface for s in sources):
        raise ValueError("reciprocal wave band: vibrating surfaces have no reciprocal here")
    c, duration, fc = low_band_setup(scene, cfg)
    plan = [(r, wave_probes(r, cfg, fc, c)) for r in receivers]

    def low_pos(s):
        return np.asarray(s.position_low if s.position_low is not None else s.position,
                          dtype=np.float64)
    pos = [low_pos(s) for s in sources]
    pats = []
    for s in sources:
        axis, a = wave_source_pattern(s, cfg, fc)
        pats.append(None if axis is None else (axis, a))
        if axis is not None:
            print("[Auralis] wave band: directional source '%s', first-order pattern a = %s "
                  "(125 Hz-1 kHz), by reciprocity: 3 probes"
                  % (s.name, np.round(a[:4], 2).tolist()))
    dom = ([low_pos(s) for s in (domain_sources or sources)]
           + [q for _r, ps in plan for q in ps])
    n_runs = sum(len(ps) for _r, ps in plan)
    t0 = _time.time()
    cols = []                                  # per receiver: per probe (n, n_sources)
    k, finfo = 0, None
    missing = set()
    with keep_grids():
        for _rcv, ps in plan:
            per = []
            for q in ps:
                if progress is not None:
                    progress(k, n_runs)
                ir, finfo = run_low_band(
                    scene, q, pos, fs=cfg.fs, duration=duration, f_cross=fc,
                    speed_of_sound=c, engine=cfg.engine, max_cells=cfg.fdtd_max_cells,
                    order=int(cfg.fdtd_order), boundary_absorber=cfg.fdtd_absorber,
                    conformal=bool(cfg.fdtd_conformal),
                    conformal_aniso=bool(cfg.fdtd_conformal_aniso),
                    signed_wall_fit=cfg.fdtd_signed_wall_fit,
                    resonant_wall_fit=cfg.fdtd_resonant_wall_fit,
                    smooth_apertures=cfg.fdtd_smooth_apertures,
                    wall_order4=cfg.fdtd_wall_order4 if cfg.fdtd_smooth_apertures else None,
                    wall_frame=cfg.fdtd_wall_frame,
                    refine_openings=cfg.fdtd_refine_openings,
                    refine_max_cells=cfg.fdtd_refine_max_cells,
                    align_grid=bool(cfg.fdtd_align), domain_box=cfg.fdtd_box,
                    ppw=float(cfg.fdtd_ppw), rcv_patterns=pats, missing_rcv_ok=True,
                    domain_points=dom)
                missing.update(int(i) for i in finfo.missing)
                per.append(np.asarray(ir, dtype=np.float64).reshape(len(ir), -1))
                k += 1
            cols.append(per)
    out = {}
    for j, s in enumerate(sources):
        if j in missing:
            print("[Auralis] WARNING: reciprocal wave band: source '%s' is outside the air of "
                  "the listeners' runs: left to the direct path" % s.name, flush=True)
            continue
        low = {}
        for (rcv, ps), per in zip(plan, cols):
            ir_r = _probe_spectrum(np.stack([p_[:, j] for p_ in per], axis=1), s, cfg, fc)
            ir_r = _decode_probes(ir_r, cfg, fc, c)
            low[rcv.name] = (ir_r if len(ps) > 1 else ir_r[:, 0], finfo, fc)
        out[s.name] = low
    print("[Auralis] low band by RECIPROCITY: %d sources, %d receivers, %d runs (one per "
          "probe) instead of %d [%s, %d cells, crossover %.0f Hz, %.1f s]"
          % (len(sources), len(receivers), n_runs,
             sum(_source_wave_runs(s, cfg, fc) for s in sources),
             finfo.engine, finfo.n_air, fc, _time.time() - t0), flush=True)
    return out


def ensemble_low_bands(scene: SceneData, sources: List[SourceDef],
                       receivers: List[ReceiverDef], config: BakeConfig = None,
                       fallback: bool = False, domain_sources: Optional[List[SourceDef]] = None,
                       progress: Optional[Callable[[int, int], None]] = None) -> dict:
    """Return each source's wave band and error for all receivers.

    If reciprocal placement fails, the solver warns and uses direct runs for the
    affected sources. An unstable reciprocal grid affects all point sources.

    Args:
        scene: Scene geometry and materials.
        sources: Sources to simulate.
        receivers: Listener probes.
        config: Simulation settings.
        fallback: Report a failed wave band per source instead of raising a runtime error.
        domain_sources: Sources defining the reciprocal grid. None uses all input sources.
        progress: Callback receiving the run index and total run count.
    """
    cfg = config or BakeConfig()
    plan = wave_plan(scene, sources, receivers, cfg)
    out = {}
    if plan["path"] == "reciprocal":
        points = [s for s in sources if not s.surface]
        print("[Auralis] wave band of %d sources and %d receivers: %d runs by reciprocity "
              "instead of %d direct" % (len(sources), len(receivers), plan["reciprocal"],
                                        plan["direct"]), flush=True)
        try:
            lows = reciprocal_low_bands(scene, points, receivers, cfg,
                                        domain_sources=[s for s in (domain_sources or sources)
                                                        if not s.surface],
                                        progress=progress)
            out.update({name: (low, None) for name, low in lows.items()})
        except ValueError as exc:
            print("[Auralis] WARNING: reciprocal wave band impossible (%s): the direct path, "
                  "source by source" % exc, flush=True)
        except RuntimeError as exc:
            if not fallback:
                raise
            out.update({s.name: ({}, str(exc)) for s in points})
    for s in sources:
        if s.name not in out:
            out[s.name] = source_low_bands(scene, s, receivers, cfg, fallback=fallback)
    return {s.name: out[s.name] for s in sources}


def bake_pair(scene: SceneData, source: SourceDef, receiver: ReceiverDef,
              config: BakeConfig = None, low: Optional[dict] = None,
              rcv_radius: Optional[float] = None, own_wave_pass: bool = True,
              progress: Optional[Callable[[float, str], Optional[bool]]] = None,
              resources=None) -> BakeResult:
    """Render a pair and retry a missing wave band only if own_wave_pass is set."""
    cfg = config or BakeConfig()
    lb = (low or {}).get(receiver.name)
    if cfg.fdtd and lb is None and not own_wave_pass:
        if cfg.wave_only:
            raise RuntimeError("wave-only output: no wave band for %s -> %s (it failed)"
                               % (source.name, receiver.name))
        cfg = replace(cfg, fdtd=False)
    if rcv_radius is not None and rcv_radius != cfg.rcv_radius:
        cfg = replace(cfg, rcv_radius=rcv_radius)
    if resources is None:
        return bake(scene, source, receiver, cfg, progress=progress, low_band=lb)
    return bake(scene, source, receiver, cfg, progress=progress, low_band=lb,
                resources=resources)


def apply_source_directivity(events: List[AcousticEvent],
                             dirv: Directivity, src_forward) -> None:
    """Scale event amplitudes by sqrt(Q_b(theta)) according to their
    emission direction from the source."""
    fwd = np.asarray(src_forward, dtype=np.float64)
    for ev in events:
        e = getattr(ev, "emit_dir", None)
        if e is None:
            continue
        ct = float(np.clip(np.dot(fwd, np.asarray(e, dtype=np.float64)),
                           -1.0, 1.0))
        ev.amps = ev.amps * dirv.amp(ct)
        if getattr(ev, "incoherent", None) is not None:
            ev.incoherent = ev.incoherent * dirv.amp(ct) ** 2
        if getattr(ev, "turbulent", None) is not None:
            ev.turbulent = ev.turbulent * dirv.amp(ct) ** 2


def add_incoherent(events, hist, dirs, bin_dt) -> None:
    """Add the energy that rough grounds take from the coherent reflections to the echogram,
    at their arrival time and from their direction. For energy metrics (receiver grids): the
    impulse responses render it with its own spectrum (ir_synthesis.scattered_part)."""
    n_bins = hist.shape[1]
    for ev in events:
        e = getattr(ev, "incoherent", None)
        t = getattr(ev, "turbulent", None)
        if t is not None:
            e = t if e is None else e + t
        if e is None:
            continue
        k = int(ev.time / bin_dt)
        if 0 <= k < n_bins:
            hist[:, k] += e
            if dirs is not None:
                dirs[k] += float(np.sum(e)) * np.asarray(ev.direction, dtype=np.float64)


def native_available() -> bool:
    return _native is not None and _native.is_available()


def gpu_available() -> bool:
    return _native is not None and _native.gpu_available()

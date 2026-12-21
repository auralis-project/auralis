"""Place wave probes and decode their responses."""
from __future__ import annotations

import os

import numpy as np

from ..acoustics.bands import CENTERS
from ..acoustics.directivity import as_directivity
from ..config import BakeConfig, ReceiverDef, SourceDef
from ..propagation.air import config_speed_of_sound


def wave_ear_half(cfg) -> float:
    """Half spacing (m) of the wave band's ear probes: cfg.wave_ear_half if set, else the
    HRTF set's diffuse-coherence equivalent, else Kuhn's low-frequency limit of a rigid
    sphere (ITD 3a/c sin, i.e. probes 1.5 a from the centre)."""
    half = float(getattr(cfg, "wave_ear_half", 0.0) or 0.0)
    if half > 0.0:
        return half
    path = getattr(cfg, "hrtf_path", "")
    if path and str(getattr(cfg, "output_layout", "binaural")).lower() != "stereo":
        from .hrtf_sofa import load_hrtf
        return load_hrtf(path, int(cfg.fs)).wave_ear_half()
    from .hrtf import HEAD_RADIUS
    return 1.5 * HEAD_RADIUS


HEAD_PROBES = {7: 1, 19: 2}      # probes of the 'hrtf' wave heads -> ambisonic order


def _wave_head_on(cfg) -> bool:
    """An 'hrtf' / 'hrtf2' wave head is used (binaural output only)."""
    return (str(getattr(cfg, "wave_head", "ears")).lower() in ("hrtf", "hrtf2")
            and str(getattr(cfg, "output_layout", "binaural")).lower() != "stereo")


def wave_head_probes(pos, forward, up, fc: float, c: float, order: int = 1):
    """The probes of the 'hrtf' wave head: the centre, then +- h along the head's front,
    left and up (7, first order); second order adds the 12 diagonals (+-h, +-h) in the
    front-left, front-up and left-up planes (19). h = one cell of the grid (fdtd.wave_dx)."""
    from ..wave.fdtd import wave_dx
    pos = np.asarray(pos, dtype=np.float64)
    f = np.asarray(forward, dtype=np.float64)
    f = f / np.linalg.norm(f)
    u = np.asarray(up, dtype=np.float64)
    u = u - np.dot(u, f) * f
    u = u / np.linalg.norm(u)
    left = np.cross(u, f)
    h = head_probe_spacing(fc, c, order)
    out = [pos] + [pos + s * h * a for a in (f, left, u) for s in (1.0, -1.0)]
    if int(order) >= 2:
        for a, b in ((f, left), (f, u), (left, u)):
            out += [pos + h * (sa * a + sb * b) for sa in (1.0, -1.0) for sb in (1.0, -1.0)]
    return out


def head_probe_spacing(fc: float, c: float, order: int = 1) -> float:
    """h of the wave head's probes: one cell of the grid (fdtd.wave_dx).

    Second order uses AURALIS_HEAD2_CELLS cells instead. 2 and 3 cells give the same
    free-field level differences as 1: the trilinear taps are not the limit."""
    from ..wave.fdtd import wave_dx
    k = 1.0 if int(order) < 2 else float(os.environ.get("AURALIS_HEAD2_CELLS", "1"))
    return k * wave_dx(fc, c)


def _head_order(cfg) -> int:
    return 2 if str(getattr(cfg, "wave_head", "ears")).lower() == "hrtf2" else 1


_HEAD_DECODERS: dict = {}


def wave_head_ambi(cols, fs: int, fc: float, c: float):
    """(n, 4) or (n, 9) ACN/SN3D ambisonics in the head frame from the 7 or 19 probes of
    wave_head_probes: W = centre; order 1 = pressure differences across 2h over 2j sin(kh);
    order 2 = second differences along the axes and across the diagonals, over -4 sin^2(kh/2)
    and -4 sin^2(kh) (a plane wave's values); regularised below 20 Hz, 0 above kh = pi/2."""
    from ..wave.fdtd import wave_dx
    p = np.asarray(cols, dtype=np.float64)
    n = p.shape[0]
    order = HEAD_PROBES[p.shape[1]]
    h = head_probe_spacing(fc, c, order)
    nfft = 1 << int(np.ceil(np.log2(2 * n)))
    f = np.fft.rfftfreq(nfft, 1.0 / int(fs))
    kh = 2.0 * np.pi * f / c * h
    kh0 = 2.0 * np.pi * 20.0 / c * h
    band = kh < 0.5 * np.pi

    def inv(d, d0):
        """Regularised 1/d below 20 Hz, 0 above kh = pi/2."""
        return np.where(band, d / (d * d + d0 * d0), 0.0)
    g = inv(np.sin(kh), np.sin(kh0)) / 2j

    def spec(x, gain):
        return np.fft.irfft(np.fft.rfft(x, nfft) * gain, nfft)[:n]

    def grad(a, b):
        return spec(p[:, a] - p[:, b], g)
    ambi = [p[:, 0], grad(3, 4), grad(5, 6), grad(1, 2)]              # W Y Z X
    if order >= 2:
        # plane wave e^{jk u.r}: (P+ - 2 P0 + P-) = -4 sin^2(k h u_a / 2) P0 ~ u_a^2 times
        # -4 sin^2(kh/2); the four diagonals of a plane: -4 sin(k h u_a) sin(k h u_b) P0
        g2 = inv(-4.0 * np.sin(0.5 * kh) ** 2, -4.0 * np.sin(0.5 * kh0) ** 2)
        gx = inv(-4.0 * np.sin(kh) ** 2, -4.0 * np.sin(kh0) ** 2)
        xx = spec(p[:, 1] - 2.0 * p[:, 0] + p[:, 2], g2)              # front
        yy = spec(p[:, 3] - 2.0 * p[:, 0] + p[:, 4], g2)              # left
        zz = spec(p[:, 5] - 2.0 * p[:, 0] + p[:, 6], g2)              # up

        def cross(k0):
            return spec(p[:, k0] - p[:, k0 + 1] - p[:, k0 + 2] + p[:, k0 + 3], gx)
        xy, xz, yz = cross(7), cross(11), cross(15)
        r3 = np.sqrt(3.0)
        ambi += [r3 * xy, r3 * yz, 0.5 * (3.0 * zz - p[:, 0]), r3 * xz,
                 0.5 * r3 * (xx - yy)]                                 # ACN 4-8, SN3D
    return np.stack(ambi, axis=1)


def wave_head_decode(cols, cfg, fc: float, c: float):
    """(n, 3) left, right, centre of the wave band from its 7 or 19 probes: first- or
    second-order ambisonics (wave_head_ambi) decoded through the HRTF set of cfg.hrtf_path
    (the head model otherwise) by ambidecode's decoder, its latency removed."""
    from .ambidecode import decode, decoder_filters
    p = np.asarray(cols, dtype=np.float64)
    n = p.shape[0]
    order = HEAD_PROBES[p.shape[1]]
    fs = int(cfg.fs)
    ambi = wave_head_ambi(p, fs, fc, c)
    path = str(getattr(cfg, "hrtf_path", "") or "")
    key = (fs, round(float(c), 6), path, order)
    if key not in _HEAD_DECODERS:
        hset = None
        if path:
            from .hrtf_sofa import load_hrtf
            hset = load_hrtf(path, fs)
        _HEAD_DECODERS[key] = decoder_filters(order, fs, c, hrtf_set=hset)
    filt, lat = _HEAD_DECODERS[key]
    ears = decode(ambi, filt)[lat:lat + n]
    if len(ears) < n:
        ears = np.pad(ears, ((0, n - len(ears)), (0, 0)))
    return np.column_stack([ears[:, 0], ears[:, 1], p[:, 0]])


def _omni_low(ir_low, n):
    """Centre pressure of a low band (3 columns), else the mean of the ears / mono."""
    lo = np.asarray(ir_low, dtype=np.float64)
    if lo.ndim == 2:
        lo = lo[:, 2] if lo.shape[1] >= 3 else lo.mean(axis=1)
    return np.pad(lo, (0, max(0, n - len(lo))))[:n]


_PACKED_WIDTHS = frozenset(2 + (order + 1)**2 for order in range(1, 11))


def _fuse_ambi_w(ambi, ir_low, fc, fs):
    """Fuse W and available world-frame channels. Other orders keep their geometric IR."""
    from ..wave.crossover import fuse_low_high
    lo = np.asarray(ir_low, dtype=np.float64)
    if lo.ndim == 2 and lo.shape[1] in _PACKED_WIDTHS:
        width = min(ambi.shape[1], lo.shape[1] - 2)
        out = ambi.copy()
        low = lo[:, 2:2 + width]
        if len(low) < len(out):
            low = np.pad(low, ((0, len(out) - len(low)), (0, 0)))
        out[:, :width] = fuse_low_high(ambi[:, :width], low[:len(out)], fc, fs)
        return out
    if lo.ndim == 2:
        lo = lo[:, 2] if lo.shape[1] >= 3 else lo.mean(axis=1)
    n = ambi.shape[0]
    if len(lo) < n:
        lo = np.pad(lo, (0, n - len(lo)))
    out = ambi.copy()
    out[:, :1] = fuse_low_high(ambi[:, :1], lo[:n], fc, fs)
    return out


def wave_source_pattern(source: SourceDef, cfg: BakeConfig, fc: float):
    """(axis, per-band a) of a directional source for the wave band, or (None, None)
    when it is omni below ~2 fc or the option is off: then a single FDTD run."""
    if not getattr(cfg, "fdtd_source_directivity", True) or getattr(source, "surface", ""):
        return None, None
    d = as_directivity(source.directivity)
    if d is None:
        return None, None
    a = d.first_order_weights()
    if np.all(a[CENTERS <= 2.0 * fc] > 0.98):
        return None, None
    return np.asarray(source.forward, dtype=np.float64), a


def wave_source_gains_db(source: SourceDef, cfg: BakeConfig, fc: float):
    """Per-octave gains (dB, 125 Hz - 8 kHz) giving the wave band the source's power per octave.

    For a directivity table that carries the radiated spectrum (on-axis level not 1 in every
    band, e.g. the BRAS dodecahedron normalised to its spherical mean at 1 kHz). The
    geometrical solver radiates that table as is, but the wave band's monopole or first-order
    pattern has an on-axis level of 1. None for tables normalised on axis: the wave band is
    then unchanged. Bands above 2 fc hold the last value."""
    d = as_directivity(source.directivity)
    if d is None or np.allclose(d.table[:, 0], 1.0) or getattr(source, "surface", ""):
        return None
    axis, _ = wave_source_pattern(source, cfg, fc)
    mq = np.maximum(d.mean_q(), 1e-9)
    p = np.ones_like(mq) if axis is None else np.clip(mq, 0.25, 1.0)
    g = 10.0 * np.log10(mq / p)
    k = np.nonzero(CENTERS <= 2.0 * fc)[0]
    last = int(k[-1]) if len(k) else 0
    g[last + 1:] = g[last]
    return g


def _wave_spectrum(ir_low, source: SourceDef, cfg: BakeConfig, fc: float):
    """The wave band (n,) or (n, probes) filtered by wave_source_gains_db (as is when None),
    with the air's absorption when cfg.wave_air."""
    if getattr(cfg, "wave_air", False):
        from ..propagation.air import apply_air_to_ir
        ir_low = apply_air_to_ir(ir_low, cfg.fs, config_speed_of_sound(cfg), cfg.temperature_c,
                                 cfg.humidity_percent, cfg.pressure_kpa)
    g = wave_source_gains_db(source, cfg, fc)
    if g is None:
        return ir_low
    from .octave_fir import filter_ir, octave_fir
    print("[Auralis] wave band: spectrum of the source '%s' from its directivity table, "
          "%s dB (125 Hz-1 kHz)" % (source.name, np.round(g[:4], 2).tolist()))
    return filter_ir(np.asarray(ir_low, dtype=np.float64), octave_fir(g, cfg.fs))


def _probe_spectrum(cols, source, cfg, fc, receivers=1):
    """Filter the head and world probes in separate batches to preserve W and the ears."""
    if not cfg.wave_ambi_order or cols.ndim == 1 or cols.shape[1] == 1:
        return _wave_spectrum(cols, source, cfg, fc)
    # The FFT may vectorize across channels. Keep the original batch size and order
    # for the head probes so adding a directional channel cannot change rounding.
    width = cols.shape[1] // receivers
    from ...wave_probes import probe_count
    extra = probe_count(cfg.wave_ambi_order)
    head = np.tile(np.arange(width) < width - extra, receivers)
    out = np.empty_like(cols, dtype=np.float64)
    for mask in (head, ~head):
        out[:, mask] = _wave_spectrum(cols[:, mask], source, cfg, fc)
    return out


def wave_probes(rcv, cfg, fc, c):
    """Head probes followed by world-axis offsets, sharing the centre pressure."""
    base = _ear_probes(rcv, cfg, fc, c)
    order = cfg.wave_ambi_order
    if not order:
        return base
    if order not in range(1, 11) or cfg.ambisonic_order < order or len(base) < 3:
        raise ValueError("wave_ambi_order needs binaural probes and matching Ambisonic order")
    if order > 2:
        from ...wave_probes import spherical_probes
        return base + list(spherical_probes(rcv.position, cfg, fc, c))
    world = wave_head_probes(rcv.position, [1, 0, 0], [0, 0, 1], fc, c, order)
    return base + world[1:]


def _decode_probes(cols, cfg, fc, c):
    """Pack the ears and W, then directional channels in world ACN/SN3D order."""
    if cols.ndim == 1 or cols.shape[1] == 1:
        return cols
    n = 0
    if cfg.wave_ambi_order:
        from ...wave_probes import probe_count
        n = probe_count(cfg.wave_ambi_order)
    head = cols[:, :-n] if n else cols
    if head.shape[1] in HEAD_PROBES:
        head = wave_head_decode(head, cfg, fc, c)
    if not n:
        return head
    probes = np.column_stack([head[:, 2], cols[:, -n:]])
    if cfg.wave_ambi_order > 2:
        from ...wave_probes import decode_spherical
        return np.column_stack([head[:, :2], decode_spherical(probes, cfg, fc, c)])
    return np.column_stack([head[:, :2], wave_head_ambi(probes, cfg.fs, fc, c)])


def _ear_probes(rcv: ReceiverDef, cfg: BakeConfig, fc: float, c: float) -> list:
    """The wave band's probes of a receiver: its position (stereo), the two ears (plus the
    centre for ambisonic W), or the 7 / 19 probes of an 'hrtf' / 'hrtf2' wave head."""
    pos = np.asarray(rcv.position, dtype=np.float64)
    if str(getattr(cfg, "output_layout", "binaural")).lower() == "stereo":
        return [pos]
    fwd = np.asarray(rcv.forward, dtype=np.float64)
    upv = np.asarray(rcv.up, dtype=np.float64)
    r = np.cross(fwd, upv)
    nr = np.linalg.norm(r)
    if nr <= 1e-9:
        return [pos]
    r = r / nr
    if _wave_head_on(cfg):
        return wave_head_probes(pos, fwd, upv, fc, c, _head_order(cfg))
    h = wave_ear_half(cfg)
    ears = [pos - h * r, pos + h * r]
    # ambisonic W needs the pressure at the centre: one more probe, the
    # ears' recordings are unchanged (columns: left, right, centre)
    return ears + [pos] if int(getattr(cfg, "ambisonic_order", 0)) > 0 else ears

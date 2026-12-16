"""Compute levels and metrics across the crossover."""
from __future__ import annotations

import numpy as np

from .bands import CENTERS, LABELS, N_BANDS


def wave_bands(fc: float) -> np.ndarray:
    """Octaves (CENTERS) the wave band covers whole: upper edge (centre x sqrt 2) <= fc."""
    return CENTERS * 2.0 ** 0.5 <= float(fc)


def wave_omni_lp(wave_omni, fc: float, fs: int) -> np.ndarray:
    """The wave band's omni IR through the crossover's low-pass (zero phase, as fused)."""
    from ..wave.crossover import design_crossover
    w = np.asarray(wave_omni, dtype=np.float64)
    lp, _hp, delay = design_crossover(fc, fs)
    return np.convolve(w, lp)[delay:delay + len(w)]


def wave_only_metrics(omni, fs: int, fc: float, metrics: dict) -> dict:
    """What a wave-only result reports: per_band from its IR (ISO 3382, true octaves), G and SPL
    of the octaves it covers, None elsewhere (the echogram's values are the geometrical
    solver's, not this result's)."""
    from .rirmetrics import band_metrics as ir_band_metrics
    ok = wave_bands(fc)
    m = ir_band_metrics(np.asarray(omni, dtype=np.float64), fs)
    per_band = {}
    for b, lab in enumerate(LABELS):
        if not ok[b]:
            per_band[lab] = {k: None for k in ("RT", "RT_method", "EDT", "C50", "C80", "D50",
                                               "Ts")}
            continue
        rt, meth = (m["T30"][b], "T30") if m["T30"][b] is not None else (m["T20"][b], "T20")
        per_band[lab] = {"RT": rt, "RT_method": meth if rt is not None else None,
                         "EDT": m["EDT"][b], "C50": m["C50"][b], "C80": m["C80"][b],
                         "D50": m["D50"][b],
                         "Ts": None if m["Ts"][b] is None else m["Ts"][b] / 1000.0}
    g = [float(v) if o else None for v, o in zip(metrics["g_bands"], ok)]
    spl = [float(v) if o else None for v, o in zip(metrics["spl_bands"], ok)]
    # overall levels need every octave: none here
    return {"per_band": per_band, "g_bands": g, "spl_bands": spl,
            "spl_db": None, "spl_dba": None, "g_mid": None, "wave_only": True,
            "wave_bands": [bool(x) for x in ok], "eax": {k: None for k in metrics["eax"]}}


def hybrid_level_shift_db(wave_omni, hist_total, fs: int, fc: float,
                          geometrical: bool = True) -> np.ndarray:
    """Per-band shift (dB) from the echogram's levels (G, SPL) to those of the hybrid IR.

    Applies to the bands the wave band reaches (centre <= 2 fc), 0 above. Per true octave:
    the energy of the low-passed wave band (omni IR, absolute 'pressure re 1 m' convention)
    plus the echogram's energy times the share of the octave the crossover's high-pass lets
    through. The geometrical part is not taken from its synthesized noise (one realisation
    varies by +-1.6 dB in the 125 Hz octave).
    geometrical=False: the wave band's energy alone (wave-only output)."""
    from ..wave.crossover import design_crossover
    from .level import band_energies, strength_g
    from .rirmetrics import strength_db
    k = CENTERS <= 2.0 * float(fc)
    out = np.zeros(N_BANDS)
    if not k.any():
        return out
    w = np.asarray(wave_omni, dtype=np.float64)
    lp, hp, delay = design_crossover(fc, fs)
    w_lp = np.convolve(w, lp)[delay:delay + len(w)]
    hp_ir = np.zeros(len(hp) + 2 * delay)
    hp_ir[:len(hp)] = hp                               # an impulse through the high-pass
    cen = CENTERS[k]

    def lin(g):
        return np.array([0.0 if v is None else 10.0 ** ((v - 20.0) / 10.0) for v in g])
    e_wave = lin(strength_db(w_lp, fs, cen))
    share_hp = lin(strength_db(hp_ir, fs, cen))
    e_echo = band_energies(hist_total)[k]
    e = e_wave + e_echo * share_hp if geometrical else e_wave
    g_echo = strength_g(band_energies(hist_total))[0][k]
    ok = e > 0
    out[np.nonzero(k)[0][ok]] = 10.0 * np.log10(e[ok]) + 20.0 - g_echo[ok]
    return out

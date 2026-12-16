"""Check late energy and combine wave and ray responses."""
from __future__ import annotations

import os

import numpy as np

from .grid import _LAMBDA, _LAMBDA4


def subsonic_highpass(f: np.ndarray, f_c: float) -> np.ndarray:
    """Frequency response of a causal 4th-order Butterworth high-pass at f_c."""
    s = 1j * np.asarray(f, float) / f_c
    s2 = s * s
    return s2 * s2 / ((s2 + 2.0 * np.sin(np.pi / 8) * s + 1.0)
                      * (s2 + 2.0 * np.sin(3 * np.pi / 8) * s + 1.0))


LATE_RISE_DB = 30.0


def late_rise(p, dt, block_s=0.02):
    """Largest late rise of a run p (n_steps, n_rcv), in dB with its time in s.

    Two readings, the worse one is returned. The varying part (first difference) may not rise
    above its quietest block since its peak in the first half: a passive room only decays.
    The mean level (the room's uniform pressure, a step or a slow decay after the source) may
    not grow above its largest value over the first tenth of the run (at least 0.1 s),
    floored 60 dB under the peak of |p| there.
    The difference alone misses a mode that grows near DC. The CUDA watchdog only sees a
    growth of 80 dB over the field at its first check, which a mode seeded by rounding can
    stay under for the whole response."""
    p = np.asarray(p, dtype=np.float64).reshape(len(p), -1)
    x = np.diff(p, axis=0)
    n = max(1, int(round(block_s / dt)))
    m = len(x) // n
    if m < 3:
        return 0.0, 0.0
    e = (x[:m * n].reshape(m, n, -1) ** 2).sum(axis=1)
    e_db = 10.0 * np.log10(e + 1e-300)
    mean = np.abs(p[:m * n].reshape(m, n, -1).mean(axis=1))
    half = max(1, m // 2)
    # the uniform pressure is set once the source has played: its level over the first
    # tenth of the run (at least 0.1 s) is the reference
    k_ref = min(m - 1, max(1, int(np.ceil(max(0.1, 0.1 * m * n * dt) / (n * dt)))))
    worst, t_worst = 0.0, 0.0
    for r in range(e_db.shape[1]):
        # the peak of the first half: a growth may end above it
        k0 = int(np.argmax(e_db[:half, r]))
        # floor 120 dB under the peak: exact silences are not a level to rise from
        tail = np.maximum(e_db[k0:, r], e_db[k0, r] - 120.0)
        rise = tail - np.minimum.accumulate(tail)
        k = int(np.argmax(rise))
        if rise[k] > worst:
            worst, t_worst = float(rise[k]), (k0 + k + 1) * n * dt
        ref = max(float(mean[:k_ref, r].max()), 1e-3 * float(np.abs(p[:k_ref * n, r]).max()),
                  1e-300)
        dc = 20.0 * np.log10(np.maximum(mean[k_ref:, r], 1e-300) / ref)
        k = int(np.argmax(dc))
        if dc[k] > worst:
            worst, t_worst = float(dc[k]), (k_ref + k + 1) * n * dt
    return worst, t_worst


def check_late_rise(p, dt, what="wave band"):
    """Raise the watchdog's RuntimeError when the energy of a closed room's run rises by
    LATE_RISE_DB after its peak (AURALIS_FDTD_LATE_RISE_DB sets the threshold, 0 turns the
    check off)."""
    limit = float(os.environ.get("AURALIS_FDTD_LATE_RISE_DB", LATE_RISE_DB))
    if limit <= 0.0:
        return
    rise, t = late_rise(p, dt)
    if rise > limit:
        raise RuntimeError(
            "FDTD instability caught by the late-rise check: the %s rises by %.0f dB after "
            "its decay (at %.2f s). Workarounds: shorten the duration, change the transition "
            "frequency, or turn the FDTD off (rays only, validated). Please report the scene."
            % (what, rise, t))


# Complementary linear-phase crossover

def design_crossover(f_cross: float, fs: int, n_taps: int = 0):
    """Windowed-sinc low-pass and high-pass = delta - low-pass: (lp, hp, delay).

    The two sum exactly to an impulse delayed by (N - 1) / 2 samples."""
    if n_taps <= 0:
        n_taps = int(2 * round(3.0 * fs / f_cross) + 1)
    n_taps |= 1
    m = np.arange(n_taps) - (n_taps - 1) / 2.0
    h = 2.0 * f_cross / fs * np.sinc(2.0 * f_cross / fs * m)
    h *= np.kaiser(n_taps, 8.0)
    h /= h.sum()
    hp = -h
    hp[(n_taps - 1) // 2] += 1.0
    return h, hp, (n_taps - 1) // 2


def _resample_fft(x: np.ndarray, fs_in: float, fs_out: int,
                  n_out: int) -> np.ndarray:
    """Resample by spectral zero-padding, the signal padded first so it does not wrap."""
    n_in = len(x)
    n_pad = int(2 ** np.ceil(np.log2(n_in * 2)))
    X = np.fft.rfft(x, n_pad)
    n2 = int(round(n_pad * fs_out / fs_in))
    Y = np.zeros(n2 // 2 + 1, dtype=complex)
    k = min(len(X), len(Y))
    Y[:k] = X[:k]
    y = np.fft.irfft(Y, n2) * (n2 / n_pad)
    return y[:n_out] if len(y) >= n_out else np.pad(y, (0, n_out - len(y)))


def auto_crossover(volume_m3: float, duration_s: float,
                   speed_of_sound: float, f_schroeder: float,
                   order: int = 4, budget_gcell: float = 40.0,
                   fcross_max: float = 700.0) -> tuple:
    """Automatic crossover frequency from a compute budget, cost ~ V duration c / (lam h^4).
    Returns (fc, fc_budget) in Hz."""
    lam = _LAMBDA4 if int(order) == 4 else _LAMBDA
    B = max(float(budget_gcell), 0.5) * 1e9
    h_star = (1.3 * max(volume_m3, 1.0) * max(duration_s, 0.05)
              * speed_of_sound / (lam * B)) ** 0.25
    fc_budget = speed_of_sound / (13.5 * h_star)
    fc = max(float(f_schroeder), min(fc_budget, float(fcross_max)))
    fc = float(np.clip(fc, 60.0, max(float(fcross_max), 60.0)))
    return fc, float(fc_budget)


def fuse_low_high(ir_geo: np.ndarray, ir_low: np.ndarray,
                  f_cross: float, fs: int):
    """ir = HP * ir_geo + LP * ir_low, delays aligned. ir_low is (n,), the same for every
    channel, or (n, n_ch)."""
    lp, hp, delay = design_crossover(f_cross, fs)
    n = ir_geo.shape[0]
    out = np.zeros_like(ir_geo)
    low2 = np.atleast_2d(ir_low.T).T
    for ch in range(ir_geo.shape[1]):
        lo = np.convolve(low2[:n, min(ch, low2.shape[1] - 1)],
                         lp)[delay:delay + n]
        hi = np.convolve(ir_geo[:, ch], hp)[delay:delay + n]
        out[:, ch] = hi + lo
    return out

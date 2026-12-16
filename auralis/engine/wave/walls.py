"""Fit wall admittance and check filter stability."""
from __future__ import annotations

import os

import numpy as np


_FIT_CACHE: dict = {}


def _fit_random_cached(alpha, centers, f_hi, l_max=None):
    """fit_admittance_random(alpha, centers, f_hi=f_hi, l_max=l_max), memoised.

    The fit is deterministic, and a series of runs would refit every material each time
    (~0.1 s each). Copies are returned."""
    from ..acoustics.reflection import fit_admittance_random
    key = (np.asarray(alpha, dtype=np.float64).tobytes(),
           np.asarray(centers, dtype=np.float64).tobytes(), float(f_hi),
           None if l_max is None else float(l_max))
    hit = _FIT_CACHE.get(key)
    from ..cachestats import count
    count("wall_fit", hit is not None)
    if hit is None:
        hit = fit_admittance_random(alpha, centers, f_hi=f_hi, l_max=l_max)
        if len(_FIT_CACHE) > 512:
            _FIT_CACHE.clear()
        _FIT_CACHE[key] = hit
    gi, A, l = hit
    return gi, np.array(A, copy=True), np.array(l, copy=True)


def gamma_from_alpha(alpha_low: np.ndarray) -> np.ndarray:
    """Normalized admittance per material from the low-band absorption, at normal incidence:
    R = sqrt(1 - alpha), gamma = (1 - R) / (1 + R)."""
    a = np.clip(np.asarray(alpha_low, dtype=np.float64), 0.0, 0.999)
    R = np.sqrt(1.0 - a)
    return np.clip((1.0 - R) / (1.0 + R), 0.0, 1.5)



def _alpha_at(gi, A, l, f):
    """Random-incidence alpha of a wall filter (continuous model) at f Hz."""
    from ..acoustics.reflection import alpha_random
    w = 2.0 * np.pi * f
    y = gi + sum(a / (1j * w + ll) for a, ll in zip(np.atleast_1d(A), np.atleast_1d(l)))
    return float(alpha_random(np.array([y]))[0])


def _phys_fit_mode():
    """Wall fit of the non-resonant physical materials.

    "auto" (fit_physical_wall) or "anchored" (the continuous anchored fit, kept for
    comparisons). Set by AURALIS_FDTD_PHYS_FIT."""
    return os.environ.get("AURALIS_FDTD_PHYS_FIT", "auto")


_WALL_FIT_CACHE: dict = {}


def _nyquist_drive(A, sections, dt, lam):
    """Dimensionless explicit drive of one unit wall face at z = -1."""
    from ..acoustics.reflection import _res_five
    # The trapezoidal state input and centred damping both vanish for alternating
    # pressures. The remaining direct feedthrough acts as a local stiffness.
    return lam * dt * (sum(A) + sum(_res_five(sec)[0] for sec in sections))


def fit_physical_wall(gamma_fn, f_max, dt, lam, key=None):
    """Discrete wall filter of a physical model with normal admittance gamma_fn(f).

    Candidates are judged on the reflection the grid realises (wall_R_discrete, normal
    incidence, 30 Hz to the crossover), never on the continuous admittance:
    1) the complex fit, kept as is when passive,
    2) the same fit with passivity enforced, when the first one is active,
    3) when both miss the model by more than 0.05 (cavities, slotted panels), a passive
       vector fit with 1-3 resonant sections, kept if it is 20 % better.
    On 99 inferred impedance-tube samples the complex fit errs by 0.058 in |R|, against 0.149
    for an alpha-only fit. Returns (gi, A, l, sections or None, label, error)."""
    from ..acoustics.reflection import (
        current_wall_closure, fit_admittance_complex, fit_wall_table, wall_R_discrete,
    )
    ck = None if key is None else (key, float(dt), float(lam), float(f_max),
                                   current_wall_closure())
    if ck is not None and ck in _WALL_FIT_CACHE:
        return _WALL_FIT_CACHE[ck]
    fg = np.geomspace(30.0, 1.2 * f_max, 48)
    gt = gamma_fn(fg)
    fe = np.geomspace(30.0, f_max / 1.5, 40)
    ge = gamma_fn(fe)
    rt = (1.0 - ge) / (1.0 + ge)
    r0 = wall_R_discrete(fe, 0.0, np.zeros(2), np.ones(2), dt, lam)
    ph = np.conj(r0 / np.abs(r0))
    fp = np.geomspace(5.0, 0.45 / dt, 300)

    def judge(gi, A, l, secs):
        err = float(np.mean(np.abs(wall_R_discrete(fe, gi, A, l, dt, lam, res=secs) * ph - rt)))
        over = float(np.abs(wall_R_discrete(fp, gi, A, l, dt, lam, res=secs)).max() - 1.0)
        if secs is None:
            over = max(over, -wall_passivity(gi, A, l, dt)[0])
        return err, over

    cands = []
    fit = fit_admittance_complex(fg, gt, l_max=0.6 / dt, dt=dt, lam=lam)
    cands.append(("complex", fit + (None,)) + judge(*fit, None))
    if cands[0][3] > 1e-4:
        fit = fit_admittance_complex(fg, gt, l_max=0.6 / dt, dt=dt, lam=lam, pass_weight=1e5)
        cands.append(("complex, passivity enforced", fit + (None,)) + judge(*fit, None))
    passive = [c for c in cands if c[3] <= 1e-4]
    best = min(passive or cands, key=lambda c: (c[3] > 1e-4, c[2]))
    if best[2] > 0.05:
        ft = np.geomspace(30.0, 1.2 * f_max, 60)
        gft = gamma_fn(ft)
        for n in (1, 2, 3):
            try:
                gi, A, l, secs, _rms = fit_wall_table(ft, gft, dt, lam, n_sections=n)
            except Exception as exc:          # warn, and keep the best fit so far
                print("[Auralis] WARNING: resonant-section wall fit failed (%s)" % exc)
                continue
            # Even without the spatial stencil the centred second difference can
            # balance at most four times the pressure at Nyquist. A reflection
            # check on propagating frequencies alone misses this unstable mode.
            drive = _nyquist_drive(A, secs, dt, lam)
            if drive >= 4:
                print("[Auralis] WARNING: rejected %d resonant sections, explicit "
                      "Nyquist drive %.3g exceeds the one-face limit" % (n, drive))
                continue
            c = ("%d resonant section(s)" % n, (gi, A, l, secs)) + judge(gi, A, l, secs)
            if c[3] <= 1e-4 and c[2] < 0.8 * best[2]:
                best = c
    gi, A, l, secs = best[1]
    out = (float(gi), np.asarray(A, float), np.asarray(l, float), secs, best[0], best[2])
    if ck is not None:
        _WALL_FIT_CACHE[ck] = out
    return out


def poromat_layers(spec):
    """Layers of a poromat spec, sugar forms ({"model": ...}, {"panel": ...}) included."""
    from ..acoustics import poromat
    return poromat.normalize_spec(spec).get("layers", [])


def wall_passivity(gi, A, l, dt, n=8192):
    """(smallest real part, its frequency in Hz) of the admittance the grid realises.

    g_inf sits in the implicit centred term, the branches are explicit at time n with the
    exponential/trapezoidal states of run_grid_python. A negative value is an active wall
    that creates energy. A fit passive in continuous time is not always passive on the grid:
    a stiff high-pass branch (l dt ~ 2, negative amplitude) can make a near-rigid wall active
    and start a slowly growing boundary mode."""
    w = np.linspace(0.0, np.pi / dt, n + 2)[1:-1]
    z = np.exp(1j * w * dt)
    acc = np.zeros(len(w), dtype=np.complex128)
    for a, ll in zip(np.atleast_1d(A), np.atleast_1d(l)):
        if a == 0.0:
            continue
        e = np.exp(-ll * dt)
        acc += a * (1.0 - (1.0 - e) * (z + 1.0) / (2.0 * (z - e)))
    re = (gi + dt * acc / (1j * np.sin(w * dt))).real
    k = int(np.argmin(re))
    return float(re[k]), float(w[k] / (2.0 * np.pi))


def wall_dc_residue(secs, dt):
    """(residue K of the admittance pole at DC, float32 rounding margin) of resonant sections.

    Near DC the sections add K / (j w) to the admittance (the branches add nothing). Re(Y)
    does not see this pole, but a negative K is a negative mass: the room's uniform-pressure
    mode grows exponentially. The margin bounds what float32 coefficients can move K by."""
    if not secs:
        return 0.0, 0.0
    from ..acoustics.reflection import _res_B_z, _res_five
    z1 = np.array([1.0 + 0.0j])
    k = float(_res_B_z(secs, z1, dt).real[0])
    size = 0.0
    for sec in secs:
        rA, rc1, rc2, b, w2 = _res_five(sec)
        part = _res_B_z([(0.0, rc1, rc2, b, w2)], z1, dt).real[0]
        size += abs(rA) + abs(float(part))
    return k, 8.0 * float(np.finfo(np.float32).eps) * size


def pin_dc_residue(secs, dt):
    """Sections whose clearly negative DC residue is raised to twice its float32 margin,
    through rA of the first (twice: the margin itself grows a little with rA). A residue within the margin (zero by construction for the physical form
    a jw / ((jw)^2 + b jw + w0^2)) is left as it is.

    rA adds the same constant at every z, so this only moves the reactance by dK / w, a
    mass far smaller than the wall's. Returns (sections, K before)."""
    k, margin = wall_dc_residue(secs, dt)
    if k >= -margin:
        return list(secs), k
    from ..acoustics.reflection import _res_five
    rA, rc1, rc2, b, w2 = _res_five(secs[0])
    return [(rA + (2.0 * margin - k), rc1, rc2, b, w2)] + list(secs[1:]), k


# Frequency-dependent admittance: fitting a passive model

def fit_admittance(alpha_bands, band_centers, f_max: float):
    """Fit a passive admittance Y(w) = g_inf + sum_k A_k / (jw + l_k) so that |R| follows
    sqrt(1 - alpha). Returns (g_inf, A (2,), l (2,))."""
    fb = np.asarray(band_centers, dtype=np.float64)
    ab = np.clip(np.asarray(alpha_bands, dtype=np.float64), 0.0, 0.999)
    sel = fb <= max(2.0 * f_max, fb[0] * 1.01)
    fb, ab = fb[sel], ab[sel]
    if len(fb) < 2:
        return float(gamma_from_alpha(ab[:1])[0]), np.zeros(2), np.ones(2)
    f = np.geomspace(max(20.0, 0.3 * fb[0]), min(1.2 * f_max, fb[-1]), 60)
    a_t = np.interp(f, fb, ab)
    R_t = np.sqrt(1.0 - a_t)
    w = 2.0 * np.pi * f

    def cost(g, A, l):
        Y = g + (A[0] / (1j * w + l[0]) + A[1] / (1j * w + l[1]))
        R = np.abs((1.0 - Y) / (1.0 + Y))
        return float(np.mean((R - R_t) ** 2))

    g0 = float(gamma_from_alpha(np.array([a_t.mean()]))[0])
    best = (cost(g0, np.zeros(2), np.ones(2)), g0, np.zeros(2), np.ones(2))
    lam_grid = 2.0 * np.pi * np.array([25.0, 45.0, 80.0, 140.0, 240.0,
                                       420.0, 700.0, 1100.0])
    for l1 in lam_grid:
        for l2 in lam_grid:
            if l2 < l1:
                continue
            for g in (0.25 * g0, g0, 2.0 * g0 + 0.02):
                for a1 in (0.0, 0.3 * l1, 1.0 * l1, 2.5 * l1):
                    for a2 in (0.0, 0.3 * l2, 1.0 * l2):
                        cc = cost(g, np.array([a1, a2]),
                                  np.array([l1, l2]))
                        if cc < best[0]:
                            best = (cc, g, np.array([a1, a2]),
                                    np.array([l1, l2]))
    _, g, A, l = best
    x = np.array([g, A[0], A[1], l[0], l[1]])
    step = 0.25 * np.maximum(np.abs(x), [0.02, 20.0, 20.0, 50.0, 50.0])
    for _ in range(120):
        improved = False
        for i in range(5):
            for sgn in (1.0, -1.0):
                y = x.copy()
                y[i] = max(0.0, y[i] + sgn * step[i])
                if i >= 3:
                    y[i] = max(y[i], 1.0)
                c = cost(y[0], y[1:3], y[3:5])
                if c < best[0]:
                    best = (c, y[0], y[1:3].copy(), y[3:5].copy())
                    x = y
                    improved = True
        if not improved:
            step *= 0.5
            if step.max() < 1e-4:
                break
    _, g, A, l = best
    return float(g), A.astype(np.float64), l.astype(np.float64)

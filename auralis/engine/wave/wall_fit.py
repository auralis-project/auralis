"""Fit wall filters to diffuse absorption data."""

from itertools import combinations

import numpy as np

from ..acoustics import reflection


def absorption(f, dt, gi, amplitudes, poles, sections=None):
    """Return diffuse absorption at frequencies in Hz for the discrete wall."""
    _, drive = reflection._wall_B(f, amplitudes, poles, dt, sections)
    return reflection.alpha_random(gi + dt * drive / (1j * np.sin(2 * np.pi * f * dt)))


def fit(alpha, centers, f_hi, dt, band_average=False, *, base=None):
    """Fit a passive wall model with two branches. Use Hz for frequencies and seconds for dt."""
    from .walls import wall_passivity

    centers = np.asarray(centers, float)
    alpha = np.asarray(alpha, float)
    if (centers.ndim != 1 or centers.size < 2 or alpha.shape != centers.shape
            or not np.isfinite(centers).all() or not np.isfinite(alpha).all()
            or centers[0] <= 0 or np.any(np.diff(centers) <= 0)
            or not (0 < f_hi < np.inf and 0 < dt < np.inf)):
        raise ValueError("Expected finite absorption and increasing positive frequencies")
    f = np.geomspace(max(50.0, 0.4 * centers[0]), 1.2 * min(f_hi, centers[-1]), 48)
    target = np.interp(f, centers, alpha)
    width = 1
    if f[0] >= f[-1] or f[-1] * dt >= .5:
        raise ValueError("No usable frequency interval below Nyquist")
    if band_average:
        # Equal log-frequency weights within each full octave or third octave.
        steps = round(1 / np.median(np.diff(np.log2(centers))))
        if steps not in (1, 3):
            raise ValueError("Expected octaves or third octaves")
        select = (centers >= f[0]) & (centers <= f_hi)
        if not select.any():
            raise ValueError("No band centres in the grid range")
        target = alpha[select]
        width = 16
        offset = ((np.arange(width) + 0.5) / width - 0.5) / steps
        f = (centers[select, None] * 2**offset).ravel()

    def average(values):
        return values.reshape(len(target), width, -1).mean(axis=1)

    def loss(model):
        return np.mean((average(absorption(f, dt, *model))[:, 0] - target) ** 2)

    conductance = np.array([reflection.invert_paris(a) for a in target])
    rates = np.geomspace(2 * np.pi * f[0], 0.6 / dt, 12)
    best = None
    for poles in combinations(rates, 2):
        poles = np.asarray(poles)
        decay = np.exp(-poles * dt)
        # Real parts of the two discrete admittances per unit DC gain.
        scale = 2 * (1 - decay) / ((1 + decay) * dt)
        den = (1 - decay) ** 2 + 4 * decay * np.sin(np.pi * dt * f[:, None]) ** 2
        basis = np.column_stack((np.ones(len(f)), (1 - decay) ** 2 / den))
        gi, a, b = np.linalg.lstsq(average(basis), conductance, rcond=None)[0]
        if gi < 0 or gi + a + b < 0:
            continue
        model = gi, scale * [a, b], poles
        error = loss(model)
        if not np.isfinite(error) or (best is not None and error >= best[0]):
            continue
        if wall_passivity(*model, dt)[0] >= 0:
            best = error, model
    if best is None:
        raise ValueError("No passive candidate for the material")
    if base is None:
        base = reflection.fit_admittance_random(alpha, centers, f_hi)
    baseline = loss(base)
    return best[1], float(np.sqrt(baseline)), float(np.sqrt(best[0]))


def resonant_fit(alpha, centers, f_hi, dt, lam, base):
    """Add one resonance if it reduces the absorption error and keeps the wall passive."""
    from .walls import _nyquist_drive, wall_dc_residue, wall_passivity

    centers = np.asarray(centers, float)
    alpha = np.asarray(alpha, float)
    if (centers.ndim != 1 or centers.size < 2 or alpha.shape != centers.shape
            or not np.isfinite(centers).all() or not np.isfinite(alpha).all()
            or centers[0] <= 0 or np.any(np.diff(centers) <= 0)
            or not (0 < f_hi < np.inf and 0 < dt < np.inf and 0 < lam < np.inf)):
        raise ValueError("Expected finite absorption and increasing positive frequencies")
    width = np.median(np.diff(np.log2(centers)))
    f = np.geomspace(max(50., .4 * centers[0]), 1.2 * min(f_hi, centers[-1]), 48)
    if f[0] >= f[-1] or f[-1] * dt >= .5:
        raise ValueError("No usable frequency interval below Nyquist")
    target = np.interp(f, centers, alpha)
    conductance = np.array([reflection.invert_paris(a) for a in target])
    rates = np.geomspace(2 * np.pi * f[0], .6 / dt, 12)
    decay = np.exp(-rates * dt)
    scale = 2 * (1 - decay) / ((1 + decay) * dt)
    den = (1 - decay)**2 + 4 * decay * np.sin(np.pi * dt * f[:, None])**2
    branches = (1 - decay)**2 / den
    best, sections = base, []
    error = np.mean((absorption(f, dt, *base) - target)**2)
    if error < 1e-20:
        return best, sections
    z = np.exp(2j * np.pi * f * dt)
    angle = np.linspace(0, np.pi, 8194)[1:-1]
    freq = angle / (2 * np.pi * dt)
    # Fix the half-power width from adjacent bands. There is no measured phase.
    for fc in centers[(centers >= f[0]) & (centers <= f_hi)]:
        w = 2 * np.pi * fc
        b = w * (2**(width / 2) - 2**(-width / 2))
        unit = [(b, b, w * w)]
        peak = (dt * reflection._res_B_z(unit, z, dt) / (1j * z.imag)).real
        for pair in combinations(range(len(rates)), 2):
            basis = np.column_stack((np.ones(len(f)), branches[:, pair], peak))
            gi, a1, a2, gain = np.linalg.lstsq(basis, conductance, rcond=None)[0]
            if gi < 0 or gi + a1 + a2 <= 0 or gain <= 0:
                continue
            idx = list(pair)
            model = gi, scale[idx] * [a1, a2], rates[idx]
            secs = [(gain * b, b, w * w)]
            loss = np.mean((absorption(f, dt, *model, secs) - target)**2)
            if not np.isfinite(loss) or loss >= error:
                continue
            if _nyquist_drive(model[1], secs, dt, lam) >= 4:
                continue
            # Require both the branches alone and the complete discrete filter to be passive.
            if wall_passivity(*model, dt)[0] < 0:
                continue
            k, margin = wall_dc_residue(secs, dt)
            if k < -margin:
                continue
            _, drive = reflection._wall_B(freq, model[1], model[2], dt, secs)
            real = gi + (dt * drive / (1j * np.sin(angle))).real
            if np.all(real >= 0):
                best, sections, error = model, secs, loss
    return best, sections

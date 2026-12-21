"""Point-source pressure around an isolated rigid sphere."""

import numpy as np


def rigid_sphere_response(
    frequencies, angles, radius, source_distance, mic_distance, speed_of_sound=343.0
):
    """Complex pressure (angles by frequencies), with free field exp(-ikd)/d.

    Frequencies in Hz, distances from the centre in metres, angles in radians
    between the source and microphone radii. One point may be flush. The other
    must be at least two radii away for the near-field series to converge quickly.
    Use DC or 0.01 <= ka <= 60, where ka is the wavenumber times the radius.
    """
    from scipy.special import spherical_jn, spherical_yn

    a, s, r, c = map(float, (radius, source_distance, mic_distance, speed_of_sound))
    if not np.isfinite([a, s, r, c]).all() or min(a, c) <= 0 or min(s, r) < a:
        raise ValueError("Use positive radius and sound speed and points on or outside the sphere")
    if max(s, r) < 2 * a:
        raise ValueError("At least one point must be two radii or more from the centre")
    f = np.atleast_1d(np.asarray(frequencies, float))
    theta = np.atleast_1d(np.asarray(angles, float))
    if any(v.ndim != 1 or not v.size or not np.isfinite(v).all() for v in (f, theta)):
        raise ValueError("Expected finite, non-empty frequency and angle vectors")
    k = 2 * np.pi * f / c
    x = k * a
    if np.any((f < 0) | ((f > 0) & (x < 0.01)) | (x > 60)):
        raise ValueError("Use DC or 0.01 <= ka <= 60")
    mu = np.cos(theta)
    d = np.sqrt(s * s + r * r - 2 * s * r * mu)[:, None]
    pressure = np.exp(-1j * k * d) / d
    # Expand only the scattered field. The evanescent tail decays as (a²/sr)^n.
    positive = f > 0
    if not positive.all():
        # Static Neumann solution for a finite-distance monopole.
        order = np.arange(48)
        q = a**2 / (s * r)
        coeff = q**order * order / (order + 1) * a / (s * r)
        pressure[:, ~positive] += np.polynomial.legendre.legval(mu, coeff)[:, None]
    k = k[positive]
    if not k.size:
        return pressure
    x = k * a
    n = np.arange(int(np.ceil(x.max())) + 36)[:, None]
    # Avoid evaluating high orders at the smallest arguments of a wide sweep.
    active = n < np.ceil(x) + 36
    n = np.where(active, n, 0)

    def outgoing(z, derivative=False):
        return spherical_jn(n, z, derivative) - 1j * spherical_yn(n, z, derivative)

    # Zero radial velocity at the wall determines each outgoing partial wave.
    ratio = spherical_jn(n, x, True) / outgoing(x, True)
    modes = 1j * k * (2 * n + 1) * ratio * outgoing(k * s) * outgoing(k * r)
    modes[~active] = 0
    pressure[:, positive] += np.polynomial.legendre.legvander(mu, len(n) - 1) @ modes
    return pressure

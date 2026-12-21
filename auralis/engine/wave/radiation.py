"""Continue a sampled outgoing pressure field beyond a spherical wave grid."""

import numpy as np


def sampling_sphere(radius, k_max):
    """Gauss-Legendre quadrature for a sphere of radius m and wavenumber in rad/m."""
    ka = k_max * radius
    order = int(np.ceil(ka + 4 * np.cbrt(ka) + 4))
    z, w = np.polynomial.legendre.leggauss(order + 1)
    count = 2 * order + 1
    phi = np.tile(np.arange(count) * (2 * np.pi / count), len(z))
    z = np.repeat(z, count)
    r = np.sqrt(1 - z * z)
    points = np.column_stack((r * np.cos(phi), r * np.sin(phi), z))
    return points * radius, np.repeat(w * (2 * np.pi / count), count), order


def _basis(points, order):
    from scipy.special import gammaln, lpmv

    phi = np.arctan2(points[:, 1], points[:, 0])
    z = np.clip(points[:, 2] / np.linalg.norm(points, axis=1), -1.0, 1.0)
    n = np.repeat(np.arange(order + 1), 2 * np.arange(order + 1) + 1)
    m = np.arange(len(n)) - n * (n + 1)
    a = abs(m)
    scale = np.exp(0.5 * (gammaln(n - a + 1) - gammaln(n + a + 1)))
    scale *= np.sqrt((2 * n + 1) * (1 + (a != 0).astype(float)) / (4 * np.pi))
    trig = np.where(m < 0, np.sin(phi[:, None] * a), np.cos(phi[:, None] * a))
    return trig * scale * lpmv(a, n, z[:, None]), n


def propagate(samples, pressure, targets, weights, order, k):
    """Map complex pressure (points, Hz) to a larger concentric sphere in free field."""
    from scipy.special import spherical_jn, spherical_yn

    r, outer = (np.linalg.norm(points[0]) for points in (samples, targets))
    if outer <= r:
        raise ValueError("The sources must lie outside the wave sampling sphere")
    ui, degrees = _basis(samples, order)
    uo, _ = _basis(targets, order)
    modes = ui.T @ (weights[:, None] * pressure)
    n = np.arange(order + 1)[:, None]
    k = np.asarray(k)
    positive = k > 0
    ratio = np.empty((len(n), len(k)), complex)
    ratio[:, ~positive] = (r / outer) ** (n + 1)

    def outgoing(radius):
        x = k[positive] * radius
        return spherical_jn(n, x) - 1j * spherical_yn(n, x)

    ratio[:, positive] = outgoing(outer) / outgoing(r)
    if not np.isfinite(ratio).all():
        raise ValueError("Unresolved outgoing modes. Reduce the bandwidth or sphere radius")
    return uo @ (modes * ratio[degrees])

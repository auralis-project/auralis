"""Check propagation, the rigid boundary and reciprocity of the sphere solution."""

import numpy as np
import pytest

from auralis import rigid_sphere_response


def test_sphere_boundary():
    a = 0.0875
    angles = np.linspace(0, np.pi, 25)
    f = [0, 250, 1700, 5000, 7750]
    h = 1e-6
    wall, near, far = [
        rigid_sphere_response(f, angles, a, 0.30, a + step) for step in (0, h, 2 * h)
    ]
    np.testing.assert_allclose(wall, rigid_sphere_response(f, angles, a, a, 0.30))
    # Zero normal velocity gives zero radial pressure derivative.
    np.testing.assert_allclose((-3 * wall + 4 * near - far) / (2 * h), 0, atol=1e-4)
    assert np.isfinite(wall).all() and np.all(abs(wall[-1]) > 0)


def test_sphere_range():
    with pytest.raises(ValueError):
        rigid_sphere_response(1000, 0, 0.1, 0.30, 0.09)
    with pytest.raises(ValueError):
        rigid_sphere_response(-1, 0, 0.1, 0.30, 0.13)
    with np.errstate(all="raise", under="ignore"):
        result = rigid_sphere_response([10, 30000], [0, np.pi], 0.1, 0.30, 0.13)
        assert np.isfinite(result).all()


def test_flush_pressure_from_wronskian():
    """Compare with the surface-only series, without adding a direct path."""
    from scipy.special import eval_legendre, spherical_jn, spherical_yn

    a, s = 0.0875, 0.30
    theta = np.linspace(0, np.pi, 48)
    frequencies = np.array([250, 1700, 2300, 5000, 7750])
    pressure = rigid_sphere_response(frequencies, theta, a, s, a)
    n = np.arange(60)
    p = eval_legendre(n, np.cos(theta[:, None]))
    for j, k in enumerate(2 * np.pi * frequencies / 343):
        hs = spherical_jn(n, k * s) - 1j * spherical_yn(n, k * s)
        dh = spherical_jn(n, k * a, True) - 1j * spherical_yn(n, k * a, True)
        surface = -p @ ((2 * n + 1) * hs / dh) / (k * a**2)
        np.testing.assert_allclose(pressure[:, j], surface, atol=1e-10, rtol=1e-10)

"""Plan wave grids and recover directional pressure from two spherical arrays."""

from functools import lru_cache

import numpy as np


def probe_count(order):
    """Extra world probes for each listener, excluding the central pressure."""
    if order in (0, 1, 2):
        return (0, 6, 18)[order]
    if order not in range(3, 11):
        raise ValueError("wave_ambi_order must be between 0 and 10")
    return 2 * (order + 3) * (2 * order + 5)


def wave_probe_plan(
    radius_m,
    frequency_hz,
    samples,
    *,
    angular_deg=180,
    memory_bytes=None,
    speed_of_sound=343.0,
    points_per_wavelength=9.0,
    cells_across=16,
    grid_spacing_m=None,
):
    """Plan a wave run and a per-listener float64 recording budget.

    The angular target uses a half-wavelength arc. The returned memory covers
    raw ear, centre and directional probes and the Ambisonic IR, excluding solver
    memory, FFT work space and copies. The spatial and angular rules are estimates.
    """
    if not all(
        np.isfinite(v) and v > 0
        for v in (radius_m, frequency_hz, speed_of_sound, points_per_wavelength, cells_across)
    ):
        raise ValueError("Use finite positive distances, frequencies and grid counts")
    if not 0 < angular_deg <= 180 or int(samples) != samples or samples < 1:
        raise ValueError("Use an angle in (0, 180] and a positive sample count")
    if memory_bytes is not None and (not np.isfinite(memory_bytes) or memory_bytes <= 0):
        raise ValueError("Use a positive recording budget in bytes")
    if grid_spacing_m is not None and (not np.isfinite(grid_spacing_m) or grid_spacing_m <= 0):
        raise ValueError("Use a positive grid spacing in metres")
    target = min(
        2 * radius_m / cells_across, speed_of_sound / (1.5 * frequency_hz * points_per_wavelength)
    )
    dx = grid_spacing_m or target
    limit = speed_of_sound / (1.5 * points_per_wavelength * dx)
    fc = min(frequency_hz, limit)
    size = 2 * np.pi * radius_m * fc / speed_of_sound
    requested = int(np.ceil(max(size, 180 / angular_deg)))
    order = min(requested, 10)
    while order:
        channels = (order + 1) ** 2
        probes = 3 + probe_count(order)
        required = 8 * int(samples) * (probes + channels)
        if memory_bytes is None or required <= memory_bytes:
            break
        order -= 1
    else:
        raise ValueError("Recording budget is too small for first order")
    return {
        "order": order,
        "requested_order": requested,
        "channels": channels,
        "probes": probes,
        "recording_bytes": required,
        "dx_m": dx,
        "target_dx_m": target,
        "transition_hz": fc,
        "fdtd_ppw": speed_of_sound / (1.5 * fc * dx),
        "grid_limit_hz": limit,
        "cells_across": 2 * radius_m / dx,
        "wave_ambi_radius": radius_m if order > 2 else 0.0,
    }


@lru_cache(maxsize=8)
def _array(order):
    """Unit vectors and SN3D projection weights for a Gauss-Legendre grid."""
    from .engine.rendering.ir_synthesis import sh_sn3d

    z, weights = np.polynomial.legendre.leggauss(order + 3)
    count = 2 * order + 5
    phi = np.tile(np.arange(count) * (2 * np.pi / count), len(z))
    z = np.repeat(z, count)
    r = np.sqrt(1 - z * z)
    directions = np.column_stack((r * np.cos(phi), r * np.sin(phi), z))
    harmonics = sh_sn3d(directions, order)
    return directions, harmonics * np.repeat(weights / (2 * count), count)[:, None]


def _radii(cfg, fc, c):
    radius = cfg.wave_ambi_radius or cfg.wave_ambi_order * c / (2 * np.pi * fc)
    if not np.isfinite(radius) or radius <= 0:
        raise ValueError("wave_ambi_radius must be a positive distance in metres or zero")
    return np.array([radius, radius / np.sqrt(2)])


def spherical_probes(position, cfg, fc, c):
    """Sample two radii to avoid losing an entire degree at a radial zero."""
    directions, _ = _array(cfg.wave_ambi_order)
    return np.vstack([position + r * directions for r in _radii(cfg, fc, c)])


def decode_spherical(cols, cfg, fc, c):
    """Recover ACN/SN3D time signals from centre and shell pressures."""
    from scipy.special import spherical_jn

    order = cfg.wave_ambi_order
    _, projection = _array(order)
    n = len(cols)
    nfft = 1 << (2 * n - 1).bit_length()
    f = np.fft.rfftfreq(nfft, 1 / cfg.fs)
    kr = (2 * np.pi / c) * _radii(cfg, fc, c)[:, None] * f
    # Plane-wave projection gives i**degree * j_degree(kr) times the arrival harmonic.
    # Limit radial gain on unresolved orders at low frequencies and near modal nulls.
    shells = np.split(cols[:, 1:], 2, axis=1)
    spectra = [np.fft.rfft(p @ projection, nfft, axis=0) for p in shells]
    out = np.empty((n, projection.shape[1]))
    out[:, 0] = cols[:, 0]
    for degree in range(1, order + 1):
        block = slice(degree**2, (degree + 1) ** 2)
        modes = spherical_jn(degree, kr)
        inverse = modes / ((modes**2).sum(axis=0) + 0.005**2)
        inverse[:, f > 1.5 * fc] = 0
        signal = sum(spec[:, block] * gain[:, None] for spec, gain in zip(spectra, inverse))
        out[:, block] = np.fft.irfft(signal / 1j**degree, nfft, axis=0)[:n]
    return out

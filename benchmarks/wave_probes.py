"""Measure probe storage and plane-wave pressure reconstruction at each order."""

import numpy as np
from scipy.special import spherical_jn

from auralis.engine.pipeline import BakeConfig, ReceiverDef, _decode_probes, wave_probes
from auralis.engine.rendering.ambidecode import virtual_layout
from auralis.engine.rendering.ir_synthesis import sh_sn3d


def measure(order, kr=4.0, fc=1000.0, c=343.0):
    """RMS error at 256 points on a sphere with dimensionless radius kr."""
    n, fs = 1024, 8000
    cfg = BakeConfig(fs=fs, ambisonic_order=order, wave_ambi_order=order)
    positions = np.asarray(wave_probes(ReceiverDef("r", np.zeros(3)), cfg, fc, c))
    u = np.array([0.36, -0.48, 0.8])
    freq = np.fft.rfftfreq(n, 1 / fs)
    delay = n / (2 * fs) - positions @ u / c
    weight = np.exp(-0.5 * ((freq - fc) / (fc / 10)) ** 2)
    cols = np.fft.irfft(weight[:, None] * np.exp(-2j * np.pi * freq[:, None] * delay), axis=0)
    out = _decode_probes(cols, cfg, fc, c)[:, 2:]
    spectrum = np.fft.rfft(out, axis=0)[round(n * fc / fs)]
    spectrum /= spectrum[0]
    points = virtual_layout(256)
    degree = np.floor(np.sqrt(np.arange(len(spectrum)))).astype(int)
    radial = (2 * degree + 1) * 1j**degree * spherical_jn(degree, kr)
    estimate = sh_sn3d(points, order) @ (radial * spectrum)
    reference = np.exp(1j * kr * (points @ u))
    error = np.sqrt(np.mean(np.abs(estimate - reference) ** 2))
    return {
        "order": order,
        "channels": len(spectrum),
        "probes": len(positions),
        "recording_bytes": cols.nbytes + out.nbytes,
        "relative_error": float(error),
    }


if __name__ == "__main__":
    for order in range(1, 11):
        print(measure(order))

"""Offline microphone and converter model for mono pressure recordings."""

from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np


def _a_weight(f):
    """Approximate A-weighting amplitude, normalised at 1 kHz."""

    def response(hz):
        x = hz**2
        return (
            12200**2
            * x**2
            / ((x + 20.6**2) * (x + 12200**2) * np.sqrt((x + 107.7**2) * (x + 737.9**2)))
        )

    return response(f) / response(1000.0)


@dataclass(frozen=True)
class Microphone:
    """Convert pressure (Pa) to volts. Clipping SPL is for a full-scale sine."""

    sensitivity_dbv_pa: float = -38.0
    self_noise_dba: float | None = None
    directivity: str = "omni"
    frequency_response: str | None = None
    clipping_spl: float = 120.0
    sample_rate: int = 48000
    adc_bits: int | None = None
    clock_ppm: float = 0.0

    def __post_init__(self):
        if self.directivity not in ("omni", "cardioid", "figure8", "hypercardioid"):
            raise ValueError("Choose omni, cardioid, figure8 or hypercardioid")
        if not isinstance(self.sample_rate, int) or self.sample_rate <= 0:
            raise ValueError("Sample rate must be a positive integer in Hz")
        if self.adc_bits is not None and (
            not isinstance(self.adc_bits, int) or not 2 <= self.adc_bits <= 32
        ):
            raise ValueError("ADC depth must be 2 to 32 bits")
        params = [self.sensitivity_dbv_pa, self.clipping_spl, self.clock_ppm]
        if self.self_noise_dba is not None:
            params.append(self.self_noise_dba)
        if not np.isfinite(params).all() or self.clock_ppm <= -1e6:
            raise ValueError("Use finite settings and a positive clock rate")

    def variant(self, sensitivity_std_db=0.0, clock_std_ppm=0.0, seed=None):
        """Draw a manufacturing offset once per microphone, with Gaussian tolerances."""
        rng = np.random.default_rng(seed)
        return replace(
            self,
            sensitivity_dbv_pa=rng.normal(self.sensitivity_dbv_pa, sensitivity_std_db),
            clock_ppm=rng.normal(self.clock_ppm, clock_std_ppm),
        )

    def _response(self, signal):
        if self.frequency_response is None:
            return signal
        curve = np.loadtxt(self.frequency_response, delimiter=",", ndmin=2)
        if (
            len(curve) < 2
            or curve.shape[1] != 2
            or not np.isfinite(curve).all()
            or curve[0, 0] < 0
            or np.any(np.diff(curve[:, 0]) <= 0)
        ):
            raise ValueError("Expected increasing frequency in Hz and relative gain in dB")
        # Double the window so the zero-phase EQ does not join the ends of the recording.
        n = len(signal) * 2
        db = np.interp(np.fft.rfftfreq(n, 1 / self.sample_rate), curve[:, 0], curve[:, 1])
        return np.fft.irfft(np.fft.rfft(signal, n) * 10 ** (db / 20), n)[: len(signal)]

    def record(self, pressure, incidence_deg=0.0, seed=None):
        """Record one finite mono signal at the nominal rate. Clock drift changes length.

        Incidence in degrees from the microphone axis may be scalar or one angle per
        sample. Self noise is white with the requested expected A-weighted RMS.
        """
        p = np.asarray(pressure, float)
        angle = np.asarray(incidence_deg, float)
        if p.ndim != 1 or not p.size or not np.isfinite(p).all():
            raise ValueError("Expected a non-empty finite mono pressure signal")
        if angle.shape not in ((), p.shape) or not np.isfinite(angle).all():
            raise ValueError("Use one finite angle or one per sample")
        a = {"omni": 0.0, "cardioid": 0.5, "figure8": 1.0, "hypercardioid": 0.75}[self.directivity]
        p = self._response(p * (1 - a + a * np.cos(np.radians(angle))))
        if self.self_noise_dba is not None:
            rms = 20e-6 * 10 ** (self.self_noise_dba / 20)
            f = np.linspace(0, self.sample_rate / 2, 8192)
            rms /= np.sqrt(np.mean(_a_weight(f) ** 2))
            p += np.random.default_rng(seed).normal(scale=rms, size=len(p))
        peak = np.sqrt(2.0) * 20e-6 * 10 ** (self.clipping_spl / 20)
        p = np.clip(p, -peak, peak)
        if self.clock_ppm:
            rate = 1 + self.clock_ppm * 1e-6
            p = np.interp(np.arange(round(len(p) * rate)) / rate, np.arange(len(p)), p)
        if self.adc_bits is not None:
            scale = 2 ** (self.adc_bits - 1)
            p = np.clip(np.rint(p * scale / peak), -scale, scale - 1) * (peak / scale)
        return p * 10 ** (self.sensitivity_dbv_pa / 20)

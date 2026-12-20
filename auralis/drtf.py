"""Directional device filters, in front, left and up coordinates."""

import json
from math import isqrt

import numpy as np


def unit_vectors(directions):
    """Normalize direction rows or generate a Fibonacci grid of the requested size."""
    if isinstance(directions, (int, np.integer)) and directions > 0:
        i = np.arange(directions)
        z = 1 - (2 * i + 1) / directions
        a = i * np.pi * (3 - np.sqrt(5))
        r = np.sqrt(1 - z * z)
        return np.column_stack((r * np.cos(a), r * np.sin(a), z))
    v = np.atleast_2d(np.asarray(directions, float))
    if v.ndim != 2 or v.shape[1] != 3 or not len(v) or not np.isfinite(v).all():
        raise ValueError("Expected a positive count or finite direction rows (x, y, z)")
    length = np.linalg.norm(v, axis=1)
    if np.any(length == 0):
        raise ValueError("A direction cannot be zero")
    return v / length[:, None]


class DRTF:
    """Pressure filters (directions, microphones, samples) relative to the device centre."""

    def __init__(
        self, directions, ir, sample_rate, positions, names=None, latency_samples=0, distance=1.0
    ):
        self.directions = unit_vectors(directions)
        self.ir = np.asarray(ir, float)
        self.positions = np.asarray(positions, float)
        self.sample_rate = int(sample_rate)
        self.distance = float(distance)
        self.latency_samples = int(latency_samples)
        if (
            self.ir.ndim != 3
            or self.ir.shape[0] != len(self.directions)
            or self.positions.shape != (self.ir.shape[1], 3)
            or not self.ir.size
            or not np.isfinite(self.ir).all()
            or not np.isfinite(self.positions).all()
            or not 0 <= self.latency_samples < self.ir.shape[2]
            or self.sample_rate <= 0
            or not np.isfinite(self.distance)
            or self.distance <= 0
        ):
            raise ValueError("Invalid DRTF dimensions, delay, distance or samples")
        if names is None:
            names = [f"mic{i + 1}" for i in range(len(self.positions))]
        self.names = tuple(names)
        if len(set(self.names)) != len(self.positions) or len(self.names) != len(self.positions):
            raise ValueError("Provide one unique name per microphone")

    def render(self, pair, orientation=(0.0, 0.0, 0.0)):
        """Decode world-frame ACN/SN3D into samples by microphone, yaw/pitch/roll in degrees."""
        from scipy.signal import fftconvolve
        from scipy.spatial.transform import Rotation

        from .engine.rendering.ir_synthesis import sh_sn3d

        if pair.ambisonic is None or pair.fs != self.sample_rate:
            raise ValueError("Use a pair with Ambisonics at the device sample rate")
        rot = Rotation.from_euler("ZYX", orientation, degrees=True)
        order = isqrt(pair.ambisonic.shape[1]) - 1
        basis = sh_sn3d(rot.apply(self.directions), order)
        if np.linalg.matrix_rank(basis) < basis.shape[1]:
            raise ValueError("The direction grid cannot resolve this Ambisonic order")
        decoder = np.einsum("kd,dmn->kmn", np.linalg.pinv(basis), self.ir, optimize=True)
        out = fftconvolve(pair.ambisonic.T[:, None], decoder, axes=-1).sum(axis=0)
        return out.T

    def compare(self, reference):
        """Compare matched microphone channels on the reference direction grid.

        Return mean absolute errors over 125 Hz steps from 250 to below 7750 Hz,
        limited by both sample rates. Delay is the inter-channel group delay below
        1250 Hz, measured against the first microphone.
        """
        from scipy.spatial import cKDTree

        if self.ir.shape[1] != reference.ir.shape[1]:
            raise ValueError("Use the same microphone count")
        indices = cKDTree(self.directions).query(reference.directions)[1]
        frequency = np.arange(250, min(7750, min(self.sample_rate, reference.sample_rate) / 2), 125)
        low = frequency < 1250
        if low.sum() < 2:
            raise ValueError("Use sample rates above 750 Hz")

        def cues(ir, fs):
            t = np.arange(ir.shape[-1]) / fs
            response = ir @ np.exp(-2j * np.pi * np.outer(t, frequency))
            db = 20 * np.log10(np.maximum(abs(response), 1e-8))
            cross = response[:, 1:, low] * response[:, :1, low].conj()
            phase = np.unwrap(np.angle(cross), axis=-1)
            df = frequency[low] - frequency[low].mean()
            delay = -1e6 * (phase @ df) / (2 * np.pi * (df @ df))
            return db, delay

        a, t = cues(self.ir[indices], self.sample_rate)
        b, u = cues(reference.ir, reference.sample_rate)
        diff = a - b
        directional = abs(diff - diff.mean(axis=0))
        errors = {
            "spectral_db": float(abs(diff).mean()),
            "directional_db": float(directional.mean()),
        }
        if t.size:
            errors["delay_us"] = float(abs(t - u).mean())
            errors["level_difference_db"] = float(abs(diff[:, 1:] - diff[:, :1]).mean())
        for lo, hi in ((250, 1250), (1250, 2500), (2500, 5000), (5000, 7750)):
            selection = (frequency >= lo) & (frequency < hi)
            if selection.any():
                errors[f"directional_{lo}_{hi}_db"] = float(directional[..., selection].mean())
        return errors

    def save(self, path):
        """Write SOFA GeneralFIR, keeping common latency and relative microphone delays."""
        import sofar

        data = sofar.Sofa("GeneralFIR")
        data.SourcePosition = self.directions * self.distance
        data.SourcePosition_Type = "cartesian"
        data.SourcePosition_Units = "metre"
        data.ReceiverPosition = self.positions
        data.Data_IR = self.ir
        data.Data_SamplingRate = self.sample_rate
        data.Data_Delay = np.zeros((1, len(self.positions)))
        data.GLOBAL_Comment = json.dumps({"names": self.names, "latency": self.latency_samples})
        sofar.write_sofa(str(path), data)

    @classmethod
    def load(cls, path):
        """Read a fixed-array free-field SOFA file with FIR data and one source distance."""
        import sofar

        data = sofar.read_sofa(str(path))
        if data.GLOBAL_SOFAConventions not in ("GeneralFIR", "SimpleFreeFieldHRIR"):
            raise ValueError("Expected GeneralFIR or SimpleFreeFieldHRIR")
        src = np.atleast_2d(data.SourcePosition)
        if data.SourcePosition_Type == "spherical":
            az, el = np.radians(src[:, :2]).T
            src = (
                np.column_stack((np.cos(az) * np.cos(el), np.sin(az) * np.cos(el), np.sin(el)))
                * src[:, 2:]
            )
        distance = np.linalg.norm(src, axis=1)
        if not np.allclose(distance, distance[0]):
            raise ValueError("Expected one source distance")
        pos = np.asarray(data.ReceiverPosition)
        if pos.ndim == 3 and pos.shape[-1] == 1:
            pos = pos[:, :, 0]
        if data.ReceiverPosition_Type != "cartesian" or pos.ndim != 2:
            raise ValueError("Expected a fixed Cartesian receiver array")
        try:
            meta = json.loads(getattr(data, "GLOBAL_Comment", ""))
        except (ValueError, TypeError):
            meta = {}
        if not isinstance(meta, dict):
            meta = {}
        ir = np.asarray(data.Data_IR).reshape(len(src), len(pos), -1)
        delay = np.broadcast_to(np.asarray(data.Data_Delay), ir.shape[:2])
        if not np.isfinite(delay).all() or np.any(delay < 0):
            raise ValueError("Use finite non-negative SOFA delays in samples")
        if np.any(delay):
            n = ir.shape[-1] + int(np.ceil(delay.max()))
            phase = np.exp(-2j * np.pi * np.fft.rfftfreq(n) * delay[:, :, None])
            ir = np.fft.irfft(np.fft.rfft(ir, n) * phase, n)
        return cls(
            src,
            ir,
            np.asarray(data.Data_SamplingRate).item(),
            pos,
            meta.get("names"),
            meta.get("latency", 0),
            distance[0],
        )

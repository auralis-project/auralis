"""Delay-aligned Ambisonic streaming with a separate direct sound filter."""

import math

import numpy as np
import torch
from torch.nn import functional as F

from .drtf import unit_vectors
from .engine.rendering.ir_synthesis import MAX_AMBI_ORDER, sh_sn3d


def _basis(directions, order):
    """ACN/SN3D on device, using associated Legendre polynomials without the pole factor."""
    x, y, z = directions.unbind(-1)
    one = torch.ones_like(x)
    columns = [one, y, z, x]
    if order == 1:
        return torch.stack(columns, -1)
    k = math.sqrt(3)
    columns.extend(
        (
            k * x * y,
            k * y * z,
            (3 * z * z - 1) * 0.5,
            k * x * z,
            0.5 * k * (x * x - y * y),
        )
    )
    if order > 2:
        powers = [(one, torch.zeros_like(x))]
        for _ in range(order):
            a, b = powers[-1]
            powers.append((a * x - b * y, a * y + b * x))
        for degree in range(3, order + 1):
            for m in range(-degree, degree + 1):
                n = abs(m)
                prev, value = 0, math.prod(range(1, 2 * n, 2))
                for j in range(n + 1, degree + 1):
                    prev, value = (
                        value,
                        ((2 * j - 1) * z * value - (j + n - 1) * prev) / (j - n),
                    )
                scale = math.sqrt(
                    (2 if n else 1) * math.factorial(degree - n) / math.factorial(degree + n)
                )
                columns.append(powers[n][int(m < 0)] * (scale * value))
    return torch.stack(columns, -1)


def _local(v, q):
    axis = -q[:, None, :3]
    change = 2 * torch.linalg.cross(axis, v)
    return v + q[:, None, 3:] * change + torch.linalg.cross(axis, change)


def _split(field, response, delta, window, order):
    """Route the direct pressure to the dense device exactly once."""
    samples = response.shape[-1]
    direct = np.zeros_like(response[:, :, :1])
    length = np.linalg.norm(delta, axis=-1)
    basis = sh_sn3d((delta / np.maximum(length[..., None], 1e-12)).reshape(-1, 3), order)
    basis = basis.reshape(*delta.shape[:2], -1, 1)
    if window is not None:
        inner, outer = window
        if not 0 <= inner < outer or not np.isfinite(outer):
            raise ValueError("Use direct_window=(inner, outer) in samples with 0 <= inner < outer")
        offset = np.arange(samples) - length[..., None] * field.sample_rate / field.speed
        gate = np.clip((outer - np.abs(offset)) / (outer - inner), 0, 1)
        direct[:, :, 0] = response[:, :, 0] * gate
    else:
        paths = getattr(field, "_paths", None)
        if not paths or "keys" not in paths:
            raise ValueError("Hybrid rendering needs direct path records or direct_window")
        for k, (i, j, plane, start, first, _) in enumerate(paths["keys"]):
            if plane == 0 and first == 0:
                lo, hi = paths["offsets"][k : k + 2]
                direct[i, j, 0, start : start + hi - lo] += paths["samples"][lo:hi]
    # Remove the same plane wave sent to the dense filter. In a hybrid field
    # the W pulse may be high-passed while higher channels are full-band.
    response -= basis * direct
    return np.concatenate((response, direct), axis=2)


class SpatialRenderer:
    """Mix delay-aligned room spectra before rotation and device decoding."""

    def __init__(self, sensor, field, device, order, hybrid, interpolation, window, fade, upload):
        if not isinstance(order, int) or not 1 <= order <= MAX_AMBI_ORDER:
            raise ValueError(f"Use an Ambisonic order between 1 and {MAX_AMBI_ORDER}")
        if device is None:
            raise ValueError("Ambisonic decoding requires a device")
        self.channels = (order + 1) ** 2
        self.order = order
        self.hybrid = hybrid
        self.sources, self.receivers = sensor.sources, sensor.receivers
        self.neighbors = sensor.neighbors
        self.simplex = interpolation == "simplex"
        if self.simplex:
            self._grid(field)
        self.batch, self.slots = sensor.batch_size, sensor.num_sources
        self.block = sensor.block_size
        if not np.isfinite(field.speed) or field.speed <= 0:
            raise ValueError("Field sound speed must be positive and finite")
        rate = field.sample_rate / field.speed
        delta = np.asarray(field.source_grid)[:, None] - np.asarray(field.receiver_grid)
        distance = (self.sources[:, None] - self.receivers).norm(dim=-1)
        data = np.array(field.responses[..., : self.channels].swapaxes(-1, -2), dtype=np.float32)
        if data.shape[2] != self.channels:
            raise ValueError("Bake the field at the requested Ambisonic order or higher")
        if hybrid:
            data = _split(field, data, delta, window, order)
        room = upload(data, (len(self.sources), len(self.receivers), None, None))
        directions = unit_vectors(device.directions)
        basis = sh_sn3d(directions, order)
        if np.linalg.matrix_rank(basis) != self.channels:
            raise ValueError("Device directions cannot resolve the requested Ambisonic order")
        self.directions = upload(directions, (None, 3))
        self.ir = upload(device.ir, (len(directions), None, None))
        # A fixed full-rank sphere projects the local rotation at each pose.
        points = unit_vectors(max(32, 2 * self.channels))
        self.points = upload(points, (None, 3))
        self.project = upload(np.linalg.pinv(sh_sn3d(points, order)), (self.channels, None))
        decoder = np.linalg.pinv(basis) @ np.asarray(device.ir).transpose(1, 0, 2)
        decoder = upload(decoder, (None, self.channels, None))
        # Leave space for both linear convolutions and the largest propagation shift.
        size = room.size(-1) + self.ir.size(-1) + self.block + float(distance.max()) * rate
        self.size = math.ceil(size / 256) * 256
        self.max_shift = (self.size - room.size(-1) - self.ir.size(-1) - self.block) / rate
        self.omega = -2 * math.pi * rate * torch.fft.rfftfreq(self.size, device=room.device)
        aligned = torch.fft.rfft(room, n=self.size) * torch.exp(
            -1j * distance[..., None, None] * self.omega
        )
        self.table = torch.view_as_real(aligned).flatten(0, 1).flatten(1)
        self.decoder = torch.fft.rfft(decoder, n=self.size)
        self.history = room.new_zeros(self.batch, self.slots, self.size - self.block)
        self.fade = None
        if fade:
            self.fade = torch.linspace(0, 1, self.block, device=room.device)
            if self.block == 1:
                self.fade.fill_(1)
            self.valid = room.new_zeros(self.batch, dtype=torch.bool)
            self.old = aligned.new_zeros(self.batch, self.slots, len(decoder), len(self.omega))

    def _grid(self, field):
        axes = []
        for grid in (field.source_grid, field.receiver_grid):
            xyz = [np.unique(x) for x in np.asarray(grid).T]
            if math.prod(map(len, xyz)) != len(grid):
                raise ValueError("Simplex interpolation needs Cartesian grids in xyz order")
            expected = np.stack(np.meshgrid(*xyz, indexing="ij"), -1).reshape(-1, 3)
            if not np.array_equal(grid, expected):
                raise ValueError("Simplex interpolation needs Cartesian grids in xyz order")
            for x in xyz:
                if len(x) > 1 and not np.allclose(np.diff(x), x[1] - x[0], rtol=1e-5):
                    raise ValueError("Simplex interpolation needs uniform spacing")
            axes.extend(xyz)
        self.low = self.sources.new_tensor([x[0] for x in axes])
        self.spacing = self.sources.new_tensor([x[1] - x[0] if len(x) > 1 else 1 for x in axes])
        dims = [len(x) for x in axes]
        self.last = self.sources.new_tensor(dims, dtype=torch.long) - 1
        self.stride = self.last.new_tensor(
            [math.prod(dims[i + 1 :]) if n > 1 else 0 for i, n in enumerate(dims)]
        )

    def _nodes(self, source, receiver):
        if self.simplex:
            point = torch.cat((source, receiver), -1)
            p = ((point - self.low) / self.spacing).clamp_min(0).minimum(self.last)
            base = p.long().minimum((self.last - 1).clamp_min(0))
            frac, axes = (p - base).sort(descending=True)
            index = (base * self.stride).sum(-1, keepdim=True)
            ids = index + F.pad(self.stride[axes].cumsum(-1), (1, 0))
            weights = F.pad(frac, (1, 0), value=1.0) - F.pad(frac, (0, 1))
            s, r = (self.low + p * self.spacing).chunk(2, -1)
            return ids, weights, s - r

        def closest(x, nodes):
            d, i = (
                (x[:, None] - nodes)
                .norm(dim=-1)
                .topk(min(self.neighbors, len(nodes)), largest=False)
            )
            return i, F.normalize(d.clamp_min(1e-10).reciprocal(), p=1, dim=1)

        si, sw = closest(source, self.sources)
        ri, rw = closest(receiver, self.receivers)
        ids = si[:, :, None] * len(self.receivers) + ri[:, None]
        return (
            ids.flatten(1),
            (sw[:, :, None] * rw[:, None]).flatten(1),
            source - receiver,
        )

    def _dense(self, local):
        # Taper to zero at the last neighbour to avoid jumps as support changes.
        scores, ids = (F.normalize(local, dim=-1) @ self.directions.T).topk(min(6, len(self.ir)))
        inv = (1 - scores).clamp_min(1e-7).reciprocal()
        w = (inv[..., :-1] - inv[..., -1:]).clamp_min(0)
        w = F.normalize(w + 1e-10, p=1, dim=-1)
        taps = (self.ir[ids[..., :-1]] * w[..., None, None]).sum(2)
        return torch.fft.rfft(taps, n=self.size)

    def reset(self, index):
        self.history[index] = 0
        if self.fade is not None:
            self.valid[index] = False
            self.old[index] = 0

    def render(self, source, receiver, rotation, signal):
        b, s, c = self.batch, self.slots, self.channels
        q = F.normalize(rotation, dim=-1)
        ids, weights, v = self._nodes(source.reshape(-1, 3), receiver.repeat_interleave(s, 0))
        mixed = F.embedding_bag(ids, self.table, mode="sum", per_sample_weights=weights)
        room = torch.view_as_complex(mixed.view(b, s, c + int(self.hybrid), -1, 2))
        rot = (self.project @ _basis(_local(self.points[None], q), self.order)).transpose(-1, -2)
        world = torch.view_as_real(room[:, :, :c]).flatten(-2)
        local = torch.view_as_complex((rot[:, None] @ world).unflatten(-1, (-1, 2)))
        filters = torch.stack([(local * kernel).sum(2) for kernel in self.decoder], 2)
        v = v.view(b, s, 3)
        if self.hybrid:
            filters += room[:, :, c:] * self._dense(_local(v, q))
        distance = v.norm(dim=-1)[..., None, None]
        filters *= torch.exp(1j * distance * self.omega)
        # Prevent circular wrap for out-of-grid queries beyond the FFT guard.
        if not self.simplex:
            filters *= distance <= self.max_shift
        frame = torch.cat((self.history, signal.reshape(b, s, -1)), dim=-1)
        self.history.copy_(frame[..., self.block :])
        spectrum = torch.fft.rfft(frame)[:, :, None]

        def convolve(bank):
            return torch.fft.irfft((bank * spectrum).sum(1), n=self.size)[..., -self.block :]

        output = convolve(filters)
        if self.fade is not None:
            alpha = torch.where(self.valid[:, None, None], self.fade, 1.0)
            output = torch.lerp(convolve(self.old), output, alpha)
            self.old.copy_(filters)
            self.valid.fill_(True)
        return output

"""Blockwise batched pressure rendering with PyTorch."""

import os

import numpy as np


def _torch():
    try:
        import torch
    except ImportError as exc:
        raise ImportError("AcousticSensor needs PyTorch. Install torch for your device.") from exc
    return torch


class _Convolver:
    """Uniform overlap-save with one input per environment and a bank of output filters."""

    def __init__(self, bank, batch, block, dynamic=False):
        torch = _torch()
        size = bank.shape[-1]
        parts = (size + block - 1) // block
        self.block = block
        self.parts = parts
        self.bank = None if dynamic else self.partition(bank)
        self.previous = bank.new_zeros(batch, block)
        self.history = bank.new_zeros(batch, parts - 1, block + 1, dtype=torch.complex64)

    def partition(self, bank):
        torch = _torch()
        padding = self.parts * self.block - bank.shape[-1]
        padded = torch.nn.functional.pad(bank, (0, padding))
        frame = padded.unflatten(-1, (self.parts, self.block))
        return torch.fft.rfft(frame, n=2 * self.block)

    def apply(self, signal, index=None, kernels=None):
        torch = _torch()
        frame = torch.fft.rfft(torch.cat((self.previous, signal), dim=-1))
        frames = torch.cat((frame[:, None], self.history), dim=1)
        self.previous.copy_(signal)
        self.history.copy_(frames[:, :-1])
        if kernels is None:
            kernels = self.bank.index_select(0, index)
        spectrum = (frames[:, None] * kernels).sum(dim=2)
        return torch.fft.irfft(spectrum, n=2 * self.block)[..., self.block :]

    def reset(self, index):
        self.previous[index] = 0
        self.history[index] = 0


class AcousticSensor:
    """Stream mono pressure blocks through a baked field and optional relative DRTF.

    Keep source slots stable across steps. Use ambisonic_order for spatial decoding
    and hybrid for dense direct sound with Ambisonic reflections. The default uses
    the nearest device direction for every arrival.
    Input tensors must be float32 on device_id. Rendering does not track gradients.
    """

    def __init__(
        self,
        field,
        device=None,
        batch_size=1,
        sample_rate=None,
        device_id="cpu",
        block_size=256,
        cuda_graph=False,
        neighbors=1,
        directional=False,
        num_sources=1,
        ambisonic_order=None,
        hybrid=False,
        interpolation="idw",
        direct_window=None,
        crossfade=True,
    ):
        torch = _torch()
        for value in (batch_size, block_size, neighbors, num_sources):
            if not isinstance(value, int) or value <= 0:
                raise ValueError("Use positive integer batch, block, neighbor and source counts")
        self.batch_size = batch_size
        self.num_sources = num_sources
        streams = batch_size * num_sources
        self.block_size = block_size
        self._shapes = [(batch_size, width) for width in (3, 3, 4, block_size)]
        if num_sources > 1:
            self._shapes[0] = (batch_size, num_sources, 3)
            self._shapes[3] = (batch_size, num_sources, block_size)
        self.sample_rate = field.sample_rate if sample_rate is None else sample_rate
        if not self.sample_rate > 0 or any(
            obj.sample_rate != self.sample_rate for obj in (field, device) if obj is not None
        ):
            raise ValueError("Sensor, field and device sample rates must match")
        if torch.device(device_id).type == "cuda" and os.environ.get("AURALIS_GPU") == "0":
            raise RuntimeError("CUDA rendering is disabled by AURALIS_GPU=0")
        self.device = torch.empty(0, device=device_id).device
        if cuda_graph and self.device.type != "cuda":
            raise ValueError("CUDA graphs require a CUDA device")

        def upload(data, shape):
            data = np.asarray(data, dtype=np.float32)
            if (
                data.ndim != len(shape)
                or not data.size
                or not np.isfinite(data).all()
                or any(s and s != n for n, s in zip(data.shape, shape))
            ):
                raise ValueError(f"Expected finite non-empty sensor data of shape {shape}")
            return torch.tensor(data, device=self.device)

        self.sources = upload(field.source_grid, (None, 3))
        self.receivers = upload(field.receiver_grid, (None, 3))
        self.neighbors = neighbors
        if interpolation not in ("idw", "simplex"):
            raise ValueError("Use idw or simplex interpolation")
        if direct_window is not None and not hybrid:
            raise ValueError("A direct window requires hybrid rendering")
        self.spatial = None
        self._graph = None
        if (
            ambisonic_order is not None
            or hybrid
            or interpolation == "simplex"
            or (directional and neighbors > 1)
        ):
            from ._spatial import SpatialRenderer

            order = 1 if ambisonic_order is None else ambisonic_order
            self.directional = True
            self.spatial = SpatialRenderer(
                self,
                field,
                device,
                order,
                hybrid,
                interpolation,
                direct_window,
                crossfade,
                upload,
            )
            if cuda_graph:
                self._capture()
            return
        self.directional = directional
        room = upload(field.ir, (len(self.sources), len(self.receivers), None))
        channels = room.flatten(0, 1)[:, None]
        if directional:
            if device is None:
                raise ValueError("Directional decoding needs a device")
            if field.responses.shape[-1] < 4:
                raise ValueError("Directional decoding needs at least first-order Ambisonics")
            data = upload(field.responses[..., :4], (*room.shape, 4))
            channels = data.flatten(0, 1).transpose(1, 2).contiguous()
        self.room = _Convolver(channels, streams, block_size, dynamic=neighbors > 1)
        if neighbors > 1:
            # Remove each direct pulse before interpolation. Reflections and the diffuse
            # tail keep their original delays, even at nodes with no line of sight.
            pulse = np.zeros_like(field.ir)
            paths = field._paths
            for k, (i, j, plane, start, first, last) in enumerate(paths["keys"]):
                if plane == 0 and first == 0:
                    lo, hi = paths["offsets"][k : k + 2]
                    pulse[i, j, start : start + hi - lo] += paths["samples"][lo:hi]
            self.direct = upload(pulse, room.shape).flatten(0, 1)
            self.residual = room.flatten(0, 1) - self.direct
            self.samples_per_m = self.sample_rate / field.speed
            self.distances = (self.sources[:, None] - self.receivers).norm(dim=-1).flatten()
            self.times = torch.arange(room.shape[-1], device=self.device, dtype=room.dtype)
        self.head = None
        if device is not None:
            directions = upload(device.directions, (None, 3))
            if (directions.norm(dim=-1) == 0).any():
                raise ValueError("Device directions must be nonzero")
            self.directions = torch.nn.functional.normalize(directions, dim=-1)
            kernels = upload(device.ir, (len(directions), None, None))
            if directional:
                from .engine.rendering.ir_synthesis import sh_sn3d

                basis = sh_sn3d(device.directions, 1)
                if np.linalg.matrix_rank(basis) != 4:
                    raise ValueError("Use device directions spanning first order")
                decoder = np.einsum("kd,dmn->kmn", np.linalg.pinv(basis), device.ir)
                kernels = upload(decoder, (4, None, None))
                self.head = _Convolver(kernels, streams * 4, block_size)
                self.components = torch.arange(4, device=self.device).repeat(streams)
            else:
                self.head = _Convolver(kernels, streams, block_size)
        if cuda_graph:
            self._capture()

    def reset(self, index=None):
        """Clear all histories, one integer index, or a tensor of indices on the device."""
        if index is None:
            index = slice(None)
        if self.spatial is not None:
            self.spatial.reset(index)
            return

        def rows(count):
            if count == 1 or (isinstance(index, slice) and index == slice(None)):
                return index
            indices = _torch().arange(self.batch_size * count, device=self.device)
            return indices.view(self.batch_size, count)[index].reshape(-1)

        self.room.reset(rows(self.num_sources))
        if self.head is not None:
            self.head.reset(rows(self.num_sources * (4 if self.directional else 1)))

    def _interpolate(self, source, receiver):
        torch = _torch()

        def weights(x, nodes):
            d, i = (
                (x[:, None] - nodes)
                .norm(dim=-1)
                .topk(min(self.neighbors, len(nodes)), largest=False)
            )
            w = d.clamp_min(1e-10).reciprocal()
            return i, w / w.sum(1, keepdim=True)

        si, sw = weights(source, self.sources)
        ri, rw = weights(receiver, self.receivers)
        target = (source - receiver).norm(dim=-1, keepdim=True)
        ir = self.direct.new_zeros(len(source), len(self.times))
        for i in range(si.shape[1]):
            for j in range(ri.shape[1]):
                idx = si[:, i] * len(self.receivers) + ri[:, j]
                old = self.distances.index_select(0, idx)[:, None]
                t = self.times + (old - target) * self.samples_per_m
                base = t.floor()
                left = base.long()
                pulse = self.direct.index_select(0, idx)

                def sample(k, pulse=pulse):
                    mask = (k >= 0) & (k < len(self.times))
                    return pulse.gather(1, k.clamp(0, len(self.times) - 1)) * mask

                shifted = torch.lerp(sample(left), sample(left + 1), t - base)
                gain = old / target.clamp_min(1e-6)
                part = self.residual.index_select(0, idx) + shifted * gain
                ir.add_(part * (sw[:, i] * rw[:, j])[:, None])
        return self.room.partition(ir[:, None])

    def _render(self, source, receiver, rotation, signal):
        if self.spatial is not None:
            return self.spatial.render(source, receiver, rotation, signal)
        if self.num_sources == 1:
            return self._mono(source, receiver, rotation, signal)
        output = self._mono(
            source.flatten(0, 1),
            receiver.repeat_interleave(self.num_sources, 0),
            rotation.repeat_interleave(self.num_sources, 0),
            signal.flatten(0, 1),
        )
        return output.unflatten(0, (self.batch_size, self.num_sources)).sum(1)

    def _mono(self, source, receiver, rotation, signal):
        torch = _torch()

        def nearest(x, nodes):
            return ((x[:, None] - nodes) ** 2).sum(-1).argmin(-1)

        if self.neighbors == 1:
            index = nearest(source, self.sources) * len(self.receivers)
            index = index + nearest(receiver, self.receivers)
            pressure = self.room.apply(signal, index)
        else:
            pressure = self.room.apply(signal, kernels=self._interpolate(source, receiver))
        if self.head is None:
            return pressure
        # Apply the inverse of the local-to-world rotation to the incident direction.
        v = source - receiver
        q = torch.nn.functional.normalize(rotation, dim=-1)
        axis = -q[:, :3]
        if self.directional:
            # ACN W,Y,Z,X to Cartesian, then rotate every arriving wave into the device.
            xyz = torch.stack((pressure[:, 3], pressure[:, 1], pressure[:, 2]), dim=2)
            step = 2 * torch.linalg.cross(axis[:, None], xyz)
            rotated = xyz + q[:, None, 3:] * step + torch.linalg.cross(axis[:, None], step)
            local = torch.stack(
                (pressure[:, 0], rotated[..., 1], rotated[..., 2], rotated[..., 0]),
                dim=1,
            )
            audio = self.head.apply(local.flatten(0, 1), self.components)
            return audio.unflatten(0, (len(source), 4)).sum(dim=1)
        t = 2 * torch.linalg.cross(axis, v)
        local = v + q[:, 3:] * t + torch.linalg.cross(axis, t)
        direction = (local @ self.directions.T).argmax(-1)
        return self.head.apply(pressure[:, 0], direction)

    def _capture(self):
        torch = _torch()
        with torch.cuda.device(self.device):
            self._inputs = [self.sources.new_zeros(shape) for shape in self._shapes]
            self._inputs[2][:, 3] = 1
            stream = torch.cuda.Stream(device=self.device)
            stream.wait_stream(torch.cuda.current_stream())
            with torch.cuda.stream(stream):
                for _ in range(3):
                    self._render(*self._inputs)
                self._graph = torch.cuda.CUDAGraph()
                with torch.cuda.graph(self._graph, stream=stream):
                    self._output = self._render(*self._inputs)
            torch.cuda.current_stream().wait_stream(stream)
            self.reset()

    def step(self, source_positions, receiver_positions, receiver_rotations, dry_audio):
        """Render (batch, microphones, block) from metres, XYZW and mono (batch, block).

        With multiple sources use (batch, sources, 3) and (batch, sources, block).
        Inputs may implement DLPack. The returned tensor owns its samples and supports
        DLPack export. Use distinct source and receiver positions.
        """
        torch = _torch()
        values = (source_positions, receiver_positions, receiver_rotations, dry_audio)
        inputs = []
        for i, (x, shape) in enumerate(zip(values, self._shapes)):
            if not torch.is_tensor(x):
                x = torch.from_dlpack(x)
            if i in (0, 3) and self.num_sources == 1 and x.ndim == 3:
                x = x.squeeze(1)
            if x.device != self.device or x.dtype != torch.float32 or x.shape != shape:
                raise ValueError(f"Expected float32 {shape} on {self.device}")
            inputs.append(x)
        with torch.no_grad():
            if self._graph is None:
                return self._render(*inputs).contiguous()
            for buffer, x in zip(self._inputs, inputs):
                buffer.copy_(x)
            self._graph.replay()
            return self._output.clone(memory_format=torch.contiguous_format)

    @classmethod
    def shards(cls, device_ids, batch_size, **settings):
        """Split a batch evenly over devices. Feed each sensor its own local tensors."""
        ids = list(device_ids)
        if not ids or batch_size < len(ids) or len(set(ids)) != len(ids):
            raise ValueError("Use distinct devices with at least one environment each")
        size, remainder = divmod(batch_size, len(ids))
        return [
            cls(batch_size=size + (i < remainder), device_id=dev, **settings)
            for i, dev in enumerate(ids)
        ]

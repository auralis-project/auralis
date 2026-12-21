"""Cross-check streaming sensor blocks against direct convolution."""

import os
from types import SimpleNamespace

import numpy as np
import pytest


def sensor_fixture():
    field = SimpleNamespace(
        source_grid=[[1, 0, 0], [-1, 0, 0]],
        receiver_grid=[[0, 0, 0]],
        ir=[[[1, 0, 0.5, 0, 0, 0.2]], [[0.4, 0.1, 0, 0, 0.3, 0]]],
        sample_rate=24000,
    )
    device = SimpleNamespace(
        directions=[[1, 0, 0], [-1, 0, 0]],
        ir=[[[1, 0, 0, 0, 0.4], [0, 0.5, 0, 0, 0]], [[0.1, 0, 0, 0, 0], [1, 0, 0, 0, 0.1]]],
        sample_rate=24000,
    )
    return field, device


@pytest.mark.parametrize("backend", ["cpu", "cuda", "graph"])
def test_streaming(backend):
    torch = pytest.importorskip("torch")
    from auralis.sensor import AcousticSensor

    gpu = backend != "cpu"
    if gpu and (os.environ.get("AURALIS_GPU") == "0" or not torch.cuda.is_available()):
        pytest.skip("CUDA disabled or unavailable")
    target = "cuda:0" if gpu else "cpu"
    field, device = sensor_fixture()
    sensor = AcousticSensor(
        field, device, 2, device_id=target, block_size=4, cuda_graph=backend == "graph"
    )
    x = torch.arange(24, device=target, dtype=torch.float32).reshape(2, 12) / 10
    src = torch.tensor(field.source_grid, device=target, dtype=torch.float32)
    rec = torch.zeros_like(src)
    q = torch.tensor([[0.0, 0, 0, 1], [0.0, 0, 1, 0]], device=target)
    result = []
    for i, block in enumerate(x.split(4, dim=1)):
        if i == 1:
            sensor.reset(0)
        result.append(sensor.step(src, rec, q, torch.utils.dlpack.to_dlpack(block)))
    audio = torch.cat(result, dim=-1).cpu().numpy()
    for b in range(2):
        for m in range(2):
            kernel = np.convolve(field.ir[b][0], device.ir[0][m])
            data = x[b].cpu().numpy()
            expected = np.convolve(data, kernel)[:12]
            if b == 0:
                expected[4:] = np.convolve(data[4:], kernel)[:8]
            np.testing.assert_allclose(audio[b, m], expected, atol=1e-6)
    sensor.reset()
    assert sensor.step(src, rec, q, x[:, :4] * 0).abs().max() < 1e-6


def test_field_alignment():
    torch = pytest.importorskip("torch")
    from auralis.sensor import AcousticSensor

    field = SimpleNamespace(
        source_grid=[[1, 0, 0], [3, 0, 0]],
        receiver_grid=[[0, 0, 0]],
        ir=np.array([[[0.0, 1, 0, 0]], [[0.0, 0, 0, 1 / 3]]]),
        speed=343,
        sample_rate=343,
        _paths={
            "keys": [[0, 0, 0, 1, 0, 1], [1, 0, 0, 3, 0, 1]],
            "samples": [1.0, 1 / 3],
            "offsets": [0, 1, 2],
        },
    )
    sensor = AcousticSensor(field, neighbors=2, block_size=4)
    output = sensor.step(
        torch.tensor([[2.0, 0, 0]]),
        torch.zeros(1, 3),
        torch.tensor([[0.0, 0, 0, 1]]),
        torch.tensor([[1.0, 0, 0, 0]]),
    )
    torch.testing.assert_close(output, torch.tensor([[[0.0, 0, 0.5, 0]]]))


@pytest.mark.parametrize("backend", ["cpu", "graph"])
def test_directional_reflection(backend):
    torch = pytest.importorskip("torch")
    from auralis import DRTF, AcousticSensor

    gpu = backend == "graph"
    if gpu and (os.environ.get("AURALIS_GPU") == "0" or not torch.cuda.is_available()):
        pytest.skip("CUDA disabled or unavailable")
    target = "cuda:0" if gpu else "cpu"
    directions = np.vstack([np.eye(3), -np.eye(3)])
    drtf = DRTF(directions, (1 + directions[:, :1])[:, :, None], 24000, [[0.1, 0, 0]])
    response = np.zeros((1, 1, 8, 4))
    response[0, 0, 1] = [1.0, 0, 0, 1.0]
    response[0, 0, 6] = [1.0, 0, 0, -1.0]
    field = SimpleNamespace(
        source_grid=[[1, 0, 0]],
        receiver_grid=[[0, 0, 0]],
        ir=response[..., 0],
        responses=response,
        sample_rate=24000,
    )
    sensor = AcousticSensor(
        field, drtf, 2, device_id=target, block_size=4, directional=True, cuda_graph=gpu
    )
    src = torch.ones(2, 3, device=target)
    q = torch.tensor([[0.0, 0, 0, 1], [0.0, 0, 1, 0]], device=target)
    x = torch.zeros(2, 4, device=target)
    x[:, 0] = 1
    first = sensor.step(src, src * 0, q, x)
    sensor.reset(0)
    second = sensor.step(src, src * 0, q, x * 0)
    expected = torch.zeros(2, 1, 8, device=target)
    expected[0, 0, 1] = expected[1, 0, 6] = 2
    torch.testing.assert_close(torch.cat([first, second], dim=2), expected, atol=1e-6, rtol=0.0)


def test_multi_gpu():
    torch = pytest.importorskip("torch")
    if os.environ.get("AURALIS_GPU") == "0" or torch.cuda.device_count() < 2:
        pytest.skip("Two CUDA devices required")
    from auralis import AcousticSensor

    field, device = sensor_fixture()
    shards = AcousticSensor.shards(
        ["cuda:0", "cuda:1"], 5, field=field, device=device, block_size=4, cuda_graph=True
    )
    assert [sensor.batch_size for sensor in shards] == [3, 2]
    for sensor in shards:
        x = torch.zeros(sensor.batch_size, 4, device=sensor.device)
        x[:, 0] = 1.0
        pose = x.roll(3, dims=1)
        result = sensor.step(x[:, :3], x[:, :3] * 0, pose, x)
        assert result.device == sensor.device and result.shape == (len(x), 2, 4)
        torch.testing.assert_close(result[:, 0, 0], x[:, 0])

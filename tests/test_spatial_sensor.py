"""Check spatial streaming against offline filters and independent sources."""

import os
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from auralis import DRTF, AcousticSensor
from auralis.drtf import unit_vectors
from auralis.engine.rendering.ir_synthesis import sh_sn3d

torch = pytest.importorskip("torch")


def scene(order=2):
    grid = np.array([[1.0, 0, 0], [3.0, 0, 0]])
    response = np.zeros((2, 1, 16, (order + 1) ** 2))
    basis = sh_sn3d([[1, 0, 0], [0, 1, 0]], order)
    for i, t in enumerate([1, 3]):
        response[i, 0, t] = basis[0]
        response[i, 0, t + 7] = 0.25 * basis[1]
    field = SimpleNamespace(
        source_grid=grid,
        receiver_grid=np.zeros((1, 3)),
        responses=response,
        ir=response[..., 0],
        speed=343,
        sample_rate=343,
        _paths={
            "keys": [[0, 0, 0, 1, 0, 9], [1, 0, 0, 3, 0, 9]],
            "samples": [1, 1],
            "offsets": [0, 1, 2],
        },
    )
    directions = unit_vectors(48)
    filters = np.random.default_rng(16).normal(size=(48, 2, 7))
    return field, DRTF(directions, filters, 343, [[0, 0.1, 0], [0, -0.1, 0]], latency_samples=3)


@pytest.mark.parametrize("order", [1, 2, 3, 5])
def test_spatial_matches_offline(order):
    field, drtf = scene(order)
    sensor = AcousticSensor(field, drtf, block_size=8, ambisonic_order=order, neighbors=2)
    angles = [37, 12, -20]
    pose = torch.tensor(Rotation.from_euler("ZYX", angles, degrees=True).as_quat()[None]).float()
    x = torch.zeros(1, 24)
    x[0, 0] = 1
    src = torch.tensor([[2.0, 0, 0]])
    output = torch.cat([sensor.step(src, 0 * src, pose, v) for v in x.split(8, 1)], -1)
    pair = SimpleNamespace(fs=343, ambisonic=np.roll(field.responses[0, 0], 1, axis=0))
    expected = drtf.render(pair, angles)
    np.testing.assert_allclose(output[0, :, : len(expected)].numpy(), expected.T, atol=2e-6)


@pytest.mark.parametrize("gpu", [False, True])
@pytest.mark.parametrize(
    "options",
    [
        {},
        {"directional": True},
        {"ambisonic_order": 2, "neighbors": 2},
        {"ambisonic_order": 2, "hybrid": True, "interpolation": "simplex"},
    ],
)
def test_source_slots_and_partial_reset(options, gpu):
    if gpu and (os.environ.get("AURALIS_GPU") == "0" or not torch.cuda.is_available()):
        pytest.skip("CUDA disabled or unavailable")
    target = "cuda" if gpu else "cpu"
    field, drtf = scene()

    def create(slots, graph=False):
        return AcousticSensor(
            field,
            drtf,
            batch_size=3,
            num_sources=slots,
            block_size=8,
            device_id=target,
            cuda_graph=graph,
            **options,
        )

    sensor = create(2, gpu)
    singles = [create(1), create(1)]
    src = torch.tensor(field.source_grid, device=target, dtype=torch.float32).repeat(3, 1, 1)
    rec = torch.zeros(3, 3, device=target)
    q = torch.tensor([[0.0, 0, 0, 1]], device=target).repeat(3, 1)
    mask = torch.tensor([True, False, True], device=target)
    for step in range(4):
        if step == 1:
            for obj in [sensor, *singles]:
                obj.reset(mask)
            q = q.roll(1, 1)
        x = torch.zeros(3, 2, 8, device=target)
        if step == 0:
            x[:, :, 7] = torch.tensor([1.0, -0.3], device=target)
        result = sensor.step(src, rec, q, x)
        expected = sum(obj.step(src[:, i], rec, q, x[:, i]) for i, obj in enumerate(singles))
        torch.testing.assert_close(result, expected, atol=3e-6, rtol=1e-5)
        if step == 1:
            assert not result[mask].any() and result[~mask].abs().max() > 0.01


def test_hybrid_preserves_direct_and_reflected_delays():
    field, drtf = scene()
    src = torch.tensor([[2.0, 0, 0]])
    q = torch.tensor([[0.0, 0, 0, 1]])
    x = torch.zeros(1, 24)
    x[0, 0] = 1
    before = field.responses.copy()

    def render(**kw):
        stream = AcousticSensor(
            field, drtf, block_size=8, ambisonic_order=2, hybrid=True, interpolation="simplex", **kw
        )
        return torch.cat([stream.step(src, 0 * src, q, v) for v in x.split(8, 1)], -1)[0].numpy()

    actual = render()
    score = drtf.directions[:, 0]
    idx = np.argsort(-score)[:6]
    inv = 1 / (1 - score[idx])
    weights = inv[:-1] - inv[-1]
    expected = np.zeros((2, 24))
    expected[:, 2:9] = np.average(drtf.ir[idx[:-1]], axis=0, weights=weights)
    decoder = np.linalg.pinv(sh_sn3d(drtf.directions, 2)) @ drtf.ir.transpose(1, 0, 2)
    expected[:, 9:16] = (0.25 * sh_sn3d([[0, 1, 0]], 2) @ decoder)[:, 0]
    np.testing.assert_allclose(actual, expected, atol=3e-6)
    np.testing.assert_array_equal(field.responses, before)
    field._paths = {}
    with pytest.raises(ValueError, match="direct_window"):
        render()
    np.testing.assert_allclose(render(direct_window=(1, 3)), expected, atol=3e-6)


def test_moving_filter_crossfade():
    field, drtf = scene()
    fade = AcousticSensor(field, drtf, block_size=8, ambisonic_order=2)
    instant = AcousticSensor(field, drtf, block_size=8, ambisonic_order=2, crossfade=False)
    fixed = AcousticSensor(field, drtf, block_size=8, ambisonic_order=2, crossfade=False)
    src = torch.tensor([[1.0, 0, 0]])
    q = torch.tensor([[0.0, 0, 0, 1]])
    x = torch.zeros(1, 8)
    x[0, 7] = 1
    for sensor in (fade, instant, fixed):
        sensor.step(src, 0 * src, q, x)
    old = fixed.step(src, 0 * src, q, x * 0)
    new = instant.step(src, 0 * src, q.roll(1, 1), x * 0)
    mixed = fade.step(src, 0 * src, q.roll(1, 1), x * 0)
    assert (old - new).abs().max() > 0.1
    torch.testing.assert_close(mixed, torch.lerp(old, new, torch.linspace(0, 1, 8)))


def test_hybrid_blocked_node_keeps_reflections():
    field, drtf = scene()
    field._paths = {"keys": []}
    field.responses[:, :, 1:4] = 0
    src = torch.tensor([[1.0, 0, 0]])
    q = torch.tensor([[0.0, 0, 0, 1]])
    x = torch.zeros(1, 24)
    x[0, 0] = 1
    for hybrid in (False, True):
        sensor = AcousticSensor(field, drtf, block_size=24, ambisonic_order=2, hybrid=hybrid)
        actual = sensor.step(src, src * 0, q, x)
        if not hybrid:
            expected = actual
    assert expected.abs().max() > 0.01
    torch.testing.assert_close(actual, expected)

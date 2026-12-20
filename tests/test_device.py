"""Check isolated devices against the rigid sphere and the room renderer."""

import numpy as np
import pytest

import auralis as au
from auralis.engine.wave.exterior import rigid_mesh_response
from benchmarks.rigid_sphere import directions, sphere


def test_sphere_drtf_delays():
    dev = au.Device.sphere(0.0875)
    dev.add_microphone("left", [0, 0.13, 0])
    dev.add_microphone("right", [0, -0.13, 0])
    filters = dev.compute_drtf([[0, 1, 0], [0, -1, 0]], taps=256)
    np.testing.assert_array_equal(filters.ir[0], filters.ir[1, ::-1])
    assert np.argmax(abs(filters.ir[0, 0])) < filters.latency_samples
    assert np.argmax(abs(filters.ir[0, 1])) > filters.latency_samples
    assert all(v == 0 for v in filters.compare(filters).values())
    with pytest.raises(ValueError, match="unique"):
        dev.add_microphone("left", [0, 0, 0])


def test_boundary_convergence():
    points = directions(24)
    f = [250, 1000, 2000, 4000]
    ref = au.rigid_sphere_response(f, np.arccos(points[:, 0] / 0.30), 0.0875, 0.30, 0.13)
    errors = []
    for level in (1, 2):
        response = rigid_mesh_response(
            sphere(level), points, np.array([[0.13, 0, 0]]), np.array([-1]), f
        )
        errors.append(np.linalg.norm(response[:, 0] - ref) / np.linalg.norm(ref))
    assert errors[1] < errors[0] and errors[1] < 0.1


def test_mesh_and_grid(tmp_path):
    trimesh = pytest.importorskip("trimesh")
    path = tmp_path / "device.stl"
    ball = trimesh.creation.icosphere(subdivisions=2, radius=87.5)
    ball.export(path)
    dev = au.Device.from_mesh(path, scale=0.001)
    assert dev.radius == pytest.approx(0.0875)
    dev.add_microphone("flush", [0.0875, 0, 0])
    assert dev.inspect()["flush"]["distance_m"] == pytest.approx(0, abs=1e-8)
    row = dev.inspect(dx=0.01)["flush"]
    assert row["reason"] is None and row["cell"] is not None
    assert row["weights"].sum() == pytest.approx(1)
    assert np.linalg.norm(row["effective"] - row["position"]) <= 0.02
    dev.add_microphone("inside", [0, 0.01, 0])
    assert "solid" in dev.inspect()["inside"]["reason"]
    with pytest.raises(ValueError, match="inside"):
        dev.compute_drtf(12)
    box = au.Device(trimesh.creation.box(extents=[0.1] * 3).triangles)
    assert box.radius is None
    box.add_microphone("port", [0.05, 0.01, 0.02])
    result = box.compute_drtf(8, taps=64, sample_rate=8000, max_hz=375)
    assert result.ir.shape == (8, 1, 64) and result.ir.any()


def test_sofa(tmp_path):
    pytest.importorskip("sofar")
    dev = au.Device.sphere(0.0875)
    dev.add_microphone("a", [0.1, 0, 0])
    dev.add_microphone("b", [-0.1, 0, 0])
    response = dev.compute_drtf(32)
    path = tmp_path / "array.sofa"
    response.save(path)
    loaded = au.DRTF.load(path)
    np.testing.assert_array_equal(loaded.ir, response.ir)
    np.testing.assert_allclose(loaded.directions, response.directions)
    assert response.names == loaded.names
    assert response.latency_samples == loaded.latency_samples


def test_device_render_and_rotation(tmp_path):
    from auralis.drtf import unit_vectors
    from auralis.engine.rendering.ir_synthesis import sh_sn3d

    dirs = unit_vectors(20)
    filters = au.DRTF(dirs, (1 + dirs[:, :1])[:, :, None], 48000, [[0.1, 0, 0]])
    signal = np.zeros((32, 4))
    signal[2] = sh_sn3d([1, 0, 0], 1)[0]
    pair = au.PairResult("S", "R", np.zeros((32, 2)), 48000, {}, ambisonic=signal)
    assert filters.render(pair)[2, 0] == pytest.approx(2)
    assert filters.render(pair, [180, 0, 0])[2, 0] == pytest.approx(0, abs=1e-12)
    room = au.Room.shoebox(
        (4, 3, 3), materials={"walls": "plaster", "floor": "parquet", "ceiling": "acoustic_tile"}
    )
    receiver = au.Receiver([2, 1, 1], device=filters)
    sim = au.Simulation(
        room,
        [[1, 1, 1]],
        [receiver],
        mode="survey",
        engine={"n_rays": 100, "ism_order": 0, "max_time": 0.05},
    )
    results = sim.run(progress=False)
    result = results[0]
    results.save(tmp_path)
    restored = au.Results.load(tmp_path)[0]
    np.testing.assert_allclose(restored.response("device"), result.device_ir, atol=1e-6)
    np.testing.assert_array_equal(result.device_ir, filters.render(result))


def test_outgoing_sphere():
    from auralis.engine.wave.radiation import propagate, sampling_sphere

    k = np.array([0.0, 1.0, 18.0, 36.0])
    points, weights, order = sampling_sphere(0.20, k.max())
    targets = directions(24)
    source = np.array([0.04, 0.01, 0.0])

    def pressure(positions):
        d = np.linalg.norm(positions - source, axis=1)[:, None]
        return np.exp(-1j * k * d) / d

    result = propagate(points, pressure(points), targets, weights, order, k)
    np.testing.assert_allclose(result, pressure(targets), rtol=1e-8, atol=1e-8)


def test_device_grid_rejection():
    pytest.importorskip("trimesh")
    dev = au.Device(sphere(2))
    dev.add_microphone("port", [0.0875, 0.0, 0.0])
    row = dev.inspect(dx=0.01)["port"]
    assert row["curvature_per_m"] > 0 and not row["sharp_edge"]
    with pytest.raises(ValueError, match="Reduce dx"):
        dev.compute_drtf(12, solver="local", dx=0.01)
    with pytest.raises(ValueError, match="distance"):
        dev.inspect(dx=0.01, solver="local", distance=0.15)


def test_drtf_phase_delay():
    directions = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]
    positions = [[0.0, 0.1, 0.0], [0.0, -0.1, 0.0]]
    pulse = np.zeros((2, 2, 128))
    pulse[:, :, 8] = 1
    ref = au.DRTF(directions, pulse, 16000, positions)
    delayed = pulse.copy()
    delayed[:, 1] = 2 * np.roll(pulse[:, 1], 3, axis=1)
    report = au.DRTF(directions, delayed, 16000, positions).compare(ref)
    assert report["delay_us"] == pytest.approx(3e6 / 16000)
    assert report["level_difference_db"] == pytest.approx(20 * np.log10(2))
    assert report["directional_db"] < 1e-10

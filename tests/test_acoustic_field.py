"""Verify direct and specular delay tracking and moving geometry."""

import numpy as np
import pytest

from auralis import Receiver, Room, Simulation, Source
from auralis.dynamic import DynamicScene, Trajectory
from auralis.field import AcousticField


def simulation():
    room = Room.shoebox(
        (5, 4, 3), materials={"floor": "parquet", "walls": "plaster", "ceiling": "acoustic_tile"}
    )
    return Simulation(
        room,
        [Source([1, 1, 1])],
        [Receiver([2, 1, 1])],
        mode="survey",
        engine={
            "n_rays": 100,
            "ism_order": 1,
            "n_threads": 1,
            "max_time": 0.04,
            "diffraction": False,
        },
    )


def test_shift_and_archive(tmp_path):
    grid = [[1, 1, 1], [1.4, 1, 1]]
    receiver = [2, 1, 1]
    field = simulation().bake_field(grid, [receiver], 1, validate=True)
    mid = [1.2, 1, 1]
    assert field.error_map.shape == (1, 8)
    np.testing.assert_array_equal(field.response(grid[0], receiver), field.responses[0, 0])
    h = field.response(mid, receiver)
    assert abs(np.argmax(abs(h[:, 0])) - 0.8 * field.sample_rate / field.speed) < 1
    assert not field.visibility_change(mid, receiver)
    # First floor and side-wall reflections coincide at this position.
    delay = round(np.hypot(0.8, 2.0) * field.sample_rate / field.speed)
    assert np.argmax(abs(h[delay - 10 : delay + 11, 0])) in (9, 10, 11)
    turned = field.render([mid], [receiver], [1.0], [[0, 0, 1, 0]])[0]
    np.testing.assert_allclose(turned, h * [1, -1, 1, -1], atol=1e-12)
    path = tmp_path / "field.npz"
    field.save(path)
    restored = AcousticField.load(path)
    np.testing.assert_array_equal(restored.response(mid, receiver), h)
    np.testing.assert_array_equal(restored.error_map, field.error_map)
    np.testing.assert_allclose(
        restored.direct_samples[:, 0], np.array([1.0, 0.6]) * field.sample_rate / field.speed
    )


def test_refinement():
    field = simulation().bake_field(
        [[1, 1, 1], [1.4, 1, 1]], [[2, 1, 1]], ambisonic_order=1, refine_steps=1, tolerance=0.0
    )
    assert len(field.source_grid) == 3


def test_repeated_geometry():
    sim = simulation()
    dynamic = DynamicScene(sim)
    original = sim.room.triangles.copy()
    dynamic.move_layer(0.1, "floor", translation=(0, 0, 0.1))
    dynamic.add_room(0.2, sim.room)
    weights = dynamic._weights([0.0, 0.05, 0.1, 0.2, 0.5])
    assert len(weights) == 2
    np.testing.assert_array_equal(weights[sim.room], [1, 0.5, 0, 1, 1])
    np.testing.assert_array_equal(sum(weights.values()), 1)
    np.testing.assert_array_equal(sim.room.triangles, original)
    with pytest.raises(ValueError):
        dynamic.add_room(-1, sim.room)


def test_moving_audio():
    dynamic = DynamicScene(simulation())
    dynamic.move_layer(0.01, "floor", translation=(0, 0, 0.1))
    dry = np.zeros(1024)
    dry[0] = dry[700] = 1.0
    track = Trajectory([0, 0.02], [[1, 1, 1], [1.1, 1, 1]])
    audio = dynamic.render(dry, source_tracks=[track], hop=256)
    assert audio.shape[1] == 2 and len(audio) > len(dry)
    assert np.isfinite(audio).all() and np.any(audio)


def test_screen_visibility():
    screen = Room(
        [[1.5, 0, 0], [1.5, 1.2, 0], [1.5, 1.2, 2], [1.5, 0, 2]],
        [[0, 1, 2], [0, 2, 3]],
        [0, 0],
        ["screen"],
        {"screen": "plaster"},
    )
    sim = simulation()
    sim.room = screen
    field = sim.bake_field([[1, 1, 1], [1, 2, 1]], [[2, 1, 1]], ambisonic_order=1)
    assert field.visibility_change([1, 1.5, 1], [2, 1, 1])


def test_incremental_geometry(monkeypatch):
    from auralis import dynamic

    original = dynamic.bake_pair
    calls = []

    def counted(*args, **kwargs):
        calls.append(1)
        return original(*args, **kwargs)

    monkeypatch.setattr(dynamic, "bake_pair", counted)
    sim = simulation()
    scene = DynamicScene(sim)
    scene.move_layer(0.01, "floor", translation=(0, 0, 0.1))
    dry = np.zeros(1024)
    dry[0] = dry[700] = 1.0
    first = scene.render(dry)
    assert len(calls) == 2
    np.testing.assert_array_equal(scene.render(dry), first)
    assert len(calls) == 2
    scene.move_layer(0.01, "floor", translation=(0, 0, 0.2))
    edited = scene.render(dry)
    assert len(calls) == 3 and not np.array_equal(edited, first)
    fresh = DynamicScene(sim)
    fresh.move_layer(0.01, "floor", translation=(0, 0, 0.2))
    np.testing.assert_array_equal(fresh.render(dry), edited)


def test_hybrid_grid_matches_simulation():
    sim = simulation()
    sim.engine_overrides.update(fdtd=True, fdtd_fcross=150.0, normalize=False)
    field = sim.bake_field([sim.sources[0].position], [sim.receivers[0].position])
    pair = sim.run(progress=False)[0]
    assert pair.transition_hz == 150
    np.testing.assert_array_equal(field.ir[0, 0], pair.omni)


def test_first_order_uses_the_room_noise_stream():
    sim = simulation()
    sim.settings["ambisonic_order"] = 1
    sim.engine_overrides["normalize"] = False
    field = sim.bake_field([sim.sources[0].position], [sim.receivers[0].position], 1)
    pair = sim.run(progress=False)[0]
    np.testing.assert_array_equal(field.responses[0, 0], pair.ambisonic)

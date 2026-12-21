"""Test pressure recovery, grid selection and the recording budget."""

from dataclasses import replace

import numpy as np
import pytest

from auralis import Receiver, Room, Simulation, Source, wave_probe_plan
from auralis.engine.pipeline import (
    BakeConfig,
    ReceiverDef,
    _decode_probes,
    _fuse_ambi_w,
    wave_probes,
)
from auralis.engine.wave.fdtd import wave_dx
from benchmarks.wave_probes import measure


def test_plan_selects_an_order_and_preserves_a_fixed_grid():
    coarse = wave_probe_plan(0.10, 3000, 2048, angular_deg=18, grid_spacing_m=0.010)
    assert coarse["order"] == 10 and coarse["channels"] == 121
    assert coarse["transition_hz"] < 3000 and coarse["target_dx_m"] < 0.010
    for target in (1000, 2300, 3000):
        plan = wave_probe_plan(0.10, target, 2048, grid_spacing_m=0.010)
        assert wave_dx(plan["transition_hz"], 343.0, plan["fdtd_ppw"]) == pytest.approx(0.010)
    limited = wave_probe_plan(
        0.10, 3000, 2048, angular_deg=18, memory_bytes=coarse["recording_bytes"] - 1
    )
    assert limited["order"] == 9 and limited["requested_order"] == 10
    with pytest.raises(ValueError):
        wave_probe_plan(0.10, 3000, 2048, memory_bytes=10)
    with pytest.raises(ValueError):
        wave_probe_plan(0.10, 3000, 2048, grid_spacing_m=0)


@pytest.mark.parametrize("order,limit", [(3, 0.45), (5, 0.08), (8, 0.01), (10, 0.02)])
def test_plane_wave_reconstruction(order, limit):
    report = measure(order)
    assert report["relative_error"] < limit
    plan = wave_probe_plan(0.1, 1000, 1024, angular_deg=180 / order)
    assert plan["recording_bytes"] == report["recording_bytes"]


def test_spherical_orders_preserve_ears_and_centre():
    cfg = BakeConfig(ambisonic_order=10, wave_ambi_order=10, wave_ambi_radius=0.2)
    assert replace(cfg, fs=8000).wave_ambi_radius == cfg.wave_ambi_radius
    r = ReceiverDef("r", [0.0, 0.0, 0.0])
    positions = np.asarray(wave_probes(r, cfg, 1000, 343))
    assert np.max(np.linalg.norm(positions[3:], axis=1)) == pytest.approx(0.2)
    x = np.random.default_rng(42).standard_normal((300, len(positions)))
    low = _decode_probes(x, cfg, 1000, 343)
    np.testing.assert_array_equal(low[:, :3], x[:, :3])
    geo = np.zeros((300, 121))
    result = _fuse_ambi_w(geo, low, 1000, cfg.fs)
    assert np.isfinite(result).all() and result[:, -1].any()
    ref = _fuse_ambi_w(geo, x[:, :3], 1000, cfg.fs)
    np.testing.assert_array_equal(result[:, 0], ref[:, 0])


def test_simulation_accepts_high_order_probes():
    materials = {"walls": "plaster", "floor": "carpet_heavy", "ceiling": "acoustic_tile"}
    room = Room.shoebox((4, 3, 3), materials=materials)
    sim = Simulation(
        room,
        [Source([1, 1, 1])],
        [Receiver([2, 1, 1])],
        ambisonic_order=10,
        engine={"wave_ambi_order": 10, "wave_ambi_radius": 0.2},
    )
    assert sim.config.wave_ambi_order == 10 and sim.config.wave_ambi_radius == 0.2
    assert sim.estimate(gpu=False)["wave_runs"]["reciprocal"] == 653


def test_manifest_keeps_custom_array_radius():
    from auralis.engine.project import build_config

    config = build_config({"engine": {"wave_ambi_radius": 0.15, "wave_ambi_order": 5}})
    assert replace(config, wave_ambi_order=10).wave_ambi_radius == 0.15

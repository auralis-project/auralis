"""The late-rise check of closed-room wave runs."""
import numpy as np
import pytest

from auralis.engine.fdtd import check_late_rise, late_rise

DT = 1.0 / 22500.0


def _decay(seconds=1.0, t60=0.4, seed=0):
    t = np.arange(int(seconds / DT)) * DT
    rng = np.random.default_rng(seed)
    return t, rng.standard_normal(len(t)) * np.exp(-6.9 * t / t60)


def test_a_decaying_room_with_its_pressurisation_passes():
    t, h = _decay()
    p = np.stack([h + 0.02 + 0.01 * t, 0.5 * h], axis=1)
    rise, _t = late_rise(p, DT)
    assert rise < 10.0
    check_late_rise(p, DT)


def test_a_float32_noise_floor_passes():
    _t, h = _decay(t60=0.2)
    assert late_rise(h.astype(np.float32)[:, None], DT)[0] < 10.0


@pytest.mark.parametrize("seed_db", [-65.0, -90.0, -110.0])
def test_a_mode_seeded_by_rounding_is_caught(seed_db):
    t, h = _decay()
    grow = 10.0 ** (seed_db / 20.0) * np.sin(2 * np.pi * 180.0 * t) * np.exp(23.0 * t)
    rise, when = late_rise((h + grow)[:, None], DT)
    assert rise > 40.0 and when > 0.5
    with pytest.raises(RuntimeError, match="late-rise"):
        check_late_rise((h + grow)[:, None], DT)


def test_the_check_can_be_turned_off(monkeypatch):
    t, h = _decay()
    grow = 1e-4 * np.sin(2 * np.pi * 180.0 * t) * np.exp(23.0 * t)
    monkeypatch.setenv("AURALIS_FDTD_LATE_RISE_DB", "0")
    check_late_rise((h + grow)[:, None], DT)


def test_a_mode_growing_near_dc_is_caught():
    # the uniform pressure of a furnished room whose wall filter had a negative mass at DC:
    # 7e-5 at 0.07 s, 0.04 at 0.95 s, while the difference rose by 25 dB only
    t, h = _decay()
    p = 0.01 * h + 6.8e-5 * np.exp(7.3 * (t - 0.07))
    rise, when = late_rise(p[:, None], DT)
    assert rise > 40.0 and when > 0.5
    with pytest.raises(RuntimeError, match="late-rise"):
        check_late_rise(p[:, None], DT)


def test_a_slowly_decaying_pressurisation_passes():
    t, h = _decay()
    p = 0.01 * h + 3e-4 * (1.0 - np.exp(-t / 0.01)) * np.exp(-0.5 * t)
    assert late_rise(p[:, None], DT)[0] < 10.0

"""Check the overlap diagnostics against delayed impulses and the production filter."""

import numpy as np
import pytest

from auralis import PairResult
from auralis.engine.wave.crossover import fuse_low_high


def test_remix_on_fixed_grid():
    geo = np.zeros(480)
    geo[100] = 1
    wave = 2 * np.roll(geo, 1)
    pair = PairResult(
        "s",
        "r",
        np.zeros((480, 2)),
        24000,
        {},
        solver_omni={"wave": wave, "geo": geo},
        transition_hz=2300,
    )
    for fc in (1700, 2300):
        report = pair.crossover(fc)
        expected = fuse_low_high(geo[:, None], wave, fc, pair.fs)
        np.testing.assert_array_equal(report["omni"], expected[:, 0])
        np.testing.assert_array_equal(report["wave"] + report["geo"], report["omni"])
        assert len(report["frequency_hz"]) > 0
        np.testing.assert_allclose(report["level_db"], 20 * np.log10(2))
        np.testing.assert_allclose(report["energy_db"], 20 * np.log10(2))
        np.testing.assert_allclose(report["phase_deg"], -360 * report["frequency_hz"] / pair.fs)
    with pytest.raises(ValueError):
        pair.crossover(2400)
    geo.fill(0)
    report = pair.crossover()
    for key in ("phase_deg", "level_db", "energy_db"):
        assert np.isnan(report[key]).all()
    pair.solver_omni = None
    with pytest.raises(ValueError):
        pair.crossover()

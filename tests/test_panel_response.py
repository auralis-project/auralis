"""Verify fixed-loss controls, modal participation and paired BRAS comparisons."""
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from tools.panel_summary import LOSSES, PAIRS, ROOMS, summarize


def test_uniform_rate_preserves_rigid_operator(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "tools"))
    from panel_response import uniform_loss

    state = np.array([[0., 0, 1, 0], [0, 0, 0, 1], [0, 0, -3, .4], [0, -10, .4, -5]])
    original = state.copy()
    result = uniform_loss(state, 4.)
    np.testing.assert_array_equal(state, original)
    np.testing.assert_array_equal(result[:2], original[:2])
    np.testing.assert_array_equal(result[:, :2], original[:, :2])
    np.testing.assert_array_equal(result[2:, 2:], -4 * np.eye(2))
    for rate in (0., -1., np.nan):
        with pytest.raises(ValueError, match="positive damping"):
            uniform_loss(state, rate)


def test_effective_volume(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "tools"))
    from panel_modes import localization

    volumes = np.array([1., 3.])
    blocks = volumes[:, None, None] * (np.eye(4) + 1) / 20
    model = SimpleNamespace(volume=volumes, mass_blocks=blocks)
    fields = np.ones((8, 17))
    fields[4:, -1] = 0
    stats = localization(model, fields)
    np.testing.assert_allclose(stats[:-1], np.tile([4., .75], (16, 1)))
    np.testing.assert_allclose(stats[-1], [1., 1.])
    np.testing.assert_allclose(localization(model, -2 * fields), stats)
    with pytest.raises(ValueError, match="modal mass"):
        localization(model, fields * 0)


def test_panel_summary():
    rows = [{"room": room, "passes": level, "loss": loss, "pair": pair,
             "mae_db": 4 - level, "shift_db": level, "wall_db": int(loss != "plane")}
            for room in ROOMS for level in range(4) for loss in LOSSES for pair in PAIRS]
    controls = {(r, p): 4 - p for r in ROOMS for p in range(4)}
    result = summarize(rows[::-1], controls)
    assert len(result) == 36
    assert result[-1] == ["CR4", 3, "uniform", 1., 3., 1., 10]
    with pytest.raises(ValueError, match="Duplicate"):
        summarize(rows + rows[:1], controls)
    with pytest.raises(ValueError, match="Incomplete"):
        summarize(rows[1:], controls)
    with pytest.raises(ValueError, match="control mismatch"):
        summarize(rows, {**controls, ("CR2", 0): 8.})
    rows[0]["shift_db"] = .1
    with pytest.raises(ValueError, match="self comparison"):
        summarize(rows, controls)

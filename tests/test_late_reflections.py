"""Verify binaural timing windows against known stereo pulses."""
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def metrics(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "tools"))
    from late_reflections import metrics

    return metrics


def test_late_energy_and_correlation(metrics):
    fs = 8000
    onset = 100
    ir = np.zeros((3000, 2))
    ir[onset + 500] = 100.
    ir[onset + 700] = 2.
    ir[onset + 1800] = 1.
    delay = 700 / fs
    # The first click is early. The second accounts for four fifths of late energy.
    # The benchmark counts the original Nyquist bin twice during interpolation.
    expected = [1 + 9 / (5 * 8192), 1 + 1 / 2048, .8, 1 / 2048]
    np.testing.assert_allclose(metrics(ir, fs, onset, delay), expected)
    np.testing.assert_allclose(metrics(-3 * ir, fs, onset, delay), expected)
    smooth = ir + np.roll(ir, 1, axis=0)
    np.testing.assert_allclose(metrics(smooth, fs, onset, delay), [1., 1., .8, 0.])
    assert metrics(ir, fs, onset, None)[2] is None
    assert metrics(ir, fs, onset, .1)[2] == 0.
    with pytest.raises(ValueError, match="duration"):
        metrics(ir, fs, onset, 1.)


def test_late_invalid_windows(metrics):
    with pytest.raises(ValueError, match="short"):
        metrics(np.ones((100, 2)), 8000, 0, None)
    with pytest.raises(ValueError, match="Silent"):
        metrics(np.column_stack((np.ones(3000), np.zeros(3000))), 8000, 0, None)

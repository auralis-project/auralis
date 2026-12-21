"""Check microphone levels, timing, directivity and converter limits."""

import numpy as np
import pytest

from auralis.microphone import Microphone


def test_response(tmp_path):
    curve = tmp_path / "response.csv"
    np.savetxt(curve, [[100, -6], [5000, -6]], delimiter=",")
    mic = Microphone(sensitivity_dbv_pa=-14, directivity="cardioid", frequency_response=curve)
    np.testing.assert_allclose(mic.record([1, 1, 1], [0, 90, 180]), [0.1, 0.05, 0], atol=1e-12)
    assert mic.variant(0.3, 10, seed=7) == mic.variant(0.3, 10, seed=7)
    assert mic.variant(0.3, 10, seed=7) != mic


def test_clock_and_adc():
    mic = Microphone(sensitivity_dbv_pa=0, clock_ppm=100, adc_bits=8)
    peak = 20 * np.sqrt(2.0)
    result = mic.record(np.linspace(-50, 50, 10000))
    assert len(result) == 10001
    assert len(np.unique(result)) == 256
    assert result.min() == pytest.approx(-peak)
    assert result.max() == pytest.approx(peak * 127 / 128)
    with pytest.raises(ValueError):
        Microphone(adc_bits=1)


def test_self_noise():
    mic = Microphone(sensitivity_dbv_pa=0, self_noise_dba=25)
    noise = mic.record(np.zeros(48000), seed=1)
    np.testing.assert_array_equal(noise, mic.record(np.zeros(48000), seed=1))
    # A-weighted white noise at 48 kHz is quieter than the unweighted signal.
    assert 25 < 20 * np.log10(noise.std() / 20e-6) < 30

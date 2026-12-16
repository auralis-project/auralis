"""Conservation and binaural separation of directional energy by octave."""
from pathlib import Path

import numpy as np
import pytest

from auralis.engine import native
from auralis.engine.geometry import make_shoebox
from auralis.engine.stochastic import trace_python


@pytest.mark.parametrize("backend", ["python", "cpu", "emu", "cuda"])
def test_octave_energy(backend):
    scene = make_shoebox((6., 5., 4.))
    args = (np.array([1., 2., 1.]), np.array([4., 2., 1.]), 1500, 8, .2, .002,
            100, 343., np.geomspace(.001, .1, 7))
    if backend == "python":
        def trace(**kwargs):
            return trace_python(scene, *args, **kwargs)
    else:
        lib = native.find_library()
        if backend == "emu":
            lib = Path(native.__file__).parents[1] / "lib" / native.platform_tag()
            lib = str(lib / "libauralis_cuda_emu.so")
        if backend == "cuda":
            lib = native.find_gpu_library() if native.gpu_available() else None
        if not lib or not Path(lib).exists():
            pytest.skip(f"{backend} unavailable")
        engine = native.NativeEngine(scene, lib_path=lib)

        def trace(**kwargs):
            return engine.trace(*args, n_threads=1, **kwargs)

    ref = np.zeros((100, 15))
    d4 = np.zeros_like(ref)
    octaves = np.zeros((100, 7, 18))
    before = trace(dirs4=ref)
    hist, dirs, stats = trace(dirs4=d4, octave_moments=octaves)
    np.testing.assert_array_equal(hist, before[0])
    np.testing.assert_array_equal(dirs, before[1])
    assert stats == before[2]
    np.testing.assert_array_equal(d4, ref)
    assert hist.max() > 0
    # (x^2 + y^2 + z^2)^2 is one for every arrival.
    energy = octaves[:, :, 3:6].sum(2) + 2 * octaves[:, :, 12:15].sum(2)
    np.testing.assert_allclose(energy.T, hist, rtol=2e-5, atol=1e-10)
    np.testing.assert_allclose(octaves.sum(1), np.column_stack((dirs, d4)),
                               atol=hist.max() * 1e-5, rtol=2e-5)
    with pytest.raises(ValueError, match="octave_moments"):
        trace(dirs4=d4, octave_moments=octaves[:, :, :-1])

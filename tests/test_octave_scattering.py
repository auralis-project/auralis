"""Per-octave scattering must not depend on losses or paths in other bands."""
from functools import partial
from pathlib import Path

import numpy as np
import pytest

from auralis.engine import native
from auralis.engine.geometry import make_shoebox, surface_dims
from auralis.engine.stochastic import trace_octaves, trace_python


def tracer(scene, backend):
    if backend == "python":
        return partial(trace_python, scene)
    if backend == "cuda":
        lib = native.find_gpu_library() if native.gpu_available() else None
    elif backend == "emu":
        lib = str(Path(native.lib_dir()) / "libauralis_cuda_emu.so")
    else:
        lib = native.find_library()
    if not lib or not Path(lib).exists():
        pytest.skip(f"{backend} unavailable")
    return partial(native.NativeEngine(scene, lib_path=lib).trace, n_threads=1)


@pytest.mark.parametrize("backend", ["python", "cpu", "emu", "cuda"])
@pytest.mark.parametrize("rbs", [False, True])
def test_band_isolation(backend, rbs):
    scene = make_shoebox((4., 3., 2.))
    scene.scattering[:] = np.linspace(0, 1, 7)
    args = (np.array([.5, 1., 1.]), np.array([3., 2., 1.]), 300, 6, .1, .002, 50, 343.)
    air = np.geomspace(.001, .1, 7)
    table = np.linspace(.3, 1., 7)[:, None] * np.ones((1, 8))
    kw = dict(src_forward=[1., 0., 0.], dir_table=table, spec_exclude_order=0,
              rbs=surface_dims(scene) if rbs else None)

    def run():
        fourth = np.zeros((50, 15))
        bands = np.zeros((50, 7, 18))
        hist, dirs, stats = trace_octaves(tracer(scene, backend), *args, air, **kw,
                                         dirs4=fourth, octave_moments=bands)
        assert stats["rays"] == 2100
        np.testing.assert_array_equal(bands.sum(1), np.column_stack((dirs, fourth)))
        energy = bands[:, :, 3:6].sum(2) + 2 * bands[:, :, 12:15].sum(2)
        np.testing.assert_allclose(energy.T, hist, rtol=2e-5, atol=1e-10)
        return hist, bands

    hist, bands = run()
    # Leave only the chosen band intact, including its radiation pattern.
    others = np.arange(7) != 4
    scene.scattering[:, others] = 0.
    scene.absorption[:, others] = 1.
    table[others] = 0.
    air[others] = 1.
    isolated, moments = run()
    assert hist[4].sum() > 0
    np.testing.assert_array_equal(hist[4], isolated[4])
    np.testing.assert_array_equal(bands[:, 4], moments[:, 4])
    assert not isolated[others].any()


def test_single_floor_reflection():
    scene = make_shoebox((8., 8., 4.))
    scene.absorption[:] = 1.
    scene.absorption[0] = 0.
    scene.transmission[:] = 0.
    scene.scattering[:] = np.linspace(0., 1., 7)
    args = (np.array([3., 4., 1.]), np.array([5., 4., 1.]), 200000, 2, .05, .00025, 200,
            343., np.zeros(7))
    trace = tracer(scene, "cpu")
    shared = trace(*args, spec_exclude_order=0)[0].sum(axis=1)
    separate = trace_octaves(trace, *args, spec_exclude_order=0)[0].sum(axis=1)
    # The reflected receiver sphere subtends a cone at a distance sqrt(8) m.
    expected = 2 * (1 - np.sqrt(1 - .3**2 / 8)) / .3**2
    assert separate[0] == pytest.approx(expected, rel=.15)
    assert shared[0] < .75 * expected
    assert shared[-1] > 1.2 * separate[-1]


def test_receiver_grid_and_motion_use_octave_paths():
    from auralis.engine import BakeConfig, MotionConfig, ReceiverDef, SourceDef, bake
    from auralis.engine import fft_convolve, render_moving
    from auralis.engine.grid import grid_metrics

    scene = make_shoebox((4., 3., 2.))
    scene.scattering[:] = np.linspace(0, 1, 7)
    source = SourceDef("source", (.5, 1., 1.))
    receiver = ReceiverDef("receiver", (3., 2., 1.))
    cfg = BakeConfig(n_rays=120, engine="python", max_time=.12, fdtd=False, ism_order=1,
                     late_anisotropy=False, normalize=False, octave_scattering=True)
    point = bake(scene, source, receiver, cfg)
    assert point.stats["rays"] == 840
    grid = grid_metrics(scene, source, np.array([receiver.position]), cfg)
    np.testing.assert_allclose(grid["G_db"][0], point.metrics["g_bands"], atol=1e-6)
    dry = np.random.default_rng(42).standard_normal(4096)
    ref = fft_convolve(dry, point.ir)
    out, _ = render_moving(scene, source, receiver, dry, MotionConfig(base=cfg, doppler=False))
    n = min(len(ref), len(out))
    np.testing.assert_allclose(out[:n], ref[:n], atol=1e-8 * abs(ref).max())


def test_estimate_counts_paths_per_octave():
    import auralis

    materials = dict.fromkeys(("floor", "ceiling", "walls"), "plaster")
    room = auralis.Room.shoebox((4., 3., 2.), materials=materials)
    source = auralis.Source((.5, 1., 1.))
    receiver = auralis.Receiver((3., 2., 1.))

    def estimate(rays, separate):
        sim = auralis.Simulation(room, [source], [receiver], mode="survey",
                                 engine={"n_rays": rays, "octave_scattering": separate})
        return sim.estimate(gpu=False)["pairs_s"]

    assert estimate(2000, True) == estimate(14000, False) > estimate(2000, False)

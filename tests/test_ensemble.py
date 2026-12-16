"""Ordered ensemble rendering and deterministic GPU synthesis checks."""
import numpy as np
import pytest

import auralis


@pytest.mark.parametrize("wave", [False, True])
def test_spawned_ensemble_preserves_pairs(monkeypatch, wave):
    monkeypatch.setenv("AURALIS_GPU", "0")
    monkeypatch.setenv("AURALIS_CALIBRATION_BACKEND", "cpu")
    monkeypatch.setenv("AURALIS_SYNTH_BACKEND", "cpu")
    sim = auralis.Simulation(
        auralis.Room.shoebox((3, 4, 2.5), materials={
            "floor": "parquet", "walls": "plaster", "ceiling": "acoustic_tile"}),
        [auralis.Source((1, y, 1), name=f"s{y}") for y in (1, 2)],
        [auralis.Receiver((2, y, 1), name=f"r{y}") for y in (1, 2)],
        mode="default" if wave else "survey",
        engine=dict(n_rays=1500, ism_order=1, max_time=.2, fdtd_fcross=140))
    ref = sim.run(progress=False, keep_bake_results=True)
    progress = []
    actual = sim.run(progress=lambda f, stage: progress.append(f),
                     keep_bake_results=True, pair_workers=2)
    assert len(ref) == len(actual) == 4
    assert progress == sorted(progress) and progress[-1] == 1
    assert not actual.meta["wave_failed"]
    for a, b in zip(ref, actual):
        assert (a.source, a.receiver) == (b.source, b.receiver)
        assert bool(b.transition_hz) == wave
        np.testing.assert_equal(a.parameters, b.parameters)
        for key in ("ir", "ambi", "hist", "hist_total", "dirs", "dirs4"):
            np.testing.assert_equal(getattr(a.bake_result, key), getattr(b.bake_result, key))
    with pytest.raises(ValueError, match="pair_workers"):
        sim.run(pair_workers=0)


def test_gpu_noise(monkeypatch):
    from auralis.engine.air import masked_noise
    from auralis.engine.native import gpu_available
    if not gpu_available():
        pytest.skip("needs a CUDA device")
    pytest.importorskip("cupy")
    for nfft, dims in ((4097, ()), (8192, (9,))):
        x = np.random.default_rng(42).standard_normal(dims + (nfft,))
        spec = np.fft.rfft(x)
        masks = [(m, i / 3) for i, m in enumerate(np.array_split(np.arange(spec.shape[-1]), 15))]
        bands = [(np.isin(np.arange(spec.shape[-1]), m), r) for m, r in masks]
        monkeypatch.setenv("AURALIS_SYNTH_BACKEND", "cpu")
        ref = masked_noise(spec, nfft, nfft - 3, 44100, bands)
        monkeypatch.setenv("AURALIS_SYNTH_BACKEND", "cuda")
        got = masked_noise(spec, nfft, nfft - 3, 44100, bands)
        np.testing.assert_allclose(got, ref, rtol=0, atol=1e-12)


@pytest.mark.parametrize("channels", [3, 8])
def test_directional_mix_exact(channels):
    from auralis.engine.native import gpu_available
    from auralis.engine.gpu_noise import DirectionalMix
    if not gpu_available():
        pytest.skip("needs a CUDA device")
    pytest.importorskip("cupy")
    draw = np.random.default_rng(42).standard_normal
    bins = np.arange(1025) // 44
    weights = draw((24, channels))
    factors = draw((24, channels, channels))
    ref = draw((1025, channels + 1))[:, 1:]
    mix = DirectionalMix(bins, weights, factors, ref)
    for _ in range(7):
        w, gain = draw((2, len(bins)))
        noise = draw((channels, len(bins) + 10))[:, :len(bins)]
        mix.add(w, noise, gain)
        for ch in range(channels):
            acc = weights[bins, ch] * w
            for j in range(channels):
                acc += factors[bins, ch, j] * noise[j]
            ref[:, ch] += gain * acc
    np.testing.assert_array_equal(mix.result(), ref)


@pytest.mark.parametrize("order", [2, 4])
def test_calibration_exact(monkeypatch, order):
    from auralis.engine.native import gpu_available
    from auralis.engine.fdtd import free_field_calibration
    if not gpu_available():
        pytest.skip("needs a CUDA device")
    pytest.importorskip("cupy")
    pulse = np.random.default_rng(42).standard_normal(21)
    args = (.071, 343.2, pulse, 256, 7, .001, order)
    monkeypatch.setenv("AURALIS_CALIBRATION_BACKEND", "cpu")
    ref = free_field_calibration(*args)
    monkeypatch.setenv("AURALIS_CALIBRATION_BACKEND", "cuda")
    actual = free_field_calibration(*args)
    for expected, got in zip(ref, actual):
        np.testing.assert_array_equal(expected, got)


def test_source_devices_respect_visibility(monkeypatch):
    from auralis.engine.parallel_wave import devices
    monkeypatch.delenv("AURALIS_FDTD_GPUS", raising=False)
    monkeypatch.setenv("CUDA_VISIBLE_DEVICES", "3,1")
    assert devices([1, 0]) == ["1", "3"]
    for bad in ([2], [-1], [True], [], [1, 1]):
        with pytest.raises(ValueError, match="source_gpus"):
            devices(bad)
    monkeypatch.setenv("AURALIS_FDTD_GPUS", "0,1")
    with pytest.raises(ValueError, match="cannot be combined"):
        devices([0, 1])


def test_parallel_source_devices(monkeypatch):
    from auralis.engine.memory import visible_gpus
    from auralis.engine.native import gpu_available
    if not gpu_available() or len(visible_gpus()) < 2:
        pytest.skip("needs two visible GPUs")
    monkeypatch.delenv("AURALIS_FDTD_GPUS", raising=False)
    sim = auralis.Simulation(
        auralis.Room.shoebox((4, 4, 3), materials={
            "floor": "parquet", "walls": "plaster", "ceiling": "acoustic_tile"}),
        [auralis.Source((1, y, 1), name=f"s{y}") for y in (1, 2, 3)],
        [auralis.Receiver((3, y, 1), name=f"r{y}") for y in (1, 2)],
        pairs=[("s1", "r2"), ("s2", "r1"), ("s3", "r2")],
        engine=dict(n_rays=1500, ism_order=1, max_time=.25, fdtd_fcross=140,
                    wave_reciprocal=False))
    ref = sim.run(progress=False)
    actual = sim.run(progress=False, source_gpus=[0, 1], pair_workers=2)
    assert len(ref) == len(actual) == 3 and not actual.meta["wave_failed"]
    for a, b in zip(ref, actual):
        assert (a.source, a.receiver) == (b.source, b.receiver)
        np.testing.assert_array_equal(a.solver_omni["wave"], b.solver_omni["wave"])
        np.testing.assert_array_equal(a.ir, b.ir)
        np.testing.assert_equal(a.parameters, b.parameters)


def test_source_pool_rejects_disabled_gpu(monkeypatch):
    from contextlib import ExitStack
    from auralis.engine.parallel_wave import SourcePool
    from auralis.engine.pipeline import BakeConfig
    monkeypatch.setenv("AURALIS_GPU", "0")
    monkeypatch.setenv("CUDA_VISIBLE_DEVICES", "0,1")
    monkeypatch.delenv("AURALIS_FDTD_GPUS", raising=False)
    with ExitStack() as stack, pytest.raises(ValueError, match="GPU wave band"):
        SourcePool(stack, None, BakeConfig(fdtd=True), [0, 1])


def test_pair_gpu_validation(monkeypatch):
    monkeypatch.setenv("CUDA_VISIBLE_DEVICES", "3,1")
    monkeypatch.setenv("AURALIS_GPU", "0")
    sim = auralis.Simulation(
        auralis.Room.shoebox((4, 4, 3), materials={
            "floor": "parquet", "walls": "plaster", "ceiling": "acoustic_tile"}),
        [auralis.Source((1, 1, 1))], [auralis.Receiver((3, 1, 1))], mode="survey")
    for bad in ([2], [True], [], [0, 0], [0, 1]):
        with pytest.raises(ValueError, match="pair_gpus"):
            sim.run(progress=False, pair_workers=2, pair_gpus=bad)
    with pytest.raises(ValueError, match="GPU tracing"):
        sim.run(progress=False, pair_gpus=[0])


@pytest.mark.parametrize("devices", [[1], [1, 0]])
def test_pair_devices_exact(devices):
    import os
    from auralis.engine.memory import visible_gpus
    from auralis.engine.native import gpu_available
    if not gpu_available() or len(visible_gpus()) < 2:
        pytest.skip("needs two visible GPUs")
    visible = os.environ.get("CUDA_VISIBLE_DEVICES")
    sim = auralis.Simulation(
        auralis.Room.shoebox((4, 4, 3), materials={
            "floor": "parquet", "walls": "plaster", "ceiling": "acoustic_tile"}),
        [auralis.Source((1, y, 1), name=f"s{y}") for y in (1, 2)],
        [auralis.Receiver((3, y, 1), name=f"r{y}") for y in (1, 2)],
        mode="survey", engine=dict(n_rays=3000, ism_order=1, max_time=.25))
    ref = sim.run(progress=False, keep_bake_results=True)
    actual = sim.run(progress=False, pair_gpus=devices, pair_workers=len(devices),
                     keep_bake_results=True)
    assert os.environ.get("CUDA_VISIBLE_DEVICES") == visible
    assert len(ref) == len(actual) == 4
    for a, b in zip(ref, actual):
        assert a.engine_used == b.engine_used == "cuda"
        assert (a.source, a.receiver) == (b.source, b.receiver)
        np.testing.assert_equal(a.parameters, b.parameters)
        for key in ("ir", "ambi", "hist", "hist_total", "dirs", "dirs4"):
            np.testing.assert_array_equal(getattr(a.bake_result, key), getattr(b.bake_result, key))

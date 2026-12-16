"""Check the diffuse energy scale, angular moments and transition to the late tail."""
from pathlib import Path

import numpy as np
import pytest

from auralis.engine import BakeConfig
from auralis.engine.diffuse import mixing_window
from auralis.engine.eyring import enclosure, energy
from auralis.engine.geometry import make_shoebox
from auralis.engine.stochastic import bind_trace


def test_energy_matches_eyring_and_lossless_limit():
    scene = make_shoebox((4., 3., 2.))
    scene.absorption[:] = .25
    scene.absorption[:, 0] = 0.
    scene.absorption[:, 1] = 1.
    volume, loss = enclosure(scene)
    assert volume == 24
    c = 343.
    hist = energy(volume, loss, c, .001, 1000)
    np.testing.assert_allclose(hist[0].sum(), 4 * np.pi * c / 24)
    assert not hist[1].any()
    np.testing.assert_allclose(hist[2, 100] / hist[2, 0], .75**(.1 * c * 52 / 96))
    np.testing.assert_allclose(hist[2].sum(), 4 * np.pi / (24 * loss[2]), rtol=1e-12)


def test_open_and_transmitting_walls_rejected():
    scene = make_shoebox((4., 3., 2.))
    scene.transmission[0] = .2
    with pytest.raises(ValueError, match="opaque"):
        enclosure(scene)
    scene.transmission[:] = 0.
    scene.tri_verts = scene.tri_verts[2:]
    scene.tri_mat = scene.tri_mat[2:]
    with pytest.raises(ValueError, match="closed"):
        enclosure(scene)


@pytest.mark.parametrize("octaves", [False, True])
@pytest.mark.parametrize("match", [False, True])
def test_tail_moments_and_source_power(octaves, match):
    scene = make_shoebox((4., 3., 2.))
    source = np.array([1., 1., 1.])
    receiver = source + [1., 0., 0.]
    cfg = BakeConfig(eyring_tail=True, octave_scattering=octaves, eyring_match=match)
    trace = bind_trace(scene, None, cfg)
    args = (source, receiver, 100, 50, .2, .001, 200, 343., np.zeros(7))
    fourth = np.zeros((200, 15))
    moments = np.zeros((200, 7, 18))
    table = np.full((7, 9), .5)
    table[1] = 0.
    hist, dirs, stats = trace(*args, dirs4=fourth, octave_moments=moments,
                              dir_table=table, src_forward=[1., 0., 0.])
    assert stats["rays"] == (700 if octaves else 100)
    assert not hist[1].any()
    np.testing.assert_allclose(moments.sum(axis=1), np.column_stack([dirs, fourth]), atol=1e-12)
    start, fade = mixing_window(scene, 1., 343.)
    late = slice(int(np.ceil((start + fade) * 1000)), None)
    assert not dirs[late].any()
    np.testing.assert_allclose(fourth[late, 0], hist[:, late].sum(axis=0) / 5)
    np.testing.assert_allclose(fourth[late, 9], hist[:, late].sum(axis=0) / 15)
    omni = trace(*args)[0]
    np.testing.assert_allclose(hist[0, late], .5 * omni[0, late], rtol=2e-6)


def test_loss_probe_counts_reflections(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "tools"))
    from loss_check import STEP, encounters
    counts = np.array([1, 5, 23])
    weights = np.array([2., 4., 6.])
    samples = [weights @ np.exp(-counts * STEP * i) for i in range(3)]
    assert encounters(*samples) == pytest.approx(np.average(counts, weights=weights), rel=1e-4)
    with pytest.raises(ValueError):
        encounters(0, 0, 0)


@pytest.mark.parametrize("match", [False, True])
def test_mixed_tail_matches_grid_and_moving_render(match):
    from auralis.engine import MotionConfig, ReceiverDef, SourceDef, bake, fft_convolve
    from auralis.engine import render_moving
    from auralis.engine.grid import grid_metrics

    scene = make_shoebox((4., 3., 2.))
    source = SourceDef("source", (.5, 1., 1.))
    receiver = ReceiverDef("receiver", (3., 2., 1.))
    cfg = BakeConfig(n_rays=300, engine="python", max_time=.2, fdtd=False, ism_order=1,
                     late_anisotropy=False, normalize=False, eyring_tail=True, eyring_match=match)
    point = bake(scene, source, receiver, cfg)
    grid = grid_metrics(scene, source, np.array([receiver.position]), cfg)
    np.testing.assert_allclose(grid["G_db"][0], point.metrics["g_bands"], atol=1e-6)
    dry = np.random.default_rng(42).standard_normal(4096)
    ref = fft_convolve(dry, point.ir)
    out, _ = render_moving(scene, source, receiver, dry, MotionConfig(base=cfg, doppler=False))
    n = min(len(ref), len(out))
    np.testing.assert_allclose(out[:n], ref[:n], atol=1e-8 * abs(ref).max())


def test_match_preserves_decay_and_warns_on_empty_overlap(capsys):
    from auralis.engine.eyring import match_energy

    times = (np.arange(12) + .5) * .001
    model = np.array([1., 2., 3., 0.])[:, None] * .9**np.arange(12)
    traced = model.copy()
    traced[:, 3:7] *= np.array([.5, 2., 0., 0.])[:, None]
    traced[:, 7:] = 99
    actual = match_energy(traced, model, times, .003, .004)
    np.testing.assert_allclose(actual[:2], model[:2] * np.array([[.5], [2.]]))
    np.testing.assert_array_equal(actual[2:], model[2:])
    assert "WARNING" in capsys.readouterr().out
    np.testing.assert_array_equal(match_energy(traced, model, times, .02, .001), model)
    assert "WARNING" in capsys.readouterr().out


def test_match_requires_eyring():
    scene = make_shoebox((4., 3., 2.))
    with pytest.raises(ValueError, match="requires eyring_tail"):
        bind_trace(scene, None, BakeConfig(eyring_match=True))


def test_matched_tail_preserves_early_trace_and_angular_energy():
    from auralis.engine.eyring import bind_tail
    from auralis.engine.geometry import NumpyRaycaster

    scene = make_shoebox((4., 3., 2.))
    src, rcv = np.array([1., 1., 1.]), np.array([2., 1., 1.])
    c, dt, n = 343., .001, 200
    start, fade = mixing_window(scene, 1., c)
    times = (np.arange(n)+.5)*dt
    volume, loss = enclosure(scene)
    tail = energy(volume, loss, c, dt, n)
    traced = 2*tail
    weight = np.sin(.5*np.pi*np.clip((times-start)/fade, 0., 1.))**2

    def trace(*args, **kwargs):
        return traced.copy(), np.zeros((n, 3)), {"rays": 100}

    args = (src, rcv, 100, 50, dt*n, dt, n, c, np.zeros(7))
    tracer = NumpyRaycaster(scene)
    for match in (False, True):
        fourth = np.zeros((n, 15))
        moments = np.zeros((n, 7, 18))
        hist, dirs, stats = bind_tail(scene, trace, tracer, match=match)(
            *args, dirs4=fourth, octave_moments=moments)
        correction = (2 if match else 1) * tail * weight
        np.testing.assert_array_equal(hist, traced*(1-weight) + correction)
        np.testing.assert_array_equal(hist[:, times < start], traced[:, times < start])
        np.testing.assert_allclose(fourth[:, 0], correction.sum(axis=0)/5)
        np.testing.assert_allclose(moments[:, :, 3], correction.T/5)
        assert not dirs.any() and stats["rays"] == 100
    assert BakeConfig().eyring_match is False

"""Conservation, reciprocity and independent integration checks for coupled room tails."""
import numpy as np
import pytest
from scipy.linalg import expm

from auralis.engine import BakeConfig
from auralis.engine.coupled import exchange, partition
from auralis.engine.eyring import energy
from auralis.engine.geometry import make_shoebox
from auralis.engine.stochastic import bind_trace

LEFT = (.25, 1., 1.)
RIGHT = (3., 1., 1.)
PLANE = {"normal": [1., 0., 0.], "offset_m": 1., "opening_m2": .8}


def test_cut_area_and_volume():
    scene = make_shoebox((4., 3., 2.))
    scene.absorption[:] = 0.
    scene.absorption[0] = .5
    rooms = partition(scene, **PLANE)
    np.testing.assert_allclose(rooms.volumes, [6., 18.])
    # Each half has one end wall and only its share of the floor absorbs.
    for i, length in enumerate((1., 3.)):
        area = 6 + length * 10
        loss = -np.log(1 - .5 * 3 * length / area) * area / (4 * 6 * length)
        np.testing.assert_allclose(rooms.losses[i], loss)
    turned = partition(scene, [-1., 0., 0.], -1., .8)
    np.testing.assert_allclose(rooms.losses, turned.losses[::-1])
    np.testing.assert_allclose(rooms.volumes, turned.volumes[::-1])


def test_diagonal_cut_through_vertices():
    scene = make_shoebox((2., 2., 2.))
    rooms = partition(scene, np.array([1., -1., 0.]) / np.sqrt(2), 0., .4)
    np.testing.assert_allclose(rooms.volumes, [4., 4.])
    np.testing.assert_allclose(rooms.losses[0], rooms.losses[1])


def test_conservation_and_reciprocity():
    scene = make_shoebox((4., 3., 2.))
    scene.absorption[:] = 0.
    rooms = partition(scene, **PLANE)
    c, dt = 343., .001
    params = (np.zeros(7), c, dt, 1500)
    same = exchange(rooms, LEFT, LEFT, *params)
    across = exchange(rooms, LEFT, RIGHT, *params)
    np.testing.assert_allclose(across, exchange(rooms, RIGHT, LEFT, *params), atol=1e-14)
    np.testing.assert_allclose(6 * same + 18 * across, 4 * np.pi * c * dt, rtol=1e-13)
    np.testing.assert_allclose(same[:, -1], across[:, -1], rtol=1e-8)
    assert np.all(np.diff(across[:, :300]) > 0)


def test_against_unsymmetrised_energy_balance():
    rooms = partition(make_shoebox((4., 3., 2.)), **PLANE)
    c, dt = 344., .002
    air = np.linspace(.001, .01, 7)
    power = np.linspace(.1, .9, 7)
    measured = exchange(rooms, LEFT, RIGHT, air, c, dt, 100, power)
    for b in range(7):
        # The augmented state integrates receiver density directly in the last row.
        matrix = np.zeros((3, 3))
        matrix[:2, :2] = c * rooms.opening / 4 * np.array([[-1., 1.], [1., -1.]]) / rooms.volumes
        matrix[:2, :2] -= np.diag(c * (rooms.losses[:, b] + air[b]))
        matrix[2, 1] = 4 * np.pi * c / rooms.volumes[1]
        for n in (1, 25, 100):
            expected = expm(matrix * n * dt)[2, 0] * power[b]
            np.testing.assert_allclose(measured[b, :n].sum(), expected, rtol=1e-12)


def test_closed_opening_and_config_errors():
    scene = make_shoebox((4., 3., 2.))
    rooms = partition(scene, [1., 0., 0.], 1., 0.)
    args = (np.zeros(7), 343., .001, 400)
    assert not exchange(rooms, LEFT, RIGHT, *args).any()
    np.testing.assert_allclose(exchange(rooms, LEFT, LEFT, *args),
                               energy(6., rooms.losses[0], *args[1:]))
    with pytest.raises(ValueError, match="plane"):
        rooms.side([1., 1., 1.])
    with pytest.raises(ValueError, match="either"):
        bind_trace(scene, None, BakeConfig(eyring_tail=True, coupled_tail=PLANE))
    for kwargs in ({"offset_m": -1.}, {"normal": [1., 1., 0.]}, {"opening_m2": -1.}):
        with pytest.raises(ValueError):
            partition(scene, **{**PLANE, **kwargs})


def test_trace_switches_to_coupled_energy():
    scene = make_shoebox((4., 3., 2.))
    trace = bind_trace(scene, None, BakeConfig(coupled_tail=PLANE))
    args = (LEFT, RIGHT, 128, 40, .25, .001, 250, 343., np.zeros(7))
    fourth = np.zeros((250, 15))
    hist, dirs, _ = trace(*args, dirs4=fourth)
    target = exchange(partition(scene, **PLANE), LEFT, RIGHT, np.zeros(7), 343., .001, 250)
    np.testing.assert_array_equal(hist[:, 100:], target[:, 100:])
    assert not dirs[100:].any()
    np.testing.assert_allclose(fourth[100:, 0], hist[:, 100:].sum(axis=0) / 5)


@pytest.mark.parametrize("with_octaves", [False, True])
def test_directional_energy_and_missing_bins(with_octaves):
    from auralis.engine.eyring import _keep_directions
    from auralis.engine.stochastic import moments4

    hist = np.zeros((7, 2))
    hist[0, 0] = 2.
    hist[1, 0] = 1.
    mixed = hist[::-1].copy()
    mixed[:, 0] = [1., 3., 0., 0., 0., 0., 0.]
    mixed[:, 1] = 1.
    axes = np.array([[1., 0., 0.], [0., 1., 0.]])
    terms = np.zeros((2, 7, 18))
    terms[0, :2] = np.column_stack((axes, moments4(axes))) * hist[:2, :1]
    total = terms.sum(axis=1)
    dirs, fourth = total[:, :3], total[:, 3:]
    count = _keep_directions(hist, mixed, dirs, fourth, terms if with_octaves else None)
    assert count == (7 if with_octaves else 1)
    expected = [1., 3., 0.] if with_octaves else [8 / 3, 4 / 3, 0.]
    np.testing.assert_allclose(dirs[0], expected)
    np.testing.assert_allclose(fourth[0, :3], expected)
    assert not dirs[1].any()
    np.testing.assert_allclose(fourth[1, :3], 7 / 5)
    np.testing.assert_allclose(fourth[1, 9:12], 7 / 15)


def test_directional_trace_keeps_energy_and_changes_moments():
    scene = make_shoebox((4., 3., 2.))
    args = (LEFT, RIGHT, 128, 40, .25, .001, 250, 343., np.zeros(7))
    config = BakeConfig(coupled_tail=dict(PLANE, trace_directions=True))
    trace = bind_trace(scene, None, config)
    fourth = np.zeros((250, 15))
    moments = np.zeros((250, 7, 18))
    hist, dirs, _ = trace(*args, dirs4=fourth, octave_moments=moments)
    target = exchange(partition(scene, **PLANE), LEFT, RIGHT, np.zeros(7), 343., .001, 250)
    np.testing.assert_array_equal(hist[:, 100:], target[:, 100:])
    assert dirs[100:].any()
    np.testing.assert_allclose(moments.sum(axis=1), np.column_stack([dirs, fourth]))
    energy = moments[:, :, 3:6].sum(axis=2) + 2 * moments[:, :, 12:15].sum(axis=2)
    np.testing.assert_allclose(energy.T, hist)


def test_exposed_wall_fractions():
    scene = make_shoebox((4., 3., 2.))
    scene.absorption[:] = .25
    original = partition(scene, **PLANE)
    empty = partition(scene, **PLANE, surface_shares=[])
    np.testing.assert_array_equal(empty.losses, original.losses)
    np.testing.assert_array_equal(empty.volumes, original.volumes)
    faces = np.flatnonzero(np.all(scene.tri_verts[:, :, 0] == 4, axis=1))
    # Move half the end wall to the opposite room, keep a quarter and hide a quarter.
    shares = [[int(i), .5, .25] for i in faces]
    new = partition(scene, **PLANE, surface_shares=shares)
    np.testing.assert_array_equal(new.volumes, original.volumes)
    for i, area in enumerate((16 + 3, 36 - 4.5)):
        np.testing.assert_allclose(new.losses[i], -np.log(.75) * area / (4 * new.volumes[i]))
    reversed_shares = [[i, b, a] for i, a, b in shares]
    turned = partition(scene, [-1., 0., 0.], -1., .8, surface_shares=reversed_shares)
    np.testing.assert_allclose(turned.losses, new.losses[::-1])


@pytest.mark.parametrize("shares", [
    {}, [[0]], [[0, 0, 1], [0, 1, 0]], [[1, -1, 1]], [[0, 1, .1]],
    [[-1, 0, 0]], [[12, 0, 0]], [[True, 1, 0]], [[0, np.nan, 0]], [[0, "0", 1]],
])
def test_bad_wall_fractions(shares):
    with pytest.raises(ValueError):
        partition(make_shoebox((4., 3., 2.)), **PLANE, surface_shares=shares)

"""DC pole of resonant wall sections: a negative residue (negative mass) must never reach the grid."""
import numpy as np

from auralis.engine import fdtd, poromat
from auralis.engine.reflection import _res_B_z

DT = 4.898e-05
# a bookshelf inferred as a thin porous layer in front of a deep air gap, from a furnished room
# whose wave band grew without bound
BOOKS = {"layers": [{"model": "miki", "d": 0.007270572909104188, "sigma": 3078.360593871446},
                    {"model": "air", "d": 0.21170000166126748}], "inferred": True}


def _re_y(secs, f, dt=DT):
    w = 2 * np.pi * f
    z = np.exp(1j * w * dt)
    return (dt * _res_B_z(secs, z, dt) / (1j * np.sin(w * dt))).real


def test_pinning_moves_only_the_reactance():
    # one section whose DC residue is negative
    secs = [(-50.0, 3.0e7, 2.0e3, 300.0, (2 * np.pi * 200.0) ** 2)]
    k0, margin = fdtd.wall_dc_residue(secs, DT)
    assert k0 < 0.0
    pinned, k_before = fdtd.pin_dc_residue(secs, DT)
    assert k_before == k0
    k1, _m = fdtd.wall_dc_residue(pinned, DT)
    assert k1 >= margin > 0.0
    f = np.geomspace(0.01, 0.45 / DT, 500)
    assert np.allclose(_re_y(pinned, f), _re_y(secs, f), rtol=0.0, atol=1e-12)


def test_a_zero_residue_is_left_untouched():
    dc = (0.01 * 2 * np.pi * 4.0, 2 * np.pi * 4.0, (2 * np.pi * 0.2) ** 2)
    k, margin = fdtd.wall_dc_residue([dc], DT)
    assert abs(k) <= margin
    pinned, _k = fdtd.pin_dc_residue([dc], DT)
    assert pinned == [dc]


def test_the_bookshelf_fit_is_repaired_without_moving_its_reflection():
    from auralis.engine.reflection import wall_R_discrete
    spec = poromat.normalize_spec(BOOKS)
    gi, A, l, secs, how, err = fdtd.fit_physical_wall(
        lambda f: poromat.gamma_full(spec, f), 1132.0, DT, fdtd._LAMBDA4)
    assert secs, how
    k, margin = fdtd.wall_dc_residue(secs, DT)
    assert k < -margin                       # the negative mass that made the room grow
    pinned, _k = fdtd.pin_dc_residue(secs, DT)
    assert fdtd.wall_dc_residue(pinned, DT)[0] >= margin
    f = np.geomspace(30.0, 1132.0 / 1.5, 40)
    r0 = wall_R_discrete(f, gi, A, l, DT, fdtd._LAMBDA4, res=secs)
    r1 = wall_R_discrete(f, gi, A, l, DT, fdtd._LAMBDA4, res=pinned)
    assert float(np.max(np.abs(r1 - r0))) < 0.05

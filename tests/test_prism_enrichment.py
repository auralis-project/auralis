"""Check quadratic prism integrals and identical eager and deferred matrix results."""
from pathlib import Path

import numpy as np
import pytest

from auralis.engine.dg import AcousticDG, Mesh, _blocks


@pytest.fixture
def prism_tools(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "tools"))
    import prism_enrichment

    return prism_enrichment


def test_quadratic_integrals(prism_tools):
    mesh = Mesh(np.vstack((np.zeros(3), np.eye(3))), np.arange(4)[None, :],
                {tuple(np.delete(np.arange(4), i)): 0 for i in range(4)})
    solver = AcousticDG(mesh)
    edges, k, m = prism_tools.matrices(solver)
    x = mesh.points[:, 0]
    # Interpolate x² with midpoint corrections. Its gradient is (2x, 0, 0).
    u = np.r_[x**2, x[edges].mean(axis=1)**2 - (x[edges]**2).mean(axis=1)]
    assert u @ (m @ u) == pytest.approx(1 / 210)
    assert u @ (k @ u) == pytest.approx(1 / 15)
    np.testing.assert_array_equal(m[:4, :4].toarray(), solver.mass.toarray())
    np.testing.assert_allclose(k[:4, :4].toarray(), solver.stiffness.toarray(), atol=1e-15, rtol=0)


def test_nested_prism_spaces(prism_tools):
    mesh = prism_tools.exact_mesh(.5)
    solver = AcousticDG(mesh)
    assert solver.volume.sum() == pytest.approx(9.)
    assert solver.boundary_area.sum() == pytest.approx(21 + 6 * np.sqrt(2))
    results = {method: (n, hz) for method, n, hz in prism_tools.evaluate(mesh)}
    n, linear = results["linear"]
    full = results["quadratic"][1]
    ref = prism_tools.target()
    assert np.all(full >= ref - 1e-8)
    np.testing.assert_allclose(full, ref, rtol=.003)
    for name in ("longest", "random", "residual"):
        size, hz = results[name]
        assert size == 2 * n
        assert np.all((full <= hz + 1e-8) & (hz <= linear + 1e-8))


def eager_matrices(solver):
    """Assemble the original discontinuous volume and face terms before any mode solve."""
    n, vol, grad = solver.ndof, solver.volume, solver.grad
    ids = np.arange(n).reshape(-1, 4)
    mass = _blocks(ids, solver.mass_blocks, n)
    k = _blocks(ids, vol[:, None, None] * (grad @ grad.transpose(0, 2, 1)), n)
    i, j = solver.left, solver.right
    a, b = solver.traces
    select = np.eye(4)[np.concatenate((a, b))]
    jump = np.concatenate((select[:len(i)], -select[len(i):]), axis=2)
    avg = .5 * np.einsum("fij,fj->fi", np.concatenate((grad[i], grad[j]), axis=1),
                         solver.normal)
    flux = jump.mean(axis=1)[:, :, None] * avg[:, None, :]
    penalty = 2 * solver.area * (1 / vol[i] + 1 / vol[j])
    loss = jump.transpose(0, 2, 1) @ ((1 + np.eye(3)) / 12) @ jump
    form = penalty[:, None, None] * loss - flux - flux.transpose(0, 2, 1)
    indices = np.concatenate((ids[i], ids[j]), axis=1)
    return mass, k + _blocks(indices, solver.area[:, None, None] * form, n)


@pytest.mark.parametrize("blend", [False, True])
def test_deferred_assembly(prism_tools, blend):
    mesh = prism_tools.exact_mesh(1.)
    old = AcousticDG(mesh, .02, blend_mass=blend)
    old.mass, old.stiffness = eager_matrices(old)
    new = AcousticDG(mesh, .02, blend_mass=blend)
    points = [[.2, .5, .8], [.5, 1.2, .9], [1.2, 2.8, 1.4]]
    for continuous in (True, False):
        before = old.basis(6, points, continuous=continuous)
        after = new.basis(6, points, continuous=continuous)
        for a, b in zip(before, after):
            np.testing.assert_array_equal(a, b)
        args = points[:2], points[1:], 8000, .02
        np.testing.assert_array_equal(old.impulse(*args, before), new.impulse(*args, after))
        if continuous:
            assert {"mass", "stiffness"}.isdisjoint(vars(new))
    for name in ("mass", "stiffness"):
        for key in ("data", "indices", "indptr"):
            np.testing.assert_array_equal(getattr(getattr(old, name), key),
                                          getattr(getattr(new, name), key))

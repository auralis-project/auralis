"""Conservation, boundary loss, adaptive refinement and integration of the DG solver."""
import numpy as np
import pytest

import auralis
from auralis.engine.dg import AcousticDG, DGOptions, Mesh
from auralis.engine.geometry import make_shoebox


def two_cells():
    points = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, -1]], float)
    cells = np.array([[0, 1, 2, 3], [4, 2, 0, 1]])
    return Mesh(points, cells, {(a, b, d): 0 for a, b in [(0, 1), (0, 2), (1, 2)]
                                for d in (3, 4)})


def test_dg_energy_and_affine_fields():
    mesh = two_cells()
    solver = AcousticDG(mesh, .2)
    k = solver.stiffness.toarray()
    np.testing.assert_allclose(k, k.T, atol=1e-14)
    np.testing.assert_allclose(k.sum(axis=0), 0., atol=1e-14)
    assert np.linalg.eigvalsh(k)[1] > 0
    assert np.linalg.eigvalsh(solver.wall.toarray()).min() > -1e-14
    xyz = mesh.points[mesh.cells.ravel()]
    np.testing.assert_allclose(xyz.T @ k @ xyz, np.eye(3) / 3, atol=1e-14)
    probes = np.array([[.2, .3, 0], [.1, .2, -.3]])
    np.testing.assert_allclose(solver.taps(probes) @ xyz, probes, atol=1e-14)
    with pytest.raises(ValueError, match="outside"):
        solver.taps([3, 4, 5])
    with pytest.raises(ValueError, match="nonnegative"):
        AcousticDG(mesh, -.01)


def test_dg_impulses_reciprocal_and_damped():
    solver = AcousticDG(two_cells(), .05)
    points = [[.2, .3, .1], [.2, .3, -.1]]
    ir = solver.impulse(points, points, 16000, .4, solver.basis(6))
    np.testing.assert_allclose(ir[0, :, 1], ir[1, :, 0], atol=1e-10)
    assert np.linalg.norm(ir[:, -1000:]) < .02 * np.linalg.norm(ir[:, :1000])


def test_mesh_conservation_and_adaptation():
    pytest.importorskip("meshpy.tet")
    box = make_shoebox((3., 2., 1.5))
    initial = AcousticDG(Mesh.from_scene(box, .2))
    frequencies, modes = initial.modes(4)
    selected = initial.mark(modes)
    assert 0 < selected.sum() < len(selected)
    refined = AcousticDG(initial.mesh.refine(selected))
    assert len(refined.volume) > len(initial.volume)
    for s in (initial, refined):
        assert s.volume.sum() == pytest.approx(9)
        np.testing.assert_allclose(np.bincount(s.tags, s.boundary_area), [6, 6, 15])
    exact = 343 / 6
    assert abs(refined.modes(1)[0][0] - exact) < abs(frequencies[0] - exact)


def test_dg_hybrid():
    pytest.importorskip("meshpy.tet")
    sim = auralis.Simulation(
        auralis.Room.shoebox((3, 2, 1.5), materials={
            "walls": "plaster", "floor": "parquet", "ceiling": "acoustic_tile"}),
        [auralis.Source((.5, 1, .8))], [auralis.Receiver((2.3, .6, .9))],
        engine=dict(n_rays=1500, ism_order=1, max_time=.25, fdtd_fcross=90))
    result = sim.run(progress=False, dg=DGOptions(.2, modes=12, refinements=0),
                     keep_bake_results=True)
    assert result.meta["dg"]["modes"] == 12 and not result.meta["wave_failed"]
    assert result[0].transition_hz == 90
    assert result[0].bake_result.stats["fdtd_engine"] == 3
    assert np.isfinite(result[0].ir).all() and result[0].solver_omni["wave"].any()


def test_mesh_frame_rotation_and_retriangulation():
    pytest.importorskip("meshpy.tet")
    box = make_shoebox((3., 2., 1.5))
    mesh = Mesh.from_scene(box, .2)
    a = np.radians(31)
    rot = np.array([[np.cos(a), np.sin(a), 0], [-np.sin(a), np.cos(a), 0], [0, 0, 1]])
    box.tri_verts = box.tri_verts @ rot
    rotated = Mesh.from_scene(box, .2)
    np.testing.assert_array_equal(mesh.cells, rotated.cells)
    np.testing.assert_allclose(mesh.points @ rot, rotated.points, atol=1e-12)
    box.tri_verts[0, 0, 0] = np.nan
    with pytest.raises(ValueError, match="finite"):
        Mesh.from_scene(box, .2)
    box = make_shoebox((3., 2., 1.5))
    a, b, c = box.tri_verts[0]
    p = (a + b) / 2
    box.tri_verts = np.concatenate((np.array([[a, p, c], [b, c, p], [p, a, b]]),
                                    box.tri_verts[1:]))
    box.tri_mat = np.r_[0, 0, box.tri_mat]
    solver = AcousticDG(Mesh.from_scene(box, .2))
    np.testing.assert_allclose(np.bincount(solver.tags, solver.boundary_area), [6, 6, 15])


def test_nested_obstacle_excluded_after_refinement():
    pytest.importorskip("meshpy.tet")
    from auralis.engine.geometry import add_box
    scene = add_box(make_shoebox((3., 2., 1.5)), (.5, .5, .5), (1., .5, .5), "plaster")
    mesh = Mesh.from_scene(scene, .2, preserve_surface=True)
    for level in range(2):
        solver = AcousticDG(mesh)
        assert solver.volume.sum() == pytest.approx(9 - .125)
        assert solver.boundary_area.sum() == pytest.approx(27 + 1.5)
        with pytest.raises(ValueError, match="outside"):
            solver.taps([1.25, .75, .75])
        if not level:
            mesh = mesh.refine(solver.mark(solver.modes(3)[1]), preserve_surface=True)


def test_residual_modes_recover_shifted_static_response():
    solver = AcousticDG(two_cells())
    points = [[.2, .3, .1], [.2, .3, -.1]]
    loads = solver.taps(points).T.toarray()
    exact = np.linalg.solve((solver.stiffness + .01 * solver.mass).toarray(), loads)
    values, fields = solver.basis(3, ports=points + points)
    assert len(values) == 5
    np.testing.assert_allclose(fields.T @ (solver.mass @ fields), np.eye(5), atol=1e-11)
    reduced = fields @ ((fields.T @ loads) / (values[:, None] + .01))
    np.testing.assert_allclose(reduced, exact, rtol=1e-10)
    np.testing.assert_allclose(fields.T @ (solver.stiffness @ fields), np.diag(values),
                               atol=1e-10)


def test_dg_cell_limit():
    pytest.importorskip("meshpy.tet")
    with pytest.raises(ValueError, match="exceeds"):
        DGOptions(.2, max_cells=4).solve(make_shoebox(), 343.)


def test_dynamic_wall_transfer_and_stability():
    solver = AcousticDG(two_cells(), .1)
    basis = solver.basis(6)
    zeros = np.zeros(2)
    poles = np.array([300., 2000.])
    constant = solver._dynamics(basis, [(.1, zeros, poles)])
    np.testing.assert_allclose(constant, solver._dynamics(basis), atol=1e-12)
    residues = np.array([15., -80.])
    state = solver._dynamics(basis, [(.1, residues, poles)])
    assert np.linalg.eigvals(state).real.max() < 1e-8
    for hz in (30, 125, 500):
        s = 2j * np.pi * hz
        aux = state[12:, 12:]
        transfer = state[6:12, 6:12] + state[6:12, 12:] @ np.linalg.solve(
            s * np.eye(len(aux)) - aux, state[12:, 6:12])
        admittance = .1 + np.sum(residues / (s + poles))
        np.testing.assert_allclose(transfer, constant[6:12, 6:12] * admittance / .1,
                                   atol=1e-10)
    with pytest.raises(ValueError, match="passive"):
        solver._dynamics(basis, [(0., residues, poles)])


def test_adaptation_with_limited_cells(capsys):
    pytest.importorskip("meshpy.tet")
    solver = AcousticDG(Mesh.from_scene(make_shoebox((3., 2., 1.5)), .2))
    _, modes = solver.modes(4)
    budget = 4 * len(solver.volume)
    mesh = solver.adapt(modes, max_cells=budget)
    assert len(solver.volume) < len(mesh.cells) <= budget
    assert "WARNING" in capsys.readouterr().out
    refined = AcousticDG(mesh)
    assert refined.volume.sum() == pytest.approx(solver.volume.sum())
    np.testing.assert_allclose(np.bincount(refined.tags, refined.boundary_area), [6, 6, 15])


def test_bisection_conformity_and_pressure_interpolation():
    mesh = two_cells()
    mesh.points[:, 2] *= .5  # The unique longest edge belongs to both cells.
    new = mesh.bisect([0], 4)
    solver = AcousticDG(new)
    assert len(new.cells) == 4
    np.testing.assert_allclose(solver.volume, 1 / 24)
    assert len(solver.left) == 4
    assert solver.boundary_area.sum() == pytest.approx(AcousticDG(mesh).boundary_area.sum())
    points = [[.2, .3, 0], [.1, .2, -.3]]
    np.testing.assert_allclose(solver.taps(points) @ new.points[new.cells.ravel()], points,
                               atol=1e-14)


def test_prescribed_surface_resolution():
    pytest.importorskip("meshpy.tet")
    box = make_shoebox((3., 2., 1.5))
    mesh = Mesh.from_scene(box, .2, preserve_surface=True, surface_edge=.7)
    faces = mesh.points[np.asarray(list(mesh.materials))]
    assert np.linalg.norm(faces - np.roll(faces, 1, axis=1), axis=2).max() <= .7
    model = AcousticDG(mesh)
    assert model.volume.sum() == pytest.approx(9.)
    np.testing.assert_allclose(np.bincount(model.tags, model.boundary_area), [6, 6, 15])


def test_invalid_remesh_uses_conforming_bisection(monkeypatch, capsys):
    mesh = two_cells()
    solver = AcousticDG(mesh)
    invalid = Mesh(mesh.points, np.vstack((mesh.cells, [0, 0, 1, 2])), mesh.materials)
    monkeypatch.setattr(mesh, "refine", lambda *args, **kwargs: invalid)
    refined = solver.adapt(solver.modes(3)[1], max_cells=10)
    assert "degenerate" in capsys.readouterr().out
    assert AcousticDG(refined).volume.sum() == pytest.approx(solver.volume.sum())


def test_dg_directional_sources_share_basis():
    pytest.importorskip("meshpy.tet")
    from auralis.engine.pipeline import BakeConfig, ReceiverDef, SourceDef
    scene = make_shoebox((3., 2., 1.5))
    cfg = BakeConfig(fdtd=True, fdtd_fcross=90, fs=16000, max_time=.25, output_layout="stereo")
    srcs = [SourceDef(str(sign), np.array([1.5, 1., .75]), directivity="cardioid",
                      forward=np.array([sign, 0., 0.])) for sign in (-1, 1)]
    rcvs = [ReceiverDef("ear", np.array([2.5, 1., .75]))]
    result = DGOptions(.2, modes=12, refinements=0).low_bands(scene, srcs, rcvs, cfg)
    a, info, fc = result["1"][0]["ear"]
    b, other, _ = result["-1"][0]["ear"]
    assert other is info and fc == 90
    assert np.isfinite(a).all() and np.isfinite(b).all()
    assert np.linalg.norm(a - b) > .01 * np.linalg.norm(a)


def test_volume_indicator_uses_helmholtz_residual():
    mesh = two_cells()
    mesh.points[-1, 2] *= 3
    solver = AcousticDG(mesh)
    uniform = np.ones((solver.ndof, 1))
    # No face jump or boundary flux. The larger cell carries the most volume residual.
    assert not solver.mark(uniform).any()
    assert solver._ranking(uniform, .5, [0.]).size == 0
    np.testing.assert_array_equal(solver._ranking(uniform, .5, [1.]), [1])
    with pytest.raises(ValueError, match="wavenumber"):
        solver._ranking(uniform, .5, [1., 2.])


def test_continuous_modes_match_restricted_dg():
    from scipy.linalg import eigh
    solver = AcousticDG(two_cells())
    lift = np.eye(5)[solver.mesh.cells.ravel()]
    mass = lift.T @ solver.mass @ lift
    stiffness = lift.T @ solver.stiffness @ lift
    values, fields = solver.basis(4, continuous=True)
    ref = eigh(stiffness, mass, eigvals_only=True)
    np.testing.assert_allclose(values, ref[:4], atol=1e-10)
    np.testing.assert_allclose(fields.T @ (solver.mass @ fields), np.eye(4), atol=1e-11)
    np.testing.assert_array_equal(fields[:3], fields[[6, 7, 5]])
    with pytest.raises(ValueError, match="mode count"):
        solver.basis(5, continuous=True)

    ports = [[.2, .3, .1], [.2, .3, -.1]]
    loads = solver.taps(ports).T.toarray()
    values, fields = solver.basis(2, ports=ports, continuous=True)
    reduced = fields @ ((fields.T @ loads) / (values[:, None] + .01))
    exact = lift @ np.linalg.solve(stiffness + .01 * mass, lift.T @ loads)
    np.testing.assert_allclose(reduced, exact, rtol=1e-10)


def test_sparse_taps_match_dense_traces():
    from benchmarks.validation.mesh.dg_ports import dense

    mesh = two_cells()
    points = np.vstack((mesh.points, [.2, .3, 0], [.2, .3, 0], [.2, 0, 0],
                        [.2, .3, 5e-11], [.2, .3, -5e-11], [.2, .3, .1]))
    solver = AcousticDG(mesh)
    ref = dense(solver, points)
    got = solver.taps(points)
    batch = solver.taps(np.tile(points, (4, 1)))
    repeated = dense(solver, np.tile(points, (4, 1)))
    for name in ("data", "indices", "indptr"):
        assert getattr(batch, name).tobytes() == getattr(repeated, name).tobytes()
        a, b = getattr(ref, name), getattr(got, name)
        assert a.dtype == b.dtype and a.tobytes() == b.tobytes()
    for continuous in (False, True):
        expected = dense(solver, np.unique(points, axis=0)).T.toarray()
        if continuous:
            nodal = np.zeros((len(mesh.points), expected.shape[1]))
            np.add.at(nodal, mesh.cells.ravel(), expected)
            expected = nodal
        actual = solver._loads(points, continuous)
        assert actual.shape == expected.shape and actual.tobytes() == expected.tobytes()
    assert solver.taps(np.empty((0, 3))).shape == (0, solver.ndof)
    with pytest.raises(ValueError, match="outside"):
        solver.taps([[0, 0, 0], [.2, .3, 1.]])


@pytest.mark.parametrize("continuous", [True, False])
def test_sparse_modal_pressure_is_exact(continuous):
    from benchmarks.validation.mesh.dg_ports import Reference

    points = np.array([[.2, .3, .1], [.2, .3, -.1], [.2, .3, 0.]])
    results = []
    for cls in (Reference, AcousticDG):
        solver = cls(two_cells(), .05)
        basis = solver.basis(2, points, continuous=continuous)
        results.append(solver.impulse(points[:2], points, 16000, .02, basis))
    assert results[0].tobytes() == results[1].tobytes()

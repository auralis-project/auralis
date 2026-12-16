"""Geometry and pressure checks for clipped tetrahedra."""
import numpy as np
import pytest

import auralis
from auralis.engine.dg import AcousticDG, CellLimitError, DGOptions
from auralis.engine.dg_cut import cut_mesh
from auralis.engine.geometry import make_shoebox


def test_cut_box_convergence():
    scene = make_shoebox((3., 2., 1.5))
    errors = []
    for h in (.5, .25):
        mesh = cut_mesh(scene, h**3 / 6, [1., 1., .8], 20000)
        solver = AcousticDG(mesh)
        assert len(mesh.materials) == len(solver.boundary_cells)
        assert set(solver.tags) == {0, 1, 2}
        assert solver.volume.max() <= h**3 / 6 + 1e-12
        np.testing.assert_allclose(solver.stiffness @ np.ones(solver.ndof), 0., atol=1e-11)
        errors.append(abs(solver.volume.sum() - 9))
    assert errors[1] < errors[0] < .45


def test_cut_mesh_limits():
    scene = make_shoebox((3., 2., 1.5))
    with pytest.raises(ValueError, match="seed"):
        DGOptions(.1, cut_cells=True).solve(scene, 343.)
    with pytest.raises(ValueError, match="surface_edge"):
        DGOptions(.1, cut_cells=True, surface_edge=.5).solve(scene, 343., seed=[1, 1, 1])
    with pytest.raises(CellLimitError):
        cut_mesh(scene, .01, [1., 1., .8], 100)
    scene.tri_verts = scene.tri_verts[:-2]
    scene.tri_mat = scene.tri_mat[:-2]
    with pytest.raises(ValueError, match="outside"):
        cut_mesh(scene, .05, [1., 1., .8], 10000)


def test_cut_adaptation():
    scene = make_shoebox((3., 2., 1.5))
    seed = [1., 1., .8]
    mesh = cut_mesh(scene, .1, seed, 2000)
    solver, (k2, _) = DGOptions(.1, modes=4, cut_cells=True, max_cells=2000,
                               volume_residual=True).solve(scene, 343., seed=seed)
    assert 0 < k2[1] and np.all(np.diff(k2) > 0)
    assert len(mesh.cells) < len(solver.volume) <= 2000
    assert solver.mesh.materials == mesh.materials
    assert solver.volume.sum() == pytest.approx(AcousticDG(mesh).volume.sum())


@pytest.mark.parametrize("continuous", [True, False])
def test_cut_hybrid(continuous):
    sim = auralis.Simulation(
        auralis.Room.shoebox((3, 2, 1.5), materials={
            "walls": "plaster", "floor": "parquet", "ceiling": "acoustic_tile"}),
        [auralis.Source((.5, 1, .8))], [auralis.Receiver((2.3, .6, .9))],
        engine=dict(n_rays=1500, ism_order=1, max_time=.25, fdtd_fcross=90))
    dg = DGOptions(.1, modes=12, refinements=0, cut_cells=True, continuous=continuous)
    result = sim.run(progress=False, dg=dg, keep_bake_results=True)
    assert result[0].bake_result.stats["fdtd_engine"] == (4 if continuous else 3)
    assert result.meta["dg"]["cut_cells"] and not result.meta["wave_failed"]
    wave = result[0].solver_omni["wave"]
    assert np.isfinite(wave).all() and wave.any()


def test_projected_wall_power():
    scene = make_shoebox((3., 2., 1.5))
    mesh = cut_mesh(scene, .1, [1., 1., .8], 2000, project_walls=True)
    beta = np.array([.01, .02, .03])
    for grid in (mesh, mesh.bisect(range(len(mesh.cells)), 2000, preserve_surface=True)):
        solver = AcousticDG(grid, beta)
        areas = np.bincount(solver.tags, solver.wall_area)
        np.testing.assert_allclose(areas, [6., 6., 15.])
        assert solver.wall.sum() == pytest.approx(areas @ beta)
        values = np.array([0.])
        fields = np.ones((solver.ndof, 1))
        filters = [(b, np.zeros(2), np.ones(2)) for b in beta]
        state = solver._dynamics((values, fields), filters)
        assert -state[1, 1] == pytest.approx(solver.c * (areas @ beta))


def test_repeated_wall_without_native_library(monkeypatch, capsys):
    from auralis.engine import native
    scene = make_shoebox((3., 2., 1.5))
    seed = [1., 1., .8]
    ref = cut_mesh(scene, .1, seed, 2000)
    scene.tri_verts = np.concatenate((scene.tri_verts, scene.tri_verts[:1]))
    scene.tri_mat = np.r_[scene.tri_mat, scene.tri_mat[0]]
    monkeypatch.setattr(native, "find_library", lambda: None)
    mesh = cut_mesh(scene, .1, seed, 2000)
    assert "NumPy ray casting" in capsys.readouterr().out
    np.testing.assert_array_equal(mesh.cells, ref.cells)
    np.testing.assert_allclose(mesh.points, ref.points, atol=1e-6)
    assert AcousticDG(mesh).volume.sum() == pytest.approx(AcousticDG(ref).volume.sum())


def test_blended_mass_and_adaptation():
    scene = make_shoebox((3., 2., 1.5))
    seed = [1., 1., .8]
    opts = DGOptions(.1, modes=6, cut_cells=True, project_walls=True, continuous=True,
                     blend_mass=True, volume_residual=True, max_cells=2400)
    solver, (k2, fields) = opts.solve(scene, 343., seed=seed)
    assert solver.mass.sum() == pytest.approx(solver.volume.sum())
    assert solver.mass.diagonal().min() > 0
    np.testing.assert_allclose(fields.T @ (solver.mass @ fields), np.eye(6), atol=1e-10)
    np.testing.assert_allclose(fields.T @ (solver.stiffness @ fields), np.diag(k2), atol=1e-9)
    with pytest.raises(ValueError, match="continuous"):
        DGOptions(.1, cut_cells=True, blend_mass=True).solve(scene, 343., seed=seed)


def test_nested_dissection_modes_and_loads():
    scene = make_shoebox((3., 2., 1.5))
    ports = [[1., 1., .8], [2., .8, 1.]]
    options = DGOptions(.1, cut_cells=True, modes=8, refinements=0, nested_dissection=True)
    model, got = options.solve(scene, 343., ports, seed=ports[0])
    order = model._dissection()
    np.testing.assert_array_equal(np.sort(order), np.arange(model.ndof))
    assert not np.array_equal(order, np.arange(model.ndof))
    np.testing.assert_array_equal(np.diff(order.reshape(-1, 4), axis=1), 1)
    ref = model.basis(8, ports)
    off = model.basis(8, ports, nested_dissection=False)
    for a, b in zip(ref, off):
        np.testing.assert_array_equal(a, b)
    np.testing.assert_allclose(got[0], ref[0], rtol=1e-8)
    expected = model.impulse(ports, ports, 8000, .1, ref)
    actual = model.impulse(ports, ports, 8000, .1, got)
    np.testing.assert_allclose(actual, expected, rtol=1e-7, atol=1e-9)
    for kwargs in ({"continuous": True}, {"cuda_modes": True}):
        with pytest.raises(ValueError, match="discontinuous CPU"):
            model.basis(8, nested_dissection=True, **kwargs)


def test_cuda_modes_disabled(monkeypatch):
    monkeypatch.setenv("AURALIS_GPU", "0")
    scene = make_shoebox((3., 2., 1.5))
    with pytest.raises(RuntimeError, match="enabled"):
        DGOptions(.1, cut_cells=True, cuda_modes=True).solve(scene, 343., seed=[1, 1, .8])


@pytest.mark.parametrize("continuous", [True, False])
def test_cuda_modal_pressure(continuous, monkeypatch):
    from auralis.engine.native import gpu_available
    if not gpu_available():
        pytest.skip("needs CUDA")
    pytest.importorskip("cupy")
    scene = make_shoebox((3., 2., 1.5))
    ports = [[1., 1., .8], [2., .8, 1.]]
    mesh = cut_mesh(scene, .1, ports[0], 2000, project_walls=True)
    model = AcousticDG(mesh, .02, blend_mass=continuous)
    cpu = model.basis(12, ports, continuous=continuous)
    gpu = model.basis(12, ports, continuous=continuous, cuda_modes=True)
    np.testing.assert_allclose(cpu[0], gpu[0], rtol=1e-8)
    ref = model.impulse(ports, ports, 8000, .1, cpu)
    # Force several batches and a partial final block.
    monkeypatch.setattr("auralis.engine.gpu_modal._BUFFER_BYTES", 8192)
    got = model.impulse(ports, ports, 8000, .1, gpu, cuda=True)
    np.testing.assert_allclose(got, ref, rtol=1e-7, atol=1e-9)
    wall = (.1, np.array([15., -80.]), np.array([300., 2000.]))
    filters = [wall] * scene.n_mats
    ref = model.impulse(ports, ports, 8000, .1, cpu, filters)
    got = model.impulse(ports, ports, 8000, .1, gpu, filters, cuda=True)
    np.testing.assert_allclose(got, ref, rtol=1e-7, atol=1e-9)


def test_continuous_ranking_matches_full_traces():
    mesh = cut_mesh(make_shoebox((3., 2., 1.5)), .1, [1., 1., .8], 2000)
    solver = AcousticDG(mesh)
    rng = np.random.default_rng(42)
    fields = rng.normal(size=(len(mesh.points), 67))[mesh.cells.ravel()]
    for k2 in (None, np.arange(67.)):
        ref = solver._ranking(fields, .5, k2)
        got = solver._ranking(fields, .5, k2, continuous=True)
        np.testing.assert_array_equal(got, ref)


def test_edge_layers_follow_box_corners():
    scene = make_shoebox((3., 2., 1.5))
    seed = [1., 1., .8]
    with pytest.raises(ValueError, match="edge_layers"):
        DGOptions(.1, edge_layers=True).solve(scene, 343., seed=seed)
    errors = []
    for h in (.5, .25):
        args = (scene, h**3 / 6, seed, 20000)
        regular = AcousticDG(cut_mesh(*args))
        fitted = AcousticDG(cut_mesh(*args, edge_layers=True))
        assert len(fitted.mesh.materials) == len(fitted.boundary_cells)
        assert fitted.volume.min() > 0
        assert fitted.volume.max() <= h**3 / 6 + 1e-12
        error = abs(fitted.volume.sum() - 9.)
        assert error < abs(regular.volume.sum() - 9.)
        errors.append(error)
    assert errors[1] < errors[0]


def test_thin_partition():
    from auralis.engine.geometry import add_box
    scene = add_box(make_shoebox((4, 3, 2)), (.02, 2.4, 2), (1.99, 0, 0), "concrete")
    seed = [1., 1., 1.]
    volume = .35**3 / 6
    base = cut_mesh(scene, volume, seed, 20000)
    mesh = cut_mesh(scene, volume, seed, 20000, split_walls=True)

    def spans(grid):
        x, y, _ = grid.points[grid.cells].transpose(2, 0, 1)
        return (x.min(axis=1) < 2) & (x.max(axis=1) > 2) & (y.max(axis=1) < 2.4)

    assert spans(base).any()
    assert not spans(mesh).any()
    model = AcousticDG(mesh)
    assert 3 in model.tags
    assert len(mesh.materials) == len(model.boundary_cells)
    assert model.volume.max() <= volume + 1e-12
    values, _ = model.basis(6, continuous=True)
    # Independent finite volume calculation in benchmarks/validation/mesh/partition_check.py.
    assert 343 * np.sqrt(values[1]) / (2 * np.pi) == pytest.approx(21.56, rel=.1)
    with pytest.raises(CellLimitError):
        cut_mesh(scene, volume, seed, len(base.cells), split_walls=True)
    with pytest.raises(ValueError, match="split_walls"):
        DGOptions(volume, split_walls=True).solve(scene, 343., seed=seed)


def test_no_partition_keeps_cut_mesh_exact():
    args = (make_shoebox((3., 2., 1.5)), .1, [1., 1., .8], 2000)
    ref = cut_mesh(*args, project_walls=True)
    result = cut_mesh(*args, project_walls=True, split_walls=True)
    np.testing.assert_array_equal(result.cells, ref.cells)
    np.testing.assert_array_equal(result.points, ref.points)
    np.testing.assert_equal(result.patches, ref.patches)
    assert result.materials == ref.materials


@pytest.mark.parametrize("blend", [False, True])
def test_midpoint_residual_against_refined_matrices(blend):
    mesh = cut_mesh(make_shoebox((3, 2, 1.5)), .1, [1, 1, .8], 2000)
    solver = AcousticDG(mesh, blend_mass=blend)
    values, fields = solver.basis(6, continuous=True)
    lam = values[1:]
    edges, scores = solver.edge_scores(fields[:, 1:], lam)
    # Evaluate the energy of the interpolant and the midpoint hat on the actual children.
    refined = solver.refine_edges(fields[:, 1:], lam, len(mesh.cells) + 10, fraction=1e-10)
    assert len(refined.points) == len(mesh.points) + 1
    model = AcousticDG(refined, blend_mass=blend)
    mids = mesh.points[edges].mean(axis=1)
    i = np.argmin(np.linalg.norm(mids - refined.points[-1], axis=1))
    _, idx = np.unique(mesh.cells.ravel(), return_index=True)
    nodes = fields[idx, 1:]
    u = np.vstack((nodes, nodes[edges[i]].mean(axis=0)))[refined.cells.ravel()]
    hat = (refined.cells.ravel() == len(mesh.points)).astype(float)
    residual = model.stiffness @ u - (model.mass @ u) * lam
    pivot = hat @ (model.stiffness @ hat) - lam * (hat @ (model.mass @ hat))
    energy = (u * residual).sum(axis=0) - (hat @ residual)**2 / pivot
    np.testing.assert_allclose(scores[i], -np.sum(energy / lam), atol=1e-10)


def test_refine_edges_options():
    scene = make_shoebox((3, 2, 1.5))
    settings = dict(cut_cells=True, edge_residual=True, modes=6, max_cells=2400)
    with pytest.raises(ValueError, match="continuous"):
        DGOptions(.1, **settings).solve(scene, 343.)
    with pytest.raises(ValueError, match="volume_residual"):
        DGOptions(.1, continuous=True, volume_residual=True, **settings).solve(scene, 343.)
    opts = DGOptions(.1, continuous=True, project_walls=True, **settings)
    solver, (values, _) = opts.solve(scene, 343., seed=[1., 1., .8])
    base = cut_mesh(scene, .1, [1., 1., .8], 2400, project_walls=True)
    assert len(base.cells) < len(solver.volume) <= 2400
    assert solver.mesh.materials == base.materials
    np.testing.assert_equal(solver.mesh.patches, base.patches)
    assert 0 < values[1] and np.all(np.diff(values) > 0)


def test_crease_limits():
    scene = make_shoebox((3., 2., 1.5))
    seed = [1., 1., .8]
    with pytest.raises(ValueError, match="crease_passes"):
        DGOptions(.1, crease_passes=1).solve(scene, 343., seed=seed)
    for n in (-1, 4, 1.5, True):
        with pytest.raises(ValueError, match="crease_passes"):
            cut_mesh(scene, .1, seed, 2000, crease_passes=n)
    base = cut_mesh(scene, .1, seed, 2000)
    with pytest.raises(CellLimitError):
        cut_mesh(scene, .1, seed, len(base.cells), crease_passes=2)


def test_crease_volume_and_conformity():
    scene = make_shoebox((3., 2., 1.5))
    seed = [1., 1., .8]
    h = .35
    volume = h**3 / 6
    base = AcousticDG(cut_mesh(scene, volume, seed, 10000))
    opts = DGOptions(volume, cut_cells=True, crease_passes=2, modes=5, refinements=0,
                     continuous=True, project_walls=True, max_cells=10000)
    model, (values, _) = opts.solve(scene, 343., seed=seed)
    assert 0 < values[1] and np.all(np.diff(values) > 0)
    assert len(base.volume) < len(model.volume) < 8 * len(base.volume)
    assert 0 < model.volume.min() <= model.volume.max() <= volume + 1e-12
    assert abs(model.volume.sum() - 9.) < abs(base.volume.sum() - 9.)
    assert len(model.mesh.materials) == len(model.boundary_cells)
    np.testing.assert_allclose(model.stiffness @ np.ones(model.ndof), 0., atol=1e-10)


def test_crease_with_partition_and_reversed_winding():
    from auralis.engine.geometry import add_box
    scene = add_box(make_shoebox((4, 3, 2)), (.02, 2.4, 2), (1.99, 0, 0), "concrete")
    args = (scene, .35**3 / 6, [1., 1., 1.], 20000)
    mesh = cut_mesh(*args, crease_passes=2, split_walls=True)
    x, y, _ = mesh.points[mesh.cells].transpose(2, 0, 1)
    assert not ((x.min(axis=1) < 2) & (x.max(axis=1) > 2) & (y.max(axis=1) < 2.4)).any()
    assert len(mesh.materials) == len(AcousticDG(mesh).boundary_cells)
    scene.tri_verts[::2] = scene.tri_verts[::2, ::-1].copy()
    other = cut_mesh(*args, crease_passes=2, split_walls=True)
    np.testing.assert_array_equal(other.cells, mesh.cells)
    np.testing.assert_allclose(other.points, mesh.points, atol=1e-6)


def test_projection_requires_cut_walls():
    scene = make_shoebox((3., 2., 1.5))
    with pytest.raises(ValueError, match="project_walls"):
        DGOptions(.1, cut_cells=True, match_wall_planes=True).solve(scene, 343.)
    with pytest.raises(ValueError, match="project_walls"):
        cut_mesh(scene, .1, [1., 1., .8], 2000, match_wall_planes=True)


def test_matching_plane_does_not_count_missing_hits():
    from auralis.engine.dg_cut import _plane_faces
    scene = make_shoebox((3., 2., 1.5))
    # One face has only one known vertex. The second straddles a triangle seam.
    scene.tri_verts[-1] = scene.tri_verts[-1, ::-1].copy()
    faces = np.arange(6).reshape(2, 3)
    hits = np.array([-1, -1, 11, 10, 11, -1])
    planes, trees = _plane_faces(scene, faces, hits, np.zeros((2, 3)))
    assert planes[10] == planes[11]
    assert set(trees) == {planes[10]}
    np.testing.assert_array_equal(trees[planes[10]][0], [1])


def test_partition_wall_loss_stays_on_the_treated_side(capsys):
    from auralis.engine.geometry import add_box
    scene = add_box(make_shoebox((4, 3, 2)), (.02, 2.4, 2), (1.99, 0, 0), "concrete")
    # Only the left side of the partition has unit admittance.
    x = scene.tri_verts[-12:, :, 0]
    scene.tri_mat[-12:] = np.where((x == x.min()).all(axis=1), 3, 2)
    args = (scene, .35**3 / 6, [1., 1., 1.], 20000)
    models = []
    for match in (False, True):
        mesh = cut_mesh(*args, split_walls=True, project_walls=True, match_wall_planes=match)
        models.append(AcousticDG(mesh, np.array([0., 0., 0., 1.])))
    assert "without matching wall planes" in capsys.readouterr().out
    a, b = models
    np.testing.assert_array_equal(a.mesh.cells, b.mesh.cells)
    np.testing.assert_array_equal(a.mesh.points, b.mesh.points)
    np.testing.assert_allclose(np.bincount(a.tags, a.wall_area), np.bincount(b.tags, b.wall_area))
    x, y, _ = mesh.points[mesh.cells.ravel()].T
    # Pressure falls to zero at the end of the wall and vanishes in the opening.
    p = np.column_stack((x < 2, x > 2)) * np.maximum(0, 1 - y[:, None] / 2.4)
    baseline = p.T @ (a.wall @ p)
    loss = p.T @ (b.wall @ p)
    assert baseline[1, 1] > .1
    assert b.wall.sum() == pytest.approx(4.8)
    assert loss[0, 0] == pytest.approx(4.8 / 3, rel=.02)
    assert loss[1, 1] < .001

"""Check frequency-balanced marking for continuous volume refinement."""
import numpy as np
import pytest

from auralis.engine.dg import AcousticDG, DGOptions
from auralis.engine.dg_cut import cut_mesh
from auralis.engine.geometry import make_shoebox


def test_band_energy_is_invariant_to_rotations_across_blocks():
    scene = make_shoebox((3., 2., 1.5))
    mesh = cut_mesh(scene, .1, [1., 1., .8], 2400)
    solver = AcousticDG(mesh, blend_mass=True)
    rng = np.random.default_rng(42)
    fields = rng.normal(size=(len(mesh.points), 36))[mesh.cells]
    hz = np.r_[np.linspace(40.1, 43.9, 34), 44.1, 47.8]
    k2 = (hz * 2 * np.pi / solver.c)**2
    before = solver._band_scores(fields, k2, 4.)
    transformed = fields.copy()
    transformed[:, :, :34] = fields[:, :, :34] @ np.linalg.qr(rng.normal(size=(34, 34)))[0]
    transformed[:, :, 34:] *= -5.
    after = solver._band_scores(transformed, k2, 4.)
    np.testing.assert_allclose(before, after, rtol=1e-12)
    assert before.sum() == pytest.approx(2)
    expected = np.zeros(len(mesh.cells))
    for part in (slice(34), slice(34, 36)):
        values = np.full_like(k2[part], k2[part].mean())
        score = solver._scores(fields[:, :, part], values, continuous=True)
        expected += score / score.sum()
    np.testing.assert_allclose(before, expected, rtol=1e-12)
    with pytest.raises(ValueError, match="sorted"):
        solver._band_scores(fields, k2[::-1], 4.)


def test_band_options_and_fixed_surface():
    scene = make_shoebox((3., 2., 1.5))
    seed = [1., 1., .8]
    options = dict(cut_cells=True, continuous=True, modes=8, volume_residual=True,
                   max_cells=2400, project_walls=True)
    for width in (-1, 0, np.inf, np.nan, True, "4"):
        with pytest.raises(ValueError, match="residual_band_hz"):
            DGOptions(.1, **options, residual_band_hz=width).solve(scene, 343., seed=seed)
    for key in ("volume_residual", "cut_cells", "continuous", "refinements"):
        with pytest.raises(ValueError, match="residual_band_hz"):
            DGOptions(.1, **{**options, key: 0}, residual_band_hz=4.).solve(scene, 343.)
    initial = cut_mesh(scene, .1, seed, 2400, project_walls=True)
    base = AcousticDG(initial)
    values, fields = base.basis(8, continuous=True)
    ranking = base._ranking(fields[:, 1:], .5, values[1:], continuous=True)
    legacy = initial.bisect(ranking, 2400, preserve_surface=True)
    default, _ = DGOptions(.1, **options).solve(scene, 343., seed=seed)
    np.testing.assert_array_equal(default.mesh.points, legacy.points)
    np.testing.assert_array_equal(default.mesh.cells, legacy.cells)
    solver, _ = DGOptions(.1, **options, residual_band_hz=4.).solve(scene, 343., seed=seed)
    assert len(initial.cells) < len(solver.volume) <= 2400
    assert solver.mesh.materials == initial.materials
    np.testing.assert_equal(solver.mesh.patches, initial.patches)
    np.testing.assert_allclose(solver.volume.sum(), base.volume.sum(), rtol=1e-12)

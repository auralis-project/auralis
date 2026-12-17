# Modal discontinuous Galerkin solver

The modal solver predicts low frequency resonances on a tetrahedral mesh. The example
starts with a small box so you can compare its modes with known frequencies.

<details class="report">
<summary>Settings, tests and results</summary>

The default DG mesher uses TetGen through MeshPy. Install it separately
with `python -m pip install meshpy`. Check the terms of both packages before
distributing an installation.

```python
import auralis
from auralis.engine.wave.dg import DGOptions

room = auralis.Room.shoebox((3, 2, 1.5), materials={
    "walls": "plaster", "floor": "parquet", "ceiling": "acoustic_tile"})
sim = auralis.Simulation(room, [auralis.Source((.5, 1, .8))],
                         [auralis.Receiver((2.3, .6, .9))],
                         engine={"fdtd_fcross": 90})
result = sim.run(dg=DGOptions(max_volume=.2, modes=12, refinements=1))
```

The wave band uses linear pressure fields on tetrahedra with four unknowns
per cell. A symmetric interior penalty couples the two traces on each face.
The mesher uses a local frame and retains material labels. It accepts a closed
shell with convex internal obstacles. It splits edges at collinear fan vertices
and checks the exterior area. Check imported geometry for self-intersections
before meshing. Coordinates from single precision scenes are rounded to a
micrometre in the local frame. With explicit surface subdivision the spacing
is a binary fraction of a metre (2 to the power of -21) so that repeated
midpoint operations preserve coplanarity.

The initial volume target is in cubic metres. Each pass marks cells that
together account for `fraction` of the summed pressure and normal derivative
jump indicator across the retained nonconstant modes. The default is half.
Set `volume_residual=True` to include the strong Helmholtz residual within
each linear tetrahedron and the normal gradient at rigid boundary faces.
This variant scales interface flux jumps by the harmonic mean of the two
normal heights. It avoids giving large weight to wide faces on thin cells.
Marked cells request one eighth of their volume. Conformity and element
quality can cause refinement elsewhere. `preserve_surface=True` prevents
the volume mesher from splitting wall triangles, so volume targets can be
missed near long triangles. Set `surface_edge` in metres to subdivide long
surface edges before generating tetrahedra. Both incident faces use the
same midpoint and each child triangle inherits its parent material.
The default limit of 30,000 cells applies before matrix assembly. If a
refinement exceeds it, the solver warns and bisects edges instead. It also
uses bisection when the remesher changes the volume, creates degenerate
cells or fails to increase the cell count. Each
selected edge splits all its incident tetrahedra at the same midpoint.
The solver tries long edges first and skips intersecting groups of cells
within a pass. If no conforming split fits, the solver raises an error. Sparse
factorization can require substantial memory even below the limit.

The reduced system retains the constant mode and the full wall damping
matrix. The wall model uses real admittance from the 125 Hz random incidence
absorption coefficient throughout the wave band. With
`dispersive_walls=True` the solver uses a passive two-pole fit to the material
data instead. Each pole adds internal states on the modal combinations
visible to that material. The matrix exponential advances pressure, velocity
and these states together. Point sources support a monopole and the same
frequency-dependent first-order pattern as FDTD. A dipole uses two additional
loads at the FDTD probe spacing. Both must lie in the air volume. Vibrating
surfaces, exterior radiation and transmission through walls are unsupported.
Set an explicit crossover and retain enough modes to reach 1.5 times that
frequency. Meeting this minimum does not guarantee accurate results.
The optional `residual_modes=True` augments the basis with the pressure
responses to the source and receiver loads in a shifted static solve.
The same reduced propagator handles all sources and probes in a group.

## Geometry and convergence

Run `python -m benchmarks.validation.mesh.dg_check` for the first four nonzero Neumann frequencies
of a rigid 3 by 2 by 1.5 m box. Both 0 and 31 degree orientations give the
following mean absolute relative errors with MeshPy 2026.1.1.

| Mesh | Tetrahedra | Frequency error |
|---|---:|---:|
| Initial | 666 | 1.804% |
| One adaptive pass | 8,397 | 0.409% |
| One uniform pass | 24,154 | 0.203% |

Uniform refinement gives a smaller error at a higher cost. This comparison
does not determine which method is better at equal error.

Run `python -m benchmarks.validation.mesh.wedge_check` for the six lowest nonzero modes of a
right triangular prism. The exact reference follows from reflection across
the diagonal of a square. The FDTD calculation uses the eigenvalues of the
rigid time step, including the time discretization. The frame variant also
changes the wall stencil and conformal correction. The fine grid halves the
spacing. Each FDTD air cell has one pressure unknown.

| Method | Pressure unknowns | Error at 0 degrees | Error at 17 degrees |
|---|---:|---:|---:|
| FDTD | 2,940 / 3,010 | 17.020% | 17.453% |
| FDTD with wall frame | 2,940 | 1.192% | 1.192% |
| Fine FDTD with wall frame | 29,700 | 1.184% | 1.184% |
| DG | 18,648 | 2.100% | 2.100% |
| Adaptive DG, six passes with a cell limit | 29,700 | 0.904% | 0.904% |
| Adaptive DG, one unrestricted pass | 95,128 | 0.463% | 0.463% |

The six passes use the fine FDTD pressure count as a cap. Each pass
recomputes the modes and marks cells again after local edge bisection.
At equal pressure counts the relative frequency error falls by 24%
compared with fine FDTD on this prism. Matrix storage and computational
cost differ between the methods. This test covers a single rigid shape.

## CR2 low frequency check

Run `python -m benchmarks.validation.mesh.dg_room_check` with MeshPy and the CR2 reference run.
All ten pairs use a 100 Hz crossover and monopoles in the wave band.
The 125 Hz octave straddles the crossover, so it tests the hybrid result.
The DG mesh uses a 0.25 cubic metre target with fixed surface triangles
and 121 modes. The subdivided cases first limit wall edges to 0.8575 m,
a quarter wavelength at 100 Hz for 343 m/s, and request the corresponding
regular tetrahedron volume. The table gives absolute errors averaged
over positions. FDTD rows specify grid points per wavelength at 150 Hz.
The results to seven decimal places are in `benchmarks/validation/mesh/data/dg_cr2.csv`.

With `--sofa` and the CR2 dodecahedron SOFA file the script also compares
the wave response before crossover to the measured microphone spectrum.
It removes each spectrum's mean level from 40 to 100 Hz and averages
absolute differences over all 61 integer frequencies and ten positions.

| Wave band | Cells | T30 (s) | EDT (s) | C50 (dB) | Ts (ms) | Spectrum (dB) |
|---|---:|---:|---:|---:|---:|---:|
| FDTD 9 | 6,405 | .1704 | .1897 | 2.659 | 10.46 | 6.93 |
| FDTD 22.5 | 124,167 | .1782 | .2155 | 3.264 | 11.03 | 5.14 |
| FDTD 27 | 219,869 | .1769 | .2218 | 3.272 | 11.36 | 4.68 |
| DG | 1,349 | .1807 | .2187 | 3.192 | 11.09 | 8.78 |
| Adaptive DG | 1,559 | .1777 | .2194 | 3.125 | 10.68 | 9.11 |
| Adaptive DG with residual modes | 1,559 | .1777 | .2194 | 3.127 | 10.71 | 9.13 |
| Same with dispersive walls | 1,559 | .1811 | .2163 | 3.186 | 11.14 | 8.36 |
| Subdivided DG | 19,471 | .1854 | .2135 | 3.061 | 11.54 | 4.04 |
| Subdivided adaptive DG | 19,528 | .1856 | .2135 | 3.062 | 11.54 | 4.05 |
| Same with volume residual | 22,060 | .1765 | .2184 | 3.041 | 11.21 | 3.87 |

The subdivided mesh improves the relative low frequency spectrum over
both fine FDTD grids, with 77,884 pressure unknowns before adaptation.
The coarse FDTD grid has smaller errors on all four hybrid metrics.
The face indicator concentrated the refinement on just 57 tetrahedra.
Including the volume residual split 2,589 tetrahedra and reduced the
spectral error by another 0.18 dB compared with that pass. The wall
models differ and the spectral test does not measure absolute level.

</details>

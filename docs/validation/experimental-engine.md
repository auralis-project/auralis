# Experimental wave and rendering options

All options on this page are off by default. The experiments use fixed inputs.
The BRAS fitted estimates already incorporate reverberation measurements.
They are useful for comparing solvers but cannot establish blind prediction accuracy.

## Modal discontinuous Galerkin solver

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

### Geometry and convergence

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

### CR2 low frequency check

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

## Cut tetrahedra for imported rooms

CR3 and CR4 fail the closed manifold check. Set `cut_cells=True` to
approximate the connected interior without MeshPy. For example, the CR3
run below uses the BRAS dodecahedron manifest from the repository root.

```python
import auralis
from auralis.engine.wave.dg import DGOptions

sim = auralis.Simulation.from_manifest(
    "BRAS/CR3/cr3_dodecahedron_fitted31_dir_omni.json",
    engine={"fdtd_fcross": 60, "fdtd_source_directivity": False})
options = DGOptions(max_volume=1.5**3 / 6, modes=360, refinements=0,
                    cut_cells=True, project_walls=True)
result = sim.run(dg=options)
```

The first source seeds a flood fill. For a direct call to `DGOptions.solve`,
supply `seed=(x, y, z)` in metres. The lattice spacing is at most
`(6 * max_volume)**(1/3)`. The flood grid uses a tenth of the shortest
lattice step. A flood that reaches the outside stops the solve.
Each tetrahedral edge between an air and a solid sample is cut at the
first wall. The solver reports missed intersections replaced by voxel
hits, cuts limited to 5–95% of the edge and isolated samples it drops.
Refinement bisects interior edges and keeps the clipped surface fixed.
To resolve more wall detail, decrease `max_volume`. The `surface_edge`
option only applies to the TetGen path.

By default, the three edge hits vote on the material of each cut face.
With `project_walls=True`, small patches of the input triangles contribute
their area and material to the nearest cut face by centroid. A patch must
lie within 2.5 fine steps of an interior air cell and within 1.5 lattice
steps of a cut face. This changes boundary damping only. Thin partitions
can still disappear and overlapping input triangles can count twice.

Run `python -m benchmarks.validation.mesh.dg_cut_check --modes 8` to check the geometry,
probe positions and first eight nonzero rigid modes at two resolutions.
The areas below are in square metres. The input includes hidden surfaces.

| Room | Step limit (m) | Tetrahedra | Volume (m³) | Input | Cut | Projected |
|---|---:|---:|---:|---:|---:|---:|
| CR2 | .55 | 13,219 | 142.85 | 201.56 | 179.47 | 198.11 |
| CR3 | 1.5 | 15,625 | 3193.03 | 2763.03 | 1673.24 | 2601.25 |
| CR4 | 2 | 15,987 | 7995.19 | 5851.33 | 3559.27 | 5383.25 |

On the rigid triangular prism, `python -m benchmarks.validation.mesh.wedge_check --cut` gives
the following mean absolute relative errors for the first six modes.
Halving the step improves both orientations. Rotating the prism changes
the lattice cuts, especially at the sharp corners.

| Step limit (m) | Original | Rotated 17° |
|---|---:|---:|
| .500 | 7.16% | 10.93% |
| .375 | 5.54% | 3.23% |
| .250 | 2.42% | 1.92% |

For the acoustic comparison, supply the dodecahedron RIR file.

```bash
python -m benchmarks.validation.mesh.dg_room_check --cut --room CR3 --sofa PATH
```

Repeat with `--project` for projected walls and with `--fdtd-only --ppw 27`
for fine FDTD. Use CR2 or CR4 in place of CR3 for the other rooms.
The three DG runs use 42, 360 and 820 modes respectively, without
refinement. The crossover is 60 Hz. The error is the mean absolute
difference in relative wave level at integer frequencies from 40 to
60 Hz over ten pairs per room. Each spectrum has its own mean removed.
The 100 Hz experiment above covers a different frequency range.

| Room | FDTD 9 ppw | FDTD 27 ppw | Cut DG | Cut DG with projected walls |
|---|---:|---:|---:|---:|
| CR2 | 9.40 dB | 4.21 dB | 3.01 dB | 2.94 dB |
| CR3 | 6.09 dB | 5.45 dB | 6.31 dB | 6.15 dB |
| CR4 | 5.90 dB | 5.90 dB | 6.50 dB | 6.36 dB |

Projecting the walls reduces the error in all three rooms. Fine FDTD
still gives smaller errors in the two larger rooms. On CR4, computing
the wave band took about 320 s for projected DG on CPU and 8 s for fine
FDTD on a GB200. These single runs shared the node with other jobs.
The crossover is below the 125 Hz octave. The hybrid T30, EDT, C50 and
centre time change very little there. See `benchmarks/validation/mesh/data/dg_cut.csv` for
the mean absolute errors.

## Continuous elements and CUDA modes

Set `continuous=True` in `DGOptions` to share pressure at every vertex.
This selects continuous linear finite elements. Interior pressure jumps
vanish. The solver expands the modes back onto the tetrahedra for wall
losses, point probes and refinement. The result statistics use
`fdtd_engine=4` for continuous elements and 3 for discontinuous ones.

With continuous cut cells, `blend_mass=True` mixes 30% of the consistent
mass matrix with 70% of its diagonal row sums. On the regular six-tetrahedron
lattice, the leading direction-averaged relative errors for stiffness and
consistent mass are −(kh)²/20 and −(kh)²/6. Here k is the wavenumber and h
the grid step. The ratio 6/20 cancels that term in the eigenvalue.
The argument assumes equal grid steps and does not cover cut or bisected
cells. On the prism at 0.25 m, blending reduces the first six modes' mean
error from 2.65% to 1.83% at 0° and from 2.17% to 1.28% at 17°.

The following runs use the same ten pairs per room and 40 to 60 Hz
comparison as above. The step is 75% of the original limit except in the
last column, which uses 50%. All use projected walls. One adaptive pass
uses the blended mass and the volume residual on the 75% grid.

| Room | Modes | Consistent | Blended | One adaptive pass | Blended at 50% |
|---|---:|---:|---:|---:|---:|
| CR2 | 42 | 2.54 dB | 2.42 dB | 2.39 dB | 2.52 dB |
| CR3 | 400 | 5.75 dB | 6.14 dB | 6.22 dB | 6.34 dB |
| CR4 | 1100 | 6.52 dB | 5.68 dB | 5.89 dB | 5.38 dB |

Blending increases the error on CR3. Adaptation increases the error on
both larger rooms. It reduces a numerical residual on a fixed boundary
approximation, which can still miss partitions. See `benchmarks/validation/mesh/data/modal_rooms.csv`
for cell counts and hybrid errors. The mode counts cover at least 90 Hz
with both mass matrices. Use the count from the table for each room.

```bash
python -m benchmarks.validation.mesh.dg_room_check --cut --room CR4 --sofa PATH --project --continuous \
    --scale .75 --modes 1100 --blend-mass --cuda-modes
```

Remove `--blend-mass` for consistent mass. Add `--refine` for one pass
or replace `.75` with `.5` for the finer lattice. Adding `--wall-filters`
to the command above uses the two-pole wall model on the 75% grid.
The errors are 5.09, 5.89 and 6.45 dB for CR2, CR3 and CR4.
Only CR3 improves over the constant wall admittances.

Use `cuda_modes=True` with CuPy to solve the dense generalized eigenproblem
and propagate all source and receiver states on one GPU. CPU mode extraction
uses sparse shift and invert. The GPU computes the full eigensystem and
retains the requested modes. The memory check allows ten dense double
precision matrices, or 80 times the squared number of unknowns in bytes.
For DG there are four unknowns per cell, so large DG runs may require the
CPU. An unavailable device or insufficient memory raises an error.

Run `python -m benchmarks.performance.modal_check CR4` to compare all 30 pressure traces
before the crossover. Each timing includes meshing, modal analysis and
wave rendering. The CPU uses one BLAS thread. The CUDA run follows it
in the same process on a GB200. Results agree to numerical precision.
The last column reports the largest L2 error divided by the corresponding
CPU trace norm.

| Room | CPU (s) | CUDA (s) | Maximum relative error |
|---|---:|---:|---:|
| CR2 | 2.61 / 3.08 | 2.88 / 3.11 | 1.10e-10 |
| CR3 | 14.13 / 18.21 | 4.26 / 4.87 | 4.59e-11 |
| CR4 | 100.31 / 101.96 | 5.44 / 5.23 | 1.15e-10 |

Both runs shared a node with other jobs and excluded ray tracing and
high frequency synthesis. Small modal bases can be faster on the CPU.

### Memory during continuous mode assembly

The continuous solve assembles matrices on the shared vertices. It now
builds the larger discontinuous mass and penalty matrices only on first
access. The DG solve still uses both. Wall integration and local mass
blocks remain available to both solvers.

Run `python -m benchmarks.performance.modal_setup` on Linux. Use a fresh process for
each repeat, one BLAS thread and one OpenMP thread. Add `--eager` to
force construction of the two matrices before the continuous solve.
This control uses the current code and can release face temporaries
earlier than the original implementation.

The CR2 mesh has 79,085 tetrahedra at a target step of 0.275 m. Each
row gives medians over three CPU runs on the same Arm node. Setup
includes assembly and 42 modes. Timings exclude mesh generation.
Peak resident memory covers the whole process through synthesis of
100 ms for two sources and five receivers at 8 kHz.

| Assembly | Assembly (s) | Setup (s) | Peak (MiB) |
|---|---:|---:|---:|
| Original | 0.669 | 3.091 | 972.0 |
| Forced with current code | 0.645 | 3.071 | 898.0 |
| Deferred | 0.343 | 2.770 | 565.6 |

All nine runs gave the same SHA-256 digest of the eigenvalues, pressure
fields and impulse responses. This check uses a constant wall admittance
of 0.02 and blended mass. It measures setup cost and numerical equality.
It does not measure agreement with CR2 recordings.

## Source and receiver batches on tetrahedral meshes

Pressure interpolation stores only the nonzero weights for each source
and receiver. The first call caches padded cell bounds, six doubles per
cell. Below 32 points each point scans the bounds of all cells. Only candidate
cells need a barycentric test. The test averages traces on shared faces
in the original cell order. Continuous residual modes accumulate these
weights directly at the mesh nodes. The static solve still needs a dense
right-hand side per distinct point.

The first two tables record the original comparison of dense and sparse
scans before the addition of the slab index below. Run the following
checks on one CPU thread. The times below are medians
of three repetitions after a warm-up on an Arm Neoverse V2 CPU. The cold column
includes rebuilding the bounds on each repetition. All comparisons
check the sparse indices, row offsets and weights byte for byte.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 AURALIS_GPU=0
for room in CR2 CR3 CR4
do
    python -m benchmarks.validation.mesh.dg_ports "$room" "$room.csv"
done
python -m benchmarks.validation.mesh.dg_port_wave short.csv
python -m benchmarks.validation.mesh.dg_port_wave full.csv --full-rate
```

The first seven points are the room sources and microphones. Larger
batches add points sampled uniformly by mesh volume with a fixed seed.
The cut meshes use closer outer layers and split wall crossings.
The table gives interpolation times in milliseconds. The last column
gives the size of the old dense temporary in decimal MB. This size
does not measure peak resident memory.

| Room | Points | Dense (ms) | Cold (ms) | Warm (ms) | Dense MB |
| --- | ---: | ---: | ---: | ---: | ---: |
| CR2 | 7 | 9.16 | 3.17 | .48 | 6.4 |
| CR3 | 7 | 13.57 | 4.51 | .63 | 9.7 |
| CR4 | 7 | 11.38 | 3.84 | .56 | 8.3 |
| CR2 | 512 | 650 | 34.7 | 32.3 | 471 |
| CR3 | 512 | 969 | 46.2 | 42.4 | 713 |
| CR4 | 512 | 823 | 41.2 | 38.6 | 604 |

### Pressure response cost

The second check starts with the prepared CR2 mesh of 28,759 cells.
Each timed call assembles the operators, solves for 42 continuous modes
with blended mass, optionally adds static residual modes and computes
all filtered pressure samples. Mesh generation, ray tracing and binaural
rendering are outside the timing. The short run covers 100 ms at 8 kHz.
The longer run covers one second at 48 kHz. Times are in seconds.

| Rate | Sources | Receivers | Residual modes | Dense | Sparse |
| --- | ---: | ---: | --- | ---: | ---: |
| 8 kHz | 2 | 5 | Off | .728 | .717 |
| 8 kHz | 2 | 5 | On | .765 | .744 |
| 8 kHz | 8 | 56 | On | 1.123 | .912 |
| 8 kHz | 8 | 504 | Off | 1.420 | .785 |
| 48 kHz | 2 | 5 | Off | .749 | .741 |
| 48 kHz | 2 | 5 | On | .786 | .747 |
| 48 kHz | 8 | 56 | On | 1.793 | 1.587 |
| 48 kHz | 2 | 254 | Off | 1.640 | 1.312 |

Pressure samples match bit for bit in all eight runs. The large gains
in interpolation matter most when there are many probes. With just
two sources and five receivers, small timing differences can be noise.
See `benchmarks/validation/mesh/data/dg_ports.csv` and `benchmarks/validation/mesh/data/dg_port_wave.csv`.

A separate CUDA comparison uses the baseline of the partition tip
room check, including projected wall areas and plane matching.
The low bands match byte for byte before and after the change on
all 30 source and microphone pairs in CR2, CR3 and CR4.

### Packed bounds for microphone arrays

At 32 points or more, the solver builds a reusable index of 16 slabs
along each coordinate axis. A bit records each cell whose padded bounds
touch a slab. Intersecting three masks gives candidate cells for a point.
The solver checks the original bounds and barycentric weights in cell
order. It divides large batches into blocks and splits dense candidate
sets before unpacking them. A single point with many candidates can
still use a direct scan.

The table gives median times in milliseconds for 512 points over seven
repetitions on one Arm Neoverse V2 CPU thread. Cold times include building
the cell bounds and any index. Warm times reuse both. The last column
counts extra array bytes for slab masks and slab boundaries.

| Room | Scan cold | Indexed cold | Scan warm | Indexed warm | Extra bytes |
|---|---:|---:|---:|---:|---:|
| CR2 | 34.98 | 7.73 | 32.48 | 4.06 | 172,968 |
| CR3 | 46.25 | 11.50 | 41.93 | 6.29 | 261,384 |
| CR4 | 40.00 | 9.97 | 39.88 | 5.88 | 221,736 |

The pressure check repeats the CR2 experiment above with the sparse
scan as reference. The large array extends the 504 receivers to 4096
with another volume-weighted sample. Each call includes assembly,
the 42-mode solve and filtered pressure output. It excludes meshing,
ray tracing and binaural rendering. The table gives median seconds for
eight sources at 8 kHz over 100 ms without residual modes. Each variant
runs three times after warm-up. CUDA runs use one B200 each.

| Receivers | CPU scan | CPU indexed | CUDA scan | CUDA indexed |
|---|---:|---:|---:|---:|
| 504 | 0.714 | 0.687 | 0.704 | 0.670 |
| 4096 | 1.313 | 1.094 | 1.185 | 0.962 |

All 18 pressure comparisons match byte for byte within each backend.
On the shared node small differences can be noise. With two sources
and 254 receivers at 48 kHz, CUDA time changes from 0.912 to 0.905 s.
See `benchmarks/validation/mesh/data/dg_slabs.csv` and `benchmarks/validation/mesh/data/dg_slab_wave.csv` for all
sizes. To repeat the checks, use separate output paths for CPU and CUDA.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for room in CR2 CR3 CR4
do
    AURALIS_GPU=0 python -m benchmarks.validation.mesh.dg_slabs "$room" "$room.csv"
done
for device in cpu gpu
do
    opts=()
    if [ "$device" = gpu ]
    then
        unset AURALIS_GPU
        opts=(--cuda)
    else
        export AURALIS_GPU=0
    fi
    python -m benchmarks.validation.mesh.dg_port_wave "$device.csv" --scan "${opts[@]}"
    python -m benchmarks.validation.mesh.dg_port_wave "${device}48.csv" --scan --full-rate "${opts[@]}"
    python -m benchmarks.validation.mesh.dg_port_wave "${device}array.csv" --scan --array "${opts[@]}"
done
```

## Complex binaural covariance

Set `hrtf_covariance=True` in the engine options with a measured HRTF,
binaural output and `late_anisotropy=True`. Leave `hrtf_late_power` and
`hrtf_spectral_coherence` off. The renderer integrates measured ear powers
and complex cross spectra over 144 solid angle sectors. It weights sectors
by the directional distribution from the ray moments, clipping negative
densities and normalizing the remaining power. The Hermitian matrix square
root colors two independent noise signals. Overlapping sine windows sum to
unit power. Energy matches the echogram in expectation. This replaces the
usual noise energy matching and diffuse head filter for the stochastic field.
It can affect early bins as well as late reverberation.

Mean absolute errors against measured BRAS binaural responses follow.
Each entry compares the default with covariance rendering.

| Room | Early IACC | Late IACC | Full ILD (dB) |
|---|---:|---:|---:|
| CR2 | .1041 / .1162 | .0433 / .0350 | 1.017 / 1.067 |
| CR3 | .1211 / .1390 | .0609 / .0444 | 1.399 / 1.447 |
| CR4 | .0591 / .0690 | .1523 / .1425 | 1.129 / 1.090 |

Late interaural correlation improves in all three rooms. Early correlation
gets worse in all three. No listening test has established a preference.
Run `python -m benchmarks.validation.rendering.spatial_check CR2 out_cr2_cov --covariance` and repeat
without the flag in a fresh directory. For CR3 and CR4 also supply
`--scenes` with the BRAS scene descriptions folder.

Use `hrtf_covariance_mixed=True` instead to retain the standard noise
until the estimated reflection density reaches one arrival per sample.
For a rectangular room the shell at time `t` gives an expected count of
`4 pi c^3 t^2 / (V fs)`. The engine approximates the volume by 85% of
the bounding box volume. Independent tails crossfade at constant expected
power from one to two arrivals per sample. This heuristic depends on sample
rate and can delay the transition substantially in large rooms. It computes
both tails. Use `--mixed` to reproduce the following results.

| Room | Early IACC | Late IACC | Full ILD (dB) |
|---|---:|---:|---:|
| CR2 | .1041 | .0347 | 1.024 |
| CR3 | .1211 | .0609 | 1.399 |
| CR4 | .0591 | .1523 | 1.129 |

The mixed option preserves the early scores to four decimals but gives
little change in the two larger rooms.

### Perceptual mixing

Use `hrtf_perceptual_mixing=True` in a closed room with a measured
head and directional moments. Keep `hrtf_covariance_mixed` off. Both
options mix independent tails and leave the deterministic events alone.

The fade starts 50.1 + 0.0117 V milliseconds after the direct flight time.
This is the 95th percentile model from
[Perceptual evaluation of physical predictors of the mixing time](https://pub.dega-akustik.de/DAGA_2010/data/articles/000278.pdf#page=2).
The renderer fades over one mean free flight time, 4 V / (S c) seconds.
It estimates the volume V in cubic metres and area S in square metres from
the convex hull. This keeps the timing independent of orientation and sample
rate. The hull can overestimate the volume of a concave room. The model
was developed for mostly rectangular rooms. Its percentile does not
predict listener preference for the rendered responses.

### Angular reconstruction

Set `hrtf_entropy=True` to reconstruct a positive angular density before
computing the complex ear covariance. This also enables covariance rendering.
Combine it with `hrtf_perceptual_mixing=True` to use it only in the late tail.
The tracer supplies spherical harmonic moments of degrees 1, 2 and 4.
The reconstruction leaves degree 3 unconstrained. It maximizes entropy
relative to the spherical quadrature weights, with a quadratic penalty
on the dual coefficients. The penalty weight is 1 / (4 π N) for N sectors
to keep the solution finite between grid directions.

Run `python -m benchmarks.validation.rendering.diffuse_check PATH` on the measured FABIAN head file
in NPZ format. The test withholds 2,390 directions from the head used
for synthesis. For a single arrival it tests each withheld direction.
For multiple incoherent arrivals it draws 256 mixtures per size with
uniform random power fractions on the simplex. The reference sums the
withheld ear powers and complex cross spectra. Results are mean absolute
errors over octaves from 500 Hz to 8 kHz. Each pair compares clipping
with entropy reconstruction.

| Arrivals | ILD (dB) | Complex coherence |
|---:|---:|---:|
| 1 | 6.047 / 0.685 | .623 / .312 |
| 2 | 3.824 / 0.575 | .428 / .220 |
| 8 | 1.363 / 0.353 | .226 / .158 |
| 32 | 0.422 / 0.272 | .106 / .098 |

These tests isolate angular reconstruction. In a room, the image sources
already carry directional HRTFs. Only the stochastic part uses the new
angular model.

### Paired room runs

The next table averages absolute errors over seeds 1234, 1235 and 1236.
Each run covers five sources at the measured head position. Entries
compare the standard renderer, covariance from the start, and covariance
with perceptual mixing. All three use the same material inputs. The
covariance columns here use clipping.

| Room | Early IACC | Late IACC | Full ILD (dB) |
|---|---:|---:|---:|
| CR2 | .1113 / .1174 / .1113 | .0390 / .0387 / .0375 | 1.000 / 1.009 / .966 |
| CR3 | .1205 / .1322 / .1205 | .0632 / .0503 / .0588 | 1.431 / 1.461 / 1.401 |
| CR4 | .0644 / .0733 / .0644 | .1481 / .1441 / .1477 | 1.117 / 1.153 / 1.140 |

Perceptual mixing keeps the mean early errors unchanged to four decimals.
Individual runs vary. The late error decreases against the standard
renderer in five of nine room and seed combinations. Full ILD improves
on average in CR2 and CR3 but gets worse in CR4. With mixing, switching
from clipping to entropy changes mean late IACC error by less than .0001
in every room. The improvement in the isolated arrival test does not
carry over to these room averages.

```bash
python -m benchmarks.validation.rendering.spatial_check CR2 paired --seeds 1234 1235 1236
python -m benchmarks.validation.rendering.spatial_check CR2 angular --seeds 1234 1235 1236 --entropy
```

Use a fresh directory per command. For CR3 and CR4 pass `--scenes` as
above. The second command compares entropy with and without perceptual
mixing. See `benchmarks/validation/rendering/data/spatial_rooms.csv` for these 45 runs, including
the errors in the 80–200, 200–500 and 500–1000 ms windows after onset.
The labels `mixed` and `mixed_entropy` in that file use perceptual mixing.

## Directional energy by octave

Set `hrtf_octave_moments=True` with binaural output, an HRTF file and
`late_anisotropy=True`. This enables covariance rendering. It cannot
assign a direction to extra energy from the turbulence shadow floor.
Disable that floor for this experiment. Native tracing requires CPU
2.10 or CUDA 2.12, including emulation.

Each ray contributes to 18 directional sums per octave and time bin in
one trace. The renderer normalizes each band by its own energy. This
preserves the distinction between simultaneous arrivals from opposite
directions when their spectra differ.

Run `python -m benchmarks.validation.rendering.octave_check HEAD.sofa` with the FABIAN head.
The test reserves one fifth of the directions before reconstruction.
For each of 1,195 pairs it compares both assignments of the louder
arrival in each octave from 500 Hz to 8 kHz. The reference sums the
two measured ear powers. The table gives mean absolute interaural
level difference (ILD) error in dB. This isolates the directional
model from the stochastic trace and the synthesis of a waveform.

| Power contrast (dB) | Broadband | By octave |
| ---: | ---: | ---: |
| 0 | 0.517 | 0.517 |
| 6 | 2.347 | 0.612 |
| 12 | 3.847 | 0.774 |
| 24 | 4.949 | 0.650 |

Run `python -m benchmarks.validation.rendering.spatial_check CR2 bands --octaves --seeds 1234 1235 1236`.
Repeat with fresh folders and the scene path for CR3 and CR4.
Both variants use entropy reconstruction and perceptual mixing.
The table averages absolute errors over the three paired seeds.
The broadband controls reproduce the nine `mixed_entropy` rows above
to the precision stored in `benchmarks/validation/rendering/data/spatial_rooms.csv`. The nine
additional rows use `mixed_entropy_octaves`.

| Room | Full ILD (dB) | By octave | Late IACC | By octave | Late coherence | By octave |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| CR2 | 0.96571 | 0.96402 | 0.03751 | 0.03746 | 0.08314 | 0.08296 |
| CR3 | 1.40111 | 1.40006 | 0.05878 | 0.05841 | 0.10081 | 0.10030 |
| CR4 | 1.14050 | 1.14060 | 0.14768 | 0.14725 | 0.17868 | 0.17772 |

Late coherence and late IACC errors decrease slightly in all three
rooms. Full ILD error changes by less than 0.002 dB. IACC error in the
500 to 1000 ms window increases in every room. These small differences
give no evidence of an audible benefit in the measured rooms.

### Angular resolution of the measured head

Set `hrtf_sector_scale` to 2 or 4 for finer binaural covariance
integration. Both settings enable covariance and require a measured
head and directional moments. The default 1 leaves the renderer choice
unchanged. Scale 1 uses eight Gauss-Legendre heights and 18 azimuths.
The scale multiplies both counts, giving 144, 576 or 2,304 sectors.
The tracer supplies the same moments at every scale. The Ambisonics
grid stays fixed.

Each sector accumulates ear powers and complex cross spectra from the
measured directions it contains. Empty sectors contribute no power.
The head caches only the last grid and transform length. For 2,048
samples, the four real spectra per sector take about 4.5, 18 or 72 MiB
respectively. With `hrtf_entropy=True` the dual penalty also decreases
as the sector count grows. The finest grid can need more Newton steps
for inconsistent moments. The solver allows up to 640 steps and still
requires the largest absolute gradient component to fall below 1e-7.

For each scale run both commands on the measured FABIAN head.

```bash
python -m benchmarks.validation.rendering.diffuse_check HEAD.npz --sector-scale 4
python -m benchmarks.validation.rendering.octave_check HEAD.npz --sector-scale 4
```

The first test holds out 2,390 directions as above. Each entry gives
the mean absolute ILD error in dB followed by the mean absolute complex
coherence error. All columns use entropy reconstruction.

| Arrivals | 144 sectors | 576 sectors | 2,304 sectors |
|---:|---:|---:|---:|
| 1 | .685 / .312 | .338 / .165 | .185 / .081 |
| 2 | .575 / .220 | .323 / .124 | .345 / .077 |
| 8 | .353 / .158 | .310 / .138 | .308 / .132 |
| 32 | .272 / .098 | .269 / .097 | .270 / .097 |

For the second test, the ILD error with octave moments at 24 dB
contrast falls from .650 to .351 to .229 dB. At equal power the
intermediate grid gives the smallest error, .298 dB against .517
and .382 dB. See `benchmarks/validation/rendering/data/sector_head.csv` and
`benchmarks/validation/rendering/data/sector_contrast.csv`.

The room comparison uses the full second-order plane set, entropy,
octave moments and frame energy weighting. Repeat for all three scales
and rooms in separate output folders. For CR3 and CR4 add the path to
the scene descriptions with `--scenes`.

```bash
python -m benchmarks.validation.rendering.spatial_check CR2 fine --second-order --sector-scale 4 --seeds 1234 1235 1236
```

Each entry gives mean absolute error in late IACC followed by full
ILD error in dB over five speakers and three seeds.

| Room | 144 sectors | 576 sectors | 2,304 sectors |
|---|---:|---:|---:|
| CR2 | .03872 / 1.0130 | .03873 / 1.0128 | .03872 / 1.0128 |
| CR3 | .04903 / 1.4557 | .04909 / 1.4551 | .04908 / 1.4552 |
| CR4 | .12882 / 1.1626 | .12910 / 1.1624 | .12885 / 1.1621 |

All 45 scale-one WAV files match the earlier second-order runs byte
for byte. The omnidirectional channels match across the three scales.
Finer sectors change the average late IACC error by less than .0003
in each room. In CR4 the early IACC error drops from .06486 to .06425
at the finest scale. The large gains on isolated arrivals do not
carry over to these room averages. See `benchmarks/validation/rendering/data/sector_rooms.csv`
for all seeds and listening windows.

### Direction over a synthesis frame

Set `hrtf_frame_energy=True` to weight the directional moments by the
energy contributing to each binaural frame. This option enables covariance
rendering and defaults to off. It needs a measured head and directional
moments. It works with either mixing model and with entropy reconstruction.

At 44.1 kHz with the 256-sample head filters, synthesis frames overlap
every 1024 samples, about 23.2 ms. A direction sampled at a frame centre
can come from a silent bin even though the same frame contributes to a
strong reflection. The new option integrates the linear interpolation
weights of the echogram under the squared sine window. Each bin contributes
its energy times that integral to the average of the smoothed directional
moments. A frame with zero energy uses an isotropic distribution. With
`hrtf_octave_moments=True` the calculation runs independently per octave.
Otherwise it uses the sum of octave energies. The sample envelope and
the random sequence stay the same.

Run `python -m benchmarks.validation.rendering.frame_check HEAD.npz bursts.csv` with the measured
FABIAN head. The check removes the most lateral direction on each side
from the head used for synthesis. For each held-out direction and octave,
one arrival moves from bin 46 to bin 69 in 1 ms steps. The test averages
ear power over eight matched noise seeds before computing ILD. The
reference uses the held-out ear powers under the same octave mask.
Both methods use entropy reconstruction.

| Octave | Centre ILD error (dB) | Weighted ILD error (dB) |
| ---: | ---: | ---: |
| 500 Hz | 1.47 | .86 |
| 1 kHz | 2.06 | 1.29 |
| 2 kHz | 2.56 | 1.62 |
| 4 kHz | 6.51 | 1.45 |
| 8 kHz | 10.84 | 1.26 |

Across 240 cases the mean absolute ILD error falls from 4.69 to 1.30 dB.
The louder ear differs from the reference in ten cases with centre
sampling and none with weighting. These are isolated stochastic arrivals.
See `benchmarks/validation/rendering/data/frame_bursts.csv`.

Run `python -m benchmarks.validation.rendering.spatial_check CR2 frames --frames --seeds 1234 1235 1236`.
Use a fresh output folder per room and supply `--scenes` for CR3 and CR4.
All runs use the measured head, entropy reconstruction and octave moments.
Each row compares centre sampling with energy weighting over five sources
and three seeds. Mixed runs apply the perceptual transition.

| Room | Mixed | Early IACC error | Late IACC error | Full ILD error (dB) |
| --- | --- | ---: | ---: | ---: |
| CR2 | No | .11690 / .11808 | .03877 / .03872 | 1.01490 / 1.01301 |
| CR3 | No | .13116 / .12565 | .04941 / .04947 | 1.46049 / 1.46194 |
| CR4 | No | .06844 / .07005 | .14305 / .14218 | 1.15039 / 1.15149 |
| CR2 | Yes | .11123 / .11116 | .03746 / .03743 | .96402 / .96430 |
| CR3 | Yes | .12050 / .12050 | .05841 / .05820 | 1.40006 / 1.39937 |
| CR4 | Yes | .06440 / .06440 | .14725 / .14695 | 1.14060 / 1.13992 |

For each mixing choice, late IACC error falls in seven of nine paired
runs. Changes in each room mean stay below .001 for late IACC and
.002 dB for full ILD. Early IACC error increases in CR2 and CR4 without
mixing. These results do not establish an audible improvement in rooms.
See `benchmarks/validation/rendering/data/frame_rooms.csv` for all 36 runs.

### First reflections after 80 ms

The late window can contain distinct reflections. Test the first bounce
on all planes with `all_first_order=True` and keep the usual 48 planes
for the second bounce. Use the same entropy, octave and frame weighting
as in the previous comparison without perceptual mixing. Keep the
published materials and the same three seeds. Each entry below gives
mean absolute error with 48 planes followed by all first reflections.

| Room | Early IACC | Late IACC | IACC 80 to 200 ms | Late coherence | Full ILD (dB) |
|---|---:|---:|---:|---:|---:|
| CR2 | .11808 / .11808 | .03872 / .03872 | .05361 / .05361 | .08298 / .08298 | 1.013 / 1.013 |
| CR3 | .12565 / .12259 | .04947 / .04947 | .06089 / .06089 | .09575 / .09575 | 1.462 / 1.463 |
| CR4 | .07005 / .06682 | .14218 / .13682 | .17190 / .16369 | .17381 / .16491 | 1.151 / 1.158 |

In CR4 a wood panel behind the listener at x = 23.55 m gives a
first reflection 87.16 to 87.38 ms after the direct sound for LS3,
LS4, LS5 and LS7. The visibility test finds no such path for LS6.
The panel ranks 176th by area. No additional first reflection falls
in the late window for the other two rooms.

For each visible path, sum both ears' squared octave pressures within
2.5 ms of its geometric delay and divide by their total from 80 ms
onward. Average the fractions across the four sources, three seeds
and octaves from 500 Hz to 4 kHz. The share rises from 3.38% to 7.00%
against 7.01% measured. The window includes other energy. Its timing
cannot establish that all measured energy there comes from this panel.
The agreement also hides source differences. For LS7 the share reaches
6.69% against 8.86% measured.

CR4 late IACC error decreases for each seed. The 200 to 500 ms error
stays at .07766 and full ILD error increases slightly. Across all five
sources and 500 Hz to 4 kHz, mean late IACC rises from .113 to .122
against .310 measured. Recovering a missing reflection accounts for
only part of the gap.

Run the commands below for each room. Supply the scene descriptions
folder with `--scenes` to each command if it is outside the default
location. Use a fresh simulation folder for each room and variant.

```bash
python -m benchmarks.validation.rendering.spatial_check CR4 control --frames --seeds 1234 1235 1236
python -m benchmarks.validation.rendering.spatial_check CR4 expanded --first-order --seeds 1234 1235 1236
python -m benchmarks.validation.rendering.late_reflections CR4 control expanded cr4.csv
```

The last command reads cached responses and checks both late and
80 to 200 ms mean IACC errors against the original reports to within
$10^{-10}$. See `benchmarks/validation/rendering/data/late_reflections.csv` for the individual
octaves and `benchmarks/validation/rendering/data/late_reflection_rooms.csv` for the room scores.
Empty share fields indicate no extra late first reflection.
Plane indices start at zero. The benchmark interpolates the correlation
by padding the real spectrum, which doubles the original Nyquist term.
The bound columns give the maximum normalized amplitude of the extra
cosine across the two windows. The sum of both bounds stays below
$10^{-7}$ in every comparison. Published scores retain the original
interpolation.

### Extending the second bounce to all planes

Keep the same binaural inputs, 48-plane control for the second bounce,
and all planes for the first bounce. Set `max_planes` to the scene
triangle count to include every extracted plane at both orders. The
image order stays at two. Each pair of numbers gives the mean absolute
error before and after extending the second bounce, over the same five
sources and three seeds.

| Room | Early IACC | Late IACC | IACC 80 to 200 ms | Late coherence | Full ILD (dB) |
|---|---:|---:|---:|---:|---:|
| CR2 | .11808 / .11808 | .03872 / .03872 | .05361 / .05361 | .08298 / .08298 | 1.013 / 1.013 |
| CR3 | .12259 / .12817 | .04947 / .04903 | .06089 / .06048 | .09575 / .09532 | 1.463 / 1.456 |
| CR4 | .06682 / .06486 | .13682 / .12882 | .16369 / .15412 | .16491 / .15285 | 1.158 / 1.163 |

In CR4 late IACC error decreases for each seed. Of the 42 additional
second reflections, 28 arrive at least 80 ms after direct sound. The
earliest extra late path for LS4 and LS5 falls at 86.03 ms. Its energy
window overlaps the first reflection discussed above. The two window
shares cannot be added. In the 500 Hz through 4 kHz octaves, mean late
IACC across the five sources rises from .122 to .137 against .310
measured. The 200 to 500 ms error stays at .07766. In CR3 early IACC
error increases. These results leave the default plane limit unchanged.

Run the following on each room using the preceding first-order output
as `expanded`. Use the same scene descriptions folder for all commands.

```bash
python -m benchmarks.validation.rendering.spatial_check CR4 both --second-order --seeds 1234 1235 1236
python -m benchmarks.validation.rendering.late_reflections CR4 expanded both order2.csv --order 2
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -m benchmarks.validation.rendering.second_order_check CR4 times.csv
```

In `benchmarks/validation/rendering/data/second_reflections.csv`, the plane column lists both
zero-based indices in source-to-receiver order for the earliest extra
late path. See `benchmarks/validation/rendering/data/second_rooms.csv` for the room scores.
The order column indicates the highest order using all reflectors.

### When does the late correlation gap appear?

Compare the same second-order runs with separate scattering decisions per
octave. Keep the ray count per octave fixed. Separate tracing uses seven
times as many paths. The table gives mean absolute errors over seven octaves,
five sources and three seeds, with shared paths first.

| Room | Early IACC | Late IACC | IACC 80 to 200 ms | Full ILD (dB) |
|---|---:|---:|---:|---:|
| CR2 | .11808 / .11825 | .03872 / .03903 | .05361 / .05367 | 1.013 / 1.018 |
| CR3 | .12817 / .12798 | .04903 / .05133 | .06048 / .06267 | 1.456 / 1.445 |
| CR4 | .06486 / .06203 | .12882 / .12718 | .15412 / .15019 | 1.163 / 1.161 |

CR4 late IACC error drops for all three seeds. In CR2 and CR3 it rises
on average. The extra cost has no consistent benefit across these rooms.

To locate the gap in CR4, find the lag of maximum absolute correlation
over the entire late response for each source and octave. Shift the right
ear by that lag and multiply it by the left ear sample by sample. Apply the
sign of the peak and the same normalization as for the whole late response.
Sum by left-ear time after onset. This preserves cross-boundary products.
The signed contributions add to late IACC. An independent peak search
in each interval would lose this property.

The following means use 500 Hz through 4 kHz in CR4. The last column
gives the fraction of late energy in both ears from 80 to 200 ms.

| Paths | Late IACC | 80 to 200 ms | 200 to 500 ms | After 500 ms | Energy fraction |
|---|---:|---:|---:|---:|---:|
| Measured | .31002 | .24944 | .05841 | .00216 | 61.35% |
| Shared | .13666 | .10308 | .03037 | .00322 | 56.05% |
| Separate | .14408 | .11120 | .03036 | .00252 | 56.16% |

About 84% of the difference between the measured and shared mean IACC
comes from 80 to 200 ms. The contribution after 500 ms differs by only
.00106. This split locates the discrepancy in time. It cannot identify
a particular reflection or separate errors in arrival direction and energy.

Reuse the preceding `both` folder. Repeat for each room with the same
scene descriptions folder. The replay checks the sum of the contributions
within $10^{-12}$ and the recorded mean late IACC error within $10^{-10}$.

```bash
python -m benchmarks.validation.rendering.spatial_check CR4 separate --second-order --octave-scattering --seeds 1234 1235 1236
python -m benchmarks.validation.rendering.late_structure CR4 both separate cr4.csv
```

See `benchmarks/validation/rendering/data/late_structure_rooms.csv` for the scores and
`benchmarks/validation/rendering/data/late_structure4.csv` for the CR4 contributions. The final digit
selects the room. Positive lag means the left ear lags the right ear.

### Third reflections through finite mirrors

With `ism_order=3` and at least 100 planes at the second bounce, the
engine bounds possible neighbours of the first and last reflectors before
building the image chains. The default order stays at two.

Mirror the source in the first plane. Any second hit must lie beyond
the first plane inside the cone from that image through the finite patch.
Bound the patch by a rectangle in its plane. For each of the four side
planes and the depth test, reject a second patch only if all its vertices
lie outside that half-space. Allow 20 mm on the bounds for the 5 mm hit
tolerance and numerical error. Repeat from the receiver through the last
plane. Both tests must admit the middle patch. The solver still checks
the actual intersections and occlusions in the original path order.

The table gives median search time in seconds per source on Arm, with
one BLAS thread, five sources and a cap of 361 planes. Both searches
use final-leg culling. Serialized events match byte for byte in all
15 pairs. These timings exclude waveform rendering and the wave solver.

| Room | Planes | Previous | With cones | Speedup |
|---|---:|---:|---:|---:|
| CR2 | 100 | .299 | .056 | 5.36× |
| CR3 | 361 | 14.177 | 1.373 | 10.33× |
| CR4 | 361 | 11.653 | .703 | 16.58× |

With all 1,450 planes in CR4, the median search takes 7.10 s. For LS7,
the bounds admit 21,948,163 of the 3,048,625,000 possible triples before
amplitude and intersection tests. All 46 events across the three orders
match a separate search without cones partitioned by first reflector.
Across the five sources, 75 of 120 third reflections arrive from 80 to
200 ms after direct sound and ten arrive later. The path count uses zero
air loss. The listening runs below use the original air losses.

Use all planes for both listening runs. Increasing the order also removes
purely specular third reflections from the stochastic tracer. The table
gives mean absolute errors over seven octaves, five sources and three
seeds, with order two first. Both CR4 runs report the same stability
limit on the parquet wall filter in the wave solver.

| Room | Early IACC | Late IACC | IACC 80 to 200 ms | Full ILD (dB) |
|---|---:|---:|---:|---:|
| CR2 | .11808 / .11615 | .03872 / .03871 | .05361 / .05360 | 1.013 / 1.016 |
| CR3 | .12817 / .12844 | .04903 / .04953 | .06048 / .06141 | 1.456 / 1.460 |
| CR4 | .06486 / .06241 | .12882 / .11840 | .15412 / .13778 | 1.163 / 1.173 |

The CR4 errors in all three IACC columns decrease for each seed. In the
500 Hz through 4 kHz octaves, mean late IACC increases from .13666 to
.15781 against .31002 measured. The contribution from 80 to 200 ms
increases from .10308 to .12411. Full ILD error rises in all three rooms
on average. The benefit depends on the room and metric.

Use the preceding second-order folder as `both`. Repeat for each room
with the same scene descriptions folder. The plane cap applies only
to the timing comparison.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python -m benchmarks.validation.rendering.second_order_check CR4 times.csv --order 3 --max-planes 361
python -m benchmarks.validation.rendering.second_order_check CR4 paths.csv --third-paths
export OMP_NUM_THREADS=4
python -m benchmarks.validation.rendering.spatial_check CR4 third --third-order --seeds 1234 1235 1236
python -m benchmarks.validation.rendering.late_structure CR4 both third contributions.csv --third-order
```

The first two commands save the timings and path counts for CR4.
See `benchmarks/validation/rendering/data/third_structure4.csv` for the contributions in CR4.
The last digit gives the room number. Use 2 for CR2 and 3 for CR3.
See `benchmarks/validation/rendering/data/third_structure_rooms.csv` for the paired errors.

### Searching from both ends of a path

For two reflections, mirror the source through the first plane and the
receiver through the last plane. Each image must lie inside the other
endpoint's cone. For three reflections, group candidates by middle plane
and reflect the opposite image through that plane before each cone test.
The tests use the same padding as the finite mirrors above. Candidates
still pass through the normal intersection, amplitude and occlusion checks
in the original order.

The solver uses both bounds for more than 8,192 combinations at the last
expansion of order two, or at order three when the neighbour test also
applies. With the default 48 planes and order two the search is unchanged.
At order three each simulation worker can reuse neighbour masks for
repeated source and receiver positions. These masks depend only on
geometry. Each worker keeps at most 32 MiB of mask data and releases
it on a change of scene or plane list. A new simulation starts empty.

The table gives total image search time in seconds for two sources and
five receivers per room, including the first pair. It uses all planes,
native CPU ray casting, the manifest air losses and spherical reflection
coefficients. The previous search uses final-leg culling for large
expansions and the finite mirror neighbour test at order three. The
middle timing uses both endpoint bounds with no reuse. The last timing
also reuses masks at order three. Speedup compares both bounds at order
two and both bounds with reuse at order three against the previous search.

| Room | Planes | Order | Previous | Both bounds | With reuse | Speedup |
|---|---:|---:|---:|---:|---:|---:|
| CR2 | 100 | 2 | .173 | .099 | n/a | 1.75× |
| CR3 | 361 | 2 | .798 | .184 | n/a | 4.34× |
| CR4 | 1,450 | 2 | 5.250 | .591 | n/a | 8.88× |
| CR2 | 100 | 3 | .776 | .467 | .443 | 1.75× |
| CR3 | 361 | 3 | 14.563 | 3.343 | 2.924 | 4.98× |
| CR4 | 1,450 | 3 | 75.849 | 14.541 | 10.333 | 7.34× |

These are single passes on Arm with one BLAS thread. They exclude the
wave solver, stochastic tracing and rendering. The benchmark rotates
execution order and verifies identical serialized events in every pair.
As a separate check, repeat the measured-head GPU runs above with seed
1234 at orders two and three on all planes. All 30 WAV files match the
previous runs byte for byte and all six score reports match exactly.

Run both commands for each room. Each output file lists the time and
event count for each source and receiver pair.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 AURALIS_GPU=0
python -m benchmarks.performance.mirror_check CR4 2 mirror42.csv
python -m benchmarks.performance.mirror_check CR4 3 mirror43.csv
```

### Cost of the previous full image search

Above 65,536 candidate combinations in the final expansion, this baseline
tests the last intersection one plane at a time before constructing
full image chains. It restores the original path order for validation.
Earlier expansions keep every eligible parent since a later reflection
can change the point of intersection. The search still considers every
candidate pair.

The timing command compares the original expansion with this test on
the same complete plane list. It alternates execution order across the
five sources. The table shows median seconds per source on an Arm
Neoverse V2 CPU with native ray casting. It excludes scene setup,
directivity and rendering, and uses zero air attenuation. The last
column counts additional second reflections across all five sources
relative to the 48-plane limit on the second bounce.

| Room | Planes | Full expansion (s) | With early rejection (s) | Extra paths |
|---|---:|---:|---:|---:|
| CR2 | 100 | .0192 | .0193 | 0 |
| CR3 | 361 | .1487 | .1041 | 19 |
| CR4 | 1450 | 2.9631 | .6610 | 42 |

CR2 stays below the threshold and uses the same algorithm in both runs.
All 15 serialized event lists agree byte for byte. A separate CR4 LS7
run at seed 1234 also reproduced the complete three-channel WAV from
the previous implementation. The 4.48-fold speedup in CR4 applies
to the full image search alone.

### Trace cost

Use an older build with the same library filename in a separate folder.
For example, run the following command on an Arm host with CUDA.

```bash
python -m benchmarks.performance.octave_trace_check previous auralis/lib/linux-aarch64/libauralis_cuda.so
```

The check rotates the order of three variants after a warm-up. It uses
100,000 rays, up to 40 bounces and 400 time bins in a 6 × 5 × 4 m room.
The table reports median trace time in milliseconds over nine repeats.
It excludes scene construction and waveform synthesis. The CPU runs
use one thread. The GPU is a GB200.

| Backend | Previous | Current broadband | Current by octave |
| --- | ---: | ---: | ---: |
| CUDA | 4.87 | 4.84 | 15.10 |
| CPU | 1323 | 1323 | 1677 |
| CUDA emulation | 2032 | 2021 | 4073 |

The previous versions were CPU 2.9 and CUDA 2.11. The echogram,
broadband direction sums, fourth moments and statistics agreed exactly
within each backend in all three variants. A second check with
`--rays 3000 --repeats 3` also compared the array bits, including signed
zeros.

### CUDA accumulation and geometry traversal

The CUDA tracer now aligns each bounding volume node on a 16-byte
boundary. For each fixed-point deposit it finds the first affected
counter and shifts the mantissa once. Up to two integer additions carry
the same bits as the previous three-counter loop. The scale, rounding,
overflow checks and order of ray intersections stay the same.

For a paired check, save the previous CUDA 2.12 library in a separate
directory before rebuilding. Both libraries must support octave moments.
Run the command below for CR2, CR3 and CR4.

```bash
python -m benchmarks.performance.octave_trace_check previous auralis/lib/linux-aarch64/libauralis_cuda.so \
    --room CR2 --paired --rays 300000 --repeats 4
```

This benchmark uses the room geometry, surface coefficients, air and
ten source and receiver positions of each fitted manifest. It uses
omnidirectional rays to isolate tracing. It rotates the four variants
after a warm-up and compares the bits of every echogram, direction sum
and fourth moment, including the per-octave arrays. It also checks the
statistics. All 30 pairs agreed.

The table gives the mean of the ten per-pair median times in milliseconds
on a GB200. Each room ran on its own GPU.

| Room | Broadband before | After | By octave before | After |
| --- | ---: | ---: | ---: | ---: |
| CR2 | 286.23 | 264.83 | 524.53 | 377.20 |
| CR3 | 168.49 | 135.72 | 193.07 | 151.93 |
| CR4 | 317.56 | 260.40 | 346.36 | 284.89 |

The gain depends on geometry and ray paths. The figures exclude
scene construction, the wave solver and waveform synthesis. As a
separate check, run `python -m benchmarks.performance.ensemble_check 4 --room CR2 --mode survey --repeats 1`
with `AURALIS_SYNTH_BACKEND=cuda`. Set `AURALIS_CUDA_LIB` to each
library in turn. Repeat for CR3 and CR4. For each room the two builds
gave the same digest of the ten directional renders, histograms,
directional moments and acoustic parameters.

On CR2 the digest also agreed for the hybrid solver. Repeat the
command without `--mode survey` and set `AURALIS_CALIBRATION_BACKEND=cuda`
alongside the CUDA synthesis backend.

## CUDA free-field calibration

Set `AURALIS_CALIBRATION_BACKEND=cuda` with CuPy to run the empty FDTD
reference grid on CUDA. This is separate from the room solve and from
the synthesis backend. The default is `cpu`. The two implementations
preserve the order of the reference stencil, including rounding of
products before addition. The final receiver dot products and Wiener
filter use the same host operations. Cache entries are backend specific.

Run `python -m benchmarks.performance.calibration_check 9 13.5 22.5` with one GPU. Each row
uses a different grid, a 100 Hz crossover, a 3.5 s target duration and
fourth order in the interior. All complex filters and effective bands
were array equal. The first CUDA call includes initialization.

| Points per wavelength | CPU (s) | CUDA (s) |
|---|---:|---:|
| 9 | 6.747 | .894 |
| 13.5 | 22.120 | .162 |
| 22.5 | 105.177 | .329 |

Calibration is usually cached after the first source. For both CR2 sources
together at 22.5 points per wavelength, the entire wave precomputation
fell from 100.74 s to 4.85 s in separate runs. At 27 it fell from 198.01 s
to 5.85 s. The room solve ran on a GPU in all four cases. The reported
acoustic errors above agreed for both calibration methods. The speedup
depends on how much of the run the empty grid takes.

## Parallel pair rendering

Use `sim.run(pair_workers=5)` inside an importable Python script guarded by
`if __name__ == "__main__":`. The parent computes the wave band and delivers
progress in source and receiver order. Each worker keeps a separate scene
and CUDA context. Account for memory per process and limit CPU threads per
worker. Small runs may lose time to process startup.

With a working Auralis CUDA library and a compatible CuPy installation,
`AURALIS_SYNTH_BACKEND=cuda` selects batched double precision FFTs for the
air absorption subbands and a CUDA kernel for directional Ambisonic
mixing up to order two. Its products and sums round separately in the
same order as CPU mixing. The default is `cpu`. This setting is independent
of the solver used for ray tracing. The CUDA filters require GPU access.

Run `python -m benchmarks.performance.ensemble_accuracy` to compare both filters with identical
CUDA tracing. On CR2, CR3 and CR4, all 30 pairs had identical echograms,
direction moments and reported acoustic parameter dictionaries. The maximum
absolute sample difference divided by the peak of each reference signal
was below 3.8e-16 across binaural, omni and Ambisonic outputs. CUDA filtered
samples can differ in their last bits.

### Ten pairs on one GPU

Run `python -m benchmarks.performance.ensemble_check 1` and repeat with five workers, then
with five workers and CUDA filters. Add `--mode survey` for the second row.
Each invocation runs three times with the same two CR2 sources and five
receivers. The table shows wall time in seconds averaged over the last two
runs, including process startup and returning full bake results.

| Mode | Serial CPU filters | Five CPU filter workers | Five CUDA filter workers |
|---|---:|---:|---:|
| Hybrid | 36.98 | 21.91 | 12.21 |
| Survey | 37.34 | 18.39 | 8.38 |

The final column uses the CUDA filters and directional mixing together
(`cuda+mix` in the CSV). A separate run with only the filters on CUDA
gave 13.28 and 8.31 seconds. The output hashes agree across these two
CUDA configurations. The small Survey timing difference is within the
variation between repeats.

The runs used one GB200, 32 available CPU cores and one OpenBLAS thread.
The serial run used four OpenMP and six synthesis threads. The parallel
runs used two OpenMP threads per worker and three CPU synthesis threads
or six with CUDA filters. Other jobs shared the node. These are indicative
timings for this scene. The check compares hashes of the audio, ray
histograms, directional moments and acoustic parameters. The hashes
match for serial and parallel rendering with CPU filters.

### Independent FDTD sources on several GPUs

```python
if __name__ == "__main__":
    results = sim.run(source_gpus=[0, 1], pair_workers=5)
```

The list uses ordinals within `CUDA_VISIBLE_DEVICES`. Each device runs
one direct FDTD source at a time, with all its receivers on the same grid.
Spawned processes keep the parent device list unchanged. Pair workers use
the normal rendering device. Each GPU must hold a complete wave grid.
This mode requires direct FDTD runs. If reciprocity would reduce the number
of runs, benchmark it before forcing `wave_reciprocal=False`. Leave
`AURALIS_FDTD_GPUS` unset. That variable splits a single grid across GPUs.
Keep CUDA initialization inside the main guard so children can select
their device first. The reported wave time spans the first submission
to the last completed wave solve in each group and can overlap rendering.

For a throughput check, `--sources 8` adds six evenly spaced sources between
the two CR2 positions. These extra positions have no measurement scores.
All runs below used 32 CPU cores, GPU tracing and GPU wave solves, with one
cold run per configuration. Other jobs shared the node. Use
`python -m benchmarks.performance.ensemble_check 1 --sources 8 --repeats 1` for the first row.
For the next two rows set both CUDA backends, change the worker count to
five and add `--source-gpus 0 1` for the final row.

| Eight sources, five receivers | Elapsed (s) | Speedup |
|---|---:|---:|
| Serial, one GPU, CPU filters and calibration | 171.05 | 1.00 |
| Five workers, one GPU | 40.55 | 4.22 |
| Five workers, two GPUs for direct wave runs | 31.91 | 5.36 |

The two CUDA rendering configurations produced identical output digests.
The serial CPU filter output has a different digest. The roundoff comparison
above is for the original measured positions only.

## Dense hybrid comparison

The `--dense` option of `benchmarks/bras/rooms/room_curves.py` repeats the
{doc}`solver-options` comparison with 13.5 grid points per wavelength,
all candidate planes, a 0.15 m receiver and 1.2 million rays.
The mean curve errors on CR2 are 0.186 s for EDT, 11.28 ms for Ts and
0.860 dB for C50. On CR4 they are 0.275 s, 20.56 ms, 1.096 dB and
0.053 for D50. The denser configuration improves all four CR4 mean
curves but still trails the published comparison there. On CR2 all
three mean curve errors increase. Neither experiment establishes
superiority over the other engine.

With `--dense --ppw 18`, only the grid resolution changes from the previous
dense case. The first two columns compare mean curves against the plotted
BRAS reference. The last column compares the individual responses with the
original recordings using the same analysis on both sides.

| Quantity | Published Treble | Auralis at 18 | Auralis by position |
|---|---:|---:|---:|
| CR2 EDT (s) | .141 | .205 | .271 |
| CR2 Ts (ms) | 13.01 | 11.66 | 19.23 |
| CR2 C50 (dB) | .858 | .838 | 1.945 |
| CR4 EDT (s) | .220 | .302 | .392 |
| CR4 Ts (ms) | 16.79 | 22.51 | 26.33 |
| CR4 C50 (dB) | .995 | 1.028 | 2.148 |
| CR4 D50 | .0490 | .0478 | .0979 |

The three smaller Auralis errors differ from the published comparison by
less than the change from reanalysing the recordings. EDT increases in
both rooms as the resolution goes from 13.5 to 18. Higher grid resolution
alone does not close the gap. These are separate fixed configurations.
Selecting the lowest error per metric would give an unrealizable result.

## Decay before and after rendering

Run `python -m benchmarks.validation.rendering.decay_check decay.csv --workers 5` for the two rooms.
The reference run of this check uses `AURALIS_SYNTH_BACKEND=cuda`.
The script checks octave absorption and scattering when building the scene.
It runs ten pairs per room with 1.2 million rays, a 0.15 m receiver and
all candidate planes. It disables the wave band to isolate the geometrical
path. The manifest case uses the BRAS fitted estimates. The chart case
replaces only the listed absorption curves with the published table.
In CR4, linoleum, white panels and wood panels keep their BRAS values.

The columns in `benchmarks/validation/rendering/data/decay_rooms.csv` give mean times in seconds.
Both fits use the same regression on the integrated energy decay.
T30 uses -5 to -35 dB and EDT uses -0.5 to -10 dB. The echogram includes
direct sound, deterministic reflections and stochastic energy. The rendered
response uses the omnidirectional channel and octave filters. Differences
between the two include filtering and interference.

The table gives the mean signed difference from measurements in seconds.
Each octave from 500 Hz through 4 kHz has equal weight. Positive values
mean that the simulation decays too slowly.

| Room | Materials | T30 echogram | T30 rendered | EDT echogram | EDT rendered |
| --- | --- | ---: | ---: | ---: | ---: |
| CR2 | Manifest | +0.058 | +0.062 | +0.089 | +0.063 |
| CR2 | Chart | +0.032 | +0.043 | +0.064 | +0.040 |
| CR4 | Manifest | +0.229 | +0.249 | +0.199 | +0.186 |
| CR4 | Chart | +0.275 | +0.309 | +0.247 | +0.243 |

At 1 kHz in CR4 with the chart, T30 is 2.530 s in the echogram and
2.497 s after rendering. The measured value is 2.092 s. Most of the
difference is already present in the geometrical simulation. This check
cannot separate errors in the scene inputs from errors in propagation.

## Rendering pairs on several GPUs

```python
if __name__ == "__main__":
    results = sim.run(source_gpus=[0, 1], pair_workers=4, pair_gpus=[0, 1, 2, 3])
```

The example distributes direct wave solves over two GPUs. Four processes
share the queue of source and receiver pairs. Each process traces rays on
its assigned GPU and uses that device for CUDA synthesis when enabled.
Pair rendering also works without a wave band. Omit `source_gpus` for Survey.

The entries of `pair_gpus` are distinct ordinals in the visible device list.
Use at least one pair and one worker per requested device. Extra workers
cycle through the list. Each worker needs its own memory for the scene,
trace buffers and synthesis. Even a single explicit device starts a child
process. Keep CUDA initialization inside the main guard. If GPU tracing is
unavailable, the call raises an error.

### Timing on CR2

Run the following command with both `AURALIS_CALIBRATION_BACKEND=cuda`
and `AURALIS_SYNTH_BACKEND=cuda`. The reference run used four visible
GB200 GPUs, 32 CPU cores, one OpenBLAS thread, two OpenMP threads and six
synthesis threads per process.

```bash
python -m benchmarks.performance.ensemble_check 4 --sources 8 --repeats 2 --source-gpus 0 1
```

Add `--pair-gpus 0 1 2 3` for the second row. For the third, also set
the worker count to eight and use `--source-gpus 0 1 2 3`. Both runs
include worker startup and full results for the same 40 pairs.

| Wave GPUs | Rendering GPUs | Workers | First run (s) | Second run (s) |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 1 | 4 | 32.59 | 30.57 |
| 2 | 4 | 4 | 24.71 | 22.81 |
| 4 | 4 | 8 | 21.60 | 19.66 |

Distributing pair rendering reduced mean elapsed time by 25% with
four workers. Increasing both wave parallelism and worker count reduced
it by 35% from the first row. The three configurations gave the same
digest in all six runs. Timings on a shared node can vary.

### Reusing event filters

Within a pair, the binaural or stereo pass and the Ambisonic pass use the
same reflection filters. The renderer retains up to 32 MiB of filter arrays
and at most 4,096 entries for the second pass. It also reuses the fractional
delay phase ramp across the channels of each Ambisonic arrival.

Use the same CUDA and thread settings as above. Repeat for CR3 and CR4.

```bash
python -m benchmarks.performance.ensemble_check 4 --mode survey --repeats 1 --room CR2 --pair-gpus 0 1 2 3
```

These single runs include worker startup and ten pairs per room. The
first column omits `--pair-gpus`. The two last columns isolate the change
to filter and delay reuse with four rendering GPUs.

| Room | One GPU before (s) | Four GPUs before (s) | Four GPUs after (s) |
| --- | ---: | ---: | ---: |
| CR2 | 10.46 | 8.78 | 8.74 |
| CR3 | 22.20 | 21.95 | 16.32 |
| CR4 | 23.10 | 22.43 | 18.76 |

All three digests agree within each room. CR2 shows little timing change
from reuse. Survey treats the non-watertight meshes of CR3 and CR4 as open
scenes. Both use longer reflection filters and report a filter length cap
of 341 ms. These timings do not describe the closed-room validation setup.

## Cut cells near the bounding box

Set `edge_layers=True` in `DGOptions` with `cut_cells=True` to place the
outermost interior lattice planes 0.15 grid steps from the bounding box.
The default distance is half a step. The smaller margin leaves at least
1.5 classification voxels and reduces the volume lost where two walls meet.
It can add a layer of cells and make the smallest tetrahedra thinner.
A 3 m by 2 m by 1.5 m box with a 0.5 m step limit loses 0.031 m³
instead of 0.241 m³ with the same 2,358 cells.

Run the following check with and without `--edge-layers`.

```bash
python -m benchmarks.validation.mesh.wedge_check --cut --angles 0 17 33 45 73 --edge-layers
```

The mean absolute frequency error covers the first six nonzero modes
of a rigid triangular prism, five rotations and three step limits.
The mean cell count increases from 5,029 to 5,202.

| Solver | Standard lattice | Closer outer layers |
| --- | ---: | ---: |
| Discontinuous P1 | 4.73% | 3.93% |
| Continuous P1 | 5.28% | 4.50% |
| Continuous P1 with mass blending | 3.19% | 2.22% |

For the room check, add `--edge-layers` to the CUDA modal command above.
Use the same mode counts, projected wall areas and 0.75 spacing scale.
The table reports mean absolute relative level errors in dB over 40 to
60 Hz. The last column also uses `--refine`. Full results are in
`benchmarks/validation/mesh/data/edge_layers.csv` and `benchmarks/validation/mesh/data/modal_rooms.csv`.

| Room | Standard lattice | Closer outer layers | Closer layers and one refinement |
| --- | ---: | ---: | ---: |
| CR2 | 2.42 | 2.18 | 2.16 |
| CR3 | 6.14 | 6.42 | 6.44 |
| CR4 | 5.68 | 5.62 | 6.11 |

The smaller margin improves CR2 and slightly improves CR4. CR3 gets worse.
Refining the volume preserves the cut surface and can increase the level
error even as the numerical residual falls.

## Thin partitions between air nodes

A coarse tetrahedron can span a partition when its corners are all in air.
Set `split_walls=True` with `cut_cells=True` in `DGOptions` to test the
segments between air nodes against the original triangles. The default
is off. The check removes blocked links before finding the component
around the source. It then splits each remaining blocked edge at the first
wall hit and cuts the incident tetrahedra on both sides. Adjacent cells
share the new vertex. The cut limits still apply, so a sheet can acquire
a small numerical thickness. Objects that touch no lattice edge can still
be missed. Use a smaller spacing to resolve narrow openings.

### Partial partition in a rigid box

Run `python -m benchmarks.validation.mesh.partition_check`. A 2 cm partition extends 2.4 m
across a 4 m by 3 m room, from floor to ceiling. An independent finite
volume calculation uses half the floor plan with zero pressure at the
symmetry plane in the opening. The lowest odd mode is 21.55 Hz at 1 cm
resolution and 21.56 Hz at 5 mm. This mode is uniform in height.

The table reports the first nonzero continuous P1 mode and the number
of cells spanning the wall centre plane entirely below the opening in
the floor plan. The split removes all such crossings in these four meshes.

| Step limit (m) | Crossings before | Before (Hz) | With splits (Hz) |
| ---: | ---: | ---: | ---: |
| 0.48 | 0 | 22.89 | 22.89 |
| 0.35 | 348 | 43.18 | 23.03 |
| 0.27 | 0 | 22.41 | 22.41 |
| 0.21 | 882 | 42.99 | 22.10 |

### Room comparison

Use the CUDA modal command with `--split-walls`. Repeat with
`--edge-layers` and with neither or both flags. Keep the 0.75 spacing
scale, mass blending and projected walls. CR3 uses 440 modes in every
column because 400 modes with both options reached only 89.5 Hz, below
the required 90 Hz. Errors are mean absolute relative level differences
in dB across ten positions from 40 to 60 Hz.

| Room | Modes | Standard | Wall splits | Closer layers | Both |
| --- | ---: | ---: | ---: | ---: | ---: |
| CR2 | 42 | 2.42 | 2.42 | 2.18 | 2.26 |
| CR3 | 440 | 6.10 | 6.04 | 6.41 | 5.62 |
| CR4 | 1100 | 5.68 | 5.15 | 5.62 | 5.35 |

Wall splits increase the CR3 mesh from 29,300 to 43,992 cells.
Adding one `--refine` pass to wall splits alone gives 2.39, 6.15 and
5.77 dB in room order. The extra volume refinement increases errors in
both larger rooms. See `benchmarks/validation/mesh/data/partition_rooms.csv` for the split
runs and CR3 controls. The other controls are in `benchmarks/validation/mesh/data/modal_rooms.csv`
and `benchmarks/validation/mesh/data/edge_layers.csv`.

## Selecting edges for volume refinement

For continuous P1 cut cells, set `edge_residual=True` and `refinements=1`
in `DGOptions`. Keep `volume_residual=False`. The two options select
different marking rules. Both keep the cut surface and projected wall
areas fixed.

The edge rule evaluates a trial pressure basis function at the midpoint
of each edge. It sums the predicted relative decrease in squared wavenumber
over all nonconstant modes. The calculation includes the change in lumped
mass when the endpoints gain a midpoint. It requires positive local
stiffness minus squared wavenumber times mass. If that condition fails,
decrease the spacing or use fewer modes within the required bandwidth.

The solver ranks interior edges with positive predicted gains. Set
`fraction` to the share of their summed gain to consider, from zero
exclusive to one inclusive. Each tetrahedron can split only once per
pass. The pass can end below `max_cells` when the remaining candidates
overlap. A decrease in eigenfrequency can increase the error when the
coarse frequency is already too low.

### Rigid modes

Run `python -m benchmarks.validation.mesh.edge_check` for the first six nonzero modes of a
box and five rotations of a triangular prism. Each case uses three step
limits and the closer outer layers. The volume rule marks half the summed
residual. Its resulting cell count sets the limit for the edge rule with
`fraction=1`. The table gives mean absolute relative frequency errors.

| Shape and mass | Before | Volume rule | Edge rule |
| --- | ---: | ---: | ---: |
| Box, consistent | 2.06% | 1.72% | 1.72% |
| Prism, consistent | 4.50% | 4.19% | 4.10% |
| Box, blended | 0.61% | 0.33% | 0.62% |
| Prism, blended | 2.22% | 2.40% | 2.12% |

The edge rule beats volume marking on all 15 prism meshes with blended
mass and loses on all three box meshes with blended mass.

### Measured rooms

Run the partition comparison with one refinement. For example, on CR3 use

```bash
python -m benchmarks.validation.mesh.dg_room_check --cut --room CR3 --sofa PATH --project --continuous \
    --scale .75 --modes 440 --blend-mass --cuda-modes --split-walls --refine \
    --edge-layers --edge-residual --cell-limit 52962
```

Omit `--edge-residual` for the volume rule. The tool uses `fraction=1`
for edge marking and 0.5 for volume marking. The following errors in dB
use the same 40 to 60 Hz level comparison and mode counts as the partition
table. Both rules start from the same mesh in each row.

| Room | Closer layers | Cell limit | Volume rule | Edge rule |
| --- | --- | ---: | ---: | ---: |
| CR2 | No | 35,557 | 2.387 | 2.406 |
| CR2 | Yes | 38,418 | 2.247 | 2.271 |
| CR3 | No | 52,054 | 6.146 | 6.084 |
| CR3 | Yes | 52,962 | 5.497 | 5.493 |
| CR4 | No | 49,028 | 5.771 | 5.154 |
| CR4 | Yes | 46,434 | 5.567 | 5.397 |

On CR4 without closer layers, edge marking uses 46,395 cells and nearly
matches the unrefined 5.149 dB result. The advantage over volume marking
does not establish an advantage over the original lattice. See
`benchmarks/validation/mesh/data/refined_rooms.csv` for the cell counts and hybrid errors.

## Balancing volume refinement across frequency bands

The experimental `DGOptions.residual_band_hz` setting gives each
occupied frequency interval the same total weight in volume marking.
It defaults to `None`. Set a positive width in Hz with `cut_cells=True`,
`continuous=True`, `volume_residual=True` and at least one refinement.

Intervals start at zero and exclude their upper endpoint. Skip the
constant mode. Within each interval use the mean squared wavenumber
for all fields in the volume residual. Sum the squared residuals and
divide each cell's score by the total for that interval. Add the
normalized scores before applying the usual marking fraction.
The common wavenumber makes the sum invariant to orthogonal rotations
of the fields within an interval. A mode crossing an interval boundary
can still change the ranking. The final solve uses the actual
eigenvalues of the refined mesh.

### Rigid controls

Run `python -m benchmarks.validation.mesh.edge_check --residual-band-hz 4`. For each of the
36 meshes the standard volume pass sets the cell limit for the other
rules. The table shows mean absolute relative frequency errors in
percent for the first six nonconstant modes. The box uses three grids
and the prism uses three grids at each of five rotations.

| Geometry and mass | Initial | Volume | Edge | Volume in 4 Hz bands |
|---|---:|---:|---:|---:|
| Box, consistent | 2.056 | 1.719 | 1.716 | 1.733 |
| Prism, consistent | 4.496 | 4.186 | 4.104 | 4.187 |
| Box, blended | 0.609 | 0.328 | 0.625 | 0.307 |
| Prism, blended | 2.221 | 2.402 | 2.116 | 2.416 |

### Measured rooms with fixed boundaries

Use the width of the ±2 Hz projection window from the pressure field
study below. Here the bands are disjoint. Both marking rules start from
the same snapped mesh and keep the surface fixed. Allow one pass with a
cell limit 20% above the initial count, rounded to the nearest cell.
The errors are mean absolute level differences in dB over 40 to 60 Hz
at ten source and receiver pairs after removing each mean level.

| Room | Modes | Cell limit | Initial | Volume | Volume in 4 Hz bands |
|---|---:|---:|---:|---:|---:|
| CR2 | 42 | 34,511 | 2.378 | 2.370 | 2.383 |
| CR3 | 440 | 52,189 | 5.425 | 5.529 | 5.596 |
| CR4 | 1100 | 44,260 | 5.244 | 5.449 | 5.356 |

Both rules reach the cap except for band marking on CR4 with 44,259
cells. Band marking improves on the standard volume pass in CR4 only.
All three initial meshes have smaller errors than the band pass.

```bash
python -m benchmarks.validation.mesh.dg_room_check --cut --room CR3 --sofa "$CR3_SOFA" --project \
    --continuous --scale .75 --modes 440 --blend-mass --cuda-modes --split-walls \
    --refine --edge-layers --match-wall-planes --snap-creases --cell-limit 52189 \
    --residual-band-hz 4
```

Omit `--residual-band-hz 4` for standard volume marking. Also omit
`--refine` for the initial mesh. Use the corresponding SOFA file, mode
count and cell limit for each room. See `benchmarks/validation/mesh/data/band_rigid.csv` and
`benchmarks/validation/mesh/data/band_rooms.csv` for individual runs. The latter also gives
125 Hz hybrid errors for T30 and EDT in seconds, C50 in dB and Ts in ms.

## Refining the lattice near wall intersections

Set `crease_passes` to 1, 2 or 3 in `DGOptions` with `cut_cells=True`.
The default is zero. This step runs before partition splitting, clipping
and any refinement based on the modal fields. It works with continuous
and discontinuous elements.

For each tetrahedron with air and solid samples, cast its crossing edges
towards the wall. Mark the tetrahedron if the hits have different normal
directions or a ray misses the surface. The normal check ignores winding.
Each marked cell proposes its longest edge for bisection. All tetrahedra
sharing a selected edge split together. Overlapping proposals can wait
until the next pass. Classify the new midpoints on the original fine
voxel grid and keep the air component containing the seed.

The three-pass limit allows one round of bisections along the body,
face and axis directions on a regular cubic lattice. Further subdivision
would still use the same classification grid. The final mesh must fit
`max_cells`. Temporary storage also includes solid cells and edges.

### Rigid prism

Run both commands from the repository root.

```bash
python -m benchmarks.validation.mesh.crease_check continuous.csv
python -m benchmarks.validation.mesh.crease_check discontinuous.csv --dg
```

The check uses the six lowest nonzero modes of the right triangular
prism at five rotations and three initial step limits. The exact volume
is 9 m³. All runs use closer outer layers. Each uniform comparison
selects a step from 65% to 100% of the initial limit in increments of
one percentage point. The selection minimizes the difference from the
three-pass mesh in either tetrahedron count or node count, using only
geometry. These counts determine the number of pressure unknowns for
discontinuous and continuous P1 respectively.

| Grid | Cells | Nodes | Volume (m³) | Blended P1 error | DG error |
| --- | ---: | ---: | ---: | ---: | ---: |
| Initial | 5202 | 1559 | 8.719 | 2.22% | 3.93% |
| One pass | 5689 | 1744 | 8.774 | 1.69% | 3.28% |
| Two passes | 6456 | 2009 | 8.823 | 1.27% | 2.79% |
| Three passes | 7867 | 2467 | 8.852 | 1.08% | 2.48% |
| Uniform by cells | 7710 | 2248 | 8.813 | 1.65% | 2.76% |
| Uniform by nodes | 8551 | 2472 | 8.795 | 1.69% | 2.73% |

The table gives means over 15 meshes. Three passes reduce mean absolute
relative frequency error on all 15 initial meshes for both solvers.
Against the uniform comparison with similar unknown counts, the error
decreases in 9 cases for DG and 14 for continuous P1 with mass blending.
Discrete layer counts prevent exact budget matches. The timing of the
eigensolve also depends on the shape and connectivity of the elements.
See `benchmarks/validation/mesh/data/crease_prism.csv` for the individual comparisons.

### Measured rooms

```bash
python -m benchmarks.validation.mesh.dg_room_check --cut --room CR3 --sofa PATH --project --continuous \
    --scale .75 --modes 440 --blend-mass --cuda-modes --split-walls --edge-layers \
    --crease-passes 3
```

Repeat for zero through three passes. CR2 uses 42 modes and CR4 uses
1100. The comparison below gives mean absolute relative level errors in
dB over 40 to 60 Hz and ten pairs per room. It keeps the initial spacing
fixed. It does not impose equal cell counts.

| Room | Initial | One pass | Two passes | Three passes | Cells before | Cells after three |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| CR2 | 2.264 | 2.265 | 2.310 | 2.350 | 28,759 | 43,672 |
| CR3 | 5.621 | 6.156 | 5.473 | 5.426 | 43,491 | 83,221 |
| CR4 | 5.349 | 5.302 | 5.457 | 5.403 | 36,883 | 97,760 |

CR3 improves after two and three passes. CR2 gets worse. CR4 more than
doubles its cell count after three passes with a small increase in error.
Resolving geometric corners alone gives no consistent improvement in
measured rooms. See `benchmarks/validation/mesh/data/crease_rooms.csv` for the hybrid errors.

## Projecting treatment onto the correct side of a partition

Set `match_wall_planes=True` with `cut_cells=True` and `project_walls=True`
in `DGOptions`. This changes how the damping matrix receives the area
of each imported material. It leaves the mesh and the rigid modes alone.
For thin partitions, also enable `split_walls` so cells cannot bridge
a detected partition.

When the two faces of a partition are closer than the grid spacing,
the nearest cut face can be across the wall. The new option groups
triangles by material and plane, ignoring winding. It rounds the unit
normal components in steps of 0.0001 and plane offsets in steps of 1 mm.
A cut face belongs to a plane when at least two of its three vertices
hit that plane. A missed ray contributes no vote.

Each accessible area sample uses the nearest matching face centroid
within 1.5 lattice steps. If only unmatched faces are close enough, the
solver uses the original nearest face and warns with the affected area.
The original distance and accessibility limits still apply. Coincident
sheets of the same material cannot be distinguished by this rule.

### Two-sided loss check

Run `python -m benchmarks.validation.mesh.wall_projection_check wall.csv`. The partial
partition extends 2.4 m across a 4 m by 3 m room and is 2 m high.
Each side has a unique material ID. Apply unit admittance to one side
at a time. The test pressure on that side falls linearly from one at
the back wall to zero at the opening. It vanishes on the other side.
The exact integral of squared pressure over the treated face is
4.8 / 3 = 1.6 m². The same field reflected to the other side gives zero.

The table averages both sides, four step limits and five rotations.
Misplaced area counts treated samples assigned to faces whose centroids
are across the middle plane. The last two columns give the mean absolute
error of the squared pressure integral on the treated side in m².

| Thickness | Nearest area error | Matched area error | Nearest loss error | Matched loss error |
| --- | ---: | ---: | ---: | ---: |
| 2 cm | 32.615% | 0.060% | 0.5513 | 0.0126 |
| 5 cm | 11.768% | 0.019% | 0.2354 | 0.0122 |
| 10 cm | 2.425% | 0.003% | 0.0668 | 0.0128 |

The treated side error decreases in 109 of 120 comparisons. For the
2 cm wall the mean integral from the opposite field drops from 0.544
to 0.000032 m². Both methods preserve the total 4.8 m² on each side.
This is a test of the wall matrix with prescribed pressures. It does
not measure airborne sound transmission. See `benchmarks/validation/mesh/data/projected_wall.csv`.

### Room check

Add `--match-wall-planes` to the crease refinement command above. Keep
the same number of modes for each room. The table gives mean absolute
relative level error in dB over 40 to 60 Hz. The final column is the
share of projected area that still uses the nearest face without a
matching plane.

| Room | Crease passes | Nearest | Matched | Fallback area |
| --- | ---: | ---: | ---: | ---: |
| CR2 | 0 | 2.264 | 2.263 | 2.21% |
| CR2 | 3 | 2.350 | 2.350 | 1.85% |
| CR3 | 0 | 5.621 | 5.642 | 6.37% |
| CR3 | 3 | 5.426 | 5.427 | 3.26% |
| CR4 | 0 | 5.349 | 5.304 | 24.48% |
| CR4 | 3 | 5.403 | 5.399 | 13.86% |

Matching the plane reduces the error slightly in CR4 and increases
it slightly in CR3. In all six runs the difference is below 0.05 dB.
See `benchmarks/validation/mesh/data/projected_rooms.csv` for hybrid errors and areas.

## Aligning cut vertices with model edges

Set `DGOptions(cut_cells=True, snap_creases=True, ...)` to move boundary
vertices onto creases. The default is off. Two adjacent cut nodes must
hit planes sharing a finite model edge. The edge must have exactly two
incident triangles on distinct, nonparallel planes. This can miss gaps
or T junctions in imported geometry. The closer node can move by at most
the distance between the nodes. The shortest moves take priority.

Each incident tetrahedron must keep its orientation, at least a quarter
of its original volume and half its original shape score. The score is
six times the volume divided by the cube of the RMS edge length. The
volume limit still applies. These local checks cannot guarantee that
distant parts of the surface never overlap.

Run `python -m benchmarks.validation.mesh.ridge_check prism.csv` for the same prism, steps
and rotations as the crease refinement check. The exact surface area
is 29.485 m². Each row averages 15 meshes. Errors are mean absolute
relative errors of the six lowest nonzero rigid modes.

| Crease passes | Align | Cells | Area (m²) | Blended P1 | DG |
| ---: | --- | ---: | ---: | ---: | ---: |
| 0 | Off | 5202 | 27.323 | 2.22% | 3.93% |
| 0 | On | 5202 | 28.358 | 1.52% | 2.97% |
| 3 | Off | 7867 | 28.087 | 1.08% | 2.48% |
| 3 | On | 7867 | 28.849 | 0.83% | 2.06% |

Alignment reduces frequency error in all 30 comparisons for each solver.
Connectivity and material labels are identical within each pair.
See `benchmarks/validation/mesh/data/ridge_prism.csv` for individual results.

### Quadratic checks on fixed prism meshes

Run `python -m benchmarks.validation.mesh.prism_enrichment prism.csv` for the six lowest
nonzero rigid frequencies of the same prism. The tool holds the mesh
fixed while changing the pressure space. Continuous quadratic elements
add a shared function $4 L_i L_j$ for each edge between barycentric
coordinates $L_i$ and $L_j$. The tool integrates all polynomial products
exactly using the tetrahedral moments. It uses consistent mass throughout.

The three partial enrichments each add one unknown per original vertex.
The residual ranking uses only the linear modes. For each candidate
edge and each mass-normalized mode $u$ with squared wavenumber $l$,
it squares the edge entry of $(K-lM)u$ and divides by
$l(K_{ee}-lM_{ee})$. Edges with the largest sum over the six modes
come first. This estimate ignores coupling between added functions.
The controls select the longest edges or a random subset with seed 42.

Entries are mean absolute relative frequency errors in percent.
The first row uses a regular subdivision that follows all five planes
exactly at three target steps of 0.5, 0.375 and 0.25 m. Each other row
uses those steps at five rotations, with edge layers enabled. The last
row adds three crease passes before alignment.

| Geometry | Linear | Random | Longest | Residual | Quadratic | Linear DG |
|---|---:|---:|---:|---:|---:|---:|
| Exact planes | 2.329 | 1.868 | 1.493 | 1.178 | 0.027 | 1.580 |
| Cut | 4.496 | 4.187 | 3.214 | 3.161 | 2.618 | 3.929 |
| Cut and aligned | 3.533 | 3.228 | 2.274 | 2.231 | 1.677 | 2.970 |
| Refined and aligned | 2.602 | 2.304 | 1.159 | 1.244 | 0.872 | 2.061 |

On exact planes the full quadratic error drops from 0.060% to 0.004%
as the step halves. On cut meshes the corresponding averages are 3.640%
and 1.259%. Changing the pressure space alone leaves substantial error.
The residual ranking beats the longest edges on 12 of 15 unaligned meshes
and only 7 of 15 refined and aligned meshes. There is no consistent case
for replacing length selection after crease refinement.

The exact and cut meshes have different element shapes and counts.
Quadratic frequencies still contain discretization error. Subtracting
rows cannot isolate a pure geometric error. Only the three partial
enrichments have equal numbers of unknowns on each mesh. The quadratic
calculation is a rigid reference experiment outside the rendering API.
See `benchmarks/validation/mesh/data/prism_enrichment.csv` for the frequencies and sizes.

### Partial projection under shape constraints

Set `DGOptions(cut_cells=True, snap_creases=True, partial_snap=True, ...)`
to try shorter moves for vertices that could not reach a crease.
The option defaults to off. All accepted full projections stay fixed.
The second pass considers the remaining proposals in the same order.
It bisects the step fraction eight times, keeping the largest tested
fraction that preserves the volume and shape bounds of every incident
cell. A move smaller than 1/256 of the proposed step is skipped.
The original mesh defines the bounds for both passes.

Run `python -m benchmarks.validation.mesh.partial_snap prism.csv` for the same three steps
and five orientations as the quadratic study. Each row averages 15
meshes. The frequency errors cover the first six nonzero modes. The
exact prism volume is 9 m³. Projection changes neither cell count nor
connectivity.

| Crease passes | Partial | Volume (m³) | DG | Blended P1 | Quadratic |
|---:|---|---:|---:|---:|---:|
| 0 | Off | 8.822 | 2.970% | 1.523% | 1.677% |
| 0 | On | 8.877 | 2.439% | 1.082% | 1.158% |
| 3 | Off | 8.888 | 2.061% | 0.832% | 0.872% |
| 3 | On | 8.906 | 1.915% | 0.744% | 0.741% |

Across the 30 paired comparisons, partial projection reduces error in
all 30 for DG and quadratic elements and in 28 for blended P1. At 45°
and 0.5 m without crease refinement, blended P1 error increases from
0.627% to 0.654%. See `benchmarks/validation/mesh/data/partial_prism.csv`.

The thin partition below shows a limitation. Run
`python -m benchmarks.validation.mesh.tip_check partition.csv --partial-snap` and compare
`benchmarks/validation/mesh/data/partial_partition.csv` with the aligned rows of
`benchmarks/validation/mesh/data/tip_partition.csv`. After three tip passes the mean first
mode error falls from 1.038 to 1.013 Hz, while the mean open area
increases from 0.04046 to 0.04083 m². This option cannot seal a wall
that the initial grid missed.

#### Paired BRAS comparison

Use the dodecahedron SOFA recording for each room. Set `LOGS` to an
empty directory outside the repository. Each run uses both sources and
all five receivers. The prism and partition experiments alone do not
establish an improvement on recorded room responses.

```bash
set -e
for room in CR2 CR3 CR4
do
    case "$room" in
        CR2) modes=42; sofa="$CR2_SOFA" ;;
        CR3) modes=440; sofa="$CR3_SOFA" ;;
        CR4) modes=1100; sofa="$CR4_SOFA" ;;
    esac
    for passes in 0 3
    do
        for variant in full partial
        do
            flag=""
            if [ "$variant" = partial ]; then flag="--partial-snap"; fi
            python -m benchmarks.validation.mesh.dg_room_check --cut --room "$room" --sofa "$sofa" \
                --project --continuous --scale .75 --modes "$modes" --blend-mass \
                --cuda-modes --split-walls --edge-layers --match-wall-planes \
                --snap-creases --crease-passes "$passes" $flag \
                > "$LOGS/${room}_${passes}_$variant.log"
        done
    done
done
python -m benchmarks.validation.mesh.partial_rooms partial_rooms.csv "$LOGS"/*.log
```

The report pairs runs by room and crease passes. It requires equal cell
counts, equal numbers of full projections and equal imported area at the
precision printed by the solver. The `extra` column counts partial moves.
`mapped_m2` is the area transferred to the mesh and `near_m2` is the
area assigned by proximity when plane matching fails. Both values are
rounded in the logs. The wave error covers relative levels from 40 to
60 Hz. The other four errors compare hybrid responses at 125 Hz.

The table gives mean absolute spectral error in dB across ten pairs
per room. Each comparison uses the same full projections. The last
column counts additional vertices moved partway towards a crease.

| Room | Crease passes | Full only | With partial moves | Extra moves |
|---|---:|---:|---:|---:|
| CR2 | 0 | 2.378 | 2.393 | 174 |
| CR2 | 3 | 2.420 | 2.434 | 355 |
| CR3 | 0 | 5.425 | 5.401 | 436 |
| CR3 | 3 | 5.623 | 5.602 | 1226 |
| CR4 | 0 | 5.244 | 5.334 | 653 |
| CR4 | 3 | 5.235 | 5.215 | 1962 |

Partial moves reduce the mean error in three of six comparisons.
The largest change is an increase of 0.091 dB in CR4 with no crease
refinement. In that case 1370 m² of the 5596 m² transferred to the
mesh use proximity because plane matching fails. Both runs have the
same reported fallback area. The measured rooms give no consistent
advantage for partial moves despite the lower rigid prism errors.
See `benchmarks/validation/mesh/data/partial_rooms.csv` for all five error measures.

#### Where the plane match fails

Run `python -m benchmarks.validation.mesh.wall_coverage coverage.csv` to account for each
material on the full projection control meshes. The tool checks the
sum against the original triangle area and the assigned area against
the actual wall patches. All areas are in square metres.

| Room | Passes | No nearby air | No nearby face | No matching plane | Plane too far | Matched |
|---|---:|---:|---:|---:|---:|---:|
| CR2 | 0 | 2.337 | 0 | 1.733 | 2.670 | 194.83 |
| CR2 | 3 | 2.337 | 0 | 1.478 | 2.206 | 195.54 |
| CR3 | 0 | 0.718 | 0.006 | 91.832 | 84.146 | 2586.32 |
| CR3 | 3 | 0.718 | 0 | 40.668 | 49.164 | 2672.48 |
| CR4 | 0 | 255.557 | 0 | 1012.81 | 357.34 | 4225.62 |
| CR4 | 3 | 255.557 | 0 | 613.73 | 161.14 | 4820.90 |

The first two categories receive no wall patch. The air search uses
2.5 classification voxels and the face search uses 1.5 target steps.
A patch can lack nearby air when buried in solid geometry. The next
two categories use the nearest face. A plane is represented when at
least two vertices of a cut face hit it with the same material.
This criterion can miss a wall even when triangles lie nearby.

In CR4 the white panels alone account for 688.28 m² without a matching
plane before refinement and 486.45 m² afterwards. Increasing the search
radius cannot recover those missing planes. See
`benchmarks/validation/mesh/data/wall_coverage.csv` for the breakdown by material.

### Refining around poorly sampled panels

Set `DGOptions(cut_cells=True, panel_passes=3, ...)` to refine the
volume near wall patches with few intersections. The default is zero.
One to three passes run after crease refinement and before splitting
edges through partitions. Neither the material name nor the measured
response influences selection.

Each pass casts edges from their air endpoints. A sheet hit twice on
the same edge counts once per material plane. The solver samples each
wall at the centroids of equal-area pieces with maximum side length
half the initial target step. A sample with fewer than two cuts on its
plane within one target step marks the closest tetrahedron with an air
vertex, if its centroid lies within that same radius. Compatible longest
edges are bisected with their incident cells. The original classification
grid stays fixed. Two nearby hits do not guarantee a shared cut face.

On the rigid prism, these are mean absolute relative frequency errors
for the six lowest nonzero modes over 15 meshes. All rows use full
crease projection. The last column also allows partial moves.

| Refinement | Mean cells | DG | Blended P1 | Quadratic | Blended P1 with partial moves |
|---|---:|---:|---:|---:|---:|
| None | 5202 | 2.970% | 1.523% | 1.677% | 1.082% |
| Three crease passes | 7867 | 2.061% | 0.832% | 0.872% | 0.744% |
| Three panel passes | 5737 | 2.188% | 0.913% | 1.013% | 0.689% |

These are different mesh budgets. Three panel passes give lower errors
than the initial grid for all three pressure spaces on average. Three
crease passes give smaller errors for all three with full moves alone.

The table below gives the area in m² assigned by proximity after plane
matching fails. These runs use the same material planes, classification
grid and search distances as the full projection controls above.

| Room | Initial | One panel pass | Two | Three | Three crease passes |
|---|---:|---:|---:|---:|---:|
| CR2 | 4.40 | 2.24 | 1.98 | 1.83 | 3.68 |
| CR3 | 175.98 | 96.24 | 75.26 | 57.64 | 89.83 |
| CR4 | 1370.15 | 1099.22 | 922.42 | 719.71 | 774.88 |

For CR4 white panels the area with no matching plane drops from
688.28 to 456.09 m². A further 21.75 m² has a plane beyond the search
radius after three passes. Refining does not recover the 255.56 m² of
room surfaces outside the air search.

The spectral comparison uses the same ten pairs, fixed mode counts
and 40 to 60 Hz level errors in dB as the partial projection study.
All runs below keep full moves only and use zero crease passes.

| Room | Initial | One panel pass | Two | Three | Cells before | Cells after three |
|---|---:|---:|---:|---:|---:|---:|
| CR2 | 2.378 | 2.413 | 2.368 | 2.423 | 28759 | 33710 |
| CR3 | 5.425 | 6.147 | 5.744 | 5.514 | 43491 | 95622 |
| CR4 | 5.244 | 5.444 | 5.617 | 5.277 | 36883 | 85939 |

Only one of nine comparisons reduces spectral error relative to the
initial grid. Better surface coverage does not predict accuracy of
the pressure response at individual positions. These comparisons
change both the cells and the projected wall patches.

To reproduce the prism and area measurements, use the commands below.
Each area file gives one row per material. The last five columns use m².

```bash
python -m benchmarks.validation.mesh.partial_snap panel_prism.csv --panel-passes 3
for n in 1 2 3
do
    python -m benchmarks.validation.mesh.wall_coverage "coverage_$n.csv" --panel-passes "$n" --creases 0
done
```

For the nine room runs use the paired BRAS command above with a new
empty log directory. Replace the two inner loops with a single loop
over `n` from 1 through 3. Replace `--crease-passes "$passes" $flag`
with `--panel-passes "$n"` and log to `"$LOGS/${room}_$n.log"`.
Run `python -m benchmarks.validation.mesh.partial_rooms --panels panel_rooms.csv "$LOGS"/*.log`.
The files in `benchmarks/validation/mesh/data/` are `panel_prism.csv`, `panel_coverage.csv`
and `panel_rooms.csv`. The coverage file groups the three runs by room.

### Separating mesh changes from the placement of wall losses

The following controls reuse the same rigid modes, source loads and
receiver probes for three loss models on each mesh. The plane model
uses the material plane assignment above. The nearest model maps each
sample to the closest face. The tool checks that the two meshes have
identical coordinates and connectivity and the same projected area per
material. Only the distribution of that area can change.

The uniform control replaces the entire velocity damping matrix with
a scalar times the identity. The scalar is the mean diagonal entry of
the initial plane model over all retained modes including DC. It stays
fixed for the four meshes of a room. This removes spatial dependence
and coupling from the damping operator. It is an experiment outside
the rendering API. All three models use the same source filters and
60 Hz crossover. The plane model reproduces the mean errors of all
twelve hybrid controls within 0.000001 dB.

Each entry below is a mean absolute difference between **predicted**
spectra after removal of their mean levels, in dB over 40 to 60 Hz and
ten positions. The first column compares zero and three panel passes
with plane matching. The second changes only the loss assignment on the
three-pass mesh. The last compares zero and three passes with the same
uniform damping.

| Room | Mesh and plane losses | Plane to nearest | Mesh with fixed damping |
|---|---:|---:|---:|
| CR2 | 0.182 | 0.002 | 0.171 |
| CR3 | 4.545 | 0.441 | 4.205 |
| CR4 | 3.754 | 0.277 | 4.363 |

Large changes persist with fixed damping in both large rooms. The
experiment cannot separate changes in rigid frequencies, mode shapes
and interpolation at the probes. The columns are separate interventions
and cannot be added as contributions to an error budget.

In CR4 six of ten errors against the recordings decrease after three
passes with plane matching. LS2-MP3 improves from 3.980 to 3.114 dB,
while LS1-MP1 worsens from 5.038 to 6.655 dB. The mean rises from
5.244 to 5.277 dB. The number of nonconstant rigid modes up to 60 Hz
changes from 303 to 319. Nine of the latter have an effective volume
below 1% of the mesh volume, compared with one on the initial grid.
Only two of those nine are between 40 and 60 Hz. A concentration of
pressure alone does not establish that a mode is spurious.

For cell volume $V_i$ and squared pressure integrated with the local
mass matrix $m_i = u_i^T M_i u_i$, the effective volume is
$(\sum_i m_i)^2 / \sum_i (m_i^2 / V_i)$. A spatially constant field
gives the entire mesh volume. The reported rank orders the frequencies
within each mesh. It does not identify a mode across different meshes.

Run the following commands on a CUDA node with the same SOFA inputs.
Use a separate output directory for each study.

```bash
for room in CR2 CR3 CR4
do
    case "$room" in
        CR2) sofa="$CR2_SOFA" ;;
        CR3) sofa="$CR3_SOFA" ;;
        CR4) sofa="$CR4_SOFA" ;;
    esac
    python -m benchmarks.validation.mesh.panel_response "$room" "$sofa" "$OUT/$room-response.csv"
    python -m benchmarks.validation.mesh.panel_modes "$room" "$OUT/$room-modes.csv"
done
python -m benchmarks.validation.mesh.panel_summary "$OUT/summary.csv" "$OUT"/CR?-response.csv
```

In `benchmarks/validation/mesh/data/panel_response.csv` and `benchmarks/validation/mesh/data/panel_summary.csv`,
`mae_db` uses the recording, `shift_db` uses the initial mesh with the
same loss model and `wall_db` uses the plane model on the same mesh.
Wins count strict improvements over the initial mesh for that loss model.
`benchmarks/validation/mesh/data/panel_modes.csv` lists nonconstant rigid frequencies below
70 Hz, effective volumes and the largest fraction of modal mass in one
cell. The combined files concatenate the three rooms in numerical order.

### Do the source and receiver weights change?

For continuous P1, sum the barycentric weights from all touching cells
at each vertex. Compare these sums by exact vertex coordinates so that
renumbering has no effect. The check rejects a probe if any contributing
vertex shares its position with a different node, as can happen on a
thin partition. It checks constant and linear reproduction at each port.

The two source loads and all fifteen receiver probes keep identical
weights in CR2 and CR3 at every pass. In CR4 only MP5 changes, at both
ears and the centre. Keeping a pair requires identical weights at its
source and all three receiver probes. The table gives mean absolute
spectral changes in dB from zero to three passes on these pairs only,
using the same 40 to 60 Hz spectra as above.

| Room | Pairs kept | Plane losses | Fixed damping |
|---|---:|---:|---:|
| CR2 | 10 | 0.182 | 0.171 |
| CR3 | 10 | 4.545 | 4.205 |
| CR4 | 8 | 4.032 | 4.657 |

With damping and interpolation fixed, the large shifts in CR3 and CR4
still occur. This leaves the rigid frequencies and the modal pressures
at the shared vertices to investigate, including the effect of retaining
a finite number of modes. This check cannot isolate the contribution
of interpolation at MP5 in CR4.

```bash
python -m benchmarks.validation.mesh.panel_probes "$OUT/probes.csv" --responses benchmarks/validation/mesh/data/panel_response.csv
```

The command prints the room, pass count, number of pairs and both shifts.
In `benchmarks/validation/mesh/data/panel_probes.csv`, receiver suffixes 0, 1 and 2 denote the
left ear, right ear and centre. The column `weight_l1` sums absolute
weight differences over the union of vertex positions. The column
`moment_m2` gives the spectral norm of the change in the second spatial
moment in square metres.

### Tracking pressure fields through panel refinement

Compare zero and three passes on tetrahedra with exactly the same four
corner coordinates. Align their corners before taking inner products
with the blended P1 mass matrix. These cells cover 94.3%, 65.1% and
68.1% of the original volumes of CR2, CR3 and CR4. All field comparisons
below apply only to this common region.

For each initial mode from 40 to 60 Hz, find the largest squared
correlation (modal assurance criterion, MAC) with any retained
nonconstant mode on the refined mesh. Also project the initial pressure
onto the span of refined modes within each frequency radius. For a vector
of inner products $p$, refined Gram matrix $G$ and initial squared norm
$m$ on the shared cells, the captured fraction is $p^T G^+ p / m$.
The pseudoinverse drops singular values at or below $10^{-10}$ times
the largest. Using the full Gram matrix accounts for the loss of
orthogonality on the restricted region.

| Room | Initial modes | Median best MAC | Median ±0.5 Hz | Median ±2 Hz | Median ±5 Hz |
|---|---:|---:|---:|---:|---:|
| CR2 | 5 | 0.99990 | 0.99993 | 0.99993 | 0.99997 |
| CR3 | 84 | 0.447 | 0.702 | 0.938 | 0.977 |
| CR4 | 195 | 0.270 | 0.662 | 0.933 | 0.982 |

Within ±2 Hz the median numbers of refined modes are 2, 18 and 46.
The span captures at least 90% of the restricted energy for 5, 63 and
165 initial modes respectively. The large rooms retain much of the
spatial pattern in groups of nearby modes even when individual matches
are poor. Larger spans have more freedom to represent a field. This
one-way projection gives no guarantee of accurate resonance frequencies
or pressure at a particular microphone.

For a separate frequency exchange, require mutual best matches, MAC
of at least 0.90 and at least half the total modal mass on the common
cells on both sides. Exchange the squared angular frequencies of all
such pairs, including those outside the band. Keep the pressure fields
on their own meshes and use the fixed uniform damping above. Compare
mean-free spectra over 40 to 60 Hz for the pairs with unchanged probes.
Forward starts on the initial mesh and reverse starts on the refined
mesh. Each shift is relative to its own starting spectrum, in dB.

| Room | Matches in band | All matches | Full shift | Forward | Reverse |
|---|---:|---:|---:|---:|---:|
| CR2 | 5/5 | 41/41 | 0.171 | 0.080 | 0.078 |
| CR3 | 1/84 | 16/439 | 4.205 | 0.046 | 0.125 |
| CR4 | 0/195 | 11/1099 | 4.657 | 0.00023 | 0.00023 |

In CR2 the forward exchange leaves a 0.147 dB gap to the refined
spectrum. In CR3 and CR4 the exchange covers too few modes to estimate
the overall effect of frequency changes. In particular, the small
forward shift in CR4 says little about its 195 unmatched modes in band.

Run on a CUDA node with an existing output directory.

```bash
for room in CR2 CR3 CR4
do
    python -m benchmarks.validation.mesh.panel_overlap "$room" "$OUT/$room"
done
```

The three `benchmarks/validation/mesh/data/panel_overlap_*.csv` files concatenate the room
outputs in numerical order with one header. The modes file lists the
best candidate for each initial mode and flags accepted exchanges.
The span file gives each projection and its mode count. The pairs file
includes all ten positions. Exclude MP5 for CR4 when reproducing the
table. The two gap columns compare each exchanged spectrum with the
original spectrum on the opposite mesh.

## Local refinement at partition tips

With `cut_cells=True` and `split_walls=True`, set `tip_passes` from 0
(the default) to 3. An air triangle with one obstructed side can wrap
around a partition tip. Each pass marks the longest unobstructed side
of such triangles. The mesh bisects compatible edges, samples the new
vertices on the voxel grid and repeats the wall intersection test.

Run `python -m benchmarks.validation.mesh.tip_check partition.csv`. The 2 cm partition above
is tested at 0°, 17°, 33°, 45° and 73° with maximum steps of 48, 35,
27 and 21 cm. The table averages the 20 cases with closer outer layers.
The first mode error uses continuous P1 with mass blending and the
21.56 Hz half-room reference. Open area measures the part of the 4.8 m²
wall midplane occupied by air. It sums tetrahedron sections clipped at
the end of the wall, including cells that extend into the doorway.

| Tip passes | Cells | Open area (m²) | Mode error (Hz) | Aligned (m²) | Aligned (Hz) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 18875 | .0851 | 1.345 | .0975 | 1.278 |
| 1 | 18988 | .0598 | 1.320 | .0643 | 1.259 |
| 2 | 19085 | .0402 | 1.125 | .0505 | 1.063 |
| 3 | 19201 | .0343 | 1.101 | .0405 | 1.038 |

Alignment increases mean open area even though it reduces mode error.
The refinement still leaves gaps. At 0° and 21 cm, two passes reduce
the number of cells crossing the midplane entirely below the tip from
72 to zero. At 33° and 48 cm the count rises from zero to 30. The
count excludes cells spanning the tip and depends on cell size.
See `benchmarks/validation/mesh/data/tip_partition.csv` for both measures.

### Comparison at similar node counts

Run `python -m benchmarks.validation.mesh.tip_budget budget.csv`. For each of the 20 cases
without alignment, compare three tip passes with a uniform grid. Try
100% down to 90% of the initial step in increments of one percentage
point. Choose the grid closest in node count before solving either
eigenproblem. Keep the larger step on ties. The initial step wins
17 of 20 selections because the number of grid layers is discrete.

| Method | Mean nodes | Mean cells | Open area (m²) | Mode error (Hz) |
| --- | ---: | ---: | ---: | ---: |
| Uniform | 5403 | 18948 | .0929 | 1.401 |
| Three tip passes | 5484 | 19201 | .0343 | 1.101 |

The adaptive mesh uses 1.5% more pressure unknowns on average.
For each metric it improves 10 cases, ties four and worsens six at
the reported precision. See `benchmarks/validation/mesh/data/tip_budget.csv`.

### Effect of alignment and tip refinement on measured rooms

Run the following command with the dodecahedron SOFA file for each room.
Use 42 modes for CR2, 440 for CR3 and 1100 for CR4.

```bash
python -m benchmarks.validation.mesh.dg_room_check --cut --room CR3 --sofa PATH --project --continuous \
    --scale .75 --modes 440 --blend-mass --cuda-modes --split-walls --edge-layers \
    --match-wall-planes
```

Compare the baseline with `--crease-passes 3`, `--tip-passes 2` and
`--tip-passes 3` separately. Repeat each with `--snap-creases`. Each
pair below gives the mean absolute relative level error in dB before
and after alignment over 40 to 60 Hz and ten source and receiver pairs.

| Room | Baseline | Three crease passes | Two tip passes | Three tip passes |
| --- | --- | --- | --- | --- |
| CR2 | 2.263 / 2.378 | 2.350 / 2.420 | 2.265 / 2.381 | 2.264 / 2.380 |
| CR3 | 5.642 / 5.425 | 5.427 / 5.623 | 5.755 / 5.523 | 5.781 / 5.557 |
| CR4 | 5.304 / 5.244 | 5.399 / 5.235 | 5.178 / 5.148 | 5.189 / 5.161 |

Alignment helps CR4 and worsens CR2. In CR3 the direction depends on
the refinement. Boundary cuts remain approximate. For example, the
aligned CR3 baseline uses nearest faces for 176 m² without matching
planes. See `benchmarks/validation/mesh/data/ridge_rooms.csv` and `benchmarks/validation/mesh/data/tip_rooms.csv`
for cell counts and hybrid errors.

## Refining the rims of narrow wall faces

Set `DGOptions.rim_passes` to an integer from 0 to 6 with
`cut_cells=True`. Zero disables the feature and is the default.
This step runs before other lattice refinement and partition splitting.
It can find the end of a thin wall even when none of the initial air
edges crosses that wall.

For each material plane, sum triangle area $A$ and the length $L$ of
shared edges with exactly two incident triangles on distinct, nonparallel
planes. Ignore coplanar seams. For a long thin rectangle with four such
edges, $2A/L$ approaches its width. Select edges on planes where
$4A < hL$, with $h$ the initial step limit. Disconnected coplanar
surfaces of the same material contribute to the same totals. Open
sheets without shared creases cannot trigger this rule.

Sample selected segments at intervals of at most $h/4$. On pass $j$,
starting at zero, mark tetrahedra with an air vertex and a centroid
within $h 2^{-j/3}$ of a sample. Bisect compatible longest edges,
classify the new vertices and check air connectivity after the final
pass. The finer mesh can exceed the cell limit in cluttered rooms.

### Thin wall at similar node counts

Run `python -m benchmarks.validation.mesh.tip_budget budget.csv --rim-passes 3` for the
same 20 partition cases as above. Keep the closer outer layers and
partition splitting. Leave tip passes and alignment off. Compare
uniform steps from 100% down to 70% in two percentage point increments.
Choose the closest node count before solving. The largest relative
node count difference from the chosen uniform grid is 10.1%.

| Method | Mean nodes | Mean cells | Open area (m²) | Mode error (Hz) |
|---|---:|---:|---:|---:|
| Uniform | 6826 | 24537 | 0.1034 | 1.350 |
| Three rim passes | 6811 | 23611 | 0.0203 | 0.968 |

Rim refinement reduces air area through the partition in 13 cases,
ties three and increases it in four. It reduces absolute error against
the 21.56 Hz reference in 15 cases and increases it in five. The
individual results are in `benchmarks/validation/mesh/data/rim_budget.csv`.

### Measured rooms

Use the preceding room command with `--snap-creases --rim-passes 3`
and no tip or crease passes. Use `--cell-limit 240000` for CR3 and CR4
at three passes. Both exceed the tool's usual limit of 120,000 cells.
Repeat with one and zero rim passes. All errors are in dB over 40 to
60 Hz for the ten pairs. The last column gives the number of tetrahedra
at three passes.

| Room | Initial | One pass | Three passes | Cells |
|---|---:|---:|---:|---:|
| CR2 | 2.378 | 2.381 | 2.401 | 53,357 |
| CR3 | 5.425 | 6.164 | 5.786 | 125,177 |
| CR4 | 5.244 | 5.525 | 5.012 | 129,115 |

Only CR4 improves over the initial mesh and it uses 3.5 times as many
cells. In CR3 the area needing nearest-face assignment drops from
176 to 56.57 m² even though the spectral error increases. See
`benchmarks/validation/mesh/data/rim_rooms.csv` for this area, cell counts and 125 Hz
hybrid errors. The three rooms give no basis for enabling the option
by default.

### Scaling the search radius to each tetrahedron

Set `DGOptions.local_rim_radius=True` with `cut_cells=True` and positive
`rim_passes` to account for uneven cell sizes after compatible splits
and near the outer wall layers. The default is false. At each pass the
local rule marks a cell if the closest rim sample to its centroid lies
within the root mean square distance from that centroid to the four
vertices. It keeps the same rim samples and longest edge splits.
This distance is a size estimate. A rim can cross a tetrahedron near
a vertex without triggering refinement.

Run `python -m benchmarks.validation.mesh.tip_budget budget.csv --rim-passes 3 --local-rim-radius`
for the 20 partition cases. The uniform grid is selected again for
each case. Its node count differs by at most 7.4% from the local mesh.

| Method | Mean nodes | Mean cells | Open area (m²) | Mode error (Hz) |
|---|---:|---:|---:|---:|
| Uniform | 6454 | 23046 | .0924 | 1.318 |
| Local radius | 6434 | 22240 | .0203 | 1.024 |

Compared with the matched uniform grids, the local rule reduces open
area in 14 cases, ties three and increases it in three. It reduces
mode error in 13 cases and increases it in seven. Compared with the
preceding three passes using a common radius, all 20 meshes have
fewer nodes and larger mode errors. Open areas agree to nine decimal
places in each case.

For BRAS, add `--local-rim-radius` to the three-pass room command
above. The tool's usual limit of 120,000 cells now suffices. The last
two columns give mean absolute relative level errors in dB over 40
to 60 Hz with the common and local radii.

| Room | Common cells | Local cells | Common error | Local error |
|---|---:|---:|---:|---:|
| CR2 | 53,357 | 48,480 | 2.401 | 2.403 |
| CR3 | 125,177 | 110,084 | 5.786 | 5.748 |
| CR4 | 129,115 | 113,391 | 5.012 | 5.212 |

The local rule saves 9 to 12% of the cells. CR3 still has higher error
than the initial mesh. CR4 retains little of the improvement obtained
with a common radius. See `benchmarks/validation/mesh/data/local_rim_budget.csv` and
`benchmarks/validation/mesh/data/local_rim_rooms.csv` for the individual partition runs,
nearest-face areas and hybrid errors.

### Discontinuous pressure on the same partition meshes

Run `python -m benchmarks.validation.mesh.dg_rim_modes modes.csv` for the five angles and
the two coarsest steps, 48 and 35 cm. Each mesh is built once. Both
linear formulations use a consistent mass matrix here. The continuous
formulation shares a pressure value at each vertex. The discontinuous
formulation has four unknowns per tetrahedron and uses a symmetric
interior penalty. The comparison holds geometry fixed. The numbers of
unknowns differ substantially.

Errors are mean absolute deviations of the first nonzero mode from
21.56 Hz across ten meshes per row. Times are medians for three rigid
modes, including the zero mode, on a Grace CPU with single-threaded
OpenBLAS. They cover the basis call and exclude mesh construction.

| Rim rule | Continuous error (Hz) | DG error (Hz) | Continuous (s) | DG (s) |
|---|---:|---:|---:|---:|
| Initial | 1.694 | 1.293 | .035 | 1.444 |
| Common radius | 1.198 | .729 | .051 | 2.327 |
| Local radius | 1.276 | .750 | .045 | 1.846 |

Discontinuous pressure gives the smaller error on 29 of 30 meshes.
Both three-pass rules improve the DG frequency in eight of ten cases
relative to the initial mesh. With the local radius, the mean number
of unknowns is 3,365 for continuous pressure and 43,696 for DG.
The timing difference limits the benefit for large modal bases.
The BRAS results above use continuous pressure. This rigid partition
test cannot establish a similar gain for damped rooms. Individual
frequencies and timings are in `benchmarks/validation/mesh/data/local_rim_modes.csv`.

### Ordering the discontinuous pressure unknowns

Set `DGOptions(nested_dissection=True, ...)` to change the sparse
factorization order for discontinuous CPU modes. The default is false.
The option also works with `AcousticDG.basis`. It requires neither
cut cells nor a particular refinement rule. Continuous fields and
the dense CUDA eigensolver use different matrices and reject this option.

Each tetrahedron has four pressure unknowns. Only face neighbours
couple different tetrahedra. The algorithm projects the cell centres
onto their longest principal axis and smooths this coordinate along
the face graph for 24 steps. Each neighbour contributes one fifth of
its value and the cell retains the remaining weight. A thin partition
therefore blocks smoothing between nearby cells on opposite sides.

Among splits in the middle third of the sorted cells, choose the one
crossing the fewest faces. Reserve the smaller of the two sets of
cells touching those faces. Order both interiors recursively before
the reserved cells. Groups of fewer than 96 cells keep their incoming
order. The shifted matrix uses this permutation for both rows and
columns. Each solve restores the original order, including for the
extra static loads at sources and receivers. Floating point roundoff
can change the returned modes. The option leaves the mesh unchanged.

Run `python -m benchmarks.validation.mesh.dg_rim_modes order.csv --compare-orders` on the
same 30 partition meshes. Each timing covers a fresh three-mode basis
including sparse assembly. The two orderings alternate which runs first
between step sizes. Speed ratios are paired before taking the median.

| Step | Default median (s) | Nested median (s) | Median speed ratio | Faster cases |
|---|---:|---:|---:|---:|
| 48 cm | 1.057 | .914 | 1.15 | 12 of 15 |
| 35 cm | 3.821 | 2.244 | 1.60 | 15 of 15 |

Across all cases the largest absolute frequency difference for either
nonzero mode was below 4e-12 Hz. The pressure check uses normalized
wall admittance .02, two sources and three receivers over half a second
at 2 kHz. The relative norm of the difference over all six responses
was below 2e-12 in every case. See `benchmarks/validation/mesh/data/dg_order_partition.csv`.

#### Many sources and receivers

Run `python -m benchmarks.validation.mesh.dg_order_check CR2 ports.csv` and repeat for CR3
and CR4. The test uses the same cut meshes and deterministic interior
points as `benchmarks/validation/mesh/dg_ports.py`. The first eight points serve as sources
and the next 64 as receivers. All 72 static loads supplement 12 rigid
modes. These are numerical checks with synthetic positions. The small
bases do not cover the full comparison band in the larger rooms.

The table gives median times in seconds over three trials on a Grace
CPU with one OpenBLAS thread. The factorization time is part of the
basis time. Basis times include ordering, matrix assembly, eigenmode
extraction and static corrections. They exclude mesh generation and
pressure synthesis.

| Room | Cells | Default LU | Nested LU | Default basis | Nested basis |
|---|---:|---:|---:|---:|---:|
| CR2 | 28,759 | 32.31 | 9.35 | 41.93 | 16.10 |
| CR3 | 43,491 | 22.52 | 15.09 | 32.88 | 24.71 |
| CR4 | 36,883 | 42.21 | 18.71 | 53.41 | 28.03 |

Over 250 ms at 8 kHz the largest relative pressure difference for
any of the 512 pairs per room was below 1e-11. The number of stored
factor entries dropped from 132 to 74 million in CR2. See
`benchmarks/validation/mesh/data/dg_order_ports.csv` for the individual runs.

#### Measured rooms with matched meshes

Use the dodecahedron SOFA file for each room. Supply 42, 440 and 1,100
modes for CR2, CR3 and CR4 respectively. Use consistent mass throughout.

```bash
export AURALIS_SYNTH_BACKEND=cuda AURALIS_CALIBRATION_BACKEND=cuda
python -m benchmarks.validation.mesh.dg_room_check --cut --room CR2 --sofa PATH --project --modes 42 \
    --split-walls --edge-layers --match-wall-planes --snap-creases
```

Repeat with `--nested-dissection`. For the continuous comparison append
`--continuous --cuda-modes` to the original command. The first two
columns give mean absolute relative level error in dB over 40 to 60 Hz
and ten measured pairs. The last two give wave precomputation time in
seconds for discontinuous CPU modes. Each configuration ran once.

| Room | Continuous | DG | Default (s) | Nested (s) |
|---|---:|---:|---:|---:|
| CR2 | 2.677 | 2.433 | 17.2 | 9.7 |
| CR3 | 7.006 | 6.245 | 155.8 | 154.0 |
| CR4 | 6.721 | 6.114 | 599.3 | 573.5 |

Changing the ordering moved each DG error by less than 3e-11 dB.
The speed advantage shrinks with large mode counts. Discontinuous
pressure improves all three errors on these coarse meshes, at a high
cost. Continuous modes on a GB200 took 3.2 to 4.6 seconds. Finer
continuous meshes with blended mass can give smaller errors still.
These runs use the existing fitted BRAS manifests. They isolate solver
differences and cannot establish a blind advantage over another engine.
See `benchmarks/validation/mesh/data/dg_order_rooms.csv` for wave times and hybrid errors.

## Separate scattering paths per octave

Set `engine={"octave_scattering": True}` in a simulation or use
`BakeConfig(octave_scattering=True)`. The default shares a path across the seven
octaves. A diffuse or specular bounce then depends on the mean scattering across
bands. This can change the energy in one octave when only the other six change.

The option traces each octave with its own losses, scattering and source directivity.
Each octave starts with the same random seed. The image sources and wave solver
stay unchanged. The option applies to point receivers, grids and moving sources.
Each band uses `n_rays` paths. The trace statistics count all seven batches.
The time estimate charges the full broadband cost for each path, so it can be high.

### Reflection from one floor

Run `python -m benchmarks.validation.rendering.scattering_check floor.csv --cuda` from an installed checkout.
Omit `--cuda` for the native CPU tracer. Only the floor reflects in an 8 by 8 by 4 m
box. The source and receiver are 2 m apart and both 1 m above the floor.
Scattering rises in equal steps from zero at 125 Hz to one at 8 kHz.
The test disables reflection-based scattering and excludes the direct path.
The reference combines the solid angle of the reflected receiver sphere with
a numerical integral of Lambertian reflection over the floor.

The table gives mean absolute relative energy error over seven octaves and three
seeds on CUDA. The raw energies are in `benchmarks/validation/rendering/data/scattering_floor.csv`.

| Path selection | Total paths per seed | Error |
|---|---:|---:|
| Shared | 2,000,000 | 24.42% |
| Separate, similar path count | 1,999,998 | 2.77% |
| Separate, same rays per octave | 14,000,000 | 0.74% |

### Room decay and clarity

The room runs keep the original materials and reflection-based scattering.
Run `benchmarks/bras/rooms/room_protocol.py` for CR1 and CR3 with and without
`--engine '{"octave_scattering":true}'`. For CR2 and CR4 use the chart and SOFA
inputs of {doc}`solver-options` with `benchmarks/bras/rooms/room_curves.py` and repeat with
`--octave-scattering`. All runs used `--workers 5` on one GB200 per run.
Both CR4 runs reached the subgrid memory limit and used subdivision factor two.

Each entry gives the shared result followed by the separate result.
Errors are mean absolute differences from the recordings by position and octave
from 500 Hz through 4 kHz. CR1 has four pairs and the others have ten each.
See `benchmarks/validation/rendering/data/scattering_rooms.csv` for signed biases and further metrics.
To rebuild this table, pass all eight result files to
`python -m benchmarks.validation.rendering.scattering_check rooms.csv --rooms run_*.json`.
The elapsed times include the wave solver on a shared node.

| Room | T30 (ms) | EDT (ms) | C50 (dB) | Time (s) |
|---|---:|---:|---:|---:|
| CR1 | 354 / 349 | 378 / 357 | 1.798 / 1.717 | 21.1 / 24.2 |
| CR2 | 122 / 117 | 106 / 103 | .771 / .772 | 18.6 / 23.9 |
| CR3 | 131 / 144 | 140 / 153 | 1.241 / 1.236 | 20.6 / 26.4 |
| CR4 | 310 / 308 | 292 / 308 | 1.220 / 1.209 | 39.2 / 48.8 |

The CR4 T30 bias stays close to +0.31 s. The large improvement for one reflection
does not carry over to all rooms. The comparison with published Treble curves
uses errors on room means, which can hide errors at individual seats.

| Mean curve error | Published Treble | Shared | Separate |
|---|---:|---:|---:|
| CR2 EDT (s) | .141 | .166 | .166 |
| CR2 Ts (ms) | 13.01 | 8.65 | 8.55 |
| CR2 C50 (dB) | .858 | .780 | .778 |
| CR4 EDT (s) | .220 | .334 | .338 |
| CR4 Ts (ms) | 16.79 | 23.03 | 23.25 |
| CR4 C50 (dB) | .995 | 1.344 | 1.315 |
| CR4 D50 | .049 | .064 | .063 |

Auralis has smaller errors for CR2 Ts and C50. The published curves have smaller
errors for CR2 EDT and all four CR4 quantities. These data do not establish an
overall advantage for either engine across rooms.

## Wall losses along late paths

`benchmarks/validation/rendering/loss_check.py` measures which walls the energy reaching the receiver has
encountered. It replays the native tracer with the same seeds and slightly lower
energy reflection factors. A path with $n$ contacts with a material loses a factor
$\exp(-nh)$ when its reflection factor is multiplied by $\exp(-h)$.
The negative derivative of log received energy at $h=0$ therefore counts contacts
weighted by received energy. The script uses a second-order forward difference
with $h=0.002$. It repeats the probe for the seating alone and for all walls.
A lossless, unscored 8 kHz band prevents early termination by Russian roulette.

The window runs from 15 to 35 dB below the initial energy in the predicted
Eyring decay. The spacing estimate divides mean flight distance by mean contact
count plus one, including both end segments. Each pair has equal weight.
This is a receiver statistic. The mean chord $4V/S$ describes a diffuse field
sampled at the walls. The two averages can differ even for a closed mesh.

Run the following command for CR3 and CR4. Repeat CR4 with `chart` and `initial`
in place of `manifest`. Each run checks the material tables and uses three seeds,
ten omnidirectional pairs and 30,000 rays per pair. Only stochastic reflections
enter the decay. The control runs use the same geometry. The uniform case
spreads the same total absorption over all surfaces. The diffuse case scatters
every reflection. The distance case moves the area-averaged Eyring wall loss
into a constant loss per metre. No measured decay enters the calculation.

```bash
python -m benchmarks.validation.rendering.loss_check losses.csv --room CR4 --materials manifest --cuda
```

At 1 kHz the results in `benchmarks/validation/rendering/data/loss_rooms.csv` give the following means.

| Quantity | CR3 | CR4 |
|---|---:|---:|
| Seating share of area | 6.47% | 9.53% |
| Seating share of contacts | 8.09% | 9.50% |
| Mean chord (m) | 4.82 | 5.92 |
| Late path spacing (m) | 6.03 | 8.36 |
| Eyring (s) | 1.330 | 2.095 |
| Traced T30 (s) | 1.492 | 2.364 |
| Uniform T30 (s) | 1.511 | 2.600 |
| Diffuse T30 (s) | 1.506 | 2.419 |
| Uniform and diffuse T30 (s) | 1.521 | 2.650 |
| Distance T30 (s) | 1.312 | 2.100 |

The seats receive at least roughly their area share of contacts. Removing the
concentration of absorption on the seats or making every bounce diffuse fails
to shorten the decay. Changing how losses accumulate along the path has a much
larger effect. The distance control checks the diffuse assumption. It cannot
establish which model best describes the actual surfaces.

## Analytical tail for Eyring materials

Use `engine={"eyring_tail": True}` or `BakeConfig(eyring_tail=True)` only for
one closed, well mixed room with opaque walls and absorption data intended for
Eyring's formula. The default keeps tracing the entire tail. Keep that default
for coupled spaces, directional late reflections and individual surface data.
The option rejects transmitting walls, large discrepancies between projected
volumes and open scenes detected by the escape test. These checks cannot
identify all openings or distinguish two rooms joined by a door.

The option uses the perceptual mixing window described above. It fades the
stochastic energy into a diffuse field with a squared sine weight over one
mean flight time in the convex enclosure. Tracing stops at the end of the fade.
The deterministic events and wave calculation stay unchanged. The late
directional moments become isotropic, including the moments for each octave.
The same model serves single pairs, receiver grids and motion.

For volume $V$, area $S$, sound speed $c$, spherical mean source power $Q$,
area-weighted absorption $a$ and air energy loss $m$ in nepers per metre,
the energy per second in each octave is

$$
\frac{4\pi c Q}{V}\exp\left[-ct\left(m-\frac{S}{4V}\ln(1-a)\right)\right].
$$

The engine integrates this expression over each bin. It uses the median of
the three signed volume projections in absolute value. Neither the level nor
the slope depends on a measured response. The run estimate still budgets a
full trace.

Use `eyring_match=True` with `eyring_tail=True` to set the analytical
level from the traced octave energy over the fade. This option is off
by default. See the [level comparison](driver-tail.md) for the effect
on mean room curves and the check with initial material estimates.

### Errors at individual receivers

The figures are mean absolute errors over source and receiver pairs and the
four octaves from 500 Hz through 4 kHz. Each cell gives the default followed
by the analytical tail. The chart cases average three seeds. The others use
the manifest seed. The BRAS fitted estimates already use measured decay and
Eyring's formula. The initial estimates provide a separate blind check.

| Room and coefficients | T30 (s) | EDT (s) | Ts (ms) | C50 (dB) |
|---|---:|---:|---:|---:|
| CR1 fitted | .354 / 1.154 | .378 / .871 | 32.34 / 39.28 | 1.798 / 2.272 |
| CR2 chart | .116 / .116 | .112 / .107 | 8.32 / 7.37 | .727 / .710 |
| CR3 fitted | .131 / .023 | .140 / .181 | 12.47 / 9.41 | 1.241 / .990 |
| CR3 initial | .201 / .237 | .172 / .320 | 13.22 / 17.49 | 1.261 / 1.508 |
| CR4 chart | .306 / .049 | .275 / .153 | 24.96 / 11.25 | 1.300 / 1.143 |
| CR4 initial | .236 / .442 | .291 / .551 | 21.89 / 32.58 | 1.539 / 1.856 |

The result depends strongly on the input assumptions. CR1 has two rooms
connected by a door. A single time constant misses their energy exchange.
Both blind checks favour the full trace. The large improvement on CR4 with
the published table does not generalise to the initial estimates.

### Published mean curves

Repeat the {doc}`solver-options` chart protocol on CR2 and CR4 with
`--workers 5`, with and without `--eyring-tail`, passing `--seed 1234`,
`--seed 2234` and `--seed 3234` in turn. Use the standard grid and ray count.
The runs used CUDA synthesis and calibration on one GB200 per run. Both
variants used subdivision factor two in CR4 after reaching the subgrid limit.
The table averages the three errors on each mean curve. The range shows
seed variation for the analytical tail. Treble has one published curve.

| Mean curve error | Published Treble | Default | Analytical tail | Range |
|---|---:|---:|---:|---:|
| CR2 EDT (s) | .141 | .172 | .175 | .171 to .181 |
| CR2 Ts (ms) | 13.01 | 8.62 | 8.08 | 7.89 to 8.43 |
| CR2 C50 (dB) | .858 | .800 | .748 | .718 to .804 |
| CR4 EDT (s) | .220 | .321 | .224 | .208 to .245 |
| CR4 Ts (ms) | 16.79 | 22.94 | 9.96 | 9.77 to 10.09 |
| CR4 C50 (dB) | .995 | 1.405 | 1.079 | 1.043 to 1.124 |
| CR4 D50 | .0490 | .0667 | .0498 | .0476 to .0522 |

The analytical tail has smaller mean curve errors on all seeds for Ts in both
rooms and C50 in CR2. The ordering changes across seeds for CR4 EDT and D50.
These are comparisons with plotted room means. They give no paired Treble
errors or evidence about perceived binaural quality.

For CR1 and CR3 use `benchmarks/bras/rooms/room_protocol.py` with and without
`--engine '{"eyring_tail":true}'`. Repeat CR3 and CR4 with `--initial` for
the blind check. Save the initial runs separately. The following command
checks the matched references and writes the scores in
`benchmarks/validation/rendering/data/eyring_rooms.csv`. The time units are seconds for T30 and EDT
and milliseconds for Ts. C50 and C80 are in dB. D50 is a fraction.

```bash
python -m benchmarks.validation.rendering.eyring_check scores.csv standard/*.json --initial initial/*.json
```

### Ten-pair trace cost

Run `python -m benchmarks.performance.eyring_trace_check CR4 --cuda` and repeat for CR2 and CR3.
One warm-up precedes five timed runs in alternating order on a GB200. The
table gives median seconds for ten omnidirectional pairs at 300,000 rays per
pair with reflection-based scattering and fourth moments. It includes the
diffuse calculation. Image sources, the wave solver and synthesis are excluded.

| Room | Full trace (s) | Analytical tail (s) | Speedup |
|---|---:|---:|---:|
| CR2 | 2.815 | .107 | 26.3× |
| CR3 | 1.399 | .155 | 9.0× |
| CR4 | 2.674 | .343 | 7.8× |

The wave calculation still dominates many hybrid runs. These ratios apply
only to the stochastic stage and involve a change in the physical model.

## Two rooms connected by an opening

Set `coupled_tail` in the simulation's engine options or in `BakeConfig`.
This experimental option replaces the stochastic tail after mixing in
two closed, opaque volumes. The default is `None`. Choose only one of
`coupled_tail` and `eyring_tail`.

```python
engine = {
    "coupled_tail": {
        "normal": [1., 0., 0.],
        "offset_m": 0.285238,
        "opening_m2": 1.50009,
        "trace_directions": False,
    }
}
```

The example describes the wider CR1 opening. The plane has unit normal
$n$ and equation $n\cdot x=d$, where $d$ is `offset_m`. Put the plane
inside the passage. Keep sources and receivers off the plane. Supply
the clear opening area in square metres from geometry. The model assumes
that the plane separates exactly two well mixed rooms and that all exchange
passes through this opening. It cannot infer an opening from a wall material.

The engine clips each wall triangle at this plane and assigns its area and
absorption to the corresponding volumes. It integrates signed distance over
the projected faces to get the volume on each side. The cap in the plane
contributes zero. The plane only affects this calculation. Rays and the wave
solver still use the original mesh.

### Exposed wall area

A door leaf can be entirely on one side of the plane while one face
opens into the opposite room. For the diffuse calculation only, set
`surface_shares` inside `coupled_tail` to a list of triples. Each triple
gives a zero-based triangle index, the fraction exposed to the negative
side ($n\cdot x < d$) and the fraction exposed to the positive side.
For example, `[[12, 1, 0], [13, 0, 0.25]]` assigns triangle 12 to the
negative side and one quarter of triangle 13 to the positive side.
The other three quarters are hidden. Use this only for known overlaps
or surfaces where the geometry identifies the receiving room.

Each index may appear once. Fractions must be non-negative and their
sum cannot exceed one. Omitted faces keep the original plane split.
The volumes, opening, ray paths, wave mesh and materials stay fixed.
The default has no overrides. See the [door panel comparison](coupled-curves.md)
for the effect on CR1.

### Energy exchange

With energy densities $u_1,u_2$ and clear area $A$, the net flow from room
one to room two is $cA(u_1-u_2)/4$. In each octave the engine adds this
exchange to the two local Eyring losses and the air loss. It integrates
both exponential modes over each time bin. This allows energy transferred
into a reverberant chamber to return to a more absorptive room. With zero
opening the model gives independent rooms. Without wall and air losses,
the total energy $V_1 u_1+V_2 u_2$ stays constant.

The default for this option stops tracing after the perceptual mixing
window and uses isotropic directions in the tail. Set `trace_directions`
to `True` to trace the whole response and scale the directional moments
to the coupled energy in each bin. With `hrtf_octave_moments` the scaling
is separate for each octave. Otherwise it uses the broadband energy.
If a bin has modelled energy but no traced arrivals, the engine warns and
uses isotropic moments for that bin.

### CR1 measurements

Run the following command for doors 1 and 3, for `fitted` and `initial`,
and for seeds 1234, 1235 and 1236. The output directory holds one JSON
file per variant and one score table per command. The joined results are
in `benchmarks/treble/data/coupled_rooms.csv`. The reference runs used CUDA synthesis
and calibration on a GB200, with four pair workers.

```bash
python -m benchmarks.bras.rooms.coupled_check results --door 3 --materials fitted --seed 1234 --workers 4
```

The opening is approximated by a rectangle between the free edge of the
door and the jamb. The mesh gives 0.0889 m² at 4.1° and 1.5001 m² at
30.4°. This neglects the depth of the passage and diffraction. The plane
lies halfway through the wall. The two volumes are about 103 and 123 m³.
The wave solver uses the same 710 Hz crossover for all three variants.
The scores cover the three octaves centred on 1, 2 and 4 kHz above that
crossover, two source positions, two receivers and three seeds. Values
are mean absolute errors. LS1 is in the chamber. LS2 and both receivers
are in the laboratory.

Each cell lists full tracing, one diffuse volume and two coupled volumes
in that order. The 125 and 250 Hz decay warnings for the chamber are
outside these scores.

| Opening and materials | T30 (s) | EDT (s) | Ts (ms) | C50 (dB) |
|---|---:|---:|---:|---:|
| 4.1° fitted | .685 / 1.165 / .304 | .488 / 1.436 / .128 | 25 / 73 / 22 | 1.88 / 5.67 / 2.20 |
| 30.4° fitted | .252 / 1.282 / .252 | .376 / 1.050 / .105 | 31 / 44 / 7 | 1.95 / 2.43 / .85 |
| 4.1° initial | .788 / 1.323 / .959 | .920 / 1.468 / 1.059 | 77 / 79 / 93 | 3.12 / 4.29 / 4.89 |
| 30.4° initial | 1.330 / 1.752 / 1.493 | .664 / 1.043 / .767 | 40 / 52 / 54 | 1.32 / 1.14 / 2.80 |

BRAS fitted the two rooms separately using Eyring decay. With these
coefficients, the two-volume option reduces EDT error for both openings.
The similar mean T30 errors at 30.4° hide opposite changes. From full
tracing to coupled volumes, LS1 improves from .440 to .121 s while LS2
worsens from .063 to .383 s. At 4.1°, LS1 C50 error increases from 1.86
to 3.84 dB. The initial estimates favour full tracing over two volumes on
all four group means at both angles. Keep full tracing for blind predictions.

### Cost of the coupled tail

Run `python -m benchmarks.performance.eyring_trace_check CR1 --cuda --repeats 4` for the
wider opening. This uses four omnidirectional pairs with 300,000 rays
each and fourth moments. After a warm-up, the order rotates across four
timed runs. Median times on a GB200 were 1.042 s for full tracing,
0.056 s for one volume, 0.057 s for two volumes and 1.051 s for two
volumes with traced directions. Replacing the late paths by two diffuse
volumes speeds up the stochastic stage by about 18 times. Retaining
traced directions costs about as much as the full trace. These timings
exclude the wave solver, image sources and audio synthesis.

### Neutral-head binaural test

Run both commands with the BRAS scene descriptions and the measured FABIAN
head available locally. Only the aggregate errors go into
`benchmarks/treble/data/coupled_ears.csv`.

```bash
python -m benchmarks.bras.rooms.coupled_ears ears.csv
python -m benchmarks.bras.rooms.coupled_ears directional.csv --directional
```

The BRIR measurements use the wider opening and a Genelec 8020c at two
positions. The neutral head faces each source separately. Both loudspeakers
are aimed horizontally towards the head. The BRIR and RIR meshes have
different origins. Matching wall vertices gives the translation from
BRIR coordinates to the RIR mesh of (−0.000262, −0.012, +0.050) m.
The check uses the BRAS octave directivity with a flat on-axis response,
the measured FABIAN filters and the BRAS band-pass. It reuses the same
wave response across variants for each source. Each signal uses its own
onset. The test makes no adjustment to match a measured decay or level.

The table reports mean absolute error over both sources and three seeds.
Early and late interaural cross-correlation (IACC) use the first 80 ms
and the remainder, averaged over 1, 2 and 4 kHz. Interaural level
difference (ILD) and late coherence use third octaves from 800 Hz through
5 kHz. Each cell gives the standard renderer followed by the covariance
renderer with perceptual mixing, entropy and octave moments.

| Tail | Early IACC | Late IACC | Full ILD (dB) | Late coherence |
|---|---:|---:|---:|---:|
| Full trace | .1464 / .1426 | .0514 / .0458 | .774 / .799 | .0955 / .1005 |
| One volume | .1041 / .1063 | .0559 / .0543 | .772 / .816 | .0968 / .0969 |
| Two volumes | .1573 / .1588 | .0633 / .0518 | .794 / .815 | .0966 / .0907 |
| Two volumes with traced directions | .1590 / .1599 | .0518 / .0457 | .791 / .812 | .0989 / .1018 |

For LS1, retaining the traced directions reduces late IACC error with
the standard renderer from .0596 to .0353. For LS2 it increases from
.0670 to .0684. The overall late IACC error with covariance is close to
the full trace. Early IACC and ILD still favour the full trace over the
coupled variants. Two neutral-head responses cannot establish a listening
preference or predict behaviour during head rotation.

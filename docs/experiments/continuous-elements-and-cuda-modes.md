# Continuous elements and CUDA modes

Set `continuous=True` to share one pressure value at each mesh vertex. On a regular
grid, blending two mass matrices can reduce the error in the first few resonances.

<details class="report">
<summary>Settings, tests and results</summary>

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
comparison as the [cut tetrahedra study](cut-tetrahedra-for-imported-rooms.md).
The step is 75% of the original limit except in the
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

## Memory during continuous mode assembly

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

</details>

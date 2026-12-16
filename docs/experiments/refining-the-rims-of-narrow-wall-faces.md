# Refining the rims of narrow wall faces

A thin wall can end between grid points. The `rim_passes` option checks the original
model edges to find tips that a coarse grid misses.

<details class="report">
<summary>Settings, tests and results</summary>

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

## Thin wall at similar node counts

Run `python -m benchmarks.validation.mesh.tip_budget budget.csv --rim-passes 3` for the
same [20 partition cases](local-refinement-at-partition-tips.md).
Keep the closer outer layers and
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

## Measured rooms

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

## Scaling the search radius to each tetrahedron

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

## Discontinuous pressure on the same partition meshes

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

## Ordering the discontinuous pressure unknowns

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

### Many sources and receivers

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

### Measured rooms with matched meshes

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

</details>

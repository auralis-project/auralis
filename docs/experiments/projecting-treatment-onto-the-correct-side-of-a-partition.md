# Projecting treatment onto the correct side of a partition

Two sides of a wall can have different finishes. With `match_wall_planes`, the solver
checks which wall plane carries the treatment before it assigns losses.

<details class="report">
<summary>Settings, tests and results</summary>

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

## Two-sided loss check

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

## Room check

Add `--match-wall-planes` to the
[crease refinement command](refining-the-lattice-near-wall-intersections.md).
Keep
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

</details>

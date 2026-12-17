# Refining the lattice near wall intersections

The `crease_passes` option adds resolution near wall intersections before the mesh is
cut. Compare the rigid prism test with measured rooms to see where this helps.

<details class="report">
<summary>Settings, tests and results</summary>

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

## Rigid prism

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

## Measured rooms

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

</details>

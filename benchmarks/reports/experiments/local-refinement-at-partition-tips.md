# Local refinement at partition tips

A coarse cell can wrap around the end of a thin wall. Extra `tip_passes` split edges
near the tip and check which air paths remain open.

<details class="report">
<summary>Settings, tests and results</summary>

With `cut_cells=True` and `split_walls=True`, set `tip_passes` from 0
(the default) to 3. An air triangle with one obstructed side can wrap
around a partition tip. Each pass marks the longest unobstructed side
of such triangles. The mesh bisects compatible edges, samples the new
vertices on the voxel grid and repeats the wall intersection test.

Run `python -m benchmarks.validation.mesh.tip_check partition.csv`.
The [2 cm partition](aligning-cut-vertices-with-model-edges.md) is tested at 0°, 17°, 33°, 45° and 73° with maximum steps of 48, 35,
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

## Comparison at similar node counts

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

## Effect of alignment and tip refinement on measured rooms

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

</details>

# Balancing volume refinement across frequency bands

A frequency range with many modes can dominate the choice of cells to refine.
`residual_band_hz` gives each occupied frequency interval equal total weight.

<details class="report">
<summary>Settings, tests and results</summary>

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

## Rigid controls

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

## Measured rooms with fixed boundaries

Use the width of the ±2 Hz projection window from the
[pressure field study][fields].
Here the bands are disjoint. Both marking rules start from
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

[fields]: aligning-cut-vertices-with-model-edges.md#tracking-pressure-fields-through-panel-refinement

</details>

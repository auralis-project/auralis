# Selecting edges for volume refinement

Which edge should the solver split next? The `edge_residual` rule estimates how much a
new midpoint could improve the predicted modes. The wall surfaces stay fixed.

<details class="report">
<summary>Settings, tests and results</summary>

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

## Rigid modes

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

## Measured rooms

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

</details>

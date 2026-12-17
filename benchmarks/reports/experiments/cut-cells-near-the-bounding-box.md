# Cut cells near the bounding box

Moving the outer layer of grid points closer to the scene boundary can preserve more
volume at corners. The trade-off is a thinner layer of tetrahedra.

<details class="report">
<summary>Settings, tests and results</summary>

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

For the room check, add `--edge-layers` to the
[CUDA modal command](continuous-elements-and-cuda-modes.md).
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

</details>

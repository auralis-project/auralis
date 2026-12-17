# Thin partitions between air nodes

An edge can pass through a wall even when both ends are in air. The `split_walls`
option checks the original triangles before linking neighbouring cells.

<details class="report">
<summary>Settings, tests and results</summary>

A coarse tetrahedron can span a partition when its corners are all in air.
Set `split_walls=True` with `cut_cells=True` in `DGOptions` to test the
segments between air nodes against the original triangles. The default
is off. The check removes blocked links before finding the component
around the source. It then splits each remaining blocked edge at the first
wall hit and cuts the incident tetrahedra on both sides. Adjacent cells
share the new vertex. The cut limits still apply, so a sheet can acquire
a small numerical thickness. Objects that touch no lattice edge can still
be missed. Use a smaller spacing to resolve narrow openings.

## Partial partition in a rigid box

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

## Room comparison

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

</details>

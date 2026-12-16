# Cut tetrahedra for imported rooms

The chamber music hall and auditorium fail the closed mesh check. With
`cut_cells=True`, the solver can approximate the connected air volume without MeshPy.

<details class="report">
<summary>Settings, tests and results</summary>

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

</details>

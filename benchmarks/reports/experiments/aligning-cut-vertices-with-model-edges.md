# Aligning cut vertices with model edges

A coarse mesh can miss the edge of a panel. `snap_creases` moves nearby boundary
vertices onto model edges. It rejects moves that would collapse or badly distort a
cell.

<details class="report">
<summary>Settings, tests and results</summary>

Set `DGOptions(cut_cells=True, snap_creases=True, ...)` to move boundary
vertices onto creases. The default is off. Two adjacent cut nodes must
hit planes sharing a finite model edge. The edge must have exactly two
incident triangles on distinct, nonparallel planes. This can miss gaps
or T junctions in imported geometry. The closer node can move by at most
the distance between the nodes. The shortest moves take priority.

Each incident tetrahedron must keep its orientation, at least a quarter
of its original volume and half its original shape score. The score is
six times the volume divided by the cube of the RMS edge length. The
volume limit still applies. These local checks cannot guarantee that
distant parts of the surface never overlap.

Run `python -m benchmarks.validation.mesh.ridge_check prism.csv` for the same prism, steps
and rotations as the crease refinement check. The exact surface area
is 29.485 m². Each row averages 15 meshes. Errors are mean absolute
relative errors of the six lowest nonzero rigid modes.

| Crease passes | Align | Cells | Area (m²) | Blended P1 | DG |
| ---: | --- | ---: | ---: | ---: | ---: |
| 0 | Off | 5202 | 27.323 | 2.22% | 3.93% |
| 0 | On | 5202 | 28.358 | 1.52% | 2.97% |
| 3 | Off | 7867 | 28.087 | 1.08% | 2.48% |
| 3 | On | 7867 | 28.849 | 0.83% | 2.06% |

Alignment reduces frequency error in all 30 comparisons for each solver.
Connectivity and material labels are identical within each pair.
See `benchmarks/validation/mesh/data/ridge_prism.csv` for individual results.

## Quadratic checks on fixed prism meshes

Run `python -m benchmarks.validation.mesh.prism_enrichment prism.csv` for the six lowest
nonzero rigid frequencies of the same prism. The tool holds the mesh
fixed while changing the pressure space. Continuous quadratic elements
add a shared function $4 L_i L_j$ for each edge between barycentric
coordinates $L_i$ and $L_j$. The tool integrates all polynomial products
exactly using the tetrahedral moments. It uses consistent mass throughout.

The three partial enrichments each add one unknown per original vertex.
The residual ranking uses only the linear modes. For each candidate
edge and each mass-normalized mode $u$ with squared wavenumber $l$,
it squares the edge entry of $(K-lM)u$ and divides by
$l(K_{ee}-lM_{ee})$. Edges with the largest sum over the six modes
come first. This estimate ignores coupling between added functions.
The controls select the longest edges or a random subset with seed 42.

Entries are mean absolute relative frequency errors in percent.
The first row uses a regular subdivision that follows all five planes
exactly at three target steps of 0.5, 0.375 and 0.25 m. Each other row
uses those steps at five rotations, with edge layers enabled. The last
row adds three crease passes before alignment.

| Geometry | Linear | Random | Longest | Residual | Quadratic | Linear DG |
|---|---:|---:|---:|---:|---:|---:|
| Exact planes | 2.329 | 1.868 | 1.493 | 1.178 | 0.027 | 1.580 |
| Cut | 4.496 | 4.187 | 3.214 | 3.161 | 2.618 | 3.929 |
| Cut and aligned | 3.533 | 3.228 | 2.274 | 2.231 | 1.677 | 2.970 |
| Refined and aligned | 2.602 | 2.304 | 1.159 | 1.244 | 0.872 | 2.061 |

On exact planes the full quadratic error drops from 0.060% to 0.004%
as the step halves. On cut meshes the corresponding averages are 3.640%
and 1.259%. Changing the pressure space alone leaves substantial error.
The residual ranking beats the longest edges on 12 of 15 unaligned meshes
and only 7 of 15 refined and aligned meshes. There is no consistent case
for replacing length selection after crease refinement.

The exact and cut meshes have different element shapes and counts.
Quadratic frequencies still contain discretization error. Subtracting
rows cannot isolate a pure geometric error. Only the three partial
enrichments have equal numbers of unknowns on each mesh. The quadratic
calculation is a rigid reference experiment outside the rendering API.
See `benchmarks/validation/mesh/data/prism_enrichment.csv` for the frequencies and sizes.

## Partial projection under shape constraints

Set `DGOptions(cut_cells=True, snap_creases=True, partial_snap=True, ...)`
to try shorter moves for vertices that could not reach a crease.
The option defaults to off. All accepted full projections stay fixed.
The second pass considers the remaining proposals in the same order.
It bisects the step fraction eight times, keeping the largest tested
fraction that preserves the volume and shape bounds of every incident
cell. A move smaller than 1/256 of the proposed step is skipped.
The original mesh defines the bounds for both passes.

Run `python -m benchmarks.validation.mesh.partial_snap prism.csv` for the same three steps
and five orientations as the quadratic study. Each row averages 15
meshes. The frequency errors cover the first six nonzero modes. The
exact prism volume is 9 m³. Projection changes neither cell count nor
connectivity.

| Crease passes | Partial | Volume (m³) | DG | Blended P1 | Quadratic |
|---:|---|---:|---:|---:|---:|
| 0 | Off | 8.822 | 2.970% | 1.523% | 1.677% |
| 0 | On | 8.877 | 2.439% | 1.082% | 1.158% |
| 3 | Off | 8.888 | 2.061% | 0.832% | 0.872% |
| 3 | On | 8.906 | 1.915% | 0.744% | 0.741% |

Across the 30 paired comparisons, partial projection reduces error in
all 30 for DG and quadratic elements and in 28 for blended P1. At 45°
and 0.5 m without crease refinement, blended P1 error increases from
0.627% to 0.654%. See `benchmarks/validation/mesh/data/partial_prism.csv`.

The thin partition below shows a limitation. Run
`python -m benchmarks.validation.mesh.tip_check partition.csv --partial-snap` and compare
`benchmarks/validation/mesh/data/partial_partition.csv` with the aligned rows of
`benchmarks/validation/mesh/data/tip_partition.csv`. After three tip passes the mean first
mode error falls from 1.038 to 1.013 Hz, while the mean open area
increases from 0.04046 to 0.04083 m². This option cannot seal a wall
that the initial grid missed.

### Paired BRAS comparison

Use the dodecahedron SOFA recording for each room. Set `LOGS` to an
empty directory outside the repository. Each run uses both sources and
all five receivers. The prism and partition experiments alone do not
establish an improvement on recorded room responses.

```bash
set -e
for room in CR2 CR3 CR4
do
    case "$room" in
        CR2) modes=42; sofa="$CR2_SOFA" ;;
        CR3) modes=440; sofa="$CR3_SOFA" ;;
        CR4) modes=1100; sofa="$CR4_SOFA" ;;
    esac
    for passes in 0 3
    do
        for variant in full partial
        do
            flag=""
            if [ "$variant" = partial ]; then flag="--partial-snap"; fi
            python -m benchmarks.validation.mesh.dg_room_check --cut --room "$room" --sofa "$sofa" \
                --project --continuous --scale .75 --modes "$modes" --blend-mass \
                --cuda-modes --split-walls --edge-layers --match-wall-planes \
                --snap-creases --crease-passes "$passes" $flag \
                > "$LOGS/${room}_${passes}_$variant.log"
        done
    done
done
python -m benchmarks.validation.mesh.partial_rooms partial_rooms.csv "$LOGS"/*.log
```

The report pairs runs by room and crease passes. It requires equal cell
counts, equal numbers of full projections and equal imported area at the
precision printed by the solver. The `extra` column counts partial moves.
`mapped_m2` is the area transferred to the mesh and `near_m2` is the
area assigned by proximity when plane matching fails. Both values are
rounded in the logs. The wave error covers relative levels from 40 to
60 Hz. The other four errors compare hybrid responses at 125 Hz.

The table gives mean absolute spectral error in dB across ten pairs
per room. Each comparison uses the same full projections. The last
column counts additional vertices moved partway towards a crease.

| Room | Crease passes | Full only | With partial moves | Extra moves |
|---|---:|---:|---:|---:|
| CR2 | 0 | 2.378 | 2.393 | 174 |
| CR2 | 3 | 2.420 | 2.434 | 355 |
| CR3 | 0 | 5.425 | 5.401 | 436 |
| CR3 | 3 | 5.623 | 5.602 | 1226 |
| CR4 | 0 | 5.244 | 5.334 | 653 |
| CR4 | 3 | 5.235 | 5.215 | 1962 |

Partial moves reduce the mean error in three of six comparisons.
The largest change is an increase of 0.091 dB in CR4 with no crease
refinement. In that case 1370 m² of the 5596 m² transferred to the
mesh use proximity because plane matching fails. Both runs have the
same reported fallback area. The measured rooms give no consistent
advantage for partial moves despite the lower rigid prism errors.
See `benchmarks/validation/mesh/data/partial_rooms.csv` for all five error measures.

### Where the plane match fails

Run `python -m benchmarks.validation.mesh.wall_coverage coverage.csv` to account for each
material on the full projection control meshes. The tool checks the
sum against the original triangle area and the assigned area against
the actual wall patches. All areas are in square metres.

| Room | Passes | No nearby air | No nearby face | No matching plane | Plane too far | Matched |
|---|---:|---:|---:|---:|---:|---:|
| CR2 | 0 | 2.337 | 0 | 1.733 | 2.670 | 194.83 |
| CR2 | 3 | 2.337 | 0 | 1.478 | 2.206 | 195.54 |
| CR3 | 0 | 0.718 | 0.006 | 91.832 | 84.146 | 2586.32 |
| CR3 | 3 | 0.718 | 0 | 40.668 | 49.164 | 2672.48 |
| CR4 | 0 | 255.557 | 0 | 1012.81 | 357.34 | 4225.62 |
| CR4 | 3 | 255.557 | 0 | 613.73 | 161.14 | 4820.90 |

The first two categories receive no wall patch. The air search uses
2.5 classification voxels and the face search uses 1.5 target steps.
A patch can lack nearby air when buried in solid geometry. The next
two categories use the nearest face. A plane is represented when at
least two vertices of a cut face hit it with the same material.
This criterion can miss a wall even when triangles lie nearby.

In CR4 the white panels alone account for 688.28 m² without a matching
plane before refinement and 486.45 m² afterwards. Increasing the search
radius cannot recover those missing planes. See
`benchmarks/validation/mesh/data/wall_coverage.csv` for the breakdown by material.

## Refining around poorly sampled panels

Set `DGOptions(cut_cells=True, panel_passes=3, ...)` to refine the
volume near wall patches with few intersections. The default is zero.
One to three passes run after crease refinement and before splitting
edges through partitions. Neither the material name nor the measured
response influences selection.

Each pass casts edges from their air endpoints. A sheet hit twice on
the same edge counts once per material plane. The solver samples each
wall at the centroids of equal-area pieces with maximum side length
half the initial target step. A sample with fewer than two cuts on its
plane within one target step marks the closest tetrahedron with an air
vertex, if its centroid lies within that same radius. Compatible longest
edges are bisected with their incident cells. The original classification
grid stays fixed. Two nearby hits do not guarantee a shared cut face.

On the rigid prism, these are mean absolute relative frequency errors
for the six lowest nonzero modes over 15 meshes. All rows use full
crease projection. The last column also allows partial moves.

| Refinement | Mean cells | DG | Blended P1 | Quadratic | Blended P1 with partial moves |
|---|---:|---:|---:|---:|---:|
| None | 5202 | 2.970% | 1.523% | 1.677% | 1.082% |
| Three crease passes | 7867 | 2.061% | 0.832% | 0.872% | 0.744% |
| Three panel passes | 5737 | 2.188% | 0.913% | 1.013% | 0.689% |

These are different mesh budgets. Three panel passes give lower errors
than the initial grid for all three pressure spaces on average. Three
crease passes give smaller errors for all three with full moves alone.

The table below gives the area in m² assigned by proximity after plane
matching fails. These runs use the same material planes, classification
grid and search distances as the full projection controls above.

| Room | Initial | One panel pass | Two | Three | Three crease passes |
|---|---:|---:|---:|---:|---:|
| CR2 | 4.40 | 2.24 | 1.98 | 1.83 | 3.68 |
| CR3 | 175.98 | 96.24 | 75.26 | 57.64 | 89.83 |
| CR4 | 1370.15 | 1099.22 | 922.42 | 719.71 | 774.88 |

For CR4 white panels the area with no matching plane drops from
688.28 to 456.09 m². A further 21.75 m² has a plane beyond the search
radius after three passes. Refining does not recover the 255.56 m² of
room surfaces outside the air search.

The spectral comparison uses the same ten pairs, fixed mode counts
and 40 to 60 Hz level errors in dB as the partial projection study.
All runs below keep full moves only and use zero crease passes.

| Room | Initial | One panel pass | Two | Three | Cells before | Cells after three |
|---|---:|---:|---:|---:|---:|---:|
| CR2 | 2.378 | 2.413 | 2.368 | 2.423 | 28759 | 33710 |
| CR3 | 5.425 | 6.147 | 5.744 | 5.514 | 43491 | 95622 |
| CR4 | 5.244 | 5.444 | 5.617 | 5.277 | 36883 | 85939 |

Only one of nine comparisons reduces spectral error relative to the
initial grid. Better surface coverage does not predict accuracy of
the pressure response at individual positions. These comparisons
change both the cells and the projected wall patches.

To reproduce the prism and area measurements, use the commands below.
Each area file gives one row per material. The last five columns use m².

```bash
python -m benchmarks.validation.mesh.partial_snap panel_prism.csv --panel-passes 3
for n in 1 2 3
do
    python -m benchmarks.validation.mesh.wall_coverage "coverage_$n.csv" --panel-passes "$n" --creases 0
done
```

For the nine room runs use the paired BRAS command above with a new
empty log directory. Replace the two inner loops with a single loop
over `n` from 1 through 3. Replace `--crease-passes "$passes" $flag`
with `--panel-passes "$n"` and log to `"$LOGS/${room}_$n.log"`.
Run `python -m benchmarks.validation.mesh.partial_rooms --panels panel_rooms.csv "$LOGS"/*.log`.
The files in `benchmarks/validation/mesh/data/` are `panel_prism.csv`, `panel_coverage.csv`
and `panel_rooms.csv`. The coverage file groups the three runs by room.

## Separating mesh changes from the placement of wall losses

The following controls reuse the same rigid modes, source loads and
receiver probes for three loss models on each mesh. The plane model
uses the material plane assignment above. The nearest model maps each
sample to the closest face. The tool checks that the two meshes have
identical coordinates and connectivity and the same projected area per
material. Only the distribution of that area can change.

The uniform control replaces the entire velocity damping matrix with
a scalar times the identity. The scalar is the mean diagonal entry of
the initial plane model over all retained modes including DC. It stays
fixed for the four meshes of a room. This removes spatial dependence
and coupling from the damping operator. It is an experiment outside
the rendering API. All three models use the same source filters and
60 Hz crossover. The plane model reproduces the mean errors of all
twelve hybrid controls within 0.000001 dB.

Each entry below is a mean absolute difference between **predicted**
spectra after removal of their mean levels, in dB over 40 to 60 Hz and
ten positions. The first column compares zero and three panel passes
with plane matching. The second changes only the loss assignment on the
three-pass mesh. The last compares zero and three passes with the same
uniform damping.

| Room | Mesh and plane losses | Plane to nearest | Mesh with fixed damping |
|---|---:|---:|---:|
| CR2 | 0.182 | 0.002 | 0.171 |
| CR3 | 4.545 | 0.441 | 4.205 |
| CR4 | 3.754 | 0.277 | 4.363 |

Large changes persist with fixed damping in both large rooms. The
experiment cannot separate changes in rigid frequencies, mode shapes
and interpolation at the probes. The columns are separate interventions
and cannot be added as contributions to an error budget.

In CR4 six of ten errors against the recordings decrease after three
passes with plane matching. LS2-MP3 improves from 3.980 to 3.114 dB,
while LS1-MP1 worsens from 5.038 to 6.655 dB. The mean rises from
5.244 to 5.277 dB. The number of nonconstant rigid modes up to 60 Hz
changes from 303 to 319. Nine of the latter have an effective volume
below 1% of the mesh volume, compared with one on the initial grid.
Only two of those nine are between 40 and 60 Hz. A concentration of
pressure alone does not establish that a mode is spurious.

For cell volume $V_i$ and squared pressure integrated with the local
mass matrix $m_i = u_i^T M_i u_i$, the effective volume is
$(\sum_i m_i)^2 / \sum_i (m_i^2 / V_i)$. A spatially constant field
gives the entire mesh volume. The reported rank orders the frequencies
within each mesh. It does not identify a mode across different meshes.

Run the following commands on a CUDA node with the same SOFA inputs.
Use a separate output directory for each study.

```bash
for room in CR2 CR3 CR4
do
    case "$room" in
        CR2) sofa="$CR2_SOFA" ;;
        CR3) sofa="$CR3_SOFA" ;;
        CR4) sofa="$CR4_SOFA" ;;
    esac
    python -m benchmarks.validation.mesh.panel_response "$room" "$sofa" "$OUT/$room-response.csv"
    python -m benchmarks.validation.mesh.panel_modes "$room" "$OUT/$room-modes.csv"
done
python -m benchmarks.validation.mesh.panel_summary "$OUT/summary.csv" "$OUT"/CR?-response.csv
```

In `benchmarks/validation/mesh/data/panel_response.csv` and `benchmarks/validation/mesh/data/panel_summary.csv`,
`mae_db` uses the recording, `shift_db` uses the initial mesh with the
same loss model and `wall_db` uses the plane model on the same mesh.
Wins count strict improvements over the initial mesh for that loss model.
`benchmarks/validation/mesh/data/panel_modes.csv` lists nonconstant rigid frequencies below
70 Hz, effective volumes and the largest fraction of modal mass in one
cell. The combined files concatenate the three rooms in numerical order.

## Do the source and receiver weights change?

For continuous P1, sum the barycentric weights from all touching cells
at each vertex. Compare these sums by exact vertex coordinates so that
renumbering has no effect. The check rejects a probe if any contributing
vertex shares its position with a different node, as can happen on a
thin partition. It checks constant and linear reproduction at each port.

The two source loads and all fifteen receiver probes keep identical
weights in CR2 and CR3 at every pass. In CR4 only MP5 changes, at both
ears and the centre. Keeping a pair requires identical weights at its
source and all three receiver probes. The table gives mean absolute
spectral changes in dB from zero to three passes on these pairs only,
using the same 40 to 60 Hz spectra as above.

| Room | Pairs kept | Plane losses | Fixed damping |
|---|---:|---:|---:|
| CR2 | 10 | 0.182 | 0.171 |
| CR3 | 10 | 4.545 | 4.205 |
| CR4 | 8 | 4.032 | 4.657 |

With damping and interpolation fixed, the large shifts in CR3 and CR4
still occur. This leaves the rigid frequencies and the modal pressures
at the shared vertices to investigate, including the effect of retaining
a finite number of modes. This check cannot isolate the contribution
of interpolation at MP5 in CR4.

```bash
python -m benchmarks.validation.mesh.panel_probes "$OUT/probes.csv" --responses benchmarks/validation/mesh/data/panel_response.csv
```

The command prints the room, pass count, number of pairs and both shifts.
In `benchmarks/validation/mesh/data/panel_probes.csv`, receiver suffixes 0, 1 and 2 denote the
left ear, right ear and centre. The column `weight_l1` sums absolute
weight differences over the union of vertex positions. The column
`moment_m2` gives the spectral norm of the change in the second spatial
moment in square metres.

## Tracking pressure fields through panel refinement

Compare zero and three passes on tetrahedra with exactly the same four
corner coordinates. Align their corners before taking inner products
with the blended P1 mass matrix. These cells cover 94.3%, 65.1% and
68.1% of the original volumes of CR2, CR3 and CR4. All field comparisons
below apply only to this common region.

For each initial mode from 40 to 60 Hz, find the largest squared
correlation (modal assurance criterion, MAC) with any retained
nonconstant mode on the refined mesh. Also project the initial pressure
onto the span of refined modes within each frequency radius. For a vector
of inner products $p$, refined Gram matrix $G$ and initial squared norm
$m$ on the shared cells, the captured fraction is $p^T G^+ p / m$.
The pseudoinverse drops singular values at or below $10^{-10}$ times
the largest. Using the full Gram matrix accounts for the loss of
orthogonality on the restricted region.

| Room | Initial modes | Median best MAC | Median ±0.5 Hz | Median ±2 Hz | Median ±5 Hz |
|---|---:|---:|---:|---:|---:|
| CR2 | 5 | 0.99990 | 0.99993 | 0.99993 | 0.99997 |
| CR3 | 84 | 0.447 | 0.702 | 0.938 | 0.977 |
| CR4 | 195 | 0.270 | 0.662 | 0.933 | 0.982 |

Within ±2 Hz the median numbers of refined modes are 2, 18 and 46.
The span captures at least 90% of the restricted energy for 5, 63 and
165 initial modes respectively. The large rooms retain much of the
spatial pattern in groups of nearby modes even when individual matches
are poor. Larger spans have more freedom to represent a field. This
one-way projection gives no guarantee of accurate resonance frequencies
or pressure at a particular microphone.

For a separate frequency exchange, require mutual best matches, MAC
of at least 0.90 and at least half the total modal mass on the common
cells on both sides. Exchange the squared angular frequencies of all
such pairs, including those outside the band. Keep the pressure fields
on their own meshes and use the fixed uniform damping above. Compare
mean-free spectra over 40 to 60 Hz for the pairs with unchanged probes.
Forward starts on the initial mesh and reverse starts on the refined
mesh. Each shift is relative to its own starting spectrum, in dB.

| Room | Matches in band | All matches | Full shift | Forward | Reverse |
|---|---:|---:|---:|---:|---:|
| CR2 | 5/5 | 41/41 | 0.171 | 0.080 | 0.078 |
| CR3 | 1/84 | 16/439 | 4.205 | 0.046 | 0.125 |
| CR4 | 0/195 | 11/1099 | 4.657 | 0.00023 | 0.00023 |

In CR2 the forward exchange leaves a 0.147 dB gap to the refined
spectrum. In CR3 and CR4 the exchange covers too few modes to estimate
the overall effect of frequency changes. In particular, the small
forward shift in CR4 says little about its 195 unmatched modes in band.

Run on a CUDA node with an existing output directory.

```bash
for room in CR2 CR3 CR4
do
    python -m benchmarks.validation.mesh.panel_overlap "$room" "$OUT/$room"
done
```

The three `benchmarks/validation/mesh/data/panel_overlap_*.csv` files concatenate the room
outputs in numerical order with one header. The modes file lists the
best candidate for each initial mode and flags accepted exchanges.
The span file gives each projection and its mode count. The pairs file
includes all ten positions. Exclude MP5 for CR4 when reproducing the
table. The two gap columns compare each exchanged spectrum with the
original spectrum on the opposite mesh.

</details>

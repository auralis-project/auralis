# CR2 geometry and spatial variation

Changing the seminar room geometry improved the predicted variation in centre time and
clarity between seats. Early decay time got worse. No single run improved all six
measures.

<details class="report">
<summary>Full study and data</summary>

The BRAS source geometry brings the errors in the spatial variation
of centre time (Ts) and early clarity (C50) below Treble's with the
published positions and nine grid points per wavelength. It increases
the error in the variation of early decay time (EDT). None of the
fourteen runs improves on all three published means and all three
spatial deviations at once. The result also depends on the positions,
the grid and how the runs are combined. We keep the original
[comparison](bras-comparison.md) and engine defaults unchanged.

## A scale check independent of the recordings

The [BRAS scene description](https://doi.org/10.14279/depositonce-6726.3)
includes the SketchUp model for the dodecahedron experiment.
The supplied `mat_CR2.txt` lists the room volume, surface area and
five material areas. We use these values to check the export before
computing any acoustical quantities. The repository OBJ is a separate
conversion of the same room.

| Quantity | BRAS | Repository | Vertices | Export |
|---|---:|---:|---:|---:|
| Volume (m³) | 146.1 | 145.053 | 146.094 | 146.094 |
| Area (m²) | 202.53 | 201.565 | 202.527 | 202.527 |
| Ceiling (m²) | 51.62 | 51.705 | 51.952 | 51.621 |
| Concrete (m²) | 56.94 | 56.649 | 56.919 | 56.936 |
| Floor (m²) | 49.29 | 49.782 | 50.020 | 49.291 |
| Plaster (m²) | 34.93 | 33.728 | 33.889 | 34.932 |
| Windows (m²) | 9.75 | 9.701 | 9.747 | 9.747 |

The 262 unique vertices match one to one after multiplying the
repository coordinates by 1.002385048. This is the mean of the three
extent ratios. The largest residual is 12.51 micrometres. The height
changes from 2.98089 to 2.988 m. The volume check balances directed
edges after splitting them at intermediate vertices, then sums signed
tetrahedron volumes and takes the absolute value.

The **vertices** control places the exact exported vertices on the
508 original triangles with their original material labels. The
**export** uses all 505 triangles from the new conversion with the
`mat_CR2_` prefix. Only this conversion reproduces all five material
areas to the stated precision. The last two columns in the acoustic
tables repeat the repository and exported geometries with the
[SOFA positions](bras-comparison.md#cr2-coordinate-check). The first
three Auralis columns use the positions from the article.

We keep the three driver heights, 710 Hz transition, wall model and
material coefficients from the [resonance study](driver-resonance.md).
The room measurements play no role in the geometry correction.
Some BRAS material estimates already use measured decay.

## Errors over 17 third octaves

For each seed take the mean and population standard deviation over
ten source and receiver pairs per band. Compare with the corresponding
[measurement curves](https://docs.treble.tech/validation/rooms/CR2)
and average absolute errors over bands, then seeds. Smaller is better.
The SOFA rows use an independent analysis of the same recordings as
the target. The column headings refer to simulation inputs. All
fourteen seeds share a wave solution for each geometry and layout.

| Mean | Treble | Repository | Vertices | Export | Repo SOFA | Export SOFA |
|---|---:|---:|---:|---:|---:|---:|
| Plot EDT (s) | 0.14142 | 0.12936 | 0.14146 | 0.14042 | 0.13061 | 0.13810 |
| Plot Ts (ms) | 13.006 | 7.210 | 6.204 | 6.305 | 6.979 | 6.089 |
| Plot C50 (dB) | 0.858 | 0.682 | 0.739 | 0.723 | 0.657 | 0.716 |
| SOFA EDT (s) | 0.14292 | 0.13008 | 0.14357 | 0.14249 | 0.13146 | 0.14048 |
| SOFA Ts (ms) | 16.597 | 8.888 | 8.239 | 8.070 | 8.559 | 7.789 |
| SOFA C50 (dB) | 0.747 | 0.486 | 0.535 | 0.526 | 0.447 | 0.530 |

| Spread | Treble | Repository | Vertices | Export | Repo SOFA | Export SOFA |
|---|---:|---:|---:|---:|---:|---:|
| Plot EDT (s) | 0.05203 | 0.04929 | 0.05641 | 0.05851 | 0.05117 | 0.05782 |
| Plot Ts (ms) | 3.742 | 3.853 | 3.385 | 3.367 | 3.984 | 3.376 |
| Plot C50 (dB) | 0.515 | 0.588 | 0.499 | 0.502 | 0.638 | 0.559 |
| SOFA EDT (s) | 0.05187 | 0.04678 | 0.05400 | 0.05607 | 0.04713 | 0.05517 |
| SOFA Ts (ms) | 3.930 | 3.635 | 3.359 | 3.407 | 3.771 | 3.337 |
| SOFA C50 (dB) | 0.488 | 0.569 | 0.482 | 0.483 | 0.624 | 0.542 |

Replacing the vertices alone explains most of the shift. With the
export and the published positions, the nine bands below 710 Hz
account for most of the change in spread. The plotted Ts error for
these bands drops from 5.059 to 4.180 ms and C50 from 0.901 to
0.741 dB. EDT rises from 0.06683 to 0.08379 s. Above 710 Hz the
respective changes are below 0.05 ms, 0.002 dB and 0.001 s.

The export improves all three means over Treble in eight of
fourteen runs against each reference. The other six miss EDT.
For the plotted spread, one run improves EDT, thirteen improve Ts
and ten improve C50. With SOFA positions none improves C50 spread.
Reading the plot as sample deviations also removes the C50 lead
on average, with 0.513 dB for the export and 0.489 dB for Treble.

The narrow margins also depend on frequency coverage. Drop one
of the 17 bands at a time and average the remaining errors over
bands and seeds. The export with article positions beats Treble
on the plotted mean EDT for nine omissions. For plotted spread
it wins once on EDT, 17 times on Ts and 12 times on C50.

If we first average the predicted parameters at each position
over the fourteen runs, the export gives plot spread errors of
0.07426 s, 3.910 ms and 0.589 dB. All three are higher than
Treble's. The two averaging orders measure different quantities.
Ray tracing and synthesis add variation even at a fixed position.

### Individual positions

The following RMS errors compare each pair with its own recording.
Each value averages fourteen RMS errors over positions and bands.
Treble does not publish equivalent individual room predictions.
The export reduces the paired Ts error and increases the other two
with the positions from the article.

| SOFA | Repository | Vertices | Export | Repo SOFA | Export SOFA |
|---|---:|---:|---:|---:|---:|
| EDT (s) | 0.30789 | 0.32142 | 0.32187 | 0.30340 | 0.32513 |
| Ts (ms) | 21.216 | 20.269 | 20.218 | 21.511 | 20.680 |
| C50 (dB) | 2.550 | 2.560 | 2.566 | 2.614 | 2.632 |

## Transfer functions

Each entry gives mean absolute error in dB, RMS error in dB and
Pearson correlation against the published measurement. We remove
the mean level over 40 to 200 Hz as in the
[transfer study](driver-resonance.md#cr2-transfer-functions).
The positions follow the article.

| Pair and step | Treble | Repository | Export |
|---|---:|---:|---:|
| LS1 to MP4, 1 Hz | 4.830 / 6.479 / 0.489 | 4.442 / 5.966 / 0.525 | 4.584 / 6.141 / 0.490 |
| LS2 to MP5, 1 Hz | 4.951 / 7.043 / 0.525 | 4.726 / 6.539 / 0.561 | 4.667 / 6.695 / 0.540 |
| LS1 to MP4, 0.25 Hz | 4.905 / 6.445 / 0.487 | 4.566 / 6.063 / 0.510 | 4.643 / 6.196 / 0.480 |
| LS2 to MP5, 0.25 Hz | 4.939 / 7.044 / 0.538 | 4.660 / 6.543 / 0.564 | 4.592 / 6.543 / 0.559 |

At 1 Hz spacing all fourteen runs with the export improve all three
scores for both pairs. At 0.25 Hz spacing all lose on correlation
at MP4. Both findings hold against either reference. With SOFA
positions the export also loses on correlation at MP5 at both
spacings. Taking LS1 from the MP5 plot title in place of LS2
raises the export error at 1 Hz spacing to 5.971 dB with the
article positions. Across all ten recordings, the mean absolute
error at 1 Hz rises from 4.514 to 4.681 dB with the export.

## Finer wave grid

The resolution check uses the article positions and the same first
seven seeds at both resolutions. The columns give the number of
grid points per wavelength at the upper design frequency of 1065 Hz. With
the same limit of 450 million subcells, the air fraction subdivision
falls from three per axis to two on the fine grid. The solver
reports 1.25 m² of unmapped wall area on the coarse export and
0.02 m² on the fine export. The corresponding figures for the
repository geometry are 1.16 and 0.02 m². This comparison changes
both the wave spacing and the air fraction sampling.

| Plot error | Treble | Repo 9 | Export 9 | Repo 18 | Export 18 |
|---|---:|---:|---:|---:|---:|
| EDT mean (s) | 0.14142 | 0.13010 | 0.14113 | 0.14114 | 0.13629 |
| Ts mean (ms) | 13.006 | 7.218 | 6.335 | 8.534 | 8.141 |
| C50 mean (dB) | 0.858 | 0.682 | 0.731 | 0.741 | 0.727 |
| EDT spread (s) | 0.05203 | 0.04987 | 0.05955 | 0.06226 | 0.06374 |
| Ts spread (ms) | 3.742 | 3.812 | 3.360 | 3.592 | 3.748 |
| C50 spread (dB) | 0.515 | 0.587 | 0.505 | 0.586 | 0.563 |

At 18 points the export improves all three means over Treble in
six of seven runs with either reference. All three average spread
errors exceed Treble's against the plot. The Ts difference is only
0.006 ms. Against SOFA the Ts spread error is smaller at 3.670 ms
versus 3.930 ms. The two coarse grid spread gains against the plot
do not survive the change in resolution.

The finer grid restores the correlation advantage at MP4. With the
export all seven seeds improve all three transfer scores on both
pairs at both spacings against both references. At 0.25 Hz spacing
the plotted MP4 errors are 4.449 and 5.824 dB with correlation
0.548. For MP5 they are 4.405 and 6.218 dB with correlation 0.600.
The finer grid also reduces the paired EDT error for the export
from 0.32065 to 0.30440 s over the same seven seeds.

## Reproduction

Use the [resonance run](driver-resonance.md#reproduction) for
`OUT/2rot9`, `OUT/2rot18`, the simulation environment, the three SVG files and
`CR2_SOFA`. Rebuild `OUT/xy` with the [coordinate
check](bras-comparison.md#reproduction). Use a new directory outside the
repository for `MESH`. Set `SKP` to `Geometry/CR2_RIR_Dodecahedron.skp`
from the BRAS scene archive. The export used OpenSKP 1.9.0,
mapbox-earcut 2.1.0, Shapely 2.2.0 and trimesh 5.2.5.

```bash
mkdir -p "$MESH"
python BRAS/skp_to_obj.py "$SKP" "$MESH/source.obj" --keep mat_CR2_
python -m benchmarks.bras.rooms.cr2_geometry "$MESH/source.obj" "$MESH/vertices.obj"
seeds="1234 2234 3234 4234 5234 6234 7234 8234 9234 10234 11234 12234 13234 14234"
for layout in vertices source sofa
do
    mesh="$MESH/$layout.obj"
    extra=()
    if [ "$layout" = sofa ]
    then
        mesh="$MESH/source.obj"
        extra=(--sofa-xy)
    fi
    for unit in low mid high
    do
        python -m benchmarks.bras.sources.driver_pressure CR2 cr2.svg "$MESH/$layout" "$CR2_SOFA" $seeds \
            --eyring-match --grid rot9 --unit "$unit" --cache-waves --resonance \
            --cr2-mesh "$mesh" "${extra[@]}"
    done
done
for unit in low mid high
do
    python -m benchmarks.bras.sources.driver_pressure CR2 cr2.svg "$MESH/fine" "$CR2_SOFA" \
        1234 2234 3234 4234 5234 6234 7234 --eyring-match --grid rot18 \
        --unit "$unit" --cache-waves --resonance --cr2-mesh "$MESH/source.obj"
done
python -m benchmarks.bras.rooms.cr2_mesh_scores "$OUT/2rot9" "$OUT/2rot18" "$OUT/xy" "$MESH" \
    cr2.svg "$CR2_SOFA" mp4.svg mp5.svg --workers 4
```

The SHA-256 digests of the input SKP and the exported OBJ are
`7ed96d69d616b986d062aa4a59db24b2c5a462aaabfffa4d7b80bf4372cb70af` and
`d7283d19e1505d88b6ab2faec660c40e4f50070218ccd05ea93091b77778bd53`.
The scorer checks the OBJ digest for every changed run. It also
rebuilds the vertex control and checks the faces and labels.

Compare `cr2_mesh.csv` and `cr2_mesh_transfer.csv` under `MESH` with
the tables in `benchmarks/treble/data/`. The five layouts in column order are
`original`, `vertices`, `source`, `positions` and `sofa`. Only `original` and
`source` have seven extra runs each with `rot18`. The room table includes
separate scores below and above 710 Hz. The rows
`first`, `repeat` and `ensemble` average predictions at each position
over the first seven, last seven and all fourteen seeds respectively.
The scorer prints the number of single band omissions favouring
Auralis for the room mean and population deviation.

</details>

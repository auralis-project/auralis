# Geometry resolution in the auditorium

Using three subdivisions per axis in CR4 reduced the error in the spread of early decay
time. Treble still had the smaller error on that curve.

<details class="report">
<summary>Full study and data</summary>

A higher memory limit lets CR4 use the same three subdivisions per
axis as CR2. With fourth order walls on the original grid, this
reduces the error on the spatial variation of early decay time
(EDT). Treble still leads on that curve.

## Controlled change

The wave solver estimates how much air each cell contains using a
finer grid. At the original placement, three subdivisions per axis
require about 105 million subcells in CR2 and 1,206 million in CR4.
With the default limit of 450 million, CR4 reports a fallback to
two subdivisions. Raising the limit to 1,300 million keeps three
in both rooms. The wave spacing, time step, materials, source,
geometry inputs and ray seeds stay fixed.

Reuse the [wall study](wall-grids.md) for CR2, including both
transfer functions. Repeat CR4 on the original grid and with a
half cell shift on all axes. Check the log for the actual factor
and compare the grid metadata with the original captures.
For each source unit, subtract the original pressure at two
independent seeds. The largest absolute difference between the
two estimates of the wave change is below 7e-18. Apply that
change to each of the 28 pressure records before filtering.

## CR4 results

Entries are mean absolute errors on population deviations over
ten positions, averaged over 17 third octaves and 28 seeds.
All four fourth order cases improve on Treble for all four room
means and for C50 and D50 spread against both references.

| Fourth order | EDT plot (ms) | EDT SOFA (ms) | Ts plot (ms) | Ts SOFA (ms) |
|---|---:|---:|---:|---:|
| Treble | 66.19 | 58.34 | 5.740 | 5.484 |
| Two subdivisions, original | 75.86 | 71.82 | 5.276 | 4.886 |
| Three subdivisions, original | 72.65 | 71.59 | 5.581 | 5.187 |
| Two subdivisions, pair | 62.44 | 57.82 | 5.486 | 5.311 |
| Three subdivisions, pair | 58.79 | 54.90 | 5.659 | 5.429 |

The change on the original grid is small against the recordings.
At 160 Hz the predicted EDT deviation with three subdivisions is
172 ms against 414 ms on the plot. At 200 Hz it is 507 ms against
327 ms. Averaging the two grid predictions at each position moves
these predictions to 316 and 417 ms.

With three subdivisions and fourth order walls, the pair wins
all eight CR4 comparisons in both series of fourteen against both
references. Only ten individual seeds win all eight against the
plots and eleven against the recordings. Reading the published
deviations as sample values reduces the pooled totals to seven
and six respectively. With second order walls the pair loses on
Ts spread against both references under the population convention.

Across both rooms, the fourth order pair still leads on 13 of
14 curves under the population convention. The exception is
CR2 C50 spread. Keeping the original grid in both rooms also
gives 13 with a deficit on CR4 EDT spread. Choosing the better
placement separately for each room would use the target results.

## Reproduction

Use the [wall study captures](wall-grids.md#reproduction) made
with the default limit. Set `FINE` to an empty folder outside
the repository. Allow several GB of extra host memory per process.
The higher limit applies only to the new captures.

```bash
mkdir -p "$FINE/second" "$FINE/fourth"
for axes in 000 111
do
    for unit in low mid high
    do
        AURALIS_SUBGRID_MAX=1300 python -m benchmarks.bras.grids.room_offsets CR4 cr4.svg "$CR4_SOFA" \
            "$ROWS" "$CROSS" "$FINE/second" "$unit" "$axes" \
            > "$FINE/second/CR4-$axes-$unit.log" 2>&1
        AURALIS_SUBGRID_MAX=1300 python -m benchmarks.bras.grids.wall_grids CR4 cr4.svg "$CR4_SOFA" \
            "$ROWS" "$CROSS" "$FINE/fourth" "$unit" "$axes" \
            > "$FINE/fourth/CR4-$axes-$unit.log" 2>&1
    done
done
python -m benchmarks.bras.grids.grid_subdivision "$ROWS" "$CROSS" "$SHIFT" "$WALLS" "$FINE" \
    cr4.svg "$CR4_SOFA" "$FINE" --workers 4
python -m benchmarks.bras.grids.offset_summary "$FINE" --study grid_subdivision
```

Compare `grid_subdivision.csv` and `grid_subdivision_bands.csv`
with the copies in `benchmarks/treble/data/`. The `x2` rows reproduce the
previous CR4 scores. The `x3` rows use finer geometry. To audit
the archived tables without the pressure files, run the summary
without the folder. Use `--study wall_grids` for the CR2 controls.

</details>

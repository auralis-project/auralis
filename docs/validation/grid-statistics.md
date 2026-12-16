# Spatial variation before and after grid averaging

Averaging predictions at each seat can hide variation across a room. In one two-grid
test, averaging variances instead raised the early decay spread error from 58.79 to
64.70 ms.

<details class="report">
<summary>Full study and data</summary>

Averaging two predictions at every seat smooths some of the
differences between seats. How much does that affect the
[grid origin comparison](room-offsets.md)? Using the same runs,
we can calculate three different estimates of spatial variation.
None closes the CR2 clarity gap.

## What changes

For a fixed band and ray seed, let $x_{gi}$ be the parameter at
source and receiver pair $i$ on grid $g$. Use population deviations
and equal weights throughout.

- **Position** takes the deviation across the ten positions after
  averaging each position over grids.
- **Deviation** computes the deviation on each grid separately,
  then averages the deviations.
- **Variance** averages the spatial variances over grids, then
  takes the square root.

The first gives the spread of the actual averaged predictions.
The other two estimate typical spread across grids. They do not
provide a new prediction at any individual seat. The room mean
is the same in all three calculations.

Position cannot exceed Deviation by the triangle inequality.
Deviation cannot exceed Variance by the root mean square inequality.
The difference of the squared outer estimates is exactly

$$
\mathbb E_g[\mathrm{Var}_i(x_{gi})]
-\mathrm{Var}_i(\mathbb E_g[x_{gi}])
=\mathbb E_i[\mathrm{Var}_g(x_{gi}-\mathbb E_j[x_{gj}])].
$$

Subtracting each grid's own mean removes common shifts. The
right side measures disagreement on the pattern across positions.
We check the identity separately for every band, seed and metric.

## CR2 clarity

Use the [fourth order wall calculation](wall-grids.md) with
the original grid and a half cell shift on all axes. Entries
give C50 deviations in dB averaged over 28 seeds. The final
column gives the right side of the identity in squared dB,
averaged after computing it for each seed.

| Hz | Plot | Position | Deviation | Variance | Lost variance |
|---|---:|---:|---:|---:|---:|
| 100 | 1.983 | 4.009 | 4.011 | 4.011 | 0.013 |
| 200 | 2.924 | 2.192 | 2.388 | 2.424 | 1.069 |
| 250 | 2.683 | 2.112 | 2.193 | 2.260 | 0.646 |
| 315 | 3.950 | 1.994 | 2.037 | 2.039 | 0.184 |

The order of operations explains part of the deficit at 200
and 250 Hz. It has little effect on the larger discrepancies
at 100 and 315 Hz.

The next table gives mean absolute errors over all 17 third
octaves and 28 seeds. Each entry gives the error against the
plot followed by the error against SOFA. All rows use three
geometry subdivisions per axis in CR2.

| Grids | Position | Deviation | Variance |
|---|---:|---:|---:|
| Second order, two | 0.567 / 0.553 | 0.552 / 0.537 | 0.546 / 0.531 |
| Second order, eight | 0.558 / 0.544 | 0.541 / 0.526 | 0.537 / 0.523 |
| Fourth order, two | 0.561 / 0.547 | 0.547 / 0.532 | 0.541 / 0.526 |

Treble gives 0.515 and 0.488 dB. The two fourth order grids
also show a tradeoff on the plot. Using Variance instead of
Position reduces the EDT spread error from 47.55 to 44.78 ms.
The Ts spread error increases from 3.613 to 3.827 ms, crossing
the Treble value of 3.742 ms.

## CR4 cross-check

With [three subdivisions](grid-subdivision.md) and two fourth
order grids, switching from Position to Variance raises the
plotted EDT spread error from 58.79 to 64.70 ms. The Ts spread
error rises from 5.659 to 5.834 ms, above Treble's 5.740 ms.
Against SOFA the EDT spread error goes from 54.90 to 59.56 ms,
above Treble's 58.34 ms. All methods use the same positions and
wave fields. The 28 seeds test variation of the ray contribution.

## Reproduction

Use the complete [grid origin captures](room-offsets.md#reproduction),
the [fourth order captures](wall-grids.md#reproduction) and
the [finer CR4 geometry](grid-subdivision.md#reproduction).
Set `STATS` to an empty folder outside the repository.

```bash
python -m benchmarks.bras.grids.grid_statistics "$MESH" "$ROWS" "$CROSS" "$SHIFT" "$WALLS" "$FINE" \
    cr2.svg cr4.svg "$CR2_SOFA" "$CR4_SOFA" "$STATS" --workers 4
```

Compare the two CSV files with the copies in `benchmarks/treble/data/`.
In `grid_statistics.csv`, filter by room, grid group, metric,
reference and `ddof=0`, then average the errors across seeds.
The alternative `ddof=1` converts plotted sample deviations to
population values. Groups ending in `-x3` use the higher memory
limit for CR4. The table `grid_statistics_bands.csv` reports
the spread estimates and lost variance for each band.

</details>

# Wall closure and the first 50 ms

Fourth-order walls gave lower errors than Treble for all six CR2 means and spreads over
28 seeds on the original grid. The spread of early decay in CR4 remained harder to
predict.

<details class="report">
<summary>Full study and data</summary>

The fourth order wall closure brings all six CR2 mean and spread
errors below Treble's on the original grid when averaged over
28 seeds. CR4 still has a larger error on the spread of early
decay time (EDT). Using two grids changes which room falls short.
Neither rule improves on all 14 published curves when applied to
both rooms.

## Comparison on matched grids

Repeat the [grid origin study](room-offsets.md) on the original
grid and the grid shifted by half a cell along all three axes.
Use the same [causal source filters](driver-phase.md), geometry,
materials, positions, wave resolution and ray seeds. The interior
stencil is fourth order. The wall stencil changes from second to
fourth order with `fdtd_wall_order4=True`. This also changes the
discrete reflection model used to fit the wall filters. No room
measurement enters that fit. Some BRAS inputs already contain
estimates from measured decays.

**One** uses the original grid. **Pair** averages parameter
predictions at each position on the two grids before calculating
the spatial statistics. Compare means and population deviations
over ten positions, then average the absolute errors over 17 third
octaves and 28 runs. These are the [population convention](plot-deviations.md)
scores against the plotted measurements. All seven mean curves
favour Auralis for each column. The table gives the errors in
spatial deviation.

| Metric | Treble | Second, one | Fourth, one | Second, pair | Fourth, pair |
|---|---:|---:|---:|---:|---:|
| CR2 EDT (s) | 0.05203 | 0.05313 | 0.05177 | 0.05019 | 0.04755 |
| CR2 Ts (ms) | 3.742 | 3.579 | 3.662 | 3.516 | 3.613 |
| CR2 C50 (dB) | 0.515 | 0.475 | 0.469 | 0.567 | 0.561 |
| CR4 EDT (s) | 0.06619 | 0.06613 | 0.07586 | 0.05920 | 0.06244 |
| CR4 Ts (ms) | 5.740 | 5.813 | 5.276 | 5.633 | 5.486 |
| CR4 C50 (dB) | 0.672 | 0.601 | 0.594 | 0.570 | 0.563 |
| CR4 D50 | 0.03022 | 0.02949 | 0.02945 | 0.02854 | 0.02841 |

The fourth order single grid wins all six plotted CR2 comparisons
on eight individual runs. The pooled EDT spread lead is only
0.26 ms, below the rounding bound. It reverses in the second
series of fourteen, where the error is 0.05235 s. Dropping one
seed preserves all six leads for 27 of the 28 omissions.

Against the SOFA recordings the fourth order single grid wins
all six CR2 comparisons in both series. For CR4 the EDT spread
error is 0.07182 s against 0.05834 s for Treble. Pair averaging
reduces this to 0.05782 s. The lead reverses in the second series
alone. In CR2, pair averaging raises the SOFA C50 spread error
from 0.449 to 0.547 dB against 0.488 dB for Treble.

## Where the C50 difference occurs

C50 is ten times the base ten logarithm of the energy ratio
between the first 50 ms and the remainder. For the fourth order
pair the predicted CR2 C50 spatial deviation at 100 Hz is
4.009 dB against 1.983 dB on the measurement plot. At 315 Hz it
is 1.994 dB against 3.950 dB. The two large errors have opposite
signs.

The change from one grid to two is especially clear at 200 and
250 Hz. The absolute errors in spatial deviation rise from 0.119
and 0.056 dB to 0.732 and 0.571 dB. The RMS error at individual
positions against the recordings, averaged across runs, falls
from 2.613 to 2.555 dB across all bands. Reducing the error at
individual positions can still reduce the predicted spatial
variation too much.

## Energy around the direct arrival

Zero phase band filters spread energy to both sides of the
arrival. Keep the end of the early interval at 50 ms after the
broadband onset in all four calculations. Use the same analysis
for simulations and SOFA recordings. The two plotted curves
stay fixed.

- **Onset** starts the energy integral at the detected onset.
- **Record** includes filtered energy from the start of the record.
- **Padded** also includes one second of negative lags from the
  zero padded FFT. The end of the record stays fixed.
- **Split** divides the broadband signal at the cutoff before
  filtering. Integrate both parts separately over the full FFT
  period. For simulated signals the source filters precede the
  split. This changes interference across the cutoff.

The controls concern C50 only. The table gives CR2 spatial
deviation errors in dB. The Treble error against the plot is
0.515 dB throughout.

| Window | Fourth, one vs plot | Fourth, pair vs plot | Fourth, pair vs SOFA | Treble vs SOFA |
|---|---:|---:|---:|---:|
| Onset | 0.469 | 0.561 | 0.547 | 0.488 |
| Record | 0.446 | 0.539 | 0.553 | 0.491 |
| Padded | 0.451 | 0.539 | 0.590 | 0.521 |
| Split | 0.543 | 0.620 | 0.682 | 0.560 |

None of these timing controls closes the gap for the two-grid
average. All four keep the fourth order pair ahead on CR4 C50
spread against both references.

## CR2 transfer functions

The fourth order single grid and the fourth order pair each
improve on Treble in all 28 runs on both published pairs against
both references at 1 Hz and 0.25 Hz spacing from 40 to 200 Hz.
For the pair, average the two relative levels in dB at each
frequency. The smallest pooled advantages across the eight
comparisons are 0.229 dB in mean absolute error, 0.283 dB in
RMS error and 0.0111 in correlation. For the single grid they
are 0.253 dB, 0.245 dB and 0.0031. The shifted grid alone loses
on correlation in at least one comparison. These are shape
scores with the [same source ambiguity](driver-grid.md) at MP5.

## Reproduction

Use the [grid origin captures](room-offsets.md#reproduction),
including the original pressure series and the `111` displacement
in `SHIFT`. Set `WALLS` to a new directory outside the repository.
The scorer checks the run logs for the two verification seeds
and the wall option. Keep the logs alongside the pressure changes.

```bash
mkdir -p "$WALLS"
for axes in 000 111
do
    for unit in low mid high
    do
        python -m benchmarks.bras.grids.wall_grids CR2 cr2.svg "$CR2_SOFA" "$MESH" "$CROSS" \
            "$WALLS" "$unit" "$axes" > "$WALLS/CR2-$axes-$unit.log" 2>&1
        python -m benchmarks.bras.grids.wall_grids CR4 cr4.svg "$CR4_SOFA" "$ROWS" "$CROSS" \
            "$WALLS" "$unit" "$axes" > "$WALLS/CR4-$axes-$unit.log" 2>&1
    done
done
python -m benchmarks.bras.grids.wall_grid_scores "$MESH" "$ROWS" "$CROSS" "$SHIFT" "$WALLS" \
    cr2.svg cr4.svg "$CR2_SOFA" "$CR4_SOFA" mp4.svg mp5.svg "$WALLS" --workers 4
```

Compare the three files with the copies under `benchmarks/treble/data/`.
The room table `wall_grids.csv` includes the 28 individual runs
and both deviation conventions. Select `ddof=0` for the tables
above. The file `wall_grids_clarity.csv` gives per-band C50
statistics and errors averaged over runs. The transfer file
`wall_grids_transfer.csv` includes the additional eight recorded
pairs and the alternate MP5 label.

</details>

# Common wave spacing and new ray seeds

With the same wave spacing, Auralis had smaller average errors on 12 of 14 room curves
against the plots and on all 14 against the recordings. Both groups of 28 ray seeds
gave the same counts.

<details class="report">
<summary>Full study and data</summary>

Auralis has smaller average errors on 12 of 14 room curves
against the published plots and on all 14 against a fresh
analysis of the BRAS recordings. Both groups of 28 ray seeds
give these counts. Treble leads on the plotted spatial
variation of C50 and D50 in CR4. The comparison depends on
the reference and on when we average over seeds.

## What stays fixed

The [resolution study](grid-resolution.md) used the same points
per wavelength in two rooms with different crossover frequencies.
This gives cells about twice as wide in CR4. Here we use nine
points per wavelength at 1065 Hz in both rooms. This frequency
is 1.5 times the higher of the two crossovers. We keep the original
crossover in each room. The small difference in spacing comes from
the speed of sound.

| Room | Crossover | Points at 1.5 times crossover | Wave cell | Geometry sample |
|---|---:|---:|---:|---:|
| CR2 | 710 Hz | 9 | 35.84 mm | 11.95 mm |
| CR4 | 355 Hz | 18 | 35.93 mm | 11.98 mm |

Keep three geometry subdivisions per axis, the original grid
placement, fourth order walls, the [source geometry in CR2](cr2-geometry.md)
and [raised rows in CR4](cr4-rows.md). Use the same materials
and [causal loudspeaker model](driver-phase.md) as before.
The rule was set before the new 18-point CR4 calculation.
Prior tests on these rooms motivated it. The comparison remains
exploratory. No new room measurement sets a material, source
parameter or grid spacing. Some supplied material values already
include estimates from measured decays.

In CR4 the new grid contains 182.3 million air cells. The solver
reports three subdivisions. The warning about 64 small air
pockets on the coarser grids does not appear on this grid.
The existing controls at 9 and 13.5 points use
three and two subdivisions respectively. Only the comparison
between 9 and 18 points holds the subdivision count fixed.
The wave step and the representation of thin objects change
with resolution.

## Repeated ray calculations

Keep the original 28 seeds and run the next 28 in the same
sequence. Each group consists of two series of fourteen.
Independently replay the first original seed in both rooms and
check every pressure sample from each of the three source units
at all ten positions for exact equality. Count the replay only
once. Check each wave change with two complete runs before
adding it to the original pressure records, as in the
[grid origin experiment](room-offsets.md).

Each error is a mean absolute difference over 17 third octaves
for one ray seed. The tables average these errors over seeds.
Standard deviations use the [population convention](plot-deviations.md)
across ten positions. CR2 has three means and three deviations.
CR4 has four of each. The ambiguous fourth CR2 panel remains
outside the counts. The new seeds check the ray contribution.
They share a wave calculation and use the same rooms, measurement
curves and recordings as the first 28.

### Both rooms

Each count below is out of 14. The last column counts individual
runs that lead on all fourteen curves, out of 56. Plot and SOFA
use the same published prediction. Only the measurement reference
changes.

| Grid | Reference | First 28 | Next 28 | All 56 | Complete runs |
|---|---|---:|---:|---:|---:|
| 9 points | Plot | 13 | 11 | 13 | 1 |
| 13.5 points | Plot | 11 | 9 | 11 | 0 |
| Common spacing | Plot | 12 | 12 | 12 | 1 |
| 9 points | SOFA | 13 | 13 | 13 | 0 |
| 13.5 points | SOFA | 12 | 12 | 12 | 0 |
| Common spacing | SOFA | 14 | 14 | 14 | 10 |

At the common spacing all seven mean curves favour Auralis
for both references. Using sample deviations instead would
give 9 of 14 against the plots and 13 of 14 against SOFA over
the 56 runs. We retain the population convention throughout.

### CR2

All six errors are smaller than Treble's for each set of 28
runs against each reference. This leads to 18 complete individual
wins out of 56 against the plot and 36 against SOFA. Here are the
pooled errors at the common spacing.

| Curve | Auralis plot | Treble plot | Auralis SOFA | Treble SOFA |
|---|---:|---:|---:|---:|
| EDT mean (s) | 0.13484 | 0.14142 | 0.13732 | 0.14292 |
| Ts mean (ms) | 6.279 | 13.006 | 8.744 | 16.597 |
| C50 mean (dB) | 0.757 | 0.858 | 0.556 | 0.747 |
| EDT spread (s) | 0.05152 | 0.05203 | 0.04866 | 0.05187 |
| Ts spread (ms) | 3.674 | 3.742 | 3.386 | 3.930 |
| C50 spread (dB) | 0.472 | 0.515 | 0.453 | 0.488 |

The plotted EDT spread advantage is 0.26 ms in the initial group
and 0.75 ms in the repeat. Its pooled value of 0.51 ms is close
to its 0.48 ms ray standard error. The four series of fourteen
give +0.84, -0.32, +2.09 and -0.58 ms. Only five of seventeen
individual bands favour Auralis for EDT spread. Equal weighting
of the absolute errors still gives Auralis the pooled lead.
The rounding bounds below do not guarantee the EDT and Ts
spread leads. All six SOFA leads clear these bounds.

For both published transfer functions, Auralis leads in all 56
runs against both references at both frequency steps. The
smallest pooled gains across the eight comparisons are 0.253 dB
in absolute error, 0.245 dB in RMS error and 0.00314 in
correlation. At 13.5 points the corresponding gains are 0.353 dB,
0.385 dB and 0.03361. These are relative level comparisons
using LS2 at MP5, with the [source label and frequency range
limitations](grid-resolution.md#cr2-transfer-functions).

### CR4

All four means improve on Treble. The common spacing reduces
the plotted EDT spread error from 72.56 ms at nine points to
59.21 ms. It increases the C50 spread error from 0.608 to
0.738 dB. The pooled errors at the common spacing follow.

| Curve | Auralis plot | Treble plot | Auralis SOFA | Treble SOFA |
|---|---:|---:|---:|---:|
| EDT mean (s) | 0.11816 | 0.22001 | 0.12454 | 0.22278 |
| Ts mean (ms) | 10.481 | 16.790 | 8.426 | 20.785 |
| C50 mean (dB) | 0.811 | 0.995 | 0.571 | 1.612 |
| D50 mean | 0.03727 | 0.04900 | 0.02628 | 0.07877 |
| EDT spread (s) | 0.05921 | 0.06619 | 0.05678 | 0.05834 |
| Ts spread (ms) | 5.100 | 5.740 | 4.869 | 5.484 |
| C50 spread (dB) | 0.738 | 0.672 | 0.651 | 0.666 |
| D50 spread | 0.03151 | 0.03022 | 0.02628 | 0.02788 |

At 200 Hz, C50 spread is 2.579 dB on the plot and 3.240 dB
from SOFA. Treble predicts 2.087 dB and Auralis averages
4.002 dB. The Auralis error margin in this band moves from
a deficit of 0.931 dB to a lead of 0.391 dB. This accounts
for 0.078 dB of the 0.081 dB shift in the full curve margin.
Omitting this band would leave Treble ahead on C50 spread
against both references. No single omission reverses Treble's
C50 spread lead against the plot.

D50 spread changes sides at several frequencies, including
125 and 200 Hz. The SOFA advantage of 0.00160 survives every
single band omission but falls below the rounding bound.
C50 and D50 both describe the split of energy at 50 ms.

### Averaging before scoring

For a separate check, average the predictions at each position
over seeds, then compute the mean and spatial deviation of those
ten averages. This estimates the error of one ensemble prediction.
Averaging errors instead estimates the expected error of one
stochastic run. These operations need not agree.

In CR2 the ensemble of 56 retains the three mean leads against
the plots but loses all three spread comparisons. The EDT spread
error increases from 51.52 to 73.86 ms. The Ts spread error
increases from 3.674 to 4.178 ms and C50 from 0.472 to 0.567 dB.
Against SOFA the ensemble retains four leads, including Ts spread.
The spatial agreement of individual runs thus depends in part
on variation in the stochastic component.

In CR4 the ensemble retains six leads against the plot. It
loses the EDT spread lead against SOFA, giving seven of eight.
Across both rooms, this gives nine of fourteen against the plot
and eleven against SOFA. A small spread error alone cannot show
that the largest and smallest values occur at the correct seats.

## Reading uncertainty

The [original rounding check](plot-deviations.md) bounds the
effect of rounding a position to the nearest decimal step.
The mean and population deviation can each move by at most
half the step. We use the same assumption but account for the
shared target of the two errors.

For one band let $I$ be the interval of possible Treble values
and $J$ the interval of possible measurement values. For SOFA,
$J$ contains only the value computed from the recordings.
Given unrounded Auralis estimates $p_s$ for the individual seeds,
a lower bound on the error advantage is

$$
\min_{x\in J} \left(\mathrm{dist}(x,I)
-\frac{1}{N}\sum_s |p_s-x|\right).
$$

Between consecutive endpoints of $I$ the distance is linear.
Subtracting the mean absolute deviation gives a concave function
there, so we only need the endpoints of $J$ and any endpoints
of $I$ inside $J$. Average these minima over the bands. A positive
result guarantees a lead under these rounding assumptions.
A negative result alone does not establish a reversal. The
calculation lets different bands, means and deviations vary
independently. It does not account for measurement error or the
choice of physical model.

The separate band check drops one third octave at a time.
It keeps the remaining bands equally weighted. The full score
always includes all bands. The ray standard error in the summary
is the sample deviation of the 56 individual error margins divided
by the square root of 56. This describes stochastic variation
conditional on the fixed wave field.

Of the 14 common spacing comparisons, ten plot leads and
thirteen SOFA leads clear the rounding bounds. Five plot leads
and eight SOFA leads survive every single band omission. The
two checks address different sources of uncertainty.

## Reproduction

Use the [wave resolution captures](grid-resolution.md#reproduction)
through both original series, including the `WALLS`, `FINE` and
`DENSE` folders. Keep the same GPU backends. Set `REPEAT` and
`COMMON` to new folders outside the repository. The large CR4
run needs substantial host memory for about 9.4 billion subcells.
Use one process at a time if memory is limited.

```bash
mkdir -p "$COMMON" "$REPEAT"
seeds="1234 $(seq 29234 1000 56234)"
for unit in low mid high
do
    AURALIS_SUBGRID_MAX=450 python -m benchmarks.bras.sources.driver_pressure CR2 cr2.svg \
        "$REPEAT/check2" "$CR2_SOFA" $seeds --eyring-match --grid rot9 \
        --unit "$unit" --cache-waves --resonance --cr2-mesh "$MESH/source.obj"
    AURALIS_SUBGRID_MAX=450 python -m benchmarks.bras.sources.driver_pressure CR4 cr4.svg \
        "$REPEAT/check4" "$CR4_SOFA" $seeds --eyring-match --grid rot9 \
        --unit "$unit" --cache-waves --resonance --seat-rows raised
    AURALIS_SUBGRID_MAX=10000 python -m benchmarks.bras.grids.wall_grids CR4 cr4.svg "$CR4_SOFA" \
        "$ROWS" "$CROSS" "$COMMON" "$unit" 000 --ppw 18 \
        > "$COMMON/CR4-000-$unit.log" 2>&1
done
python -m benchmarks.bras.grids.wave_spacing CR2 "$MESH" "$CROSS" "$REPEAT" "$WALLS" "$DENSE" \
    "$COMMON" cr2.svg "$CR2_SOFA" "$COMMON" --plots mp4.svg mp5.svg --workers 4
python -m benchmarks.bras.grids.wave_spacing CR4 "$ROWS" "$CROSS" "$REPEAT" "$FINE/fourth" "$DENSE" \
    "$COMMON" cr4.svg "$CR4_SOFA" "$COMMON" --workers 4
for suffix in "" "_bands" "_limits"
do
    cat "$COMMON/wave_spacing_CR2$suffix.csv" > "$COMMON/wave_spacing$suffix.csv"
    tail -n +2 "$COMMON/wave_spacing_CR4$suffix.csv" >> "$COMMON/wave_spacing$suffix.csv"
done
python -m benchmarks.bras.grids.spacing_summary "$COMMON"
```

Omit the folder from the last command to read the four archived
tables in `benchmarks/treble/data/` using the Python standard library. Select
`--ddof 1` for the alternative reading of the plotted deviations.
The limits and per-band tables use the population convention.
The transfer table includes the alternate MP5 label and the
eight pairs without a published prediction.

</details>

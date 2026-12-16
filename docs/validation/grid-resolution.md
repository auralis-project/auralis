# Wave spacing at fixed geometry sampling density

A finer grid improved the CR2 transfer correlations. The error in how clarity varies
between seats rose from 0.561 to 0.615 dB.

<details class="report">
<summary>Full study and data</summary>

The finer grid increases the smallest correlation lead over Treble
on the published CR2 transfer functions from 0.0111 to 0.0377
when averaging two placements. It also increases the error on CR2
clarity variation from 0.561 to 0.615 dB. The transfer advantage
depends on the upper end of the published frequency range.

## Two resolutions

Use the [fourth order wall model](wall-grids.md) with the
[causal source filters](driver-phase.md) in both rooms.
Keep the geometry, material tables, crossover frequencies,
source heights, receiver positions and 28 ray seeds fixed.
Some BRAS material estimates already contain fits to decays.
Both placements use the same wall frame. The original origin
is `000`. The shifted origin `111` moves by half a wave cell
towards lower coordinates along each axis.

The wave spacing equals the sound speed divided by the product of
the points per wavelength (PPW) and 1.5 times the crossover frequency.
Compare 9 PPW with 13.5 PPW, the resolution in the dense room
protocol. Use three subdivisions per axis on the first grid
and two on the second. Both products equal 27, so the sampling
distance for air fractions stays fixed within each room.

| Room | Crossover | Wave spacing, 9 | Wave spacing, 13.5 | Air fraction spacing |
|---|---:|---:|---:|---:|
| CR2 | 710 Hz | 35.84 mm | 23.90 mm | 11.95 mm |
| CR4 | 355 Hz | 71.86 mm | 47.91 mm | 23.95 mm |

The fine sample locations can still shift. The wave time step,
discrete wall filters and representation of thin objects change
with resolution. At the original origin, CR2 goes from about
3.0 to 10.4 million air cells and CR4 from 22.2 to 76.4 million.
Both CR4 grids report a limit of 64 small air pockets.
The higher resolution uses more than three times as many cells
and takes more steps per second of audio.

## Room curves

For the pair, average predictions for the two placements at
each position before computing the mean and population deviation.
Report the mean absolute errors over 17 third octaves and 28 seeds.
The tables compare with the measured curves in the published
figures. The archive also includes the SOFA comparisons and the
alternative deviation convention.

### CR2

| Grid | EDT (s) | Ts (ms) | C50 (dB) | SD EDT (s) | SD Ts (ms) | SD C50 (dB) |
|---|---:|---:|---:|---:|---:|---:|
| Treble | 0.14142 | 13.006 | 0.858 | 0.05203 | 3.742 | 0.515 |
| 9 original | 0.13512 | 6.238 | 0.753 | 0.05177 | 3.662 | 0.469 |
| 9 pair | 0.12996 | 6.429 | 0.703 | 0.04755 | 3.613 | 0.561 |
| 13.5 original | 0.12910 | 8.037 | 0.764 | 0.05808 | 3.936 | 0.611 |
| 13.5 shifted | 0.14123 | 7.583 | 0.766 | 0.04630 | 3.690 | 0.619 |
| 13.5 pair | 0.13303 | 7.804 | 0.765 | 0.05182 | 3.803 | 0.615 |

The finer pair leads on four of six plot curves. The EDT deviation
lead is only 0.21 ms and reverses in the second series of fourteen.
Against SOFA the pair leads on five. The C50 deviation error is
0.593 dB against 0.488 dB for Treble. None of the 28 individual
runs on any of the three fine grid choices leads on all six plot
curves.

At the ten individual SOFA positions, the paired RMS errors of
the two-grid average fall from 0.314 to 0.306 s for EDT, from
20.85 to 20.57 ms for Ts and from 2.555 to 2.527 dB for C50.
These are RMS values over positions and bands averaged over
seeds. Greater accuracy at individual positions can coexist with
a larger error on their spread. The published plots do not
provide corresponding paired errors for Treble.

### CR4

The table gives errors on the four deviations. All six choices
give lower errors than Treble on all four means over 28 seeds.

| Grid | SD EDT (s) | SD Ts (ms) | SD C50 (dB) | SD D50 |
|---|---:|---:|---:|---:|
| Treble | 0.06619 | 5.740 | 0.672 | 0.03022 |
| 9 original | 0.07265 | 5.581 | 0.592 | 0.02933 |
| 9 shifted | 0.06977 | 6.137 | 0.505 | 0.02596 |
| 9 pair | 0.05879 | 5.659 | 0.558 | 0.02834 |
| 13.5 original | 0.06204 | 5.549 | 0.633 | 0.02938 |
| 13.5 shifted | 0.06228 | 5.444 | 0.617 | 0.02853 |
| 13.5 pair | 0.06133 | 5.490 | 0.624 | 0.02900 |

All three fine grid choices lead on all eight plot curves in
each series of fourteen seeds. The original, shifted and paired
placements respectively do so on 11, 9 and 11 individual runs.
On the original placement the four mean errors are 0.1303 s,
9.727 ms, 0.791 dB and 0.0381 against Treble's 0.2200 s,
16.790 ms, 0.995 dB and 0.0490.

Against SOFA the finer original grid also leads on all eight
curves over 28 seeds. Its EDT spread error is 58.14 ms against
58.34 ms. In the second series alone it rises to 59.89 ms.
The shifted and paired placements both lose on EDT spread
against SOFA. The finer pair also increases the paired C50 RMS
error from 2.680 to 2.737 dB.

### Same rule for both rooms

At 9 PPW the original grid leads on 13 of 14 curves against
both references. At 13.5 PPW it leads on 11 against the plots
and 12 against SOFA. The finer pair gives 12 against each.
Combining the original 9 PPW grid in CR2 and 13.5 PPW in CR4
would give 14 on the pooled scores. Choosing a different PPW
for each room from its measured errors would use the targets.
The small EDT spread leads also reverse in the second series
in CR2 against the plot and in CR4 against SOFA.

## CR2 transfer functions

Remove the mean level from 40 to 200 Hz separately at each spacing.
The pair averages relative levels in dB. Compare each of the two
published pairs at 1 Hz and 0.25 Hz spacing against the plot and
the recordings. Take the smallest advantage over Treble across
these eight comparisons for each score after averaging over seeds.
A positive number means lower error or higher correlation.

| Grid | MAE gain (dB) | RMS gain (dB) | Correlation gain | Runs ahead on all checks |
|---|---:|---:|---:|---:|
| 9 original | 0.253 | 0.245 | 0.0031 | 28 |
| 9 shifted | 0.069 | 0.141 | -0.0013 | 0 |
| 9 pair | 0.229 | 0.283 | 0.0111 | 28 |
| 13.5 original | 0.353 | 0.385 | 0.0336 | 28 |
| 13.5 shifted | 0.385 | 0.428 | 0.0359 | 28 |
| 13.5 pair | 0.377 | 0.411 | 0.0377 | 28 |

At 1 Hz the finer pair gives correlations of 0.527 and 0.565
against the plots, compared with 0.489 and 0.525 for Treble.
For MP5 this follows the [article's LS2 label](driver-grid.md).
With LS1 as in the figure title, the correlation drops to 0.300.

At the other eight recorded pairs there is no published Treble
curve. The finer pair reduces average absolute error from 4.565
to 4.551 dB at 1 Hz and from 4.604 to 4.526 dB at 0.25 Hz.
At the finer frequency spacing seven of eight positions improve
on all three measures for every seed. At LS2 to MP1 absolute
error increases by 0.203 dB. At 1 Hz only five positions improve
on all three measures for every seed.

### Sensitivity to frequency selection

Repeat the 1 Hz comparison starting at 40, 40.25, 40.5 or
40.75 Hz. Stop at the last bin at or below 200 Hz. Recompute
the mean level of each retained spectrum before scoring.
For the finer pair, all 16 combinations of position, reference
and starting frequency favour Auralis on all three measures in
all 28 runs. The smallest pooled correlation lead is 0.0253.
The 9 PPW pair wins 15 of 16 by this test.

As a second check, divide 40 to 200 Hz into eight adjacent
20 Hz intervals. Assign each boundary to the interval on its
right and include 200 Hz in the final interval. Remove one
interval at a time and centre the remaining levels again.
At each frequency spacing the finer pair wins 30 of the 32
combinations in every run. The two reversals occur at LS1 to
MP4 against both references when removing 180 to 200 Hz.
At 1 Hz against the plot, Treble then has a 0.154 dB lower
absolute error and a 0.0346 higher correlation. At LS2 to MP5
the ranking survives every omission. These checks use overlapping
data and do not give independent confidence intervals.

### Source cross terms

The omitted interval from 180 to 200 Hz overlaps the [transition
between low and mid drivers](driver-radiation.md#driver-covariance).
Repeat the spectral checks with the off-diagonal entries of the
source covariance set to zero, keeping individual powers fixed.
At 0.25 Hz the finer pair's correlation gain against the MP4 plot
changes from 0.0468 to 0.0424. After removing the final interval
the gains are -0.0201 and -0.0223. The reversal persists without
the source cross terms. This control concerns transfer functions
only.

## Reproduction

Start with the [wall captures](wall-grids.md#reproduction) in
`WALLS` and the [three subdivisions](grid-subdivision.md#reproduction)
in `FINE`. Set `DENSE` to an empty folder outside the repository.
The 200 million subcell limit deliberately triggers the reported
reduction from three subdivisions to two for these runs. This
setting limits the initial request for three subdivisions. The
two-subdivision calculation can require more memory than the limit.

```bash
mkdir -p "$DENSE"
for axes in 000 111
do
    for unit in low mid high
    do
        AURALIS_SUBGRID_MAX=200 python -m benchmarks.bras.grids.wall_grids CR2 cr2.svg "$CR2_SOFA" \
            "$MESH" "$CROSS" "$DENSE" "$unit" "$axes" --ppw 13.5 \
            > "$DENSE/CR2-$axes-$unit.log" 2>&1
        AURALIS_SUBGRID_MAX=200 python -m benchmarks.bras.grids.wall_grids CR4 cr4.svg "$CR4_SOFA" \
            "$ROWS" "$CROSS" "$DENSE" "$unit" "$axes" --ppw 13.5 \
            > "$DENSE/CR4-$axes-$unit.log" 2>&1
    done
done
python -m benchmarks.bras.grids.grid_resolution CR2 "$MESH" "$CROSS" "$WALLS" "$FINE" "$DENSE" \
    cr2.svg "$CR2_SOFA" "$DENSE" --plots mp4.svg mp5.svg --workers 4
python -m benchmarks.bras.grids.grid_resolution CR4 "$ROWS" "$CROSS" "$WALLS" "$FINE" "$DENSE" \
    cr4.svg "$CR4_SOFA" "$DENSE" --workers 4
for suffix in "" "_bands"
do
    cat "$DENSE/grid_resolution_CR2$suffix.csv" > "$DENSE/grid_resolution$suffix.csv"
    tail -n +2 "$DENSE/grid_resolution_CR4$suffix.csv" >> "$DENSE/grid_resolution$suffix.csv"
done
python -m benchmarks.bras.grids.grid_transfer "$MESH" "$CROSS" "$WALLS" "$DENSE" "$CR2_SOFA" \
    mp4.svg mp5.svg "$DENSE"
python -m benchmarks.bras.grids.offset_summary "$DENSE" --study grid_resolution
```

Omit the folder from the last command to read the archived
tables in `benchmarks/treble/data/`. The `_bands` table uses population
deviations. The `_transfer` table contains individual scores.
The `_checks` table contains mean gains and counts of runs
ahead on all three measures for the original matrix and diagonal
control. For the original matrix the transfer check verifies
every full-range score for the two published pairs against the
separate room study calculation.

</details>

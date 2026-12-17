# Sensitivity to the wave grid origin

Shifting the wave grid can reverse the ranking of the two simulations even when the
source and listener stay fixed. Different cells touch the walls after the shift.

<details class="report">
<summary>Full study and data</summary>

Moving the wave grid changes which cells touch a wall. It can
reverse the ranking of Auralis and Treble even when all source and
receiver positions stay fixed. We test the same rules in both
rooms without selecting an origin from the measured errors.
The engine defaults and the [main comparison](bras-comparison.md)
are unchanged.

## Grid placement

Start with the [causal source model](driver-phase.md), the exported
CR2 geometry and the raised rows in CR4. In the wall frame, the
cell spacing is 35.84 mm for CR2 and 71.86 mm for CR4. The geometry
subdivision factor is three for CR2. The 450 million subcell limit
reduces it to two for CR4, as in the original experiment. The solver
also reports a limit of 64 small air pockets in CR4.

Use the original lower bound on each axis or extend it down by half
a cell. A digit of one means a shift on that axis, in x, y, z order.
The original grid is `000`. The two-grid average uses `000` and
`111`. The eight-grid average uses all binary combinations.

The separate **centred** grid splits the unused space equally
between the ends of each axis. For span $L$ and spacing $h$, the
shift in cells is $(\lceil L/h \rceil-L/h)/2$. The span includes
the source and receiver margins. The resulting shifts are
(0.157, 0.058, 0.320) in CR2 and (0.455, 0.013, 0.204) in CR4.
This extra grid enters neither average.

## Three ways to average

All weights are equal. We work at each source and receiver pair
separately before scoring the ten positions.

- **Pressure** averages the waveforms. The phases affect the sum.
- **Energy** averages the squared signals after source and band
  filtering. Detect the onset from the corresponding average of
  broadband powers. For transfer functions average linear powers
  before taking logarithms.
- **Prediction** averages each acoustic parameter or relative
  level in dB across the grids. This needs no common onset.

We use the same material tables, crossover, ray settings and 28
seeds throughout. The hybrid signal adds a deterministic low band
to the ray contribution. Subtract the original pressure from the
shifted pressure for the same seed after undoing peak normalisation.
Check this difference independently with seeds 1234 and 15234 for
all drivers, displacements and positions. The largest absolute
discrepancy is below $10^{-15}$. Add each verified difference to
the stored responses of the 28 seeds. These runs test ray variability.
They share the same wave solutions.

## Comparison with the plots

For each run, take the mean and population standard deviation
over ten positions in each third octave. Average absolute errors
over the 17 bands and then over runs. EDT uses seconds, Ts
milliseconds, C50 dB and D50 a fraction. The ambiguous fourth
panel in CR2 stays outside the counts.

### CR2

| Grid | Mean EDT | Mean Ts | Mean C50 | SD EDT | SD Ts | SD C50 |
|---|---:|---:|---:|---:|---:|---:|
| Treble | 0.14142 | 13.006 | 0.858 | 0.05203 | 3.742 | 0.515 |
| Original | 0.13500 | 6.238 | 0.751 | 0.05313 | 3.579 | 0.475 |
| Centred | 0.14463 | 6.315 | 0.669 | 0.05038 | 3.639 | 0.563 |
| Two pressures | 0.16915 | 12.866 | 0.821 | 0.04178 | 3.324 | 0.534 |
| Two energies | 0.12917 | 6.392 | 0.699 | 0.05234 | 3.514 | 0.566 |
| Two predictions | 0.12892 | 6.404 | 0.700 | 0.05019 | 3.516 | 0.567 |
| Eight pressures | 0.21691 | 15.507 | 0.916 | 0.04669 | 3.438 | 0.527 |
| Eight energies | 0.13171 | 6.427 | 0.704 | 0.05640 | 3.550 | 0.556 |
| Eight predictions | 0.13129 | 6.475 | 0.705 | 0.05494 | 3.551 | 0.558 |

The eight binary grids individually give four to six wins out of
six. Only `101` gives six on average. It does so on 12 of 28
individual runs. Selecting it from these results would use the
measurements to set a numerical parameter. None of the uniform
averages improves on the original five wins. Averaging eight
pressures loses all three means.

### CR4

All four means favour Auralis for all grid choices when averaged
over 28 runs. The table gives errors on the spatial deviations.

| Grid | SD EDT | SD Ts | SD C50 | SD D50 |
|---|---:|---:|---:|---:|
| Treble | 0.06619 | 5.740 | 0.672 | 0.03022 |
| Original | 0.06613 | 5.813 | 0.601 | 0.02949 |
| Centred | 0.06096 | 5.566 | 0.576 | 0.02670 |
| Two pressures | 0.06139 | 5.514 | 0.562 | 0.02613 |
| Two energies | 0.05880 | 5.649 | 0.573 | 0.02856 |
| Two predictions | 0.05920 | 5.633 | 0.570 | 0.02854 |
| Eight pressures | 0.05960 | 5.715 | 0.551 | 0.02514 |
| Eight energies | 0.05546 | 5.736 | 0.564 | 0.02802 |
| Eight predictions | 0.05444 | 5.715 | 0.562 | 0.02806 |

Centring and all six averages give eight wins over 28 runs.
The eight-grid energy and prediction averages each lose one
comparison in the second series of fourteen. Also, centring
increases all four paired RMS errors against the recordings.
For example, EDT rises from 0.389 to 0.428 s. Better spatial
statistics need not give a better prediction at a specific seat.

## One rule across both rooms

Averaging the predictions of `000` and `111` in both rooms gives
**13 of 14** against the plots and **13 of 14** against the
recordings. In each case all seven means and six spatial deviations
favour Auralis. The exception is CR2 C50 spread at 0.567 versus
0.515 dB against the plot and 0.553 versus 0.488 dB against SOFA.
This result holds in both fourteen-seed averages and after dropping
any one of the 28 seeds. No individual run wins all six CR2
comparisons against the plots with this rule.

The total depends on the deviation convention. If the published
deviations use a sample denominator of nine, the same prediction
average gives 10 of 14 against the plots and 11 of 14 against
SOFA after converting to population deviations. The experiment
compares several approaches on the same rooms. The counts are
exploratory and do not establish a general advantage.

## CR2 relative transfer functions

Each entry below is the smallest advantage over Treble across
two pairs, two frequency spacings (1 and 0.25 Hz) and two targets
(plot and SOFA). First average the scores of the 28 seeds at each
combination. Then take the smallest difference separately for
each column. Positive means lower error or higher correlation.
Use 40 to 200 Hz, removing the mean level at each spacing.

| Grid | MAE (dB) | RMS (dB) | Correlation |
|---|---:|---:|---:|
| Original | 0.232 | 0.233 | 0.00114 |
| Centred | 0.131 | 0.230 | -0.00873 |
| Two pressures | 0.232 | 0.310 | 0.00302 |
| Two energies | 0.232 | 0.333 | 0.01140 |
| Two predictions | 0.226 | 0.282 | 0.01013 |
| Eight pressures | 0.232 | 0.270 | -0.00605 |
| Eight energies | 0.273 | 0.399 | 0.01818 |
| Eight predictions | 0.260 | 0.356 | 0.01131 |

Both energy averages improve on Treble on all three measures for
every seed and combination. The [MP5 source ambiguity](driver-grid.md)
still applies. These results test spectral shape only.

At the eight other SOFA positions, compare with the original
Auralis grid. Treble has no published spectra for these pairs.
At 1 Hz spacing the average absolute error falls from 4.713 dB
to 4.534 dB for two energies and 4.543 dB for eight. At 0.25 Hz
it falls from 4.754 dB to 4.571 and 4.572 dB respectively. Both
energy averages improve all three measures at all eight positions
for each seed and spacing. This gain does not extend to every
room parameter.

## Reproduction

Follow the [crossover study](driver-crossover.md#reproduction)
through both additional seed series. Keep the same environment
and variables. Set `SHIFT` to a new folder outside the repository.

```bash
for axes in 111 100 010 001 011 101 110 centred
do
    for unit in low mid high
    do
        python -m benchmarks.bras.grids.room_offsets CR2 cr2.svg "$CR2_SOFA" "$MESH" "$CROSS" \
            "$SHIFT" "$unit" "$axes"
        python -m benchmarks.bras.grids.room_offsets CR4 cr4.svg "$CR4_SOFA" "$ROWS" "$CROSS" \
            "$SHIFT" "$unit" "$axes"
    done
done
python -m benchmarks.bras.grids.offset_scores CR2 "$MESH" "$CROSS" "$SHIFT" cr2.svg "$CR2_SOFA" \
    "$SHIFT" --plots mp4.svg mp5.svg --workers 4
python -m benchmarks.bras.grids.offset_scores CR4 "$ROWS" "$CROSS" "$SHIFT" cr4.svg "$CR4_SOFA" \
    "$SHIFT" --workers 4
cat "$SHIFT/room_offsets_CR2.csv" > "$SHIFT/room_offsets.csv"
tail -n +2 "$SHIFT/room_offsets_CR4.csv" >> "$SHIFT/room_offsets.csv"
python -m benchmarks.bras.grids.offset_summary "$SHIFT"
```

Compare `room_offsets.csv` and `room_offsets_transfer.csv` with
the tables under `benchmarks/treble/data/`. Select numeric seeds and `ddof=0`
for the room tables above. The other convention takes the chart
deviations as sample values and converts them to population values.
The rows `first`, `repeat` and `ensemble` average predictions before
scoring across the first fourteen, last fourteen and all 28 seeds.
Run `python -m benchmarks.bras.grids.offset_summary` without arguments to audit
the archived tables. The transfer file also includes the other eight SOFA recordings
and the alternate source in the MP5 plot title.

</details>

# Third octave boundaries in the room comparison

Changing third-octave boundaries left the two largest gaps at 250 Hz in CR2 and 160 Hz
in CR4. A smaller difference in CR4 early decay changed sign on two of three
alternative grids.

<details class="report">
<summary>Full study and data</summary>

The two largest deficits in the [phase study](driver-phase.md) occur
at 250 Hz in CR2 and 160 Hz in CR4. Both persist when adjacent
third octaves share their boundaries. A narrower lead on the
variation of early decay time (EDT) in CR4 changes sign on two
of the three alternative grids.

This check changes the analysis of the simulated pressures and
BRAS recordings together. It leaves the engine's octave bands,
the [published curves](bras-comparison.md) and the original scores
unchanged. The labels on the plots give the nominal frequencies.
They do not identify the analysis filters used to produce them.

## Power coverage

Each filter has a sine ramp extending six percent of the edge
frequency to either side. At a common edge one filter's squared
gain is the complement of the other's. Their sum is one. We
compare four ways to set the edges.

- **Nominal** uses each label $f$ as the centre and scales it by
  $2^{-1/6}$ and $2^{1/6}$. The labels are rounded, so the upper
  edge of one band can differ from the lower edge of the next.
- **Shared** puts each boundary at the geometric mean of adjacent
  labels. Use 80 Hz and 5 kHz for the two outside neighbours.
- **Binary** places three centres per factor of two, starting at
  1 kHz and counting in both directions. Edges lie halfway
  between centres on the logarithmic scale.
- **Decimal** places ten centres per factor of ten with the
  same anchor and logarithmic midpoints.

At the boundary between the 125 and 160 Hz bands, Nominal gives
140.31 Hz for the upper edge and 142.54 Hz for the lower edge.
The three alternatives give 141.42, 140.31 and 141.25 Hz
respectively. Across the FFT bins from 100 Hz to 4 kHz at 44100 Hz
with 262144 samples, the sum of squared gains ranges from 0.7944
to 1.1034 for Nominal. All three other grids give one to within
$10^{-14}$. This check concerns spectral weights before cropping
the filtered signals in time.

## Sensitivity of spatial variation

Use the causal source factor, the exported CR2 mesh and raised
CR4 rows. Keep the same broadband onset, ten positions, 17 bands
and 28 seeds as in the phase study. Take the population standard
deviation over the positions, average its absolute error over bands
and then over runs. EDT uses seconds, Ts milliseconds and C50 dB.
D50 is a fraction.

| Published measurement | Treble | Nominal | Shared | Binary | Decimal |
|---|---:|---:|---:|---:|---:|
| CR2 EDT | 0.05203 | 0.05313 | 0.05324 | 0.05377 | 0.05400 |
| CR2 Ts | 3.742 | 3.579 | 3.618 | 3.570 | 3.553 |
| CR2 C50 | 0.515 | 0.475 | 0.465 | 0.471 | 0.469 |
| CR4 EDT | 0.06619 | 0.06613 | 0.06662 | 0.06593 | 0.06708 |
| CR4 Ts | 5.740 | 5.813 | 5.927 | 5.923 | 5.974 |
| CR4 C50 | 0.672 | 0.601 | 0.603 | 0.618 | 0.605 |
| CR4 D50 | 0.03022 | 0.02949 | 0.02946 | 0.02982 | 0.02941 |

All seven mean curves favour Auralis on every grid after averaging
errors. In CR2 at 250 Hz the EDT spread error ranges from 0.145
to 0.150 s against 0.017 s for Treble. In CR4 at 160 Hz the Ts
spread error ranges from 10.81 to 12.27 ms against 0.08 ms for
Treble. The choice of boundaries alone cannot explain either gap.

## Comparison with the recordings

Here each analysis also changes the measured target. Each entry
gives the Auralis error followed by the Treble error for the
same reanalysis. The Treble simulation curves stay fixed.

| SOFA spread | Nominal | Shared | Binary | Decimal |
|---|---:|---:|---:|---:|
| CR2 EDT | 0.05077 / 0.05187 | 0.05044 / 0.05493 | 0.05223 / 0.05527 | 0.05250 / 0.05379 |
| CR4 EDT | 0.06199 / 0.05834 | 0.06313 / 0.05862 | 0.06184 / 0.06032 | 0.06306 / 0.05692 |
| CR4 Ts | 5.416 / 5.484 | 5.469 / 5.420 | 5.472 / 5.435 | 5.532 / 5.440 |

In CR2 all six quantities favour Auralis on all four grids in
both fourteen-seed averages. In CR4 all three alternatives reverse
the nominal Ts spread lead in both series. Changing the analysis
can change the ranking without changing a single simulated pressure.

## Reproduction

Use the inputs from the [phase study](driver-phase.md#reproduction).
Set `BANDS` to an output folder outside the repository.

```bash
python -m benchmarks.bras.grids.third_octave_grid "$MESH" "$ROWS" "$CROSS" cr2.svg cr4.svg \
    "$CR2_SOFA" "$CR4_SOFA" "$BANDS" --workers 4
```

Compare `third_octave_grid.csv` and `third_octave_bands.csv` with
the tables in `benchmarks/treble/data/`. Select numeric seeds and `ddof=0`
for the tables above. The band file includes the exact boundaries,
measured targets and average errors for each grid. The nominal
rows reproduce the original causal study exactly.

</details>

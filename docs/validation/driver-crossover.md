# Frequency dependence within the driver crossover

One speaker model gave smaller errors than Treble on 12 of 14 published curves. The
exceptions were the spread of early decay time in CR2 and of centre time in CR4.

<details class="report">
<summary>Full study and data</summary>

With one source model in both rooms, the 28-run comparison
favours Auralis on 12 of 14 published mean and spread curves.
Treble leads on the variation of early decay time in CR2 and
centre time in CR4. See the [repeat results](#fourteen-more-seeds)
for the margins and their sensitivity to the seed series.

The [CR2 geometry check](cr2-geometry.md) left a large difference
in the spatial variation of early decay time (EDT) at 200 Hz.
This band also contains a rapid change in the balance of the
three loudspeaker units. The low unit supplies 91.8% of the
radiated power at 160 Hz, 26.3% at 200 Hz and 0.7% at 250 Hz.
Using a single weight throughout a band misses this change.

The [BRAS source files](https://doi.org/10.14279/depositonce-6726.3)
give complex pressures on a third octave grid. We use only those
files for the crossover. The room calculations keep the positions,
absorption tables, wall fit, grid orientation and three driver
heights of the [resonance study](driver-resonance.md). Some BRAS
material estimates already use measured decays. This is a comparison
on two known rooms.

## Four source models

Start with the three simulated pressures before peak normalisation.
Keep their propagation delays and use the same broadband onset as
the [three-height experiment](driver-heights.md) in all four cases.
Use the same third octave analysis masks for predictions and
measurements. The crossover here is between source units. The wave
to ray transition stays at 710 Hz for CR2 and 355 Hz for CR4.

- **Band** takes each unit's share of the total radiated power at
  the band centre and weights the squared band signals.
- **Shares** interpolates those fractions at every Fourier frequency
  and applies their square roots to pressure. Add the three squared
  time signals in each band. This gives the source model already
  used for the independent [transfer functions](driver-grid.md).
- **Power** interpolates the three source powers directly. This
  retains the frequency response of their sum, including the low
  frequency roll-off.
- **Matrix** uses the [angular covariance](driver-radiation.md#driver-covariance)
  of the complex pressures with unit trace at each centre. Interpolate
  the matrix entries, then take the positive Hermitian square root at
  each Fourier frequency. This includes the cross terms between units.

All interpolations are linear in log frequency with constant
extrapolation. Let $z$ be a row of three complex transfer values and
$C$ the interpolated covariance matrix. The three outputs $zH$, with
$H=C^{1/2}$, have total power $z C z^H$. Apply the analysis mask and
inverse real Fourier transform to each output before summing its
squared pressure with the others. If the covariance is diagonal,
this reduces to **Shares**.

The positive root gives a fixed phase convention for the three
outputs. Total spectral power alone cannot determine a unique time
response. We assume a common phase reference across the source
files. Neither the electrical filters nor the launch directions of
individual paths are known from these data.

## CR2 seminar room

Use the exported [BRAS geometry](cr2-geometry.md), the positions
from the article and nine grid points per wavelength. Each value
is a mean absolute error across 17 third octaves, averaged over
the original fourteen seeds. For each seed compute the mean and
population standard deviation over ten source and receiver pairs.
The **Plot** rows use the published measured curves. **SOFA** uses a
new analysis of the corresponding BRAS recordings. Both use the
same published Treble prediction. EDT uses seconds, Ts milliseconds
and C50 dB.

| Quantity | Treble | Band | Shares | Power | Matrix |
|---|---:|---:|---:|---:|---:|
| Plot EDT mean | 0.14142 | 0.14042 | 0.13983 | 0.14000 | 0.13771 |
| Plot Ts mean | 13.006 | 6.305 | 6.385 | 6.347 | 6.424 |
| Plot C50 mean | 0.858 | 0.723 | 0.730 | 0.727 | 0.725 |
| Plot EDT spread | 0.05203 | 0.05851 | 0.05672 | 0.05587 | 0.05376 |
| Plot Ts spread | 3.742 | 3.367 | 3.466 | 3.413 | 3.638 |
| Plot C50 spread | 0.515 | 0.502 | 0.481 | 0.500 | 0.466 |
| SOFA EDT mean | 0.14292 | 0.14249 | 0.14189 | 0.14207 | 0.13977 |
| SOFA Ts mean | 16.597 | 8.070 | 8.178 | 8.097 | 8.237 |
| SOFA C50 mean | 0.747 | 0.526 | 0.529 | 0.528 | 0.528 |
| SOFA EDT spread | 0.05187 | 0.05607 | 0.05428 | 0.05335 | 0.05133 |
| SOFA Ts spread | 3.930 | 3.407 | 3.408 | 3.489 | 3.335 |
| SOFA C50 spread | 0.488 | 0.483 | 0.464 | 0.482 | 0.445 |

### Low frequency EDT

These values are spatial standard deviations in seconds before
scoring. The simulation columns average deviations over the seeds.

| Hz | Plot | SOFA | Treble | Band | Shares | Power | Matrix |
|---|---:|---:|---:|---:|---:|---:|---:|
| 125 | 0.298 | 0.337 | 0.342 | 0.450 | 0.450 | 0.450 | 0.451 |
| 160 | 0.205 | 0.227 | 0.354 | 0.281 | 0.287 | 0.292 | 0.288 |
| 200 | 0.348 | 0.395 | 0.189 | 0.206 | 0.239 | 0.267 | 0.305 |
| 250 | 0.145 | 0.162 | 0.162 | 0.279 | 0.283 | 0.291 | 0.293 |

Matrix reduces the plotted 200 Hz spread error from 0.141 to
0.043 s. At 125 Hz the low unit supplies 99.4% of the power and
the large error persists. At 250 Hz Matrix increases the error.
The paired RMS errors against individual SOFA responses also
increase from Band to Matrix. EDT goes from 0.322 to 0.325 s,
Ts from 20.22 to 20.52 ms and C50 from 2.566 to 2.584 dB.
A better spatial deviation does not establish a better prediction
at a particular seat.

### Transfer functions

Each entry gives mean absolute error in dB, RMS error in dB and
Pearson correlation against the plotted measurement. Relative levels
cover 40 to 200 Hz. Band and Shares have the same frequency domain
transfer calculation. The title ambiguity for MP5 remains as in
the [original comparison](driver-resonance.md#cr2-transfer-functions).

| Pair and step | Treble | Shares | Matrix |
|---|---:|---:|---:|
| LS1 to MP4, 1 Hz | 4.830 / 6.479 / 0.489 | 4.584 / 6.141 / 0.490 | 4.561 / 6.139 / 0.496 |
| LS2 to MP5, 1 Hz | 4.951 / 7.043 / 0.525 | 4.667 / 6.695 / 0.540 | 4.715 / 6.811 / 0.531 |
| LS1 to MP4, 0.25 Hz | 4.905 / 6.445 / 0.487 | 4.643 / 6.196 / 0.480 | 4.614 / 6.162 / 0.489 |
| LS2 to MP5, 0.25 Hz | 4.939 / 7.044 / 0.538 | 4.592 / 6.543 / 0.559 | 4.645 / 6.652 / 0.550 |

All fourteen Matrix runs improve all three transfer scores over
Treble on both pairs at both spacings with both references.
The smallest correlation advantage against the plot is about
0.0011 at MP4. Power increases the MP4 mean absolute error at
1 Hz to 5.008 dB, above Treble's 4.830 dB.

On the finer grid with 18 points per wavelength and seven seeds,
Matrix improves all three room means and Ts spread over Treble.
EDT and C50 spread errors against the plot rise to 0.06026 s and
0.576 dB. The same two metrics also trail against SOFA. On the
original repository mesh at nine points, Matrix loses on plotted
Ts and C50 spread at 3.892 ms and 0.565 dB.

## CR4 auditorium

Use [raised seat backs](cr4-rows.md) and the original fourteen
seeds. The units are the same as for CR2. D50 is a fraction.

| Quantity | Treble | Band | Shares | Power | Matrix |
|---|---:|---:|---:|---:|---:|
| Plot EDT mean | 0.22001 | 0.14147 | 0.13981 | 0.14159 | 0.13953 |
| Plot Ts mean | 16.790 | 9.308 | 9.299 | 9.443 | 9.053 |
| Plot C50 mean | 0.995 | 0.872 | 0.874 | 0.874 | 0.881 |
| Plot D50 mean | 0.04900 | 0.04318 | 0.04333 | 0.04311 | 0.04358 |
| Plot EDT spread | 0.06619 | 0.06086 | 0.06267 | 0.06414 | 0.06513 |
| Plot Ts spread | 5.740 | 6.031 | 5.890 | 6.087 | 5.771 |
| Plot C50 spread | 0.672 | 0.639 | 0.640 | 0.650 | 0.648 |
| Plot D50 spread | 0.03022 | 0.02911 | 0.02910 | 0.02923 | 0.02907 |
| SOFA EDT mean | 0.22278 | 0.13856 | 0.13683 | 0.13869 | 0.13659 |
| SOFA Ts mean | 20.785 | 9.482 | 9.494 | 9.634 | 9.318 |
| SOFA C50 mean | 1.612 | 0.633 | 0.630 | 0.639 | 0.593 |
| SOFA D50 mean | 0.07877 | 0.02741 | 0.02724 | 0.02776 | 0.02554 |
| SOFA EDT spread | 0.05834 | 0.05640 | 0.05832 | 0.05971 | 0.06071 |
| SOFA Ts spread | 5.484 | 5.579 | 5.435 | 5.635 | 5.318 |
| SOFA C50 spread | 0.666 | 0.619 | 0.625 | 0.633 | 0.618 |
| SOFA D50 spread | 0.02788 | 0.02594 | 0.02585 | 0.02586 | 0.02540 |

All four source models improve seven of eight plotted quantities.
Treble retains the lower Ts spread error. On the original seating
patch both time spread errors favour Treble for all four models.
With raised rows, Matrix improves all four paired SOFA errors over
Band. They go from 0.397 to 0.392 s for EDT, 27.64 to 27.18 ms
for Ts, 2.726 to 2.698 dB for C50 and 0.1224 to 0.1216 for D50.

## Stability of the comparison

Each row counts the quantities with lower mean absolute error than
Treble. **Average** scores each run before averaging errors.
**Ensemble** first averages the predicted parameters at each position.
**Joint** counts individual seeds winning every quantity. **Omit**
counts how many of the fourteen single seed omissions leave all
average errors below Treble's.

| Case and target | Average | Ensemble | Joint | Omit |
|---|---:|---:|---:|---:|
| CR2 Matrix plot | 5/6 | 3/6 | 3/14 | 0/14 |
| CR2 Matrix SOFA | 6/6 | 4/6 | 3/14 | 14/14 |
| CR4 Shares plot | 7/8 | 8/8 | 2/14 | 0/14 |
| CR4 Shares SOFA | 8/8 | 7/8 | 4/14 | 5/14 |

The two models above are different hypotheses about the same
source. Applying **one** hypothesis to both rooms matters. Both
Shares and Matrix improve 12 of 14 quantities against the plots
and 13 of 14 against SOFA. Matrix misses CR4 EDT spread against
SOFA. Shares misses CR2 EDT spread. With sample deviations for
the published curves the plotted average counts fall to four of
six for CR2 Matrix and six of eight for CR4 Shares.

The SOFA EDT spread margins for these two cases are just 0.538 ms
and 0.025 ms respectively. Dropping each third octave in turn
preserves the lead on that quantity for eleven of seventeen
omissions in CR2 and ten in CR4. These small differences do not
establish a reliable advantage.

## Fourteen more seeds

We repeated both modified rooms on the nine point grid with
fourteen new seeds and unchanged inputs. Each series varies the
ray tracing and synthesis, with a common wave calculation per
source height within each series. The same ten pairs are used
throughout. These repeats test numerical variation in the same
two rooms. They do not add independent measurements.

Here we compare averages of per-run errors. Each cell gives
the counts for the first fourteen seeds, the new fourteen and
all 28 together. The maximum is six for CR2 and eight for CR4.

| Geometry and reference | Band | Shares | Power | Matrix |
|---|---:|---:|---:|---:|
| CR2 export, plot | 5 / 5 / 5 | 5 / 5 / 5 | 5 / 5 / 5 | 5 / 5 / 5 |
| CR2 export, SOFA | 5 / 4 / 5 | 5 / 5 / 5 | 5 / 5 / 5 | 6 / 5 / 6 |
| CR4 raised, plot | 7 / 7 / 7 | 7 / 7 / 7 | 7 / 6 / 7 | 7 / 6 / 7 |
| CR4 raised, SOFA | 7 / 6 / 7 | 8 / 7 / 7 | 6 / 6 / 6 | 7 / 7 / 7 |

Neither narrow SOFA lead for EDT spread repeats. In the new series
Treble leads CR2 Matrix by 0.036 ms and CR4 Shares by 1.76 ms.
The two CR2 transfer comparisons with Matrix still favour Auralis
on all three measures at both spacings on every new seed against
both references.

With Matrix in **both** rooms, the pooled scores favour Auralis
on all seven means and five of seven spatial deviations against
the plots. Against SOFA the counts are seven and six. This table
gives the pooled errors for the population deviations.

| Metric | Auralis plot | Treble plot | Auralis SOFA | Treble SOFA |
|---|---:|---:|---:|---:|
| CR2 EDT (s) | 0.05398 | 0.05203 | 0.05162 | 0.05187 |
| CR2 Ts (ms) | 3.640 | 3.742 | 3.333 | 3.930 |
| CR2 C50 (dB) | 0.468 | 0.515 | 0.449 | 0.488 |
| CR4 EDT (s) | 0.06613 | 0.06619 | 0.06162 | 0.05834 |
| CR4 Ts (ms) | 5.784 | 5.740 | 5.342 | 5.484 |
| CR4 C50 (dB) | 0.640 | 0.672 | 0.611 | 0.666 |
| CR4 D50 | 0.02837 | 0.03022 | 0.02490 | 0.02788 |

The 28-run lead in plotted CR4 EDT spread is only 0.062 ms.
Treble leads by 0.94 ms on the second series alone. Even with
the same physical source assumption the results are sensitive
to the seed series and the measurement analysis.

## Reproduction

Use the [CR2 export](cr2-geometry.md#reproduction) and
[CR4 rows](cr4-rows.md#reproduction) to create the original pressure
captures. Keep their environment and path variables. Use a new
directory outside the repository for `CROSS`. The two additional
series use the same geometry and settings with new random seeds.

```bash
seeds="15234 16234 17234 18234 19234 20234 21234 22234 23234 24234 25234 26234 27234 28234"
for unit in low mid high
do
    python -m benchmarks.bras.sources.driver_pressure CR2 cr2.svg "$CROSS/check2" "$CR2_SOFA" $seeds \
        --eyring-match --grid rot9 --unit "$unit" --cache-waves --resonance \
        --cr2-mesh "$MESH/source.obj"
    python -m benchmarks.bras.sources.driver_pressure CR4 cr4.svg "$CROSS/check4" "$CR4_SOFA" $seeds \
        --eyring-match --grid rot9 --unit "$unit" --cache-waves --resonance \
        --seat-rows raised
done
python -m benchmarks.bras.sources.driver_crossover "$OUT" "$MESH" "$ROWS" cr2.svg cr4.svg \
    "$CR2_SOFA" "$CR4_SOFA" mp4.svg mp5.svg "$CROSS" --checks "$CROSS" --workers 4
python -m benchmarks.bras.sources.crossover_summary "$CROSS"
```

Compare the following files with `benchmarks/treble/data/`.

- `driver_crossover.csv` includes the two references, both spread
  conventions and the original and modified room geometries. The
  numeric seed rows score a single run. The labels `first`, `repeat`
  and `ensemble` average predictions over the first seven, last
  seven and all fourteen seeds within a series. The finer grid
  has only the first seven.
- `driver_crossover_bands.csv` gives the population deviations and
  errors by frequency. The error columns average individual errors
  before rounding.
- `driver_crossover_transfer.csv` includes the two spacings and
  all ten recorded pairs in CR2. The Shares rows also apply to Band.

Run `python -m benchmarks.bras.sources.crossover_summary` without arguments to audit
the archived tables with the standard library alone. In the first table, the last
columns count single band omissions that preserve the lead on
population spread in the order EDT, Ts, C50 and, for CR4, D50.
The final lines give pooled margins for the original and additional
series. A positive value means a smaller error for Auralis.

</details>

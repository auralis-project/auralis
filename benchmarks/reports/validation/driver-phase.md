# Source filter phase and arrival time

Changing the filter phase reduced the mean centre time error from 8.886 to 8.011 ms in
CR4. The number of curves favouring each solver stayed the same.

<details class="report">
<summary>Full study and data</summary>

The [driver crossover experiment](driver-crossover.md) compared a
three-way loudspeaker with the measured BRAS source covariance.
A spectrum can have more than one impulse response. This check
changes the phase of the source filters while preserving the
predicted spectral power. It also checks two assumptions about
the time origin of the room analysis.

The causal filters reduce the error in the mean centre time in
CR4 from 8.886 to 8.011 ms. In CR2 they reduce the error in the
spatial variation of early decay time (EDT) from 53.98 to 53.13 ms.
The published Treble error is 52.03 ms. Neither change alters the
number of room curves favouring Auralis.

## Spectral factorisation

Let $C$ be the normalised covariance of the three source units
and $z$ a row of three simulated transfers to a receiver. If
$H H^H=C$, the total power of the three outputs $zH$ equals
$z C z^H$. We compare two factors.

- **Matrix** is the positive Hermitian square root used in the
  previous experiment. Its filters can spread an impulse to times
  before the input.
- **Causal** uses an iterative spectral factorisation on the real
  FFT grid. We first factor the diagonal power spectra by taking
  the causal part of their logarithms and exponentiating. Divide
  the covariance by the resulting complex gains on both sides.
  This keeps large differences in driver levels out of the iteration.

For the resulting matrix $B$, start with $G=I$. At each frequency
compute $R=G^{-1}B(G^{-1})^H$. Update $G$ by right multiplication
with the causal part of $I+R$. This projection keeps positive lags,
halves lag zero and the self-paired halfway lag, and removes the
negative lags. Stop when the largest absolute entry of $R-I$ is
below $10^{-10}$. Restore the driver gains by left multiplication.
The code rejects indefinite inputs and reports failure if the
iteration does not converge.

The [BRAS source data](https://doi.org/10.14279/depositonce-6726.3)
span 20 Hz to 20 kHz. Between centres we interpolate the covariance
linearly in log frequency. Outside the table, hold the real parts
constant and taper the imaginary parts linearly in frequency to zero
at DC and Nyquist. This gives real FFT endpoints. All scored bands
and transfer frequencies lie inside the table.

### Numerical checks

For each driver, sum the squared impulse responses of the three
filters and divide the energy in the second half of the FFT record
by the total. The second half represents negative lags. These are
fractions of **filter** energy, before propagation or room analysis.

| Driver | Matrix | Causal | Causal, double FFT length |
|---|---:|---:|---:|
| Low | 0.49846 | 6.20e-8 | 2.63e-9 |
| Mid | 0.46164 | 4.00e-9 | 7.10e-11 |
| High | 0.02870 | 9.69e-13 | 6.57e-14 |

The room analysis uses 262144 samples at 44100 Hz. The largest
entrywise error in the reconstructed covariance is below $10^{-12}$.
Doubling the FFT length changes the factor on the original bins by
0.0081% in relative Euclidean norm. Residual energy at negative
lags reflects the finite periodic grid. The factor is a hypothesis
about timing. The measured source spectra do not determine the
actual electrical crossover.

A separate four second FFT checks the **centred** levels from
40 to 200 Hz at 1 Hz and 0.25 Hz spacing. The largest difference from
the direct covariance calculation across all ten CR2 positions and
28 seeds is below $10^{-12}$ dB. The [transfer results](driver-crossover.md#transfer-functions)
therefore carry over to the causal factor. This calculation does
not measure absolute calibration.

## Room comparison

Use the [exported CR2 geometry](cr2-geometry.md) and [raised CR4
rows](cr4-rows.md) with the article positions and nine grid points
per wavelength. Compute the mean and population deviation over ten
pairs in each third octave. Average absolute errors over 17 bands,
then over the same 28 seeds for each factor. The wave calculation is
shared within each series of fourteen seeds. The materials and all
propagation settings are unchanged. Some BRAS material estimates
already include a fit to measured decay.

Each cell gives the mean curve error followed by the spread curve
error. Lower is better. EDT uses seconds, Ts milliseconds and C50 dB.
D50 is a fraction. The [fourth CR2 panel](bras-comparison.md#the-fourth-cr2-panel)
remains ambiguous and is excluded.

### Against the published measured curves

| Metric | Treble | Matrix | Causal |
|---|---:|---:|---:|
| CR2 EDT | 0.14142 / 0.05203 | 0.13618 / 0.05398 | 0.13500 / 0.05313 |
| CR2 Ts | 13.006 / 3.742 | 6.319 / 3.640 | 6.238 / 3.579 |
| CR2 C50 | 0.858 / 0.515 | 0.721 / 0.468 | 0.751 / 0.475 |
| CR4 EDT | 0.22001 / 0.06619 | 0.13805 / 0.06613 | 0.13507 / 0.06613 |
| CR4 Ts | 16.790 / 5.740 | 8.886 / 5.784 | 8.011 / 5.813 |
| CR4 C50 | 0.995 / 0.672 | 0.878 / 0.640 | 0.908 / 0.601 |
| CR4 D50 | 0.04900 / 0.03022 | 0.04318 / 0.02837 | 0.04419 / 0.02949 |

Both factors improve all seven means and five of seven spatial
deviations over Treble. Causal has a 1.05 ms lead on CR4 EDT spread
in the first series. Treble leads by 0.92 ms in the second.
The pooled advantage of 0.067 ms is fragile.

The largest spread deficits are localised. For CR2 EDT at 250 Hz,
Causal gives an error of 0.149 s and Treble 0.017 s. For CR4 Ts at
160 Hz, Causal gives 10.81 ms and Treble 0.08 ms. At 100 Hz in CR4
the direction reverses, with 4.53 ms and 19.23 ms respectively.
Omitting one band at a time gives Causal a smaller spread error than
Treble in three of seventeen omissions for CR2 EDT and eight for
CR4 Ts. All main scores retain every band.

### Against the BRAS recordings

A new analysis of the same recordings gives the following errors.
The Treble predictions are still the published curves.

| Metric | Treble | Matrix | Causal |
|---|---:|---:|---:|
| CR2 EDT | 0.14292 / 0.05187 | 0.13857 / 0.05162 | 0.13739 / 0.05077 |
| CR2 Ts | 16.597 / 3.930 | 8.131 / 3.333 | 8.459 / 3.305 |
| CR2 C50 | 0.747 / 0.488 | 0.526 / 0.449 | 0.554 / 0.456 |
| CR4 EDT | 0.22278 / 0.05834 | 0.13571 / 0.06162 | 0.13273 / 0.06199 |
| CR4 Ts | 20.785 / 5.484 | 9.171 / 5.342 | 8.921 / 5.416 |
| CR4 C50 | 1.612 / 0.666 | 0.595 / 0.611 | 0.542 / 0.572 |
| CR4 D50 | 0.07877 / 0.02788 | 0.02548 / 0.02490 | 0.02371 / 0.02485 |

Causal improves all six CR2 quantities over Treble in each
fourteen-seed average. Fourteen individual seeds improve all six
together, compared with nine for Matrix. In CR4, EDT spread again
favours Treble in both series.

At individual positions the paired CR4 RMS errors improve from
Matrix to Causal for all four parameters. They fall from 0.391 to
0.389 s, 27.13 to 26.79 ms, 2.706 to 2.637 dB and 0.1220 to 0.1188.
In CR2 only EDT improves. The other errors rise from 20.56 to
20.79 ms and 2.586 to 2.622 dB. The plots give no paired Treble
scores for this comparison.

## Timing controls

The main calculation keeps the broadband onset from the three
unfiltered pressure responses. In the **onset** control we detect
the first crossing of 10% of the peak amplitude after mixing,
using the square root of the total instantaneous energy. The
largest shift for Causal is 0.068 ms in CR2 and 0.204 ms in CR4.
For CR4 Ts the plotted spread error rises from 5.813 to 5.873 ms.

The zero phase third octave masks can ring before the start of
the record. The **pad** control includes one second of leading
silence in both simulated and recorded responses for the decay
fit. It takes the negative lags from the existing padded transform
and keeps the original end time. The Ts, C50 and D50 integrations
still start at the broadband onset. The CR2 EDT spread errors for
Causal and Treble become 0.05286 and 0.05203 s against the plot,
and 0.04828 and 0.05218 s against the recordings. Neither timing
control changes the two losses against the plots.

## Reproduction

Use the pressure captures, source data and SVG files from the
[driver crossover runs](driver-crossover.md#reproduction), including
both extra series. Set `PHASE` to an output folder outside the
repository.

```bash
python -m benchmarks.bras.sources.driver_phase "$MESH" "$ROWS" "$CROSS" cr2.svg cr4.svg \
    "$CR2_SOFA" "$CR4_SOFA" "$PHASE" --verify-factors --workers 4
```

Compare `driver_phase.csv` and `driver_phase_bands.csv` under
`PHASE` with the files in `benchmarks/treble/data/`. The room file includes
both deviation conventions. For the main tables select numeric
seeds and `ddof=0`. The Treble rows labelled `pad` use the padded
recordings. The rows `first`, `repeat` and `ensemble` average
predictions at each position before scoring over the first fourteen,
last fourteen and all 28 seeds respectively. The band file reports
population spread errors averaged over individual runs.

</details>

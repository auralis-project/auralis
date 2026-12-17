# Interpolating source power ratios and coherence

Interpolating the power and coherence of the speaker units improved predictions at
frequencies left out of the input. The two remaining CR4 errors still exceeded Treble’s
on the plots.

<details class="report">
<summary>Full study and data</summary>

The [common spacing study](wave-spacing.md) leaves two larger
errors than Treble on the published plots. Both involve the
division of energy at 50 ms in CR4. The 200 Hz band accounts
for much of the disagreement between the two measurement
references for C50. It also contains a steep crossover between
loudspeaker units.

Here we change the interpolation between the measured source
frequencies in both rooms. This improves the average prediction
of withheld source data. The plotted deficits in CR4 remain.

## Predicting a withheld source frequency

The [source matrices](driver-radiation.md#driver-covariance)
have unit trace. Their diagonals contain the power fractions
of the three units. The original method interpolates all entries
linearly in log frequency. Instead, we can assume constant slopes
in decibels per octave for the ratios of the powers.

For each source matrix $C$ let $p_i=C_{ii}$ and
$R_{ij}=C_{ij}/\sqrt{p_i p_j}$. Interpolate $\log p_i$ and
the real and imaginary parts of $R$ linearly in log frequency.
Exponentiate the interpolated log powers and divide by their
sum to get fractions $q_i$. Reconstruct the matrix as

$$
\widehat C_{ij}=\sqrt{q_i q_j}\,\widehat R_{ij}.
$$

The correlation matrix stays positive definite between measured
centres because it is a convex combination. Scaling by the
positive amplitudes preserves this property. Both methods agree
at the centres. A common gain at a centre cancels in the ratios.

Drop each interior frequency in turn and predict its matrix
using only the neighbouring source bands. Report the mean
Frobenius norm of the matrix error and the mean Euclidean
norm of its diagonal. The held out values come from the source
description alone. No room pressures or target curves enter
this check.

| Frequencies | Matrix linear | Matrix coherence | Diagonal linear | Diagonal coherence |
|---|---:|---:|---:|---:|
| All 29 interior centres | 0.16646 | 0.12000 | 0.10069 | 0.03021 |
| 17 centres from 100 to 4000 Hz | 0.19923 | 0.14294 | 0.11606 | 0.02093 |
| 40 to 200 Hz | 0.27607 | 0.27683 | 0.10155 | 0.01732 |
| 200 Hz alone | 0.73374 | 0.93683 | 0.28165 | 0.05688 |

At 200 Hz the power fractions are easier to predict with the
new method, but the complex cross terms are harder. The large
improvement at 1250 Hz accounts for part of the mean advantage.
Predicting a missing centre across two intervals does not
establish the true phase within an interval.

## Room scores

Restore every source centre for the room test. Use the same
interpolation for the [causal factor](driver-phase.md) and
the two CR2 transfer spectra. Keep the original broadband onset,
56 ray seeds, raised rigid rows and wave spacing. Average the
absolute errors of individual runs over 17 bands and seeds.
Each spread is the population deviation over ten positions.

| Plot spread error | Treble | Linear | Coherence |
|---|---:|---:|---:|
| CR2 EDT (ms) | 52.03 | 51.52 | 51.13 |
| CR2 Ts (ms) | 3.742 | 3.674 | 3.662 |
| CR2 C50 (dB) | 0.515 | 0.472 | 0.472 |
| CR4 EDT (ms) | 66.19 | 59.21 | 59.02 |
| CR4 Ts (ms) | 5.740 | 5.100 | 5.017 |
| CR4 C50 (dB) | 0.672 | 0.738 | 0.741 |
| CR4 D50 | 0.03022 | 0.03151 | 0.03086 |

All seven mean errors stay below Treble's with both methods.
The plotted CR4 D50 spread deficit falls from 0.00129 to
0.00064. C50 spread improves at 200 Hz from 4.002 to 3.884 dB
against 2.579 dB on the plot, but its overall error increases.
Both groups of 28 seeds give 12 of 14 leads against the plot.
The CR2 EDT spread lead now clears the assumed rounding bound
by 0.10 ms. The Ts spread lead still fails that check.

Against SOFA the new method gives 14 of 14 in the first
group and 13 of 14 in the second. The CR4 C50 spread lead
of 0.01204 dB over all runs becomes a deficit of 0.00079 dB
in the second group. Averaging the predictions before scoring
gives nine leads against the plot and eleven against SOFA.
At individual positions the mean RMS error in C50 against SOFA
falls from 2.611 to 2.596 dB in CR2 and rises from 2.733 to
2.754 dB in CR4.

Both CR2 transfer functions lead for all 56 seeds at both
frequency steps against both references, using LS2 at MP5.
The smallest pooled improvements are 0.2405 dB in mean absolute
error, 0.2354 dB in centred RMS error and 0.00332 in correlation.
The [frequency range and label caveats](grid-resolution.md#cr2-transfer-functions)
still apply.

## Reproduction

Use the [common spacing captures](wave-spacing.md#reproduction).
Set `SOURCE` to an empty folder outside the repository. The first
command needs the BRAS source descriptions only.

```bash
python -m benchmarks.bras.sources.driver_coherence source "$SOURCE"
python -m benchmarks.bras.sources.driver_coherence room CR2 "$MESH" "$CROSS" "$REPEAT" "$WALLS" \
    cr2.svg "$CR2_SOFA" "$SOURCE" --plots mp4.svg mp5.svg --workers 4
python -m benchmarks.bras.sources.driver_coherence room CR4 "$ROWS" "$CROSS" "$REPEAT" "$COMMON" \
    cr4.svg "$CR4_SOFA" "$SOURCE" --workers 4
for suffix in "" "_bands" "_limits"
do
    cat "$SOURCE/driver_coherence_CR2$suffix.csv" > "$SOURCE/driver_coherence$suffix.csv"
    tail -n +2 "$SOURCE/driver_coherence_CR4$suffix.csv" >> "$SOURCE/driver_coherence$suffix.csv"
done
```

Compare the five resulting tables with `benchmarks/treble/data/driver_coherence*.csv`.
The source table contains one error per method and withheld
frequency. The other tables follow the common spacing study.
The [seating study](cr4-absorption.md) checks both interpolations
with absorption on the row backs.

</details>

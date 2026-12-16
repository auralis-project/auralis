# Auralis and the published Treble curves

The [repeat with new ray seeds](bras-repeat.md) gives smaller
average errors for Auralis on **50 of 50 comparable published
results**. The 16 CR2 and CR4 comparisons hold over each of
two groups of 56 seeds. The remaining 34 use earlier experiments.
Against the recordings, Auralis leads on 48, Treble on one,
and one is unresolved. The result depends on the seat model
and several margins are small. The table below preserves the
original room comparison for reference.

We read the published predictions from the figures. We compare
each prediction with two references. **Plot** uses the measured
curve in the same figure. **SOFA** uses a fresh analysis of the
BRAS recording. Both columns use the same Treble prediction.
The two references describe the same experiments.

## Coverage

Each entry counts comparisons favouring Auralis out of the number
with a published counterpart. A spectrum must improve in both
Pearson correlation and centred RMS error. For CR2 transfer functions
we also require smaller mean absolute error. Removing the mean level
tests spectral shape and leaves absolute calibration untested.

| Scene and quantity | Plot | SOFA | Configuration |
|---|---:|---:|---|
| RS1 spectra | 11/11 | 11/11 | [Common grid, directional magnitudes](plane-scattering.md) |
| RS5 spectra | 9/9 | 8/9 and one tie | [Mass transmission](screen-transmission.md) |
| RS6 spectra | 2/2 | 2/2 | [Measured phase, far chamber](source-response.md) |
| RS7 spectra | 4/4 | 4/4 | [Measured phase, pitch grid](source-response.md#rs7-seat-array) |
| CR1 means | 8/8 | 8/8 | [Exposed door faces](coupled-curves.md#exposed-faces-of-the-door) |
| CR2 means | 3/3 | 3/3 | [Three heights and resonant fit](driver-resonance.md) |
| CR4 means | 4/4 | 4/4 | [Three heights and resonant fit](driver-resonance.md) |
| CR2 transfer functions | 2/2 | 2/2 | Same runs as CR2 means, MP5 as LS2 |
| CR2 spatial spread | 1/3 | 2/3 | Population convention |
| CR4 spatial spread | 2/4 | 2/4 | Population convention |

These are separate experiments. They use different models and
windows. Some material inputs already contain BRAS fitted estimates.
The settings come from source descriptions, geometry, material data
and physical models. The studies include comparisons of alternatives
on these same scenes. This is not a blind test of engine defaults.
A lead over a digitised line can be smaller than the uncertainty in
reading it. There is no combined score across units or references.

- RS1 uses 30 ms from emission. Moving the window changes the result.
  The two proposed subtractions in Figure 6 give correlations of
  0.725 and 0.830 against the plot, compared with the reported 0.63
  and 0.81. The pair labels are uncertain. We omit these subtractions
  and count each distinct spectrum once.
- RS5 uses 100 to 1783 Hz and 25 ms after onset. At LS1 to MP1 the
  nominal SOFA advantage is only 0.0064 dB. Removing one column
  reverses it. We count a tie despite the positive numerical margin.
  With [delayed radiation loading](screen-loading.md), Treble's
  SOFA RMS error is lower by 0.00454 dB at this pair. All nine
  positions still favour Auralis against the published curves.
  Starting the window at emission reverses the mean plot ranking.
- RS6 uses 40 ms from emission and 160 Hz to just below 2 kHz.
  RS7 uses 80 ms from emission against the plot and the full recording.
  Only LS1 has a published RS7 comparison.
- CR1 uses seven seeds and compares two sources separately. All seeds
  improve all eight errors. A conservative five-pixel reading allowance
  leaves only LS2 Ts clearly ahead against the plot.
- CR2 and CR4 use the same fourteen seeds. All seven mean errors
  improve for every seed. The two CR2 transfer results hold at both
  1 Hz and 0.25 Hz spacing. The [CR2 article](https://docs.treble.tech/validation/rooms/CR2)
  identifies LS2 at MP5 and the recording matches LS2. The figure
  title says LS1. With LS1, Treble leads on all three scores at MP5.
  No transfer ranking is available for the other eight pairs.

## Variation across the room

For each third octave, take the standard deviation across ten
source and receiver pairs. Compare this with the measured standard
deviation. Average the absolute differences over 17 bands, then
over seeds. Each cell below gives Auralis / Treble. Smaller is better.

| Curve | Plot | SOFA |
|---|---:|---:|
| CR2 EDT (s) | 0.0493 / 0.0520 | 0.0468 / 0.0519 |
| CR2 Ts (ms) | 3.853 / 3.742 | 3.635 / 3.930 |
| CR2 C50 (dB) | 0.588 / 0.515 | 0.569 / 0.488 |
| CR4 EDT (s) | 0.0822 / 0.0662 | 0.0707 / 0.0583 |
| CR4 Ts (ms) | 7.237 / 5.740 | 6.842 / 5.484 |
| CR4 C50 (dB) | 0.539 / 0.672 | 0.509 / 0.666 |
| CR4 D50 | 0.0261 / 0.0302 | 0.0227 / 0.0279 |

The table reads the dashed lines as population deviations.
An [arithmetic check on the plotted values](plot-deviations.md)
supports this reading. Assuming decimal rounding at each position,
272 of 272 deviations pass the population check and 11 pass the
sample check.
If the figures use sample deviations, multiply their deviations
by $\sqrt{9/10}$ before comparing them with population values.
This changes the CR2 EDT plot ranking in favour of Treble.
A mean and a deviation cannot recover the error at each microphone.

### Which bands explain the spread errors?

Split the third octaves by centre frequency at 710 Hz in CR2 and
355 Hz in CR4. Each entry gives the population spread error against
the plot for Auralis / Treble. The last column first averages the
fourteen Auralis predictions at each position, then takes the
spatial deviation and scores it over all bands.

| Curve | Below crossover | Above crossover | Averaged predictions |
|---|---:|---:|---:|
| CR2 EDT (s) | 0.0668 / 0.0696 | 0.0296 / 0.0323 | 0.0638 |
| CR2 Ts (ms) | 5.059 / 5.174 | 2.496 / 2.131 | 4.329 |
| CR2 C50 (dB) | 0.901 / 0.737 | 0.235 / 0.266 | 0.672 |
| CR4 EDT (s) | 0.1294 / 0.1134 | 0.0564 / 0.0404 | 0.0787 |
| CR4 Ts (ms) | 12.009 / 9.011 | 4.634 / 3.956 | 6.392 |
| CR4 C50 (dB) | 0.528 / 0.780 | 0.545 / 0.613 | 0.531 |
| CR4 D50 | 0.0261 / 0.0341 | 0.0261 / 0.0281 | 0.0262 |

The CR2 C50 deficit comes from the lower bands. The Ts deficit
comes from the upper bands. CR4 EDT and Ts trail in both ranges.
The crossover blends the solvers, so the split cannot isolate a
solver defect. Averaging the predictions reduces the CR4 time
errors but increases all three CR2 errors. For example, above
710 Hz the average CR2 EDT deviation falls from 0.108 to 0.030 s.
The corresponding measurement gives 0.092 s.

The [driver radiation study](driver-radiation.md) checks two source
assumptions on the same positions. Neither polar radiation nor
correlation between drivers changes the ranking of the seven
population spread errors averaged over seeds.

The [CR4 seat row experiment](cr4-rows.md) changes the geometry
seen by the wave solver. With raised row backs, three of the four
CR4 population spread errors improve on Treble when scoring each
seed separately and averaging the errors. Averaging the fourteen
predictions at each position before scoring gives four out of four
against the plot and three out of four against SOFA. This result
depends on the row geometry and the treatment of the 100 Hz band.
The table above retains the original common room protocol.

The [CR2 geometry check](cr2-geometry.md) uses a fresh export of
the BRAS room that matches all five material areas. At nine grid
points per wavelength with the article positions, this lowers the
Ts and C50 spread errors below Treble's and raises EDT above it.
Using SOFA positions removes the C50 lead. These separate checks
leave the configurations in the coverage table unchanged.

The [driver crossover experiment](driver-crossover.md) changes the
balance between units within each band. On the exported CR2 mesh
with the phase model, the error in EDT spread at 200 Hz falls from
0.141 to 0.043 s. At 125 Hz the error remains above 0.15 s.
The experiment includes a second set of fourteen seeds for CR2
and CR4 and keeps both measurement references separate.
With the covariance model in both modified geometries, the
28-run average favours Auralis on seven means and five of seven
spatial deviations against the plots. Treble leads on CR2 EDT
spread and CR4 Ts spread. The CR4 EDT spread lead for Auralis
reverses on the second set of seeds.

The [source phase check](driver-phase.md) preserves spectral power
while changing the timing of the three source filters. It narrows
the plotted CR2 EDT spread deficit from 1.96 to 1.10 ms and
increases the CR4 Ts spread deficit from 0.044 to 0.073 ms.
The causal model improves all six CR2 quantities against the
recordings in both fourteen-seed averages.

Sharing [third octave boundaries](third-octave-grid.md) removes
gaps and overlaps in the summed filter power. CR2 EDT and CR4 Ts
spread still favour Treble against the plots. The small CR4 EDT
spread lead for Auralis reverses on two of three alternative grids.

Moving the [wave grid origin](room-offsets.md) changes the ranking
for CR2 spatial variation. Averaging energy over eight grids raises
the smallest correlation lead on the two CR2 transfer functions
from 0.0011 to 0.0182. The same average loses two of the three
CR2 spread comparisons against the plots.

With two grids and equal weights on their parameter predictions
in both rooms, Auralis leads on 13 of 14 curves against each
reference. Treble leads on CR2 C50 spread. This assumes population
deviations and averages errors over all 28 seeds. The alternative
sample convention reduces the counts to 10 and 11.

With [fourth order walls](wall-grids.md) on the original grid,
Auralis leads on all six CR2 curves and seven of eight CR4 curves
against the plots. The CR2 EDT spread lead is only 0.26 ms and
reverses on the second series of fourteen seeds. Averaging the
two grids restores the lead on CR4 EDT spread and loses it on
CR2 C50 spread.

[Symmetric grid placements](grid-symmetry.md) improve some CR4
scores but cost accuracy in CR2. Using [three subdivisions per
axis](grid-subdivision.md) in both rooms reduces the CR4 EDT spread
error on the original fourth order grid from 75.86 to 72.65 ms
against 66.19 ms for Treble. The fourth order pair leads on all
eight CR4 curves in both series against both references. The
CR2 C50 spread deficit remains.

[Averaging spatial variances](grid-statistics.md) recovers some
of the CR2 C50 variation lost when averaging predictions per
position. The fourth order error remains above Treble's at
0.541 against 0.515 dB. A [finer wave grid](grid-resolution.md)
increases the smallest CR2 transfer correlation lead from 0.0111
to 0.0377 with two placements. The C50 spread error rises to
0.615 dB. The transfer lead at MP4 reverses when the upper
20 Hz of the published 40 to 200 Hz range are omitted.

At 13.5 points per wavelength the original grid leads on all
eight CR4 curves over 28 seeds against both references. It leads
on three of six CR2 curves against the plots and four against
SOFA. The six CR2 wins at nine points per wavelength belong to a
different resolution. We keep the two comparisons separate.

The [common spacing study](wave-spacing.md) uses nine points
per wavelength at 1065 Hz in both rooms. In two groups of 28
seeds Auralis leads on 12 of 14 room curves against the plots
and 14 of 14 against SOFA. The C50 spread at 200 Hz in CR4
explains most of the change in that curve's margin. Averaging
the predictions at each position before scoring gives 9 of 14
and 11 of 14 respectively. The main scores estimate the average
error of one run, including ray variation.

Two further checks keep the same spacing and 56 seeds.
[Interpolating driver coherence](driver-coherence.md) reduces
the CR4 D50 spread deficit from 0.00129 to 0.00064 against
the plot but slightly increases the C50 spread deficit.
[Sharing absorption with the seat backs](cr4-absorption.md)
increases the C50 spread error from 0.738 to 0.749 dB with
the original source. Both changes together give 12 of 14
leads against the plots and 13 of 14 against SOFA. Even the
rigid control has a spatial correlation of only 0.14 for
EDT in CR4, weighting each band and run by the product of
the measured and predicted deviations.

[Separating the seat backs and opening the gaps](cr4-tablets.md)
gives eight of eight plot leads in CR4 on the nine-point grid
over 56 seeds. Using nine points in both rooms gives all 14
mean and spread leads against the plots. The [independent
repeat](bras-repeat.md) reproduces these counts. Treble leads
on Ts spread in CR4 against SOFA. A [thin-sheet estimate of
slit flow](cr4-slit.md) changes the ranking in five CR4
comparisons. The physical geometry of the gaps remains uncertain.

## The fourth CR2 panel

The caption calls this quantity D50. The vertical axis says D80.
We use the same pressure samples for both readings and leave both
out of the main counts. Definition is the fraction of total energy
within the specified interval after onset. All errors are absolute
differences of fractions, averaged over the 17 third octaves.

| Cutoff | BRAS plot vs recording | Plot Auralis / Treble | SOFA Auralis / Treble |
|---|---:|---:|---:|
| 50 ms | 0.01690 | 0.03127 / 0.04412 | 0.02242 / 0.03790 |
| 80 ms | 0.13189 | 0.12123 / 0.04412 | 0.03365 / 0.14671 |

The first column of errors compares only the two measurement analyses.
It supports the caption. The 80 ms SOFA comparison would penalise
Treble heavily if the plotted result actually uses 50 ms. The
population spread errors at 50 ms against the plot are 0.02378 and
0.02379. The order reverses with the sample convention.

As a check, at each position $D_{50}=g(C_{50})$ where
$g(c)=1/(1+10^{-c/10})$. Taking the mean before this conversion
changes the result. Taylor's theorem bounds the difference by
$(\ln(10)/10)^2\,\mathrm{Var}(C_{50})/(12\sqrt{3})$.
With population deviations the largest excess over the bound is
0.00053 for the plotted measurement and 0.00049 for the simulation.
This small discrepancy prevents exact identification from C50 alone.

## CR2 coordinate check

Does the difference between the published layout and the SOFA
coordinates explain the spread errors? We repeated all 42 driver
runs with the SOFA emitter x and y values and receiver coordinates.
For example, LS2 x moves from 0.190 to 0.119 m and MP1 y from 1.460
to 1.426 m. The three driver heights stay at 0.462, 0.720 and 1.023 m.
The material fit, grid, seeds and Treble curves stay fixed.

| Plot error | Original layout | SOFA layout | Treble |
|---|---:|---:|---:|
| EDT mean (s) | 0.1294 | 0.1306 | 0.1414 |
| Ts mean (ms) | 7.210 | 6.979 | 13.006 |
| C50 mean (dB) | 0.682 | 0.657 | 0.858 |
| EDT spread (s) | 0.0493 | 0.0512 | 0.0520 |
| Ts spread (ms) | 3.853 | 3.984 | 3.742 |
| C50 spread (dB) | 0.588 | 0.638 | 0.515 |

All three spread errors increase with both references. The 14 runs
still improve all three mean curves over Treble. At LS2 to MP5,
correlation at 1 Hz spacing falls from 0.561 to 0.520 against the
plot. Treble gives 0.525. The correlation loss holds at both spacings
and with both references. Both level errors still favour Auralis.
We keep the coordinate change separate from the main comparison.

## Reproduction

Run `python -m benchmarks.treble.bras_coverage` for the [repeated comparison](bras-repeat.md).

From the repository root, rebuild the comparison from the published
score tables with Python and its standard library.

```bash
python -m benchmarks.treble.bras_comparison comparison.csv
cmp comparison.csv benchmarks/treble/data/bras_comparison.csv
```

A positive margin favours Auralis. The `wins` column counts strict
numerical improvements over the fixed Treble result. It includes
small margins such as the RS5 tie. The `title`, `panel_mean` and
`panel_spread` groups preserve the alternate readings. For spread,
`ddof=0` means population and `ddof=1` means sample in the plot.
Repeated seeds share the wave solution.

To regenerate the source tables, follow the linked experiments.
For the band split and both CR2 checks, use the environment from the
[resonance run](driver-resonance.md#reproduction). Keep all pressure
files outside the repository. Use a fresh folder for the SOFA layout.

```bash
python -m benchmarks.bras.sources.driver_spread "$OUT" cr2.svg cr4.svg
python -m benchmarks.bras.rooms.room_definition "$OUT/2rot9" cr2.svg "$CR2_SOFA" "$OUT/room_definition.csv"
seeds="1234 2234 3234 4234 5234 6234 7234 8234 9234 10234 11234 12234 13234 14234"
for unit in low mid high
do
    python -m benchmarks.bras.sources.driver_pressure CR2 cr2.svg "$OUT/xy" "$CR2_SOFA" $seeds \
        --eyring-match --grid rot9 --unit "$unit" --cache-waves --resonance --sofa-xy
done
python -m benchmarks.bras.sources.driver_positions "$OUT/xy" cr2.svg "$CR2_SOFA" mp4.svg mp5.svg
```

Compare `driver_spread.csv`, `room_definition.csv`, `driver_positions.csv`
and `driver_positions_transfer.csv` with the files in `benchmarks/treble/data/`.
The scorer rejects a mixture of the two layouts.

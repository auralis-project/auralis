# Reflection from a plane

The published floor comparison leaves the microphone pair unclear. For the likely pair,
the diffuser correlation exceeds the published value with both time windows. The margin
is small.

<details class="report">
<summary>Full study and data</summary>

The [Treble RS1 article](https://docs.treble.tech/validation/fundamental-effects/RS1)
reports correlations of 0.63 for rigid minus absorbing and 0.81 for
rigid minus diffuse, from 160 Hz to 2 kHz. Figure 6 does not name its
source and receiver pairs. Figure 3 names LS2 to MP4 and Figure 4 names
LS2 to MP1. In Figure 5 the plot title names MP4 and the caption names
MP1. The [individual spectra](plane-spectra.md) support MP4.

The original Auralis benchmark
reports means over three and four pairs respectively. Comparing those
means directly with a single plotted curve can be misleading.

## Identifying the measurements

Read the blue BRAS stroke in the top panel of each JPEG. Use the
1 and 2 kHz ticks on the log axis and the 0 and 40 dB ticks on the
vertical axis. Interpolate the stroke centre onto the linear frequency
grid of the Auralis benchmark. The blue curve has finite width. In
particular, the highest peak of the diffuser plot touches the frame.

Compare this curve with the difference of the two measured SOFA spectra
in dB for every pair available in both states. Keep the Auralis runs
out of this identification step. For a second check, keep the rigid
pair from Figure 3 fixed and vary the other pair. A subtraction across
different microphones can retain directivity and distance effects.

Use two windows. The benchmark ends 30 ms after arrival and includes
1 ms before arrival with a 1 ms taper at each end. The other window
uses the first 30 ms from emission without a taper. The article gives
a duration of 30 ms but leaves the time origin unclear.

| Surface | Rigid pair | Other pair | Plot vs SOFA, arrival | Plot vs SOFA, emission |
|---|---|---|---:|---:|
| Absorber | LS2 to MP1 | LS2 to MP1 | -0.350 | -0.345 |
| Absorber | LS2 to MP4 | LS2 to MP1 | 0.847 | 0.854 |
| Absorber | LS2 to MP4 | LS1 to MP2 | 0.844 | 0.847 |
| Diffuser | LS2 to MP1 | LS2 to MP1 | 0.384 | 0.387 |
| Diffuser | LS2 to MP4 | LS2 to MP4 | 0.921 | 0.929 |
| Diffuser | LS2 to MP4 | LS2 to MP1 | 0.745 | 0.746 |

For the diffuser, LS2 to MP4 is the clearest match. The next closest
of the ten common pairs reaches only 0.384 with the arrival window.
For the absorber, LS2 to MP4 has no absorbing recording. None of the
nine common pairs exceeds 0.061 with either window. Combining the
positions in Figures 3 and 4 gives a much closer match, but LS1 to
MP2 gives a similar result. The exact subtraction remains uncertain.

A second check subtracts the blue curves in all 32 combinations of
published plots. Figures 3 and 4 give 0.876 against Figure 6a. Replacing
Figure 4 with its repeat in Figure 8a gives 0.877. The next distinct
combination gives 0.683. Figures 3 and 5 give 0.952 against Figure 6b,
followed by 0.760. This supports the two proposed subtractions among
the published plots. It cannot rule out an unpublished position.

## Comparing the predictions

Use the original Auralis impulse responses, with the low tier below
700 Hz and the high tier above it. Recomputing the arrival scores
against SOFA gives all seven published correlations to within
`1e-14`. No material, geometry or source parameter changes.

| Subtraction | Window | Auralis vs SOFA | Auralis vs blue curve | Treble, reported |
|---|---|---:|---:|---:|
| Diffuser at MP4, LS2 | Arrival | 0.840 | 0.831 | 0.81 |
| Diffuser at MP4, LS2 | Emission | 0.848 | 0.836 | 0.81 |
| Rigid MP4, absorber MP1, LS2 | Arrival | 0.768 | 0.682 | 0.63 |
| Rigid MP4, absorber MP1, LS2 | Emission | 0.777 | 0.677 | 0.63 |

Auralis exceeds the reported diffuser correlation under both windows
for the likely pair. The margin against the digitised curve is small.
The last two rows test a possible reading of the article. They cannot
establish a lead for the absorber at a shared microphone. The exact
frequency sampling used to compute the published scores is unknown.

## Reproduction

Save [Figure 6a](https://docs.treble.tech/assets/images/11-278a162c27daab9c47aeb2508c9d137d.jpg)
and [Figure 6b](https://docs.treble.tech/assets/images/12-cbb031a6977e9d0d27899d04bafdbc06.jpg)
as `fig6a.jpg` and `fig6b.jpg` outside the repository. Set `PLOTS` to
their directory and `SCENE` to the BRAS RS1 folder containing the RIRs.
Use Pillow and h5py. The script checks the hashes of both images.

```bash
python -m benchmarks.bras.objects.rs1_scores BRAS/RS1/reference_run "$PLOTS" "$SCENE" "$PLOTS/scores.csv"
```

See `benchmarks/treble/data/rs1_scores.csv`. The two pair columns identify the
subtraction. Empty Auralis scores indicate positions outside the
published runs. The plot column always uses the blue measurement.
The script does not estimate Treble scores from the black stroke.

The [individual spectra](plane-spectra.md) study extends the seven
original comparisons to all 19 shared positions across the two treatments.
It also gives the commands to reproduce the 32 combinations above.

</details>

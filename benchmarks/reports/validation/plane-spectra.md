# RS1 individual spectra

One of the 12 published spectra appears twice. With measured speaker magnitudes, the
two-tier grid improved both scores in 10 of the 11 distinct cases. Figure 9b was the
exception.

<details class="report">
<summary>Full study and data</summary>

The [Treble RS1 article](https://docs.treble.tech/validation/fundamental-effects/RS1)
shows 12 individual spectra. Figures 4 and 8a show the same floor and
position. Counting Figure 4 once gives 11 comparisons. Auralis with the
measured loudspeaker magnitudes scores better on both measures in 10 of
them. Figure 9b remains worse on this two-tier grid. The
[common grid experiment](plane-scattering.md) also improves on Treble
in Figure 9b for the emission window. These are estimates from JPEGs. Treble
reports numerical correlations for the [differences](plane-reflection.md)
in Figure 6, a separate comparison.

## Which positions are shown?

Compare each blue curve with every BRAS recording for its floor.
The plot title gives the highest correlation for all 12 plots with
each of three windows. Use the first 30 ms, a window ending 30 ms
after arrival, and the whole recording. The last is only an identity
check. Two captions disagree with the titles.

- For Figure 5 the title gives LS2 to MP4 and the caption gives MP1.
  The first 30 ms give 0.976 at LS2 to MP4 and 0.558 for the next best pair.
- For Figure 8c the title gives LS2 to MP3 and the caption gives LS3 to MP3.
  LS2 to MP3 gives 0.995 and the next best pair gives 0.941.

This check uses only the measured spectra. It never uses the simulated
pressure to choose a position.

## Reading the comparison

Each cell gives Pearson correlation of levels / centred RMS error in dB.
Higher correlation and lower error are better. Centring removes one
constant level offset per spectrum. This tests spectral shape and cannot
establish absolute level accuracy. Each plot carries the same weight.

Use the first 30 ms and compare both predictions with the blue stroke.
Treble is the black stroke. Read the centres of both strokes on the log
axis, mask the legend and ticks and interpolate onto the same 5,469
linear frequency bins from 160 Hz to 2 kHz. These bins are correlated.
The JPEG has only a few hundred columns in that range.

| Figure | Floor | Pair | Treble | Auralis with source magnitudes |
|---|---|---|---:|---:|
| 3 | Rigid | LS2 to MP4 | 0.878 / 2.703 | 0.890 / 2.655 |
| 4 | Absorbing | LS2 to MP1 | 0.765 / 2.093 | 0.874 / 1.971 |
| 5 | Diffuse | LS2 to MP4 | 0.811 / 2.947 | 0.872 / 2.581 |
| 7a | Rigid | LS1 to MP1 | 0.720 / 4.959 | 0.900 / 3.019 |
| 7b | Rigid | LS2 to MP1 | 0.702 / 4.569 | 0.908 / 2.762 |
| 7c | Rigid | LS3 to MP1 | 0.616 / 4.853 | 0.895 / 2.870 |
| 8b | Absorbing | LS2 to MP2 | 0.583 / 2.823 | 0.898 / 1.996 |
| 8c | Absorbing | LS2 to MP3 | 0.273 / 3.469 | 0.802 / 2.277 |
| 9a | Diffuse | LS1 to MP1 | 0.613 / 4.421 | 0.869 / 2.530 |
| 9b | Diffuse | LS1 to MP2 | 0.829 / 2.748 | 0.803 / 2.975 |
| 9c | Diffuse | LS1 to MP3 | 0.527 / 4.108 | 0.869 / 2.656 |
| Mean | | | 0.665 / 3.608 | 0.871 / 2.572 |

The extraction warns when it interpolates missing blue columns or uses
the blue centre for black columns with too little ink. To check for bias,
keep only regions where the strokes are both visible and more than 1.5
pixels apart. The means become 0.627 / 3.802 and 0.866 / 2.622 respectively.
The mask depends on the plotted curves, so this is a sensitivity check.

Using the original BRAS SOFA recordings as the target gives 0.639 / 3.856
and 0.857 / 2.748. Moving the window to the arrival gives 0.641 / 3.822
and 0.855 / 2.768 against SOFA. In all eight combinations of window,
target and mask, Figure 9b is the only exception to the lead on both
measures. Small margins such as Figure 3 are sensitive to image resolution.
The black stroke is digitised even in the SOFA comparisons.

## Source and grid checks

The reference runs use a point source at the woofer, 44 mm below the
BRAS reference in the tilted source frame. Combine the two complex
pressure spectra after gating, with the finer grid from 700 Hz upwards.
For the magnitude model, subtract the free field of the woofer from the
total pressure to estimate the reflected field. The free field at
distance `d` is `exp(-i k d) / d`, with sound speed 343.6 m/s.

Weight the direct and reflected fields separately by the measured
Genelec 8020C magnitudes, then add the two complex fields. Interpolate
the vertical impulse responses linearly at one degree spacing before
taking magnitudes. Use the directions from the BRAS reference to the
microphone and its mirror across the surface. For the diffuser, use
the slat tops at 240 mm. A single departure angle is an approximation
for an extended scatterer.

Apply each source model to every plot. No room response is used to
estimate a source weight. These are exploratory postprocessing checks.
They leave the engine defaults and the original benchmark unchanged.

| Source model | Mean correlation | Mean error (dB) | Better on both |
|---|---:|---:|---:|
| Point source | 0.845 | 2.575 | 9/11 |
| Common on-axis spectrum | 0.840 | 2.651 | 9/11 |
| Directional magnitudes | 0.871 | 2.572 | 10/11 |
| Magnitudes relative to axis | 0.865 | 2.598 | 9/11 |
| Complex directional responses | 0.797 | 3.230 | 6/11 |
| Complex responses relative to axis | 0.788 | 3.275 | 6/11 |
| Relative complex direct sound only | 0.821 | 2.958 | 8/11 |

For the complex models, move the propagation origin back to the BRAS
reference before applying the measured phase. For the reflected field
use the ratio of the two free fields at the mirror. This assumes a single
reflected path. The direct-only check leaves the reflected field unchanged.

The coarse grid covers the whole diffuser. Extending the fine grid to
cover all the slats changes the mean over the four diffuser plots from
0.853 / 2.685 to 0.851 / 2.717 with directional magnitudes. Figure 9b
moves from 2.975 to 3.070 dB. Extending the domain does not close the gap.

### Where Figure 9b falls behind

Split the centred residual at the 700 Hz grid boundary. Keep the same
level offset for both tiers. Against the SOFA recording the measured
magnitude model gives 3.346 dB below 700 Hz and 3.263 dB above it.
Treble gives 2.745 and 2.896 dB. The point source gives 2.670 and
3.228 dB. At this position the source weighting loses the small
low-frequency advantage and leaves the high-frequency deficit in place.
The columns ending in `low_db` and `high_db` give these checks for every
plot and model.

## Floor differences

For Figure 6, the likely LS2 to MP4 diffuser subtraction gives 0.835
against SOFA and 0.836 against the blue difference with directional
magnitudes. For the absorber hypothesis using two microphones, the
correlations are 0.710 and 0.657. Both checks use the first 30 ms.
The point source gives slightly higher correlations for these cases.

Across **all** shared positions, the mean correlations with the SOFA
differences are 0.793 for nine absorber pairs and 0.732 for ten diffuser
pairs with directional magnitudes. The point source gives 0.793 and
0.734. The diffuser is particularly difficult at LS2 to MP3 and LS3 to
MP3, with correlations of 0.503 and 0.388. The article gives no mean
over this set. These values cannot be compared directly to Figure 6.

## Reproduction

Use the [BRAS data](https://doi.org/10.14279/depositonce-6726.3).
Set `SCENE` to the RS1 folder and `SOURCE` to
`2_source_and_receiver_descriptions-Genelec_8020c.zip` or its extracted
`Genelec8020c_1x1_64442_IR_front_pole.csv`. The reader verifies the
123 vertical responses from -61 to +61 degrees at 44.1 kHz.
Install Pillow and h5py. Save the original JPEGs from the article under
`PLOTS` as `fig3.jpg`, `fig4.jpg`, `fig5.jpg`, `fig6a.jpg`, `fig6b.jpg`,
`fig7.jpg`, `fig8.jpg` and `fig9.jpg`. The script checks their hashes.

Choose three separate empty directories outside the repository for
`OUT`, `FULL` and `REPORT`. The cache does not record the domain option.
The commands reuse the original positions and compute six new positions
for each floor. The full domain check uses matching rigid and diffuse runs.

```bash
export AURALIS_FDTD_CONFORMAL=1 AURALIS_FDTD_CONFORMAL_ANISO=1 AURALIS_SUBGRID_MAX=100000
mkdir -p "$OUT" "$FULL" "$REPORT"
cp BRAS/RS1/reference_run/*.npz "$OUT/"
python BRAS/bras_simple.py "$SCENE" --conditions Rigid Absorbing Diffuse \
    --pairs LS1-MP2 LS1-MP3 LS2-MP2 LS2-MP3 LS3-MP2 LS3-MP3 \
    --two-tier --lf-fc 1600 --fc 4000 --fmax 2000 --margin 1.3 --src-dz -0.044 \
    --engine gpu --max-cells 2000000000 --no-plots --out "$OUT"
python BRAS/bras_simple.py "$SCENE" --conditions Rigid Diffuse \
    --pairs LS1-MP1 LS1-MP2 LS1-MP3 LS2-MP4 --diffuse-full \
    --two-tier --lf-fc 1600 --fc 4000 --fmax 2000 --margin 1.3 --src-dz -0.044 \
    --engine gpu --max-cells 2000000000 --no-plots --out "$FULL"
python -m benchmarks.bras.objects.rs1_panels "$OUT" "$PLOTS" "$SCENE" "$SOURCE" "$REPORT" --full "$FULL"
```

Compare the three tables with those in `benchmarks/treble/data/`.

- `rs1_panels.csv` contains both metrics. For the first table use `origin`,
  `plot`, `all` and `magnitude`. Exclude Figure 8a from all means.
- `rs1_pairs.csv` contains the floor differences. Keep equal pair names
  for the 19 shared positions. Its RMS error retains the level offset.
- `rs1_attribution.csv` checks the 32 combinations of plotted measurements
  against Figure 6. Rows in the first two files with model prefix `full_`
  use the larger domain.

</details>

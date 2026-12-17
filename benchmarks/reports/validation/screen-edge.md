# Diffraction around a screen

The two grid placements gave similar results. Each beat Treble on plotted RMS error for
three of nine pairs. The average correlation remained lower.

<details class="report">
<summary>Full study and data</summary>

The [Treble RS5 study](https://docs.treble.tech/validation/fundamental-effects/RS5)
publishes transfer functions for three sources and three microphones.
It reports a 2 kHz wave calculation, a 25 ms response and a comparison
up to 1.8 kHz. There are no numerical scores. We estimate the curves
from Figures 4, 5 and 6 of the article.
Figure 3 repeats LS2 to MP1 and is excluded.

## Reading the plots

The figures show LS2, LS3 and LS1 respectively. Each panel group runs
from MP1 to MP3 to MP4, in order of increasing height. The article
excludes the lowest microphone MP2 and the lowest source LS4.
For each source the plotted measurement correlates most strongly with
the corresponding SOFA microphone in all nine cases using the 25 ms
arrival window above 100 Hz.

The reader checks the image hashes, masks legends and excludes titles
and tick labels. The green stroke marks Treble and the black stroke
marks BRAS. Where the lines cross, the green stroke can obscure the
black one. We linearly interpolate the missing black centres between
visible neighbours. At most 3% of columns in any panel need this step.
The resolved subset drops these columns. The axes use 853 pixels per
octave and a separate vertical calibration for each panel.

The main comparison uses 3546 log-spaced columns from 100.05 to
1783.49 Hz. The lower limit is the stated chamber cutoff. The full
plot starts at 60.26 Hz. The benchmark subset covers 160 to 1500 Hz.
We compare the transfer functions directly. The insertion loss in
the main BRAS benchmark subtracts a computed free field.

We report Pearson correlation and the root mean square difference
in dB after removing the mean of each spectrum. This compares spectral
shape without using the unknown absolute plot gain. Calculate each
score separately for each pair and average the nine scores equally.

## Simulation

Use the same finite 4.75 m screen, 25 mm thickness, MDF coefficients
and 343.6 m/s speed of sound as the RS5 harness. All three microphones
share one grid per source. The baseline fourth-order calculation has 12.73 mm
cells. The default 450 million subcell limit reduces the conformal
subgrid to factor two. No changes apply to the existing benchmark.

- Original uses 1.3 m of floor padding, the default open boundary
  and the woofer 44 mm below the BRAS reference.
- Wide uses the [RS6 boundary settings](finite-body.md). A 2 m floor
  extension reaches beyond the 43 absorbing cells. The top clearance
  is one wavelength at 160 Hz above the highest microphone.
- Reference moves the wide source to the BRAS point.
- Infinite extends the wide screen through the absorbing sides.
- Mesh uses the wide domain and the BRAS OBJ panel extents. The front
  and back are at x = 5.48715 and 5.51215 m and the height is 2.070 m.
  The original harness centres the screen at 5.487 m and uses 2.066 m.
- Directional adds the first-order Genelec pattern to Mesh. All three
  sources face along positive x. The existing pattern uses measured
  directivity normalised on axis.
- Chamber repeats Directional using the 100 Hz chamber cutoff for
  both the top clearance and the absorbing layer thickness. This
  increases the latter from 43 to 68 cells.

## Scores

The main window ends 25 ms after broadband onset. The BRAS harness
includes 1 ms before onset and a 1 ms taper at each end. The article
does not specify its time origin. Ending at 25 ms from emission leaves
only about 7 ms after arrival. This gives 3.50 dB average disagreement
between the two measurement references, compared with 0.89 dB using
25 ms after onset and 0.71 dB with 30 ms after onset. We retain all
three windows. The published Treble spectrum stays fixed.

| Model | Plot correlation | Plot RMS (dB) | SOFA correlation | SOFA RMS (dB) |
|---|---:|---:|---:|---:|
| Treble, estimated | 0.746 | 3.040 | 0.752 | 2.926 |
| Original | 0.611 | 3.774 | 0.614 | 3.734 |
| Wide | 0.720 | 3.104 | 0.723 | 3.074 |
| Reference | 0.705 | 3.174 | 0.707 | 3.147 |
| Infinite | 0.501 | 4.111 | 0.502 | 4.025 |
| Mesh | 0.717 | 3.131 | 0.719 | 3.102 |
| Directional | 0.728 | 3.028 | 0.731 | 2.995 |
| Chamber | 0.743 | 2.977 | 0.744 | 2.958 |

The domain and absorber changes together reduce the error more than
the change in screen coordinates. Extending the screen into the side
boundaries loses diffraction around the two vertical edges. It raises
the wide model's error by about 1 dB against either reference.

Against the plot the Chamber run has a smaller average RMS error than
Treble. The gain comes mainly from LS3 to MP4, where the error falls
from 3.066 to 1.473 dB. Removing this pair reverses the ranking.
Only three pairs improve on RMS and two on correlation. The RMS lead
persists on the resolved subset (2.990 versus 3.063 dB) but reverses
against SOFA. There is no consistent advantage over Treble here.

| Pair | Treble RMS (dB) | Chamber RMS (dB) |
|---|---:|---:|
| LS1 to MP1 | 4.598 | 4.479 |
| LS1 to MP3 | 3.605 | 3.773 |
| LS1 to MP4 | 3.416 | 3.488 |
| LS2 to MP1 | 3.568 | 3.768 |
| LS2 to MP3 | 2.234 | 2.170 |
| LS2 to MP4 | 1.912 | 2.053 |
| LS3 to MP1 | 2.961 | 3.465 |
| LS3 to MP3 | 2.003 | 2.127 |
| LS3 to MP4 | 3.066 | 1.473 |

## Grid alignment

Repeat Chamber with two 12.5 mm cells across the thickness of the
screen. The absorbing layer now spans 69 cells. Align the two faces
normal to x with grid planes. The height is still fractional in cells.
For the second run, move the lower x boundary back by half a cell
(6.25 mm). The screen, source and receivers stay fixed. These runs
use about 358 million cells per source.

| Mode | Plot correlation | Plot RMS (dB) | SOFA correlation | SOFA RMS (dB) |
|---|---:|---:|---:|---:|
| Treble, estimated | 0.746 | 3.040 | 0.752 | 2.926 |
| Chamber | 0.743 | 2.977 | 0.744 | 2.958 |
| Aligned | 0.745 | 2.951 | 0.746 | 2.927 |
| Shifted | 0.744 | 2.964 | 0.745 | 2.944 |

The RMS improvement over Chamber survives the grid shift. Both grids
beat Treble on plotted RMS for only three pairs out of nine. The
average correlation remains lower. The aligned SOFA RMS differs
from Treble by about 0.001 dB. On the 160 to 1500 Hz subset, the
plotted RMS changes from 2.6065 to 2.6169 dB with the shift. This
reverses the ranking against the Treble estimate of 2.6128 dB.

With the [measured loudspeaker response](source-response.md), the
aligned run reaches 2.835 dB against the plot and 2.754 dB against
SOFA. Its mean advantage in both metrics survives dropping any one
pair with the 25 ms arrival window.

The [source array experiment](screen-array.md) compares directional
amplitudes and phases on both grids and with more lateral clearance.

## Reproduction

Save the three original PNG files as `fig4.png`, `fig5.png` and
`fig6.png` in a separate folder. Set `SCENE` to the BRAS RS5 scene
folder containing the RIRs. Use Pillow, h5py and a CUDA build.
Keep the raw responses outside the repository.

```bash
export AURALIS_SUBGRID_MAX=450
for mode in original wide reference infinite mesh directional chamber aligned shifted
do
    for source in 1 2 3
    do
        python -m benchmarks.bras.objects.rs5_curves "$OUT" "$source" "$mode"
    done
done
python -m benchmarks.bras.objects.rs5_scores "$OUT" "$PLOTS" "$SCENE" "$OUT/scores.csv"
```

See `benchmarks/treble/data/rs5_scores.csv`. For the main table select `band=chamber`
and `window=0.025`, then average by mode and reference. The mode named
`chamber` sets the computational domain. The band with that name sets the
frequency range for every mode. The `origin` rows use the first 25 ms
from emission without a taper.

</details>

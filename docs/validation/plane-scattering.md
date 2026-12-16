# RS1 on a common wave grid

With a common wave grid and the first 30 ms of sound, Auralis improved on Treble across
all 11 distinct floor spectra in this test.

<details class="report">
<summary>Full study and data</summary>

Auralis improves on the black curves in all **11 distinct spectra**
from the [Treble RS1 article](https://docs.treble.tech/validation/fundamental-effects/RS1)
using the first 30 ms after emission. The comparison uses one
configuration across all three floors. It also holds with the original
SOFA recordings as targets for the same window. The result depends on
the window and does not establish a lead at every BRAS position.

This is an experimental configuration in `benchmarks/bras/objects/rs1_scatter.py`.
The engine defaults and the original benchmark remain unchanged.
See the [two-tier comparison](plane-spectra.md) for the microphone
identification, the duplicate plot and the limitations of reading JPEGs.

## Spectral shape

Each cell gives the mean Pearson correlation / centred RMS error in dB
from 160 Hz to 2 kHz. Higher correlation and lower error are better.
Each of the 11 plots has equal weight. Centring removes a constant
level offset for each spectrum. The comparison tests shape only.
Treble scores here are estimated from the images.

| Source and grid | Blue reference | SOFA reference |
|---|---:|---:|
| Treble | 0.665 / 3.608 | 0.639 / 3.856 |
| Auralis, two tiers with magnitudes | 0.871 / 2.572 | 0.857 / 2.748 |
| Common grid, point source | 0.875 / 2.205 | 0.867 / 2.375 |
| Common grid, directional magnitudes | 0.902 / 2.181 | 0.894 / 2.271 |
| Common grid, array magnitudes | 0.902 / 2.170 | 0.896 / 2.241 |
| Common grid, complex response | 0.825 / 2.930 | 0.801 / 3.168 |
| Common grid, complex array | 0.874 / 2.402 | 0.857 / 2.598 |

Use directional magnitudes for the checks below, as in the two-tier
comparison. For Figure 9b (diffuser, LS1 to MP2), the two-tier grid
gave 0.803 / 2.975 against the plot. Treble gives 0.829 / 2.748.
The following comparisons keep the source model fixed.

| Diffuser run | All four plots | Figure 9b |
|---|---:|---:|
| Smaller top clearance and thinner absorbing layer | 0.879 / 2.411 | 0.856 / 2.578 |
| More clearance and thicker absorbing layer | 0.877 / 2.443 | 0.870 / 2.500 |
| Same box with measured sheet absorption | 0.871 / 2.486 | 0.870 / 2.492 |
| Measured sheet with a half-cell shift | 0.857 / 2.630 | 0.859 / 2.593 |

All four cases improve on the plotted Treble result at this position.
The absorption change alone has little effect here. The first row
already changes the spacing, the box and the treatment of the floor
edges from the original simulation. This comparison cannot isolate
one cause for the improvement.

Shifting the grid gives 0.897 / 2.238 against the plot and 0.891 /
2.309 against SOFA over all 11 spectra. The lead on both metrics holds
for all 11 on both grids with the emission window. It also holds if
we exclude areas where the two plotted lines overlap.

With a window ending 30 ms after arrival, the mean against SOFA on
the main grid is 0.879 / 2.446. Treble gives 0.641 / 3.822. In Figure
9b the correlation still favours Auralis (0.834 vs 0.824), but the RMS
error favours Treble (3.004 vs 2.843 dB). On the shifted grid the same
case gives 2.893 dB for Auralis. The plotted black curve is fixed
throughout. The article leaves the time origin unclear.

## All BRAS positions

With the emission window, 28 of 29 spectra improve on both metrics
against SOFA compared with the earlier Auralis run with the same
source model. The mean moves from 0.797 / 3.010 to 0.839 / 2.514.
At LS1 to MP1 on the diffuser it deteriorates from 0.838 / 2.920 to
0.789 / 3.456. Two diffuser positions remain poor even after the
improvement. LS2 to MP3 gives 0.017 / 6.875 and LS3 to MP3 gives
0.184 / 6.476. Treble does not show these two spectra.

The [differences between floors](plane-reflection.md) are a separate
test. Across all matched positions the mean correlation against SOFA
moves from 0.793 to 0.871 for the absorber and from 0.732 to 0.782
for the diffuser. Treble gives no mean for those sets.

For the proposed Figure 6 subtractions, the first 30 ms give the
following correlations. The absorber comparison uses different
microphones. The labels of Figure 6 do not confirm either subtraction.

| Difference for LS2 | Against SOFA | Against blue | Treble, reported |
|---|---:|---:|---:|
| Rigid MP4 minus absorbing MP1 | 0.852 | 0.725 | 0.63 |
| Rigid MP4 minus diffuse MP4 | 0.846 | 0.830 | 0.81 |

The second margin against the plot falls to 0.001 with the arrival
window. The shifted grid gives 0.806 instead of 0.811 for this case.
This comparison cannot establish a reliable lead.

## What changes in the simulation?

Use the positions, source tilt and 44 mm woofer offset from the
[original RS1 runs](plane-reflection.md). Keep all 33 slats and use
one grid for the full band. The spacing is 121 mm divided by 12, so
each slat starts at the same offset within a cell. The 1 mm gaps remain
smaller than a cell. This is a grid sensitivity study. It does not
resolve viscous losses in the gaps.

The main calculation uses a common box for all source and receiver
positions. The floor continues through the absorbing layer. Above the
highest possible source probe, allow six cells plus one wavelength at
160 Hz. Use a quarter wavelength at 160 Hz for the absorbing layer,
rounded up to 54 cells. Repeat with the grid origin half a cell further
left. Keep the physical positions fixed.

Use the same uncoated MDF data as the RS6 harness. The 31 third-octave
values are from the independent impedance tube test of the flat sheet
in BRAS. The solver takes these as absorption inputs to its boundary
model. This is approximate because the tube measures normal incidence.
The structured surface coefficients in BRAS were derived from the RS1
reflections themselves. Using them here would leak the test result into
the prediction.

Two diffuser controls keep the original seven absorption coefficients.
The `clear` control uses the larger domain. The `short` control removes
the extra wavelength at the top and uses a 14-cell absorbing layer.
The grid spacing, slat dimensions and source positions are the same in
these controls.

## Directivity and reciprocity

By reciprocity, a run from each microphone to probes at the loudspeaker
positions gives all the corresponding point-source responses. A second
calculation sends sound in the original direction for LS1 and LS2 on
the diffuser. Across these seven paths the largest relative waveform
error is 0.39%. The largest centred RMS difference between the two
directions is below 0.012 dB over both windows.

The `magnitude` model uses the same [two directions](plane-spectra.md)
as the earlier study. The flat and complex models are controls.
Two additional models approximate the source with a vertical array
in the tilted speaker frame. These test whether one departure angle
for all reflected sound misses important scattering from the slats.

The array includes the woofer and nine probes spaced 30 mm apart
over a 240 mm line centred on the BRAS reference. At each frequency
calculate the spherical wave from each probe at the 2 m measurement
radius. Divide by the wave from the centre. Use the resulting complex
matrix to reproduce the independent loudspeaker pattern on even angles
from -60 to +60 degrees. Divide by the measured on-axis response before
solving and restore it afterwards. Minimise the mean squared complex
error plus `0.01²` times the squared distance of the weights from a
unit woofer. This limits cancellation at long wavelengths.

- `array_magnitude` uses measured magnitudes with the woofer phase.
  The RMS pressure error on the unused odd angles is 0.92% of the
  on-axis pressure.
- `array_complex` uses the full measured phase. The corresponding
  error is 8.74%.

Use these weights on each gated probe spectrum. The array captures
only the vertical cut of the radiation pattern. The odd angles check
the source approximation. No room response enters the
weight calculation.

## Reproduction

Follow the [original procedure](plane-spectra.md) to prepare `SCENE`,
`OUT`, `SOURCE` and `PLOTS`. Use a new directory `WAVES` for the
pressures and `REPORT` for the CSV files. The 30 reciprocal solves
and two forward checks need a GPU with enough memory for about 341
million cells in the larger domain. The comparison itself runs on CPU.

```bash
export AURALIS_FDTD_CONFORMAL=1 AURALIS_FDTD_CONFORMAL_ANISO=1 AURALIS_SUBGRID_MAX=100000
for mode in short clear tube shift rigid rigid_shift absorbing absorbing_shift
do
    for mp in 1 2 3 4
    do
        if [[ "$mode" == absorbing* && "$mp" == 4 ]]
        then
            continue
        fi
        python -m benchmarks.bras.objects.rs1_scatter "$SCENE" "$WAVES" run "$mode" "$mp"
    done
done
for ls in 1 2
do
    python -m benchmarks.bras.objects.rs1_scatter "$SCENE" "$WAVES" forward "$ls" "$SOURCE"
done
python -m benchmarks.bras.objects.rs1_scatter "$SCENE" "$WAVES" score "$PLOTS" "$SOURCE" "$OUT" "$REPORT"
```

Compare the following files with those under `benchmarks/treble/data/`.

- `rs1_scatter.csv` contains the 11 plotted spectra. The two controls
  cover the four diffuser plots only. The first table uses `origin`,
  `all` and `plot`.
- `rs1_scatter_pairs.csv` contains the 19 matched differences and the
  separate two-microphone hypothesis for the absorber in Figure 6.
- `rs1_scatter_sofa.csv` contains all 29 recordings, including those
  without a plot. For each floor the mode is the individual run name.
  The original columns use the earlier two-tier grid. They are empty
  for the two array models because that grid had no array probes.

</details>

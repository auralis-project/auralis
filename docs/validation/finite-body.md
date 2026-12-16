# Diffraction around a finite body

Two microphones at different heights respond differently when the simulation boundary
moves. A larger domain does not guarantee a smaller error at both positions.

<details class="report">
<summary>Full study and data</summary>

The [Treble RS6 article](https://docs.treble.tech/validation/fundamental-effects/RS6)
shows two transfer functions for LS3 in Figure 2. MP2 is 0.4 m above
the floor and MP3 is 0.8 m above it. The article gives no numerical
scores. The comparisons below are estimates from that figure.

## What the comparison measures

The goal is to predict the shape of the spectrum in dB. Report Pearson
correlation and the RMS difference after removing the mean of each
spectrum. This removes one constant level offset. No filter, position
or material is estimated from the measured response. The insertion loss
in the main RS6 validation is a different quantity.

The script verifies the original JPEG by its hash and uses the 100 and
1000 Hz tick positions to map pixels to frequency. It estimates the blue
centre from colour and the thin black line from neutral dark pixels.
It uses the blue centre where it cannot resolve the thin line. This can
favour Treble against the plotted reference. The resolved subset drops
these columns. It also changes the frequency distribution. Even visible
lines are uncertain near crossings and sharp dips.

The main band uses 406 columns from 160 Hz to just below 2 kHz, equally
weighted on the log plot. The resolved subset retains 291 for MP2 and
262 for MP3. The full plot uses 511 columns from about 83 Hz to 1987 Hz.
It includes frequencies below the chamber's stated 100 Hz cutoff.

The article specifies 40 ms of impulse response. We take 40 ms from
time zero, including the flight of about 18 ms. We also evaluate 30
and 40 ms after onset with the BRAS harness taper. The latter two
windows use 1 ms before onset. The SOFA comparison applies each window
to the recording too. Treble's published curve stays fixed throughout.

## Geometry and outer boundaries

Use the RS6 MDF body, floor and 343.79 m/s sound speed from the Auralis
BRAS harness. The article gives slightly different atmospheric conditions.
The rounded source and microphones use the article coordinates.
The reference positions use the SOFA coordinates. The woofer is 44 mm
below that reference, from the loudspeaker drawing. This is the existing
RS6 source convention.

The baseline 2 kHz wave calculation uses a 12.73 mm grid. All runs used the
factor-two conformal subgrid because factor three exceeded the default
450 million subcell limit. The solver reported the reduction. Use the
same limit for reproduction. A finer grid alone (3 kHz) does not remove
the effect of truncating the floor.

The bounded calculation uses a box with 1 m horizontal clearance
around the source, microphones and body. Its top is one wavelength
at 160 Hz above the highest microphone. The double-height control
uses two wavelengths of clearance. The absorbing layer has 14 cells
by default. The thick layer uses a quarter wavelength at 160 Hz,
rounded up to 43 cells. Its outer margin extends beyond the original
1.3 m floor padding. The wide floor extends 2 m and crosses the whole
absorbing layer. This prevents a second air region under the floor from
connecting to the upper region at a spurious edge.

## Results

Each cell gives correlation and centred RMS error in dB, using the
plotted BRAS curve and 40 ms from time zero. Larger correlation and
smaller error are better.

| Configuration | MP2 | MP3 |
|---|---:|---:|
| Treble, estimated | 0.793 / 3.44 | 0.907 / 1.99 |
| Original floor, woofer | 0.729 / 3.84 | 0.717 / 3.27 |
| Original floor, finer grid | 0.744 / 3.72 | 0.692 / 3.40 |
| Bounded, 14 cells | 0.765 / 3.56 | 0.899 / 2.91 |
| Bounded, 14 cells, double clearance | 0.816 / 3.22 | 0.880 / 2.26 |
| Thick layer, original floor | 0.799 / 3.32 | 0.764 / 3.04 |
| Thick layer, wide floor, rounded | 0.772 / 3.56 | 0.899 / 2.06 |
| Thick layer, wide floor, reference | 0.779 / 3.51 | 0.898 / 2.07 |
| Thick layer, wide floor, woofer | 0.860 / 2.82 | 0.907 / 1.97 |
| Same with double clearance | 0.858 / 2.84 | 0.905 / 2.00 |
| Wide, first-order directivity | 0.851 / 2.91 | 0.909 / 1.95 |
| Wide, resonant MDF | 0.851 / 2.91 | 0.906 / 1.99 |
| Wide, rigid body | 0.860 / 2.82 | 0.907 / 1.98 |
| Wide, rigid speaker cabinet | 0.574 / 5.10 | 0.715 / 4.31 |

The last four controls change one assumption each relative to the wide
woofer run. The directional source uses the existing first-order Genelec
pattern. The cabinet uses the manufacturer's drawing. The MDF resonance
uses the BRAS harness mass and cavity depth. It lies below the scored band.

At MP2 the wide woofer configuration improves both scores for every
combination of window, reference and frequency subset. The advantage
depends on using the woofer position. Treble's rounded source position
gives a weaker Auralis result.

At MP3 the 40 ms result from time zero is effectively a tie. Against
SOFA the wide woofer gives 2.135 dB versus 2.127 dB for Treble. First-order
directivity gives 2.122 dB. Such differences are smaller than one pixel
(0.27 dB). Using 40 ms after onset gives 2.217 dB against the plotted
curve with the wide woofer versus 1.987 dB for Treble. Using the full
plot also favours Treble here. The blue curve differs from the SOFA
spectrum by 0.51 dB at MP3 and 0.73 dB at MP2 with the main window.
There is no robust lead at MP3.

## Grid alignment

Repeat the directional wide run with 10 mm cells. The body spans
72 cells in depth and height. Its width remains fractional in cells.
The 160 Hz absorbing layer spans 54 cells. Align the front and back
faces with grid planes, then repeat with the lower x boundary moved
back by 5 mm. All physical positions stay fixed. This increases the
grid from 137 to 279 million cells.

| Configuration | MP2 | MP3 |
|---|---:|---:|
| Treble, estimated | 0.793 / 3.438 | 0.907 / 1.987 |
| Wide, directional | 0.851 / 2.910 | 0.909 / 1.954 |
| Aligned | 0.854 / 2.886 | 0.910 / 1.947 |
| Shifted | 0.856 / 2.864 | 0.911 / 1.934 |

At MP2 both grids improve on Treble in both metrics for all 18
combinations of window, reference and band. At MP3 both give a small
lead on the main plot. Against SOFA the RMS errors are 2.122 and
2.107 dB versus 2.127 dB for Treble. With 40 ms after onset, both
give about 2.113 dB against the plot versus 1.987 dB for Treble.
Including the full frequency range also reverses the ranking.

## Boundary distance and chamber cutoff

Hold the source at the woofer and use first-order directivity except
for the omnidirectional control. The baseline uses 1 m of horizontal
clearance. Add 79 cells per side for the far runs and 158 for the
outer run, giving about 2 m and 3 m respectively. Whole cells keep
the body at the same offset within the grid. The floor extends
another metre beyond the inner edge of the absorbing layer.

The chamber runs set the top clearance to one wavelength at the
100 Hz chamber cutoff and the layer thickness to a quarter wavelength.
This uses 68 cells at 12.73 mm. The far chamber controls with 12 mm
cells use 72 absorbing cells and add 84 cells per side. The body spans
60 cells in depth. Align its front and back faces with the grid and
then shift the lower x boundary back by 6 mm. The largest run uses
about 493 million cells.

The table uses the same flat on-axis response and 40 ms from
emission as the preceding tables.

| Mode | MP2 | MP3 |
|---|---:|---:|
| Treble, estimated | 0.7930 / 3.4378 | 0.9066 / 1.9866 |
| `wide_direct` | 0.8506 / 2.9105 | 0.9094 / 1.9537 |
| `wide_far` | 0.8652 / 2.7703 | 0.9012 / 2.1101 |
| `wide_chamber` | 0.8535 / 2.8954 | 0.9093 / 1.9569 |
| `wide_chamber_omni` | 0.8648 / 2.7805 | 0.9069 / 1.9816 |
| `wide_far_chamber` | 0.8487 / 2.9473 | 0.9161 / 1.8837 |
| `wide_far_chamber_aligned` | 0.8513 / 2.9237 | 0.9130 / 1.9205 |
| `wide_far_chamber_shifted` | 0.8550 / 2.8829 | 0.9147 / 1.9004 |
| `wide_outer_chamber` | 0.8407 / 3.0356 | 0.9213 / 1.8264 |

See [the loudspeaker comparison](source-response.md) for the same
boundary tests with the measured on-axis response. The two microphones
respond differently to the boundary distance. A larger domain does
not guarantee a smaller error at both positions.

## Reproduction

Save [Figure 2](https://docs.treble.tech/assets/images/5-288f6dada0fae6332ea7eed7afb5db90.jpg)
as `fig2.jpg` outside the repository. Set `SCENE` to the BRAS RS6 scene
folder containing the RIRs. Use a fresh output directory, a CUDA build,
Pillow and h5py. These runs use the existing solver options and leave
the published RS6 benchmark unchanged.

```bash
export AURALIS_SUBGRID_MAX=450
for mode in rounded reference woofer refined high infinite double infinite_ref \
    thick thick_double thick_ref thick_round wide wide_double wide_ref wide_round \
    wide_direct wide_panel wide_rigid wide_cabinet wide_aligned wide_shifted \
    wide_chamber wide_far wide_far_chamber wide_chamber_omni \
    wide_far_chamber_aligned wide_far_chamber_shifted wide_outer_chamber
do
    python -m benchmarks.bras.objects.rs6_curves "$OUT" "$mode"
done
python -m benchmarks.bras.objects.rs6_scores "$OUT" "$PLOTS/fig2.jpg" "$SCENE" "$OUT/scores.csv"
```

See `benchmarks/treble/data/rs6_scores.csv`. The `high` control raises only the top.
The `infinite` and `double` controls clip the floor with the default
absorbing layer. The `thick` and `wide` groups use 43 absorbing cells
except for the 10 mm grids and the chamber runs described above.
The suffixes `ref` and `round` select the reference point and article coordinates.
The other bounded cases use the woofer. The window column gives seconds
after onset or `origin` for the first 40 ms.

</details>

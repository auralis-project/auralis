# A three-dimensional loudspeaker model for RS5

Seven of nine source and microphone pairs improved on both metrics against both
references. At LS3 to MP1, correlation improved but the plotted RMS error still
exceeded Treble’s by 0.061 dB.

<details class="report">
<summary>Full study and data</summary>

In the [screen experiment](screen-edge.md), the wave model uses a
first-order directional source at the woofer. Multiplying by the
[measured on-axis response](source-response.md) puts back the
frequency response of the loudspeaker. The sound passing over the
screen, around its sides and via the floor leaves the speaker in
different directions. Here we test whether representing their
different amplitudes and phases improves the spectral shape.

## Independent source data

Use the [BRAS Genelec 8020c data](https://doi.org/10.14279/depositonce-6726.3)
at a radius of 2 m. The front-pole coordinate system has its axis
along positive x, with zero azimuth pointing up and 90 degrees
pointing along positive y. We use 481 directions within 60 degrees
of the forward axis.

- Use the axis and rings at 6, 12, ..., 60 degrees for the fit.
- Reserve rings at 3, 9, ..., 57 degrees for validation.
- Sample each ring every 15 degrees in azimuth. Give each direction
  equal weight. This samples the forward region more densely per
  unit solid angle than the outer part of the cone.

The array has a point at the woofer, 44 mm below the BRAS reference,
and 27 more points on a rectangular lattice. The offsets from the
reference in mm are -120, -60 and 0 along x, -60, 0 and 60 along y,
and -90, 0 and 90 along z. This is a numerical representation of
the source within a small volume. It does not model the cabinet
as a reflecting obstacle.

For each direction and point compute the spherical pressure relative
to a unit source at the centre, using the distance to the measurement
position. For distance $d$ in metres the ratio is

$$
H = (2/d) \exp(-2 \pi i f (d-2)/c).
$$

Divide the measured complex pressures by the measured pressure on
axis. Fit both of the following targets at each frequency.

- **Magnitude** retains the measured relative magnitude and takes
  the phase from the spherical wave at the woofer.
- **Complex** uses the measured relative pressure including its phase.

Use the same penalty as for the [vertical array](plane-scattering.md).
Minimise the mean squared complex residual plus $0.01^2$ times the
squared Euclidean distance of the weights from a unit woofer. No
recording behind the screen or published curve enters the calculation.

Across the 240 unused directions and 156 frequency bins between
100 and 1783.49 Hz, the RMS residual relative to the axial pressure
is 0.90% for magnitude and 8.09% for complex. These are errors
against different targets. The smaller number does not demonstrate
better phase accuracy. Neither check covers radiation outside the
cone. Both use samples from the same interpolated loudspeaker data.

## Wave calculation

The aligned and shifted grids are the same as in the
[screen study](screen-edge.md#grid-alignment). The far grid adds
80 cells on each horizontal side of the aligned box, taking the
clearance from about 1 m to 2 m. Extend the rigid floor by the
same amount. Keep the 12.5 mm spacing, 69 absorbing cells, 2 kHz
crossover, conformal subdivision factor of two and 343.6 m/s sound
speed. The three grids use the same screen and physical positions.

Use reciprocity to obtain all 28 point responses per speaker with
one solve per microphone. Two additional probes at the woofer,
one grid cell ahead and behind, provide a first-order dipole
control. Each calculation gives 55 ms of pressure at 44.1 kHz.
The four models share exactly the same probe recordings.

- **Omni** uses only the woofer.
- **Dipole** uses the first-order band weights and the longitudinal
  pressure difference. It operates on the complete probe fields.
  The original forward calculation treats direct sound analytically
  and combines the dipole before resampling. The two procedures
  need not give identical pressures.
- **Magnitude** and **complex** combine the 28 probes with the
  respective weights.

Use the 4096-point frequency grid of the original source measurements.
Below 20 Hz the arrays use a unit woofer. Between 3 and 4 kHz
linearly fade their weights back to the unit woofer. Centre the
inverse transforms at zero lag. Apply the relative filters and
the original axial impulse by linear convolution. Align the axial
peak to zero lag and crop to the simulation length before detecting
the onset. This keeps the late axial response from wrapping around
the start of the impulse.

## Spectral shape

Use the [same nine pairs and plot samples](screen-edge.md#reading-the-plots)
from 100 to 1783 Hz and the window ending 25 ms after onset.
Average the Pearson correlations and centred RMS errors in dB over
the nine pairs. The forward row uses the aligned first-order run
with the measured axial response. Treble scores are estimates from
the plotted curves.

| Model | Plot correlation | Plot RMS | SOFA correlation | SOFA RMS |
|---|---:|---:|---:|---:|
| Treble | 0.7462 | 3.0404 | 0.7517 | 2.9257 |
| forward | 0.7772 | 2.8348 | 0.7840 | 2.7541 |
| aligned omni | 0.7656 | 2.9325 | 0.7725 | 2.8555 |
| aligned dipole | 0.7778 | 2.8286 | 0.7845 | 2.7480 |
| aligned magnitude | 0.7840 | 2.7848 | 0.7907 | 2.7021 |
| aligned complex | 0.7875 | 2.7785 | 0.7943 | 2.6944 |
| shifted omni | 0.7656 | 2.9425 | 0.7723 | 2.8676 |
| shifted dipole | 0.7777 | 2.8413 | 0.7843 | 2.7632 |
| shifted magnitude | 0.7844 | 2.7919 | 0.7908 | 2.7120 |
| shifted complex | 0.7850 | 2.8088 | 0.7915 | 2.7276 |
| far omni | 0.7694 | 2.9145 | 0.7753 | 2.8450 |
| far dipole | 0.7815 | 2.8105 | 0.7873 | 2.7368 |
| far magnitude | 0.7878 | 2.7655 | 0.7934 | 2.6896 |
| far complex | 0.7916 | 2.7573 | 0.7971 | 2.6805 |

On all three grids both arrays improve on the corresponding
dipole in both mean scores against both references. The complex
array has the smaller RMS error on the aligned and far grids.
Shifting the grid reverses the order. The differences between the
two arrays are small compared with the effect of removing directivity.

The far complex run retains a mean advantage over Treble when
dropping any one pair. The smallest advantages against the plot
are 0.0186 in correlation and 0.154 dB in RMS error. Against SOFA
they are 0.0155 and 0.126 dB. The lead also holds on the resolved
columns, in the 160 to 1500 Hz band and for 30 ms after arrival.
Ending at 25 ms from emission reverses the mean ranking against
the plot. The article leaves the time origin unclear.

### Individual positions

The following rows compare the far complex model and Treble
against the plotted measurement.

| Pair | Auralis correlation | Auralis RMS | Treble correlation | Treble RMS |
|---|---:|---:|---:|---:|
| LS1-MP1 | 0.8590 | 4.2809 | 0.8101 | 4.5977 |
| LS1-MP3 | 0.7720 | 3.2974 | 0.7423 | 3.6055 |
| LS1-MP4 | 0.5947 | 3.2128 | 0.5557 | 3.4160 |
| LS2-MP1 | 0.7814 | 3.4090 | 0.7635 | 3.5678 |
| LS2-MP3 | 0.8778 | 1.9328 | 0.8766 | 2.2344 |
| LS2-MP4 | 0.8513 | 1.9584 | 0.8586 | 1.9124 |
| LS3-MP1 | 0.6240 | 3.0223 | 0.6176 | 2.9615 |
| LS3-MP3 | 0.8475 | 1.9535 | 0.8340 | 2.0026 |
| LS3-MP4 | 0.9165 | 1.7489 | 0.6570 | 3.0659 |

Seven pairs improve on both metrics against both references. At
LS3 to MP1, correlation improves on the far grid but the RMS error
remains 0.061 dB above Treble against the plot and 0.049 dB above
it against SOFA. At LS2 to MP4, Treble leads on both measures.
The small correlation lead for Auralis at that pair on the aligned
grid against the plot disappears on the far grid and against SOFA.
No grid or phase is selected separately for individual pairs.

The [transmission study](screen-transmission.md) tests the two
remaining positions and all seven controls with a pressure estimate
on both faces of the panel.

## Reproduction

Use the [screen inputs](screen-edge.md#reproduction) and a separate
output folder. Set `SOURCE` to the original BRAS Genelec ZIP or its
extracted `Genelec8020c_1x1_64442_IR_front_pole.csv`. The reader
checks the SHA-256 digest of the 481 selected lines. Use a GPU for
the nine wave calculations. The largest grid has about 531 million
cells. The scoring step uses the CPU.

```bash
export AURALIS_FDTD_CONFORMAL=1 AURALIS_FDTD_CONFORMAL_ANISO=1 AURALIS_SUBGRID_MAX=450
for grid in aligned shifted far
do
    for mp in 1 3 4
    do
        python -m benchmarks.bras.objects.rs5_array "$OUT" run "$grid" "$mp"
    done
done
python -m benchmarks.bras.objects.rs5_array "$OUT" score "$PLOTS" "$SCENE" "$SOURCE"
```

The copies in `benchmarks/treble/data/` contain the following results.

- `rs5_array.csv` includes all four frequency masks, three windows
  and both references for each grid, model and pair. The main table
  uses `band=chamber` and `window=0.025`.
- `rs5_pattern.csv` reports the relative RMS pressure errors on
  the unused directions at each fitted frequency before the taper.
- The forward comparison comes from `rs_source.csv` using
  `scene=RS5`, `mode=aligned` and `phase=measured`.

</details>

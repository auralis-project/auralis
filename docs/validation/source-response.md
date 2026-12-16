# Loudspeaker response in the diffraction studies

Putting back the measured speaker response changed the predicted seat dip. For the four
LS1 curves, the pitch grid gave a correlation of 0.8614 and an RMS error of 4.263 dB
over the first 80 ms.

<details class="report">
<summary>Full study and data</summary>

The BRAS source measurements include the frequency response on axis.
The directivity patterns used in the wave calculations have unit gain
on axis. Here we put back the measured response of the Genelec 8020c.
This is a separate scoring option. It leaves the wave solver, the
stored pressures and the original BRAS results unchanged.

## Procedure

Use the frontal impulse response from the
[BRAS source data](https://doi.org/10.14279/depositonce-6726.3).
Section 2.2 of the database documentation describes the front pole
coordinates. The script checks the SHA-256 digest of the first row
(`P000T000`, 4096 samples at 44.1 kHz). The same response applies
to every source position, receiver, grid and scene. It comes from
the independent loudspeaker measurement. No room recording enters
the filter.

Divide by the largest absolute sample and align that peak to zero
lag. Apply linear convolution to the simulation before finding the
onset or cutting the time window. Keep the original duration. The
absolute gain drops out of both scores. This treats the response
as a common filter for all directions. It cannot describe the
angle dependence of the loudspeaker phase.

The control labelled `zero` keeps the magnitudes at the 4096 point
Fourier transform bins and sets the phase to zero. Centre this
impulse on zero lag. It can put energy before the direct sound.
Time gating and convolution do not commute. With short windows the
two phase choices can give different spectra and onset times.

The tables give Pearson correlation and centred RMS error in dB.
Higher correlation and lower error are better. The Treble values
are estimates from the published curves. Both the Treble traces and
the reference spectra are held fixed when the source filter changes.

## RS5 screen

Use the [nine screen pairs](screen-edge.md) with equal weights,
100 to 1783 Hz and 25 ms after onset. Plot uses the digitised
measurement. SOFA uses the BRAS recording with the same window.

| Model | Plot correlation | Plot RMS | SOFA correlation | SOFA RMS |
|---|---:|---:|---:|---:|
| Treble, estimated | 0.7462 | 3.0404 | 0.7517 | 2.9257 |
| Aligned, flat | 0.7446 | 2.9511 | 0.7461 | 2.9267 |
| Chamber, measured | 0.7760 | 2.8589 | 0.7827 | 2.7803 |
| Aligned, measured | 0.7772 | 2.8348 | 0.7840 | 2.7541 |
| Shifted, measured | 0.7768 | 2.8510 | 0.7834 | 2.7726 |
| Aligned, zero phase | 0.7305 | 3.0337 | 0.7348 | 2.9989 |

With the measured response, the aligned run improves on Treble in
correlation for six pairs and RMS for seven against the plot.
Against SOFA the corresponding counts are seven and five. Both
metrics still favour Treble at LS2 to MP4 and LS3 to MP1.

To check dependence on a single pair, drop each pair in turn and
average the remaining eight. The smallest mean RMS advantage is
0.0785 dB against the plot and 0.0559 dB against SOFA. The smallest
correlation gains are 0.0036 and 0.0026. The mean advantage in both
metrics also survives shifting the grid by 6.25 mm, excluding
overlapping strokes, restricting the band to 160 to 1500 Hz or
ending the window 30 ms after onset.

The result depends on the window and phase convention. Cutting at
25 ms from emission leaves little sound after arrival. The aligned
run then gives 3.955 dB against the plot and 1.851 dB against SOFA.
The zero phase control also loses the lead in correlation with
the main window.

The [three-dimensional source experiment](screen-array.md) tests
the measured radiation pattern with the same axial response and
the same nine RS5 pairs.

## RS6 finite body

Use [the two LS3 pairs](finite-body.md), 160 Hz to just below 2 kHz
and 40 ms from emission. Each entry gives correlation and RMS error
in dB against the plotted measurement. All Auralis rows here include
the measured loudspeaker response.

| Mode | MP2 | MP3 |
|---|---:|---:|
| Treble, estimated | 0.7930 / 3.4378 | 0.9066 / 1.9866 |
| `wide_direct` | 0.8594 / 2.8356 | 0.8968 / 2.1110 |
| `wide_far` | 0.8562 / 2.8785 | 0.9073 / 2.0476 |
| `wide_chamber` | 0.8527 / 2.9335 | 0.9083 / 1.9793 |
| `wide_chamber_omni` | 0.8636 / 2.8143 | 0.9075 / 1.9854 |
| `wide_far_chamber` | 0.8536 / 2.9187 | 0.9152 / 1.8987 |
| `wide_far_chamber_aligned` | 0.8536 / 2.9252 | 0.9157 / 1.8954 |
| `wide_far_chamber_shifted` | 0.8563 / 2.8924 | 0.9171 / 1.8772 |
| `wide_outer_chamber` | 0.8557 / 2.8974 | 0.9108 / 1.9522 |

The far and outer chamber runs use the chamber cutoff for the top clearance and
absorbing layer. With about 2 m of horizontal clearance
(`wide_far_chamber`), a repeat run on a different GPU returned identical
pressure samples. Against SOFA this run gives 3.089 dB at MP2 and
2.063 dB at MP3, compared with 3.611 and 2.127 dB for Treble.

Across the three windows and both references, all four chamber runs
with at least 2 m clearance improve both metrics at both microphones
in the main band. This includes the 12 mm grid, its half-cell shift
and the 3 m clearance check. These tests reuse the same recordings.
They check sensitivity to analysis choices and grid settings.

Including the full and resolved bands gives 18 comparisons per
microphone. With `wide_far_chamber`, Auralis improves both metrics
in all 18 at MP2 and 17 at MP3. The exception uses the full plot
from about 83 Hz with 40 ms from emission. The MP3 RMS is 1.860 dB
versus 1.839 dB for Treble. With zero phase, only five of the 18
comparisons favour Auralis in both metrics at MP3. At 3 m clearance
the measured-phase lead on the main SOFA RMS shrinks to 0.003 dB.
These small margins warrant caution given the JPEG resolution.

## RS7 seat array

On [the four LS1 curves](seat-dip.md), the pitch grid with measured
source response gives 0.8614 and 4.263 dB for the first 80 ms, against
0.8033 and 5.386 dB for Treble. Both scores favour Auralis for each
microphone. This holds for 70 ms from emission and 80 ms after onset.
The flat source gives a slightly lower mean error of 4.221 dB.
For LS2 the error against the full recording rises from 3.905 to
3.982 dB with the filter. There is no Treble comparison for LS2.

## Reproduction

Run the [screen](screen-edge.md), [body](finite-body.md) and
[seat array](seat-dip.md) commands in separate output directories.
Set `RUN5` through `RUN7` to those directories, `PLOTS5` through
`PLOTS7` to the corresponding figure directories and `SCENE5`
through `SCENE7` to the BRAS scene directories. Use NumPy, h5py
and Pillow. Set `SOURCE` to the BRAS archive
`2_source_and_receiver_descriptions-Genelec_8020c.zip` or its
`Genelec8020c_1x1_64442_IR_front_pole.csv`. The reader needs only
the first line. Keep the source files outside the repository.

```bash
python -m benchmarks.bras.objects.rs_source "$SOURCE" "$RUN6/source.csv" \
    --rs5 "$RUN5" "$PLOTS5" "$SCENE5" \
    --rs6 "$RUN6" "$PLOTS6/fig2.jpg" "$SCENE6" \
    --rs7 "$RUN7" "$PLOTS7" "$SCENE7"
```

See `benchmarks/treble/data/rs_source.csv` for both phase choices. For flat
responses use the matching rows of `rs5_scores.csv`, `rs6_scores.csv`
and `rs7_scores.csv` in the same folder. Match on pair, mode, window,
band and reference. The main window and band are `0.025` and
`chamber` for RS5, `origin` and `benchmark` for RS6, and `80` and
`article` for RS7.

</details>

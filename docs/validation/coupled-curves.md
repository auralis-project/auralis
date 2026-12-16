# Coupled rooms at the wider door opening

The model with exposed door faces had smaller errors than Treble on all eight CR1
means. The lead for reverberation time at source LS2 was too small to survive the full
plot-reading uncertainty.

<details class="report">
<summary>Full study and data</summary>

The [Treble CR1 study](https://docs.treble.tech/validation/rooms/CR1)
puts LS1 in the reverberation chamber and LS2 in the laboratory.
Both microphones are in the laboratory. The two positions called
MP1 and MP2 in the article are MP3 and MP4 in the Auralis manifest.
The SOFA coordinates agree within 5 mm of the rounded article values.

## Protocol

Use the BRAS DoorAngle3 mesh, a 710 Hz transition, full ray tracing
for the tail and all planes for third-order image sources. The
simulation lasts nine seconds to avoid cutting off slow decays.
Keep the mid unit at 0.77 m for LS1 and 0.72 m for LS2.
The two additional runs use the heights of 0.462 and 1.023 m given
in the article. The [three-height check](driver-heights.md) describes
the separate pressure and energy models.

Use the octave absorption table in the article including the door.
The original mesh assigns painted concrete and equipment to the door.
The script changes only the absorption of these 23 triangles in memory
and preserves their scattering. This includes both layers of the leaf
and excludes the floor. The sum of triangle areas is 10.48 m² and
includes hidden faces. Material inference is off. These inputs already
include fitted BRAS estimates, so this is not a blind prediction test.

The geometry key `surface_materials` assigns a material name to a list
of zero-based triangle indices. `Room.from_manifest` applies these
assignments after reading the OBJ or inline triangles. Its face labels
must agree exactly with those from the engine's `build_scene`.

## Reading the plots

Figures 4 to 7 contain two panels each. We read the 19 third octaves
from 63 Hz to 4 kHz using the axis ticks. A circular template locates
the blue BRAS markers. A connected sequence of straight segments
follows the red Treble line through overlaps. JPEG compression and
line thickness limit the precision. The script checks the hashes of
the original images so changes to the axes cannot pass unnoticed.

For each source and frequency, average the two microphone values.
Take the absolute difference from the plotted BRAS mean. Average
over frequency and then over seeds 1234, 2234 and 3234. EDT and
T30 use seconds, Ts uses milliseconds and C80 uses dB. The displayed
digits help reproduce the calculations and exceed the plot precision.

Standard uses the original wall fit and grid. Signed enables
`fdtd_signed_wall_fit`. Smooth enables `fdtd_smooth_apertures`.
Both enables both options. The first four Auralis columns use the
middle unit as in the Treble study. The last two include all three
heights. The CSV also reports the three-height runs on the standard grid.

| Metric | Source | Treble | Standard | Signed | Smooth | Both | Both, pressure | Both, energy |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| EDT | LS1 | 0.568 | 0.297 | 0.323 | 0.272 | 0.253 | 0.255 | 0.269 |
| EDT | LS2 | 0.407 | 0.377 | 0.383 | 0.435 | 0.426 | 0.427 | 0.420 |
| T30 | LS1 | 0.681 | 0.433 | 0.479 | 0.407 | 0.424 | 0.430 | 0.426 |
| T30 | LS2 | 0.515 | 0.434 | 0.440 | 0.497 | 0.567 | 0.549 | 0.559 |
| Ts | LS1 | 45.995 | 26.000 | 23.745 | 24.714 | 21.767 | 23.435 | 24.174 |
| Ts | LS2 | 25.166 | 19.471 | 18.421 | 25.334 | 23.554 | 22.611 | 22.793 |
| C80 | LS1 | 1.776 | 1.572 | 1.548 | 2.066 | 2.023 | 1.858 | 1.828 |
| C80 | LS2 | 3.152 | 3.262 | 3.308 | 3.681 | 3.628 | 3.671 | 3.671 |

With both wall options and the mid source, the largest improvements
occur through the door. LS1 EDT error falls from about 0.57 to
0.25 s and Ts from 46 to 22 ms compared with Treble. In the
laboratory the same model has larger EDT, T30 and C80 errors than
Treble. Changing to three heights leaves the C80 deficit for LS2.

With the standard walls and mid source, seven of the eight mean
errors are smaller than Treble's. The remaining LS2 C80 error is
3.26 versus 3.15 dB. Small differences are sensitive to plot
resolution. No room-specific choice of wall model follows from this
comparison.

The article reports 17% for EDT, 14% for T30 and 21% for Ts.
Averaging both sources before computing mean absolute percentage
errors gives about 17.8%, 12.4% and 22.0% from the plotted curves.
Computing the percentage error separately for each source and then
averaging gives 35.5%, 18.1% and 28.5%. The signed C80 difference
is about −1.96 dB. The published curves cannot establish the exact
averaging convention or recover the individual microphone errors.
We compare like quantities extracted from the same panels.

## Sensitivity to the reference

The same comparison below uses the original SOFA recordings with
the same analysis as Auralis. Treble's published curve stays fixed.
The analysis uses third-octave power masks, broadband onset, EDT
from −0.5 to −10 dB and T30 from −5 to −35 dB.

| Metric | Source | Treble | Standard | Signed | Smooth | Both | Both, pressure | Both, energy |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| EDT | LS1 | 0.603 | 0.277 | 0.287 | 0.303 | 0.279 | 0.288 | 0.303 |
| EDT | LS2 | 0.407 | 0.361 | 0.374 | 0.420 | 0.420 | 0.418 | 0.411 |
| T30 | LS1 | 0.682 | 0.389 | 0.404 | 0.312 | 0.320 | 0.330 | 0.334 |
| T30 | LS2 | 0.700 | 0.605 | 0.612 | 0.539 | 0.585 | 0.576 | 0.573 |
| Ts | LS1 | 47.146 | 26.163 | 25.298 | 26.588 | 23.641 | 25.443 | 26.556 |
| Ts | LS2 | 29.630 | 23.133 | 23.740 | 27.127 | 26.733 | 25.807 | 26.000 |
| C80 | LS1 | 1.479 | 1.337 | 1.297 | 1.663 | 1.617 | 1.471 | 1.441 |
| C80 | LS2 | 2.977 | 2.984 | 3.030 | 3.341 | 3.330 | 3.393 | 3.365 |

The CSV reports the paired Auralis error separately. It also splits
the curves at the 710 Hz transition. Positive margins favour Auralis.
The lower margin subtracts a five-pixel displacement for each occurrence
of a plotted ordinate in the two errors. The plotted BRAS mean occurs
twice and Treble once. Only Treble contributes this uncertainty against
SOFA. This is a sensitivity check, not a statistical confidence bound.

## Reproduction

Save the original JPEGs from the article as `fig4.jpg` through
`fig7.jpg` in a separate folder. Install Pillow and h5py.
Use the DoorAngle3 dodecahedron SOFA file. Keep the output folders
outside the repository. The CUDA runs use the same backends as the
[public room protocol](solver-options.md).

```bash
for flags in "" "--signed" "--smooth" "--smooth --signed"
do
    python -m benchmarks.bras.rooms.cr1_curves "$OUT/mid" 1234 2234 3234 $flags
done
for unit in low high
do
    for flags in "" "--smooth --signed"
    do
        python -m benchmarks.bras.rooms.cr1_curves "$OUT/$unit" 1234 2234 3234 --unit "$unit" $flags
    done
done
python -m benchmarks.bras.rooms.cr1_scores "$OUT/mid" "$PLOTS" "$SOFA" "$OUT/results.csv" --heights "$OUT"
```

See `benchmarks/treble/data/cr1_scores.csv`. The `pooled` rows average both sources
before scoring. The summary columns use the mean absolute percentage
error for the time parameters and the signed mean difference for C80.
They should be distinguished from the absolute errors above.

## Two coupled diffuse volumes

The broadband onset for LS2 falls at samples 389 and 515 in the recordings.
The standard simulation with seed 1234 gives 392 and 509 at 44.1 kHz.
The larger difference is 0.14 ms. For the standard walls, C80 error
on LS2 is smaller than Treble's below the crossover but larger above it.

To test the late energy, keep the same middle source, three seeds,
materials and four wall configurations. Replace the late ray response
with the [coupled model](../experiments/two-rooms-connected-by-an-opening.md) after mixing.
The door mesh gives a 1.50009 m² clear slot. The separating plane
is halfway through the wall at x = 0.285238 m. Neither quantity uses
the measured responses. The model assumes diffuse energy on each
side. This is most relevant to material estimates derived with Eyring.

The table shows mean absolute errors for the standard walls only.
The two references use different processing. In both cases the
Treble prediction comes from the same JPEG.

| Metric | Source | Plot Treble | Full rays | Coupled | SOFA Treble | Full rays | Coupled |
|---|---|---:|---:|---:|---:|---:|---:|
| EDT (s) | LS1 | 0.568 | 0.297 | 0.383 | 0.603 | 0.277 | 0.361 |
| EDT (s) | LS2 | 0.407 | 0.377 | 0.290 | 0.407 | 0.361 | 0.277 |
| T30 (s) | LS1 | 0.681 | 0.433 | 0.552 | 0.682 | 0.389 | 0.507 |
| T30 (s) | LS2 | 0.515 | 0.434 | 0.562 | 0.700 | 0.605 | 0.733 |
| Ts (ms) | LS1 | 45.995 | 26.000 | 32.583 | 47.146 | 26.163 | 33.002 |
| Ts (ms) | LS2 | 25.166 | 19.471 | 13.966 | 29.630 | 23.133 | 17.871 |
| C80 (dB) | LS1 | 1.776 | 1.572 | 1.550 | 1.479 | 1.337 | 1.397 |
| C80 (dB) | LS2 | 3.152 | 3.262 | 2.559 | 2.977 | 2.984 | 2.367 |

From 800 Hz to 4 kHz the LS2 C80 error against the plot falls
from 2.557 to 0.938 dB. Treble gives 1.757 dB. Across all bands,
each seed improves on full tracing and Treble. The five-pixel
sensitivity check can reverse the lead against the plot. Against
SOFA the mean lead remains 0.357 dB after this check. Scoring
microphones separately also reduces error from 3.606 to 3.064 dB.

The LS2 T30 error rises in every run. Above the crossover it grows
from 0.252 to 0.545 s against the plot, compared with 0.348 s for
Treble. Both tails beat seven of the eight plotted mean errors,
with a different exception. Choosing a tail per metric would hide
this trade-off. Keep full tracing as the default.

Averaging both sources first gives 11.7% EDT, 13.2% T30, 10.9% Ts
and a signed C80 difference of −1.28 dB with coupled volumes.
The corresponding Treble curve estimates are 17.8%, 12.4%, 22.0%
and −1.96 dB. T30 ranks differently against the article's rounded
14% and against the reconstructed curves.

Use a separate output directory. The scorer checks the opening and
rejects files from the full tracing protocol. See
`benchmarks/treble/data/cr1_coupled.csv` for all 12 simulations.

```bash
for flags in "" "--signed" "--smooth" "--smooth --signed"
do
    python -m benchmarks.bras.rooms.cr1_curves "$OUT/two" 1234 2234 3234 --coupled $flags
done
python -m benchmarks.bras.rooms.cr1_scores "$OUT/two" "$PLOTS" "$SOFA" "$OUT/two.csv" --coupled
```

## Exposed faces of the door

The centre plane puts all 10.480 m² of door mesh in the chamber.
The laboratory sees the back of the open door through the passage.
The 1.57 × 2.17 m panel has a 1.43 × 2.14 m inset on this side.
Counting both rectangles in full includes 3.060 m² of covered surface.

The `--leaf` run uses [explicit area shares](../experiments/two-rooms-connected-by-an-opening.md)
for those two rectangles. It assigns the inset and the uncovered rim
to the laboratory, a total of 3.407 m². The other 4.012 m² remain
in the chamber. The script checks the orientation, extent and area
of both rectangles. Each has uniform absorption, so the aggregate
uncovered fraction suffices. The small edges stay on the original
side. Room volumes still use the centre plane. This is an approximation
for a swinging leaf. No acoustic measurement sets an area or fraction.

At 1 kHz the chamber wall loss falls from 0.00921 to 0.00801 per metre.
The laboratory loss rises from 0.05303 to 0.05381 per metre. This
slows the return decay from the chamber. The opening, early reflections
and wave model remain unchanged.

On the first three seeds, standard walls give LS2 T30 error of 0.456 s
against the plot, down from 0.562 s with the centre plane alone. LS2
C80 error changes from 2.559 to 2.560 dB. The configuration with both
wave options still trails Treble on LS2 T30 and LS1 C80. We repeated
the standard walls with four additional ray and synthesis seeds.

The standard wall fit triggers the existing passivity safeguard on the
equipment material. It raises the high-frequency conductance by 0.000028
and changes absorption at 125 Hz from 0.0694 to 0.0696. The same warning
appears with the original plane split.

The first and repeat columns are errors against the plotted BRAS means.
The two columns headed Seven average errors over all seven seeds.
Use the SOFA columns to check sensitivity to processing the recordings
directly. The same published Treble prediction is used in each comparison.

| Metric | Source | Plot Treble | First 3 | Repeat 4 | Seven | SOFA Treble | Seven SOFA |
|---|---|---:|---:|---:|---:|---:|---:|
| EDT (s) | LS1 | 0.568 | 0.298 | 0.305 | 0.302 | 0.603 | 0.282 |
| EDT (s) | LS2 | 0.407 | 0.292 | 0.291 | 0.291 | 0.407 | 0.278 |
| T30 (s) | LS1 | 0.681 | 0.453 | 0.455 | 0.455 | 0.682 | 0.410 |
| T30 (s) | LS2 | 0.515 | 0.456 | 0.464 | 0.460 | 0.700 | 0.632 |
| Ts (ms) | LS1 | 45.995 | 27.732 | 27.191 | 27.423 | 47.146 | 27.755 |
| Ts (ms) | LS2 | 25.166 | 13.923 | 14.465 | 14.233 | 29.630 | 18.135 |
| C80 (dB) | LS1 | 1.776 | 1.465 | 1.489 | 1.479 | 1.479 | 1.312 |
| C80 (dB) | LS2 | 3.152 | 2.560 | 2.616 | 2.592 | 2.977 | 2.412 |

All eight errors are smaller for every seed against both references.
The conservative five-pixel lower margin stays positive on seven of
eight SOFA comparisons. LS2 T30 is the exception. Against the plots,
only LS2 Ts retains a positive lower margin. The repeats test random
variation within this room. They cannot resolve image precision,
validate the model on new geometry or recover Treble's per-microphone
predictions.

Averaging sources before scoring gives 9.84% EDT, 9.76% T30, 9.31% Ts
and a signed C80 difference of −1.33 dB. All four are closer to zero
than the corresponding estimates from the plotted Treble curves.
The same caveat about the article's averaging convention applies.

### Reproduce the panel comparison

Use the same inputs as above. The first file includes all four wall
configurations. Select `smooth=0`, `signed=0`, `band=all` and `layout=mid`
in both files. Combine individual seed rows before averaging.
See `benchmarks/treble/data/cr1_leaf.csv` and `benchmarks/treble/data/cr1_leaf_repeat.csv`.

```bash
for flags in "" "--signed" "--smooth" "--smooth --signed"
do
    python -m benchmarks.bras.rooms.cr1_curves "$OUT/leaf" 1234 2234 3234 --leaf $flags
done
python -m benchmarks.bras.rooms.cr1_scores "$OUT/leaf" "$PLOTS" "$SOFA" "$OUT/leaf.csv" --leaf
python -m benchmarks.bras.rooms.cr1_curves "$OUT/repeat" 4234 5234 6234 7234 --leaf
python -m benchmarks.bras.rooms.cr1_scores "$OUT/repeat" "$PLOTS" "$SOFA" "$OUT/repeat.csv" \
    --leaf --standard-only --seeds 4234 5234 6234 7234
```

</details>

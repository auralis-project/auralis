# Multiple diffraction over the seat array

The four published LS1 positions include listeners between the seat rows and beyond
them. With the measured speaker response, the pitch grid kept its advantage at all four
microphones.

<details class="report">
<summary>Full study and data</summary>

The [Treble RS7 study](https://docs.treble.tech/validation/fundamental-effects/RS7)
describes two sources. Its four Figure 2 plots identify LS1 only.
MP1 and MP2 lie beyond the array. MP3 and MP4 lie between the rows.
We also simulate LS2 against BRAS and leave its Treble columns empty.

## Recovering the two spectra

Read the black BRAS and green Treble paths in each original SVG.
The reader checks the file hashes and skips the legend and the
translucent copies of the green line. Interpolate the plotted line
segments in log frequency and dB. The horizontal axis runs from 100
to 1400 Hz. The vertical scale runs from 20 to −45 dB. Use the SVG
path coordinates even where a narrow dip passes below the visible axis.

The BRAS vertices fall on a 4 Hz grid. The full 250 ms SOFA response
has exactly that spacing. On the 326 frequencies from 100 to 1400 Hz,
the centred RMS difference between the published measurement and the
direct Fourier transform of the recording is at most 0.011 dB at
each microphone. The scoring script rejects a difference over 0.02 dB.
This checks the receiver order, colour key and axis calibration.

The article mentions both 80 ms and 70 ms. We evaluate both windows
from emission, zero padded to the recording length. A separate control
uses the BRAS harness taper from 1 ms before onset to 80 ms after it.
For each simulation window compare with the plotted measurement, the
full recording and the recording cut with the same window. The Treble
prediction stays fixed. The article gives no numerical scores.

We report Pearson correlation and the RMS error after subtracting one
constant level from each spectrum. This compares spectral shape. Each
4 Hz bin gets the same weight. Average the four microphone scores
equally. The second band starts at 160 Hz, as in the main RS7 benchmark.
That benchmark also reports insertion loss, a separate quantity.

## Configurations

All runs use the BRAS model of 15 hollow MDF beams on a rigid floor,
the same panel resonance and 343.36 m/s as the Auralis RS7 harness.
Each beam is 0.12 m wide and 0.24 m high. The clear gap of 0.22 m
gives a pitch of 0.34 m. These are the BRAS geometry dimensions.
The article lists a different width and inconsistent spacing.
The comparison uses the same measured scene and does not claim
identical simulation inputs.

The four receivers share a grid per source. Original uses 1.3 m
of floor padding and the existing 2 kHz wave settings. Wide takes
the [RS6 open boundary settings](finite-body.md). The floor extends
beyond the entire absorbing layer. The clearance above 0.52 m is one
wavelength at 160 Hz. The layer thickness is a quarter wavelength
rounded up to a whole cell. Both use the woofer offset of 44 mm along
the speaker's local vertical. LS2 points down by 10 degrees.

The following controls use the wide domain unless stated otherwise.

- Rounded uses a 1.4 kHz grid with source and receiver coordinates
  rounded to centimetres, as in the article.
- Exact uses the same grid at the SOFA reference coordinates.
- Coarse uses the same grid at the woofer.
- Reference uses the 2 kHz grid at the SOFA reference coordinates.
- Directional adds the measured first-order Genelec pattern to Wide.
- Chamber repeats Directional using 100 Hz for clearance and layer
  thickness, as in the [RS5 study](screen-edge.md).
- Pitch uses an omnidirectional woofer on a 10 mm grid at 2 kHz.
  The first beam face lies on a grid plane. Each pitch spans 34
  cells, the beam width spans 12 and its height spans 24.
- Shift moves the lower x boundary of Pitch by half a cell. It
  leaves the physical source, microphones, beams and floor fixed.

All simulations used fourth-order propagation. The solver reported
a reduction to a factor-two conformal subgrid because the factor-three
grid exceeded the default 450 million subcell limit.

## Results

The main comparison uses the first 80 ms from emission and the entire
plotted band. These are our estimates from the vector curves. Higher
correlation and lower centred RMS error are better.

| LS1 position | Treble correlation | Pitch correlation | Treble RMS (dB) | Pitch RMS (dB) |
|---|---:|---:|---:|---:|
| MP1 | 0.839 | 0.862 | 5.587 | 4.728 |
| MP2 | 0.810 | 0.820 | 5.508 | 4.971 |
| MP3 | 0.793 | 0.876 | 5.303 | 3.955 |
| MP4 | 0.771 | 0.899 | 5.148 | 3.231 |
| Mean | 0.803 | 0.864 | 5.386 | 4.221 |

Pitch improves both scores at all four microphones with each of
the three simulation windows against both the plotted reference
and the full SOFA recordings. Mean RMS error is 4.215 dB at 70 ms
and 4.319 dB in the arrival window. Restricting the 80 ms comparison
to 160 to 1400 Hz retains the lead on both metrics at every microphone.

Cutting the SOFA reference to the same window as Auralis changes
one result. At 70 ms only three microphones improve on correlation.
All four retain smaller RMS errors. In this check only Auralis can
be cut to the same length as the reference. Treble's impulse
responses are unavailable.

The following control uses full SOFA recordings and 80 ms simulations.
The Treble estimate for LS1 is 0.803 and 5.387 dB. LS2 checks whether
the same physical choices also help another source.

| Setting | LS1 correlation | LS1 RMS (dB) | LS2 correlation | LS2 RMS (dB) |
|---|---:|---:|---:|---:|
| Rounded | 0.776 | 5.277 | 0.716 | 4.998 |
| Exact | 0.774 | 5.347 | 0.711 | 5.218 |
| Coarse | 0.769 | 5.286 | 0.739 | 4.901 |
| Original | 0.800 | 5.054 | 0.787 | 3.975 |
| Reference | 0.839 | 4.669 | 0.768 | 4.445 |
| Wide | 0.834 | 4.609 | 0.789 | 4.324 |
| Directional | 0.839 | 4.529 | 0.785 | 4.374 |
| Chamber | 0.842 | 4.493 | 0.793 | 4.242 |
| Pitch | 0.864 | 4.221 | 0.816 | 3.905 |
| Shift | 0.861 | 4.261 | 0.797 | 4.092 |

At 1.4 kHz the simulations trail Treble in mean correlation.
The stronger result uses a finer grid and the BRAS geometry.
At 80 ms, shifting the 10 mm grid retains both improvements at
all four LS1 microphones. On LS2 the modest reduction in mean RMS
error from Original to Pitch disappears with the half-cell shift.
This limits the evidence for transfer to other source positions.

Pitch uses about 255 million cells for LS1, compared with about
28 million for Original. The grid and absorber settings belong to
this comparison only. The published BRAS benchmark stays unchanged.

The [measured loudspeaker response](source-response.md) gives
4.263 dB for Pitch on LS1. The advantage over Treble remains at
all four microphones. The LS2 error increases slightly.

## Reproduction

Save the four original Figure 2 SVGs in microphone order
as `mp1.svg` through `mp4.svg` outside the repository. Set `SCENE` to
the BRAS RS7 folder containing the RIRs. Use a CUDA build and h5py.
Keep the raw responses outside the repository.

```bash
export AURALIS_SUBGRID_MAX=450
for mode in rounded exact coarse original reference wide directional chamber pitch shift
do
    for source in 1 2
    do
        python -m benchmarks.bras.objects.rs7_curves "$OUT" "$source" "$mode"
    done
done
python -m benchmarks.bras.objects.rs7_scores "$OUT" "$PLOTS" "$SCENE" "$OUT/scores.csv"
```

See `benchmarks/treble/data/rs7_scores.csv`. The first table uses LS1, `mode=pitch`,
`window=80`, `band=article` and `reference=plot`. The second table uses
the same window and band with `reference=full` and all configurations.
The CSV also includes the shorter band and the matched windows.

</details>

# Three source heights in CR2 and CR4

Accounting for driver heights reduced absolute and RMS errors at both microphone
positions in the energy model. Treble still had a higher correlation at MP4.

<details class="report">
<summary>Full study and data</summary>

The [CR2 seminar room](https://docs.treble.tech/validation/rooms/CR2)
and [CR4 auditorium](https://docs.treble.tech/validation/rooms/CR4)
use a three-way loudspeaker. The public descriptions give these
heights in metres.

| Room | Low | Mid | High |
|---|---:|---:|---:|
| CR2 | 0.462 | 0.720 | 1.023 |
| CR4 | 1.120 | 1.380 | 1.680 |

We keep the same horizontal coordinates and simulate an omnidirectional
point at each height. All runs use the [discrete wall fit](solver-options.md),
smoothed directional apertures, nine points per wavelength, third-order
images on all planes and the Eyring tail. The material tables, receiver
positions, transition frequencies and analysis stay fixed. The BRAS
fitted estimates already incorporate measured room decays. No room
measurement enters the source model.

## Source models

The BRAS source files give complex third-octave spectra for the three
units. Integrate the squared magnitudes of the mid and high units over
the sphere with sine weights on the polar grid. Use the omnidirectional
low unit directly. We check four ways of using the three heights.

- **Mid** uses the middle height throughout. This reproduces the single
  source comparison.
- **Dominant** uses the unit with the largest power in each band.
  This selects low at 100 to 160 Hz, mid at 200 to 1250 Hz and high
  at 1600 to 4000 Hz. This gives separate parameters for each band.
- **Combined** adds pressures with the propagation delays intact.
  Take the square roots of the powers and divide by their sum at each
  centre. Interpolate these gains in log frequency from 63 Hz to
  8 kHz and hold the endpoints outside that interval. The gains sum
  to one. This assumes zero relative electrical phase and makes a
  single waveform for analysis.
- **Energy** assumes uncorrelated units. Weight the squared band
  signals by each unit's fraction of radiated power before measuring
  decay and early energy. For the common onset use the root of the
  weighted broadband energy with the mean fractions over the 17 bands.
  This model cannot reproduce coherent cancellation between units.

The last two models undo peak normalisation for each response. They
test sensitivity to phase assumptions. They do not reconstruct the
electrical crossover or the full directional field of the loudspeaker.
The public plots do not establish which treatment Treble used.

## Mean room curves

Each cell gives the mean absolute error over 17 third octaves after
averaging ten positions. Average the three errors from seeds 1234,
2234 and 3234. EDT uses seconds, Ts milliseconds and C50 dB.
D50 is a fraction. The Treble column uses the single published curve.
The CR2 D50 panel is excluded because of the conflicting labels.

| Room and quantity | Treble | Mid | Dominant | Combined | Energy |
|---|---:|---:|---:|---:|---:|
| CR2 EDT | 0.1414 | 0.1481 | 0.1349 | 0.1461 | 0.1372 |
| CR2 Ts | 13.0065 | 9.0382 | 8.9820 | 8.9705 | 8.7481 |
| CR2 C50 | 0.8584 | 0.8331 | 0.7386 | 0.7552 | 0.6884 |
| CR4 EDT | 0.2200 | 0.2163 | 0.2216 | 0.2205 | 0.2192 |
| CR4 Ts | 16.7900 | 8.8232 | 9.7397 | 9.3283 | 10.0627 |
| CR4 C50 | 0.9952 | 0.7725 | 0.7573 | 0.6679 | 0.7127 |
| CR4 D50 | 0.0490 | 0.0361 | 0.0355 | 0.0313 | 0.0337 |

The energy model gives lower mean errors than the published Treble
curves on all seven quantities in this first series. Only two seeds
out of three improve EDT in each room. In CR4 the mean EDT advantage
is below one millisecond. The combined pressure model has larger
EDT errors than Treble in both rooms. This first series alone does
not establish a consistent gain for the combined pressure model.

## Repeat with new seeds

We kept the energy model fixed and ran four more seeds, 4234, 5234,
6234 and 7234. These use the same positions and rooms. They check
random variation in the simulation. The last column counts individual
runs with a smaller mean curve error than Treble.

| Room and quantity | Treble | First three | Next four | All seven | Wins |
|---|---:|---:|---:|---:|---:|
| CR2 EDT | 0.1414 | 0.1372 | 0.1291 | 0.1326 | 6/7 |
| CR2 Ts | 13.0065 | 8.7481 | 8.6700 | 8.7035 | 7/7 |
| CR2 C50 | 0.8584 | 0.6884 | 0.6785 | 0.6828 | 7/7 |
| CR4 EDT | 0.2200 | 0.2192 | 0.2129 | 0.2156 | 5/7 |
| CR4 Ts | 16.7900 | 10.0627 | 10.0337 | 10.0461 | 7/7 |
| CR4 C50 | 0.9952 | 0.7127 | 0.7990 | 0.7620 | 7/7 |
| CR4 D50 | 0.0490 | 0.0337 | 0.0384 | 0.0364 | 7/7 |

Both series give the energy model a lower error on each of the
seven published mean curves. The separate combined pressure check
also has smaller errors on all seven curves when averaged over all
seven seeds. Its CR2 and CR4 EDT errors are .1401 and .2155 s.
Each is lower than Treble for five seeds out of seven.

The CR4 EDT ranking reverses when we analyse the original SOFA
recordings ourselves instead of reading the measured mean from the
figure. The errors become .2228 s for Treble, .2284 s for energy
and .2288 s for combined pressure. Only Ts in both rooms retains
the energy model advantage for both references, every seed and
every omission of three adjacent bands.

The plots provide no paired Treble errors. Compared with the mid
source alone, adding energies reduces Auralis paired EDT RMSE from
.325 to .313 s in CR2 and from .463 to .454 s in CR4. In CR4 it
increases paired C50 RMSE from 2.747 to 2.756 dB and D50 RMSE from
.1235 to .1243. These are averages of seven per-seed RMSE values.
This study covers two rooms and does not rank listening quality,
computation time or accuracy on new scenes.

The CSV also gives a second calculation called `ensemble`. Average
each predicted parameter across seeds at each pair and frequency
before taking errors. Each `omit` row repeats this after dropping one
seed from that series. These calculations estimate sensitivity to sampling. They
reuse the same ten positions and do not provide independent validation.
For each reference the margin columns omit three consecutive bands
and report the smallest and largest advantage over Treble. The low
and high columns use the bands where the low or high unit dominates.

A [follow-up comparison](driver-tail.md) keeps the source model
fixed and matches the analytical tail level to the traced energy
in each octave. It repeats both references for all seven seeds.

## CR2 transfer functions

At integer frequencies from 40 to 200 Hz, remove the mean level from
each spectrum as in the [transfer checks](solver-options.md).
For the energy and dominant models interpolate the power fractions
in log frequency before summing spectral energies or choosing a unit.
The second plot title and article disagree. We give both readings in
`benchmarks/treble/data/driver_transfer.csv`. The table follows the article and averages all seven seeds.

| Model | LS1 to MP4 MAE (dB) | Correlation | LS2 to MP5 MAE (dB) | Correlation |
|---|---:|---:|---:|---:|
| Treble | 4.830 | .489 | 4.951 | .525 |
| Mid | 5.055 | .451 | 4.985 | .525 |
| Dominant | 4.713 | .462 | 4.892 | .521 |
| Combined | 4.907 | .399 | 4.872 | .544 |
| Energy | 4.589 | .471 | 4.749 | .542 |

The energy model reduces the absolute and RMS errors at both
positions. Treble has higher correlation at MP4. Using LS1 instead
of LS2 for the second plot increases the energy model error to
6.419 dB. The comparison tests spectral shape only.

## Reproduction

Use the BRAS source descriptions, the original Dodecahedron SOFA
files and the SVG plots from the public comparisons. Set the same
CUDA backends as in the [room protocol](solver-options.md). Keep
the raw arrays and input files outside the repository. Use a fresh
output folder. Repeat the first two commands for CR4 with its own
SOFA and SVG files. Only CR2 has the two transfer plots.

```bash
python -m benchmarks.bras.sources.driver_pressure CR2 cr2.svg "$OUT" "$CR2_SOFA" 1234 2234 3234
python -m benchmarks.bras.sources.room_driver_scores CR2 cr2.svg "$OUT/d2.csv" "$OUT"/CR2-*.json \
    --pressure "$OUT"
python -m benchmarks.bras.sources.driver_transfer "$OUT" mp4.svg mp5.svg "$OUT/transfer.csv"
```

The scorer checks each driver's parameters against its stored pressure
before mixing. The first series reproduced the same octave and third-octave
parameters across two independent runs for every driver and height.
The two room CSVs share a header in
`benchmarks/treble/data/room_driver_scores.csv`. To repeat an individual run
without storing waveforms, use `benchmarks/bras/sources/room_driver.py` with the room,
chart, output JSON, SOFA file, `--unit` and `--seed`.

For the repeat, use a separate folder. Give `driver_pressure.py`
the four new seeds in place of the first three and append
`--seeds 4234 5234 6234 7234` to both scoring commands. The repeat
scores are in `benchmarks/treble/data/room_driver_repeat.csv` and
`benchmarks/treble/data/driver_transfer_repeat.csv`.

</details>

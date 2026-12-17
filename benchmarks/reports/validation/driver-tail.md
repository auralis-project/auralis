# Matching the Eyring tail to traced energy

Matching levels during the fade improved all four errors in the two test rooms. Tracing
the full decay still gave the smallest errors.

<details class="report">
<summary>Full study and data</summary>

The [three-height study](driver-heights.md) found that the CR4 early
decay time (EDT) ranking changed with the measurement reference.
A check using only the two simulated fields showed a level difference
during the fade. At 1 kHz in CR4 the traced energy exceeded the
analytical prediction by about 1.15 dB. In CR2 the difference was
about −0.04 dB. These are ratios averaged over the ten pairs before
conversion to dB, for the middle source height. We test the same
level correction in both rooms.

## Method

Use `engine={"eyring_tail": True, "eyring_match": True}` for one
closed, well mixed room. Both options default to false. The
[analytical tail](../experiments/analytical-tail-for-eyring-materials.md)
sets the decay rate from the room and air losses. Matching changes
only its level.

For each pair and octave, sum the stochastic ray energies in the bins
whose centres fall in the existing fade interval, including its start
and excluding its end. Divide by the sum of the analytical energies
in those same bins. Multiply the analytical tail by this ratio before
applying the fade. The window starts after the direct arrival, with a
delay of 51.9 ms in CR2 and 174.8 ms in CR4. Its duration is 9.6 ms
and 39.5 ms respectively. The wave calculation, image sources,
traced arrivals before the fade and the late decay rate stay fixed.

The gain uses only simulated energies. The engine warns and retains
the original level for a nonzero tail with no usable overlap.
Sparse ray counts can make the estimate noisy. A local reflection
in the overlap can bias the entire late field.

## Mean room curves

We use the same seven seeds, three heights and power weights as in
the [source study](driver-heights.md). For each seed we combine the
driver energies before extracting parameters, average the ten pairs
in each third octave and take the mean absolute error across 17 bands.
The tables average these seven errors. EDT uses seconds, Ts
milliseconds and C50 dB. D50 is a fraction. The CR2 D50 plot has
conflicting labels and stays excluded.

The first reference uses the BRAS mean drawn in the public
[CR2](https://docs.treble.tech/validation/rooms/CR2) and
[CR4](https://docs.treble.tech/validation/rooms/CR4) plots.
The second uses our analysis of the original BRAS SOFA recordings.
Both use the same published Treble curve. The last column counts
individual seeds with a smaller error than Treble. The source
and receiver positions are the same in every run.

### Published BRAS mean

| Curve | Treble | Original | Matched | Wins |
|---|---:|---:|---:|---:|
| CR2 EDT | 0.1414 | 0.1326 | 0.1325 | 6/7 |
| CR2 Ts | 13.0065 | 8.7035 | 8.6670 | 7/7 |
| CR2 C50 | 0.8584 | 0.6828 | 0.6757 | 7/7 |
| CR4 EDT | 0.2200 | 0.2156 | 0.1254 | 7/7 |
| CR4 Ts | 16.7900 | 10.0461 | 10.9893 | 7/7 |
| CR4 C50 | 0.9952 | 0.7620 | 0.8482 | 7/7 |
| CR4 D50 | 0.0490 | 0.0364 | 0.0410 | 7/7 |

### Reanalysed SOFA mean

| Curve | Treble | Original | Matched | Wins |
|---|---:|---:|---:|---:|
| CR2 EDT | 0.1429 | 0.1333 | 0.1333 | 6/7 |
| CR2 Ts | 16.5971 | 9.0055 | 8.9577 | 7/7 |
| CR2 C50 | 0.7474 | 0.5056 | 0.5007 | 7/7 |
| CR4 EDT | 0.2228 | 0.2284 | 0.1345 | 7/7 |
| CR4 Ts | 20.7847 | 8.6515 | 8.5848 | 7/7 |
| CR4 C50 | 1.6115 | 0.6540 | 0.6459 | 7/7 |
| CR4 D50 | 0.0788 | 0.0285 | 0.0278 | 7/7 |

The CR4 EDT ranking now agrees for both references in every run.
Even when omitting any three consecutive bands, the smallest
advantage across seeds and references is 0.038 s. The coherent
pressure model gives the same ranking for EDT with mean errors of
0.1204 s against the chart and 0.1300 s against the SOFA mean.

The gain has a cost. On the chart, Ts, C50 and D50 in CR4 have
larger errors than with the original level. The matched model
still beats the published curve for all seven seeds on the full
band range. Dropping three adjacent bands can reverse that result
for C50 and D50.

For CR4 the average of the seven paired EDT root mean square errors
falls from 0.454 to 0.426 s. The corresponding Ts error rises from
27.43 to 28.06 ms. The published plots provide no paired Treble
errors. These comparisons cover room means and cannot establish
a ranking for individual listeners or for other rooms.

In CR2 the change in EDT error is below one millisecond. One
seed still favours Treble. The [CR2 transfer checks](driver-heights.md#cr2-transfer-functions)
also retain their ranking from 40 to 200 Hz. At LS1 to MP4 the
mean absolute error is 4.589 dB against 4.830 dB for Treble, but
correlation remains lower at 0.471 against 0.489. At LS2 to MP5
the errors are 4.749 and 4.951 dB, with correlations of 0.542 and
0.525. Reading the second plot as LS1 to MP5 gives 6.419 dB for
Auralis. The source label is ambiguous.

The [CR2 grid comparison](driver-grid.md) repeats the same source
and tail model at two wave resolutions. It checks both spectra and
room parameters from the same pressure responses.

## Initial material estimates

The main comparison uses published material tables and BRAS fitted
estimates. Those estimates already incorporate room measurements.
To check the effect with different inputs, we used the initial BRAS
materials in CR3 and CR4, with material inference disabled.
These runs use the standard single-source-height room protocol,
the manifest seed and no changes to the wave solver or image order.

Each cell gives the mean absolute error at ten source and receiver
pairs across the four octaves from 500 Hz to 4 kHz. Within a cell
the order is full tracing, original Eyring level and matched level.

| Room | T30 (s) | EDT (s) | Ts (ms) | C50 (dB) |
|---|---:|---:|---:|---:|
| CR3 | .201 / .237 / .227 | .172 / .320 / .211 | 13.22 / 17.49 / 14.13 | 1.261 / 1.508 / 1.351 |
| CR4 | .236 / .442 / .413 | .291 / .551 / .363 | 21.89 / 32.58 / 24.20 | 1.539 / 1.856 / 1.611 |

Matching reduces all four errors relative to the original analytical
tail in both rooms. Full tracing still gives the smallest errors in
this check. Neither the chart results nor these two cases justify
changing the default.

## Reproduction

Follow the [source study](driver-heights.md#reproduction) for input
files and CUDA settings. Use a fresh output folder outside the
repository. Run the following commands for CR2, then repeat for
CR4 with its own SVG and SOFA files.

```bash
seeds="1234 2234 3234 4234 5234 6234 7234"
python -m benchmarks.bras.sources.driver_pressure CR2 cr2.svg "$OUT" "$CR2_SOFA" $seeds --eyring-match
python -m benchmarks.bras.sources.room_driver_scores CR2 cr2.svg "$OUT/d2.csv" "$OUT"/CR2-*.json \
    --pressure "$OUT" --seeds $seeds --eyring-match
```

To reproduce the level check at the middle height, run
`python -m benchmarks.bras.sources.driver_tail CR2 --cuda` and repeat for CR4.
For the two CR2 transfer plots, use the same SVG files as in the
source study and run the following command.

```bash
python -m benchmarks.bras.sources.driver_transfer "$OUT" mp4.svg mp5.svg "$OUT/transfer.csv" --seeds $seeds
```

The two room CSVs share a header in `benchmarks/treble/data/driver_tail.csv`.
The scorer requires matching engine settings at all heights and
checks the stored pressures against the single-driver parameters.
The `energy_matched` rows with numeric seeds give the comparisons
above. The file also includes the other three source models, the mean
prediction across seeds and every leave-one-seed-out prediction.
The original levels use the numeric seed rows in
`benchmarks/treble/data/room_driver_scores.csv` and `benchmarks/treble/data/room_driver_repeat.csv`.

For the initial materials repeat this command for CR3 and CR4.
Remove `"eyring_match":true` and the preceding comma for the original
tail. Omit `--engine` and its argument for the full trace.
Use a separate output file each time.

```bash
python -m benchmarks.bras.rooms.room_protocol CR3 "$OUT/initial3.json" --initial --workers 5 \
    --engine '{"eyring_tail":true,"eyring_match":true}'
```

</details>

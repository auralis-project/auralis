# CR2 grid orientation and resolution

A grid that predicts the room average well can miss the response at one seat. None of
the tested grids beat Treble on both mean early decay time and the 1 Hz correlation at
MP4.

<details class="report">
<summary>Full study and data</summary>

The [matched tail study](driver-tail.md) reduced the mean errors on
the three published CR2 room parameters. For the LS1 to MP4 transfer
function the simulation still had a lower correlation than the
[published Treble simulation](https://docs.treble.tech/validation/rooms/CR2)
at integer frequencies. Here we score the same runs on the room
parameters and the transfer functions. We keep the three driver
heights, independent source powers, published positions, material
tables, 710 Hz transition, image sources and ray settings fixed.
Some BRAS material estimates already use measured decays. No room
measurement sets a grid option or a source weight.

## Six grid configurations

The number in a grid label is the points per wavelength at 1065 Hz,
one and a half times the transition frequency. The `base` grids use
the input axes. The `rot` grids use `fdtd_wall_frame`, which rotates
the geometry, sources and receivers together by 0.086° to align the
dominant walls to the axes. All six configurations use smoothed
directional apertures, the signed wall fit and the second-order wall
closure. The earlier [single-height comparison](solver-options.md)
used a fourth-order closure on its aligned grids.

The solver samples the air fraction inside each cell on a finer
grid. With the usual limit of 450 million subcells, the subdivision
factor is three per axis at nine points per wavelength and two at
eighteen. Both runs labelled `_x2` use a lower limit to force two
subdivisions at nine points per wavelength. Compare these with the
fine grids to keep the subdivision factor fixed. The same geometry
can give different effective boundaries on different grids.

## Relative transfer functions

We combine the driver energies with the [source power fractions](driver-heights.md)
and remove each spectrum's mean level from 40 to 200 Hz.
We compare against the two published measurement curves at 1 Hz
spacing. Each entry gives the mean absolute error in dB, RMS error
in dB and Pearson correlation, averaged over seven seeds. The last
column gives mean absolute error against the eight SOFA recordings
outside the two plots. Treble has no published spectra for those
positions.

| Grid | LS1 to MP4 | LS2 to MP5 | Other eight |
|---|---:|---:|---:|
| treble | 4.830 / 6.479 / 0.489 | 4.951 / 7.043 / 0.525 |  |
| base9 | 4.589 / 6.323 / 0.471 | 4.749 / 6.731 / 0.542 | 4.511 |
| rot9 | 4.455 / 6.019 / 0.518 | 4.688 / 6.507 / 0.562 | 4.483 |
| base9_x2 | 4.504 / 6.010 / 0.508 | 4.703 / 6.524 / 0.560 | 4.386 |
| rot9_x2 | 4.532 / 6.044 / 0.509 | 4.743 / 6.594 / 0.552 | 4.457 |
| base18 | 4.267 / 5.738 / 0.563 | 4.335 / 6.200 / 0.599 | 4.298 |
| rot18 | 4.273 / 5.744 / 0.563 | 4.288 / 6.131 / 0.606 | 4.285 |

With the finer wall-aligned grid, both published pairs improve
over Treble on all three measures for each of the seven seeds. Across the
eight other pairs, mean absolute error falls from 4.511 dB on
`base9` to 4.285 dB on `rot18`. At nine points per wavelength
switching from three subdivisions to two on the input axes alone
raises MP4 correlation from 0.471 to 0.508. The grid comparisons
therefore depend on how the solver represents the wall geometry.
Holding the subdivision factor at two, doubling the grid resolution
increases MP4 correlation by about 0.055 on both orientations.
The difference between orientations at eighteen points is below 0.001.
The wave grid grows from about 3.0 to 24.7 million air cells.

Across the ten recordings, `rot18` reduces the absolute error from
4.545 to 4.286 dB. Nine pairs improve. LS2 to MP1 gets worse by
0.264 dB. Even after leaving out any one pair the mean reduction
is at least 0.235 dB. These are comparisons between Auralis runs.

The MP5 label differs between the plot title and the article.
The two plotted measurements match the LS1 to MP4 and LS2 to MP5
recordings with correlations above 0.99. We follow the article for
the second simulation, as in the [transfer checks](solver-options.md).
This cannot verify which source Treble simulated. Using LS1 for MP5
would raise the `rot18` absolute error to 6.445 dB.

### Frequency sampling

The following table repeats the calculation at 0.25 Hz spacing.
The plotted curves are interpolated in log frequency. Zero padding
the simulated and recorded responses gives denser samples of the
same signals.

| Grid | LS1 to MP4 | LS2 to MP5 | Other eight |
|---|---:|---:|---:|
| treble | 4.905 / 6.445 / 0.487 | 4.939 / 7.044 / 0.538 |  |
| base9 | 4.597 / 6.080 / 0.496 | 4.626 / 6.507 / 0.563 | 4.496 |
| rot9 | 4.569 / 6.079 / 0.506 | 4.638 / 6.554 / 0.563 | 4.468 |
| base9_x2 | 4.557 / 6.094 / 0.496 | 4.637 / 6.512 / 0.563 | 4.373 |
| rot9_x2 | 4.589 / 6.115 / 0.497 | 4.690 / 6.591 / 0.552 | 4.428 |
| base18 | 4.356 / 5.790 / 0.555 | 4.276 / 6.069 / 0.612 | 4.274 |
| rot18 | 4.323 / 5.731 / 0.561 | 4.227 / 6.011 / 0.618 | 4.259 |

At MP4 the original `base9` changes rank for correlation. Its value
of 0.471 is below Treble at 1 Hz spacing, while 0.496 exceeds Treble
at 0.25 Hz. The `rot18` lead holds for both pairs, all three metrics
and both frequency spacings. The seven seeds share the same wave
calculation. They test variation in the stochastic part of the
responses, and give little variation far below the transition.

## Room means and spatial spread

We retain the [room protocol](driver-tail.md). For each seed
we calculate mean absolute error over 17 third octaves after averaging
ten positions, then average the seven errors. EDT uses seconds, Ts
milliseconds and C50 dB. The first three columns use the published
BRAS means. The last three use the original SOFA recordings.

| Grid | EDT | Ts | C50 | SOFA EDT | SOFA Ts | SOFA C50 |
|---|---:|---:|---:|---:|---:|---:|
| treble | 0.14142 | 13.00647 | 0.85841 | 0.14292 | 16.59709 | 0.74735 |
| base9 | 0.13255 | 8.66703 | 0.67569 | 0.13327 | 8.95773 | 0.50068 |
| rot9 | 0.14152 | 9.03191 | 0.68950 | 0.14254 | 9.44793 | 0.48686 |
| base9_x2 | 0.14405 | 9.36380 | 0.67221 | 0.14508 | 9.35104 | 0.49888 |
| rot9_x2 | 0.14193 | 9.22914 | 0.63816 | 0.14296 | 9.21177 | 0.46411 |
| base18 | 0.14531 | 9.36789 | 0.72803 | 0.14787 | 9.57913 | 0.53117 |
| rot18 | 0.14658 | 9.32763 | 0.74376 | 0.14914 | 9.59128 | 0.54789 |

For `rot18` both Ts and C50 have smaller errors than Treble in
all seven runs. Mean EDT favours Treble in all seven. Comparing
Auralis with its own `base9` results at individual positions gives a
different picture. The average paired RMS errors fall from 0.313 to
0.307 s for EDT, 21.15 to 20.96 ms for Ts and 2.535 to 2.501 dB for
C50. Treble has no published paired errors on these third octaves.

The room CSV includes the [spread checks](solver-options.md) with both
population and sample conventions. For example, taking the plotted
standard deviations as population values gives a C50 spread error
of 0.591 dB on `rot18` against 0.515 dB for Treble. Small errors on
the mean need not imply agreement on spatial variation.

## Repeat with seven more ray seeds

On the first seven seeds the EDT difference on `rot9` is about
0.1 ms in favour of Treble on the published chart. The ranking
reverses on the SOFA mean. We repeated the two nine-point grids
with the standard subdivision limit, changing only the ray seed.
The following table reports EDT errors in seconds. Wins count
individual seeds with smaller error than Treble. The range gives
the mean of thirteen errors after dropping each seed in turn.

| Grid | Reference | Treble | First seven | Next seven | All 14 | Wins | Omit one |
|---|---|---:|---:|---:|---:|---:|---:|
| base9 | chart | 0.14142 | 0.13255 | 0.13222 | 0.13238 | 13/14 | 0.13148 to 0.13311 |
| base9 | sofa | 0.14292 | 0.13327 | 0.13331 | 0.13329 | 13/14 | 0.13232 to 0.13392 |
| rot9 | chart | 0.14142 | 0.14152 | 0.14241 | 0.14197 | 7/14 | 0.14133 to 0.14262 |
| rot9 | sofa | 0.14292 | 0.14254 | 0.14369 | 0.14311 | 8/14 | 0.14240 to 0.14368 |

On `base9` both sets of seven runs favour Auralis for EDT. Dropping
one seed leaves the mean below Treble for both references. On
`rot9` Treble has a small lead over fourteen seeds, but dropping one
seed can reverse that ranking for either reference. The transfer
results are more stable. With `rot9` all fourteen runs beat Treble
on all three measures at both plotted pairs and both frequency
spacings. With `base9` all fourteen lose on MP4 correlation at 1 Hz.

No single configuration tested here gives a smaller mean EDT
error on the published chart and a higher MP4 correlation at 1 Hz
than Treble. The two comparisons use the same ten positions.
The additional seeds measure variation in the simulation. They
provide no new room measurements.

The [material resonance comparison](driver-resonance.md) repeats
the room and transfer checks with an additional wall filter section.
It uses the same aligned nine-point configuration in CR2 and CR4.

## Reproduction

Use the [matched tail inputs](driver-tail.md#reproduction), the two
transfer SVGs and the same CUDA calibration and synthesis settings.
Keep the output directory and all raw data outside the repository.
The loop processes one height at a time. Separate processes can
work on different heights with distinct devices.

```bash
export AURALIS_SYNTH_BACKEND=cuda AURALIS_CALIBRATION_BACKEND=cuda
seeds="1234 2234 3234 4234 5234 6234 7234"
for run in base9 rot9 base18 rot18 base9_x2 rot9_x2
do
    export AURALIS_SUBGRID_MAX=450
    case "$run" in
        *_x2) export AURALIS_SUBGRID_MAX=60 ;;
    esac
    for unit in low mid high
    do
        python -m benchmarks.bras.sources.driver_pressure CR2 cr2.svg "$OUT/$run" "$CR2_SOFA" $seeds \
            --eyring-match --grid "${run%_x2}" --unit "$unit" --cache-waves
    done
done
export AURALIS_SUBGRID_MAX=450
seeds="8234 9234 10234 11234 12234 13234 14234"
for grid in base9 rot9
do
    python -m benchmarks.bras.sources.driver_pressure CR2 cr2.svg "$OUT/repeat/$grid" "$CR2_SOFA" $seeds \
        --eyring-match --grid "$grid" --cache-waves
done
unset AURALIS_SUBGRID_MAX
python -m benchmarks.bras.sources.driver_grid "$OUT" cr2.svg "$CR2_SOFA" mp4.svg mp5.svg --repeat
```

For the first six cases alone, omit the second loop and `--repeat`.
The scorer accepts `--workers` to analyse several seeds in parallel.
The optional wave cache keeps a copy of each deterministic solution
in memory for one process. It compares all arguments to the wave
solver, including the scene and probe coordinates. The ray seed
does not enter this calculation. Rays and synthesis run again for
each seed. Repeating seeds 1234 and 2234 on `base9` gave identical
pressure samples, octave results and third-octave results to the
separate uncached runs for all three heights.

The scoring script checks the engine settings, seed and height
coverage, SOFA measurements and the parameters recomputed from
each stored pressure. It writes `driver_grid.csv` and
`driver_grid_transfer.csv`. The copies in `benchmarks/treble/data/` include
both measurement references. The `title` rows use the alternate
source label for the second transfer plot.

</details>

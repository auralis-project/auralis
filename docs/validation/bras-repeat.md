(repeating-the-bras-comparison-with-new-ray-seeds)=
# Repeating the BRAS tests

We repeated the 16 CR2 and CR4 comparisons with **56 new ray seeds**.
The other 34 results stayed fixed. The count against the published curves
held in both groups.

The counts below show how often Auralis was closer than Treble.

| Test | Plot | Recording |
| --- | ---: | ---: |
| Object spectra | 26/26 | 25/26 |
| Coupled rooms | 8/8 | 8/8 |
| Seminar room | 8/8 | 8/8 |
| Auditorium | 8/8 | 7/8 |
| **Total** | **50/50** | **48/50** |

The recording favours Treble on one CR4 comparison. One screen result is too close to call.
Several leads are smaller than the uncertainty in reading a plot.
These counts apply to the tested scenes and settings.


<details class="report">
<summary>Scoring rules, room errors and commands</summary>

## What counts as a comparison

Use the [original coverage rules](bras-comparison.md#coverage).
Count 26 reflection and scattering spectra, eight CR1 room means,
seven room means and seven spatial deviations in CR2 and CR4,
and two CR2 transfer functions. A spectrum needs a smaller
centred RMS error and a higher correlation. Each transfer also
needs a smaller mean absolute error. All three conditions must
hold at both 1 Hz and 0.25 Hz spacing from 40 to 200 Hz.
A count gives no weight to the magnitude of a lead.

The published reference is the measurement drawn on the same
plot as the Treble prediction. The second reference uses the BRAS
recordings. The two references are correlated. The RS5 comparison
at LS1 to MP1 remains a tie against the recording because a
one-column change reverses it. As before we use LS2 at MP5
in CR2, retain the conflicting title as a separate check, and
exclude the [ambiguous CR2 definition panel](bras-comparison.md#the-fourth-cr2-panel).

The new runs cover the 16 CR2 and CR4 comparisons. The other
34 use the same archived experiments. No single Auralis preset
produces the whole table. The frequencies and scoring windows
are those of the individual studies. These are exploratory
tests on familiar rooms. The repeat checks variation due to
ray sampling. It does not provide independent validation of
materials, geometry, recording conditions or the application
of the models to other rooms.

## Protocol fixed before the repeat

Use nine points per wavelength at 1.5 times the crossover
in each room. This gives a 35.84 mm cell in CR2 and a 71.86 mm
cell in CR4. Use the original origin, three geometry subdivisions
per axis, fourth order walls, the [CR2 source geometry](cr2-geometry.md)
and [separate seat backs with open gaps](cr4-tablets.md) in CR4.
Use a [causal three-driver source](driver-phase.md) in both rooms.
Keep the BRAS material inputs. Some of these already include
estimates from measured decays. No parameter was fitted to the
room curves for these tests.

The open model led on all 14 room curves in the first 56 seeds
against the plots. This motivated the repeat. Its plug flow
approximation has a [known grid dependence](cr4-slit.md).
Keep two continuous-backrest controls at 9 and 18 points in CR4.
The latter gives [common physical spacing](wave-spacing.md)
across rooms. Keep each prediction intact for both references
and all metrics.

For each seed take the mean absolute difference over 17 third
octaves, 100 Hz to 4 kHz. Compute each population deviation over
ten positions before taking the absolute difference. Then average
the per-seed errors. This estimates the error expected from one
stochastic run. An average over seeds at each seat answers a
different question.

The original seeds run from 1234 to 56234 in steps of 1000.
Continue with the next 56 values from 57234 to 112234.
Independently replay 1234 and require exact equality of the
three original driver pressure arrays for all ten positions
in each room. Count the replay only once. Each series shares
a deterministic wave field. The [pressure difference check](room-offsets.md)
verifies the wave changes at two seeds.

## Results

The entries count smaller average errors. The last column uses
the same Auralis and Treble predictions as the plot columns.

| Comparisons | Plot, first 56 | Plot, next 56 | Plot, all 112 | SOFA, all 112 |
|---|---:|---:|---:|---:|
| RS spectra, fixed | 26/26 | 26/26 | 26/26 | 25/26 and a tie |
| CR1 means, fixed | 8/8 | 8/8 | 8/8 | 8/8 |
| CR2 transfer functions | 2/2 | 2/2 | 2/2 | 2/2 |
| CR2 means and spreads | 6/6 | 6/6 | 6/6 | 6/6 |
| CR4 means and spreads | 8/8 | 8/8 | 8/8 | 7/8 |
| **Total** | **50/50** | **50/50** | **50/50** | **48/50 and a tie** |

Both transfer functions pass all checks in all 112 runs.
Across both frequency steps, positions and references the
smallest pooled improvements are 0.253 dB in absolute error,
0.245 dB in RMS error and 0.00314 in correlation.

### Room errors

Lower values are better. These are averages over all 112 seeds
and 17 bands. EDT and Ts are in milliseconds. C50 is in dB
and D50 is a fraction.

| Room and quantity | Auralis plot | Treble plot | Auralis SOFA | Treble SOFA |
|---|---:|---:|---:|---:|
| CR2 EDT mean | 134.68 | 141.42 | 137.13 | 142.92 |
| CR2 Ts mean | 6.229 | 13.006 | 8.701 | 16.597 |
| CR2 C50 mean | 0.753 | 0.858 | 0.552 | 0.747 |
| CR2 EDT spread | 51.54 | 52.03 | 48.61 | 51.87 |
| CR2 Ts spread | 3.677 | 3.742 | 3.387 | 3.930 |
| CR2 C50 spread | 0.471 | 0.515 | 0.451 | 0.488 |
| CR4 EDT mean | 144.65 | 220.01 | 142.09 | 222.78 |
| CR4 Ts mean | 8.928 | 16.790 | 8.970 | 20.785 |
| CR4 C50 mean | 0.899 | 0.995 | 0.544 | 1.612 |
| CR4 D50 mean | 0.04312 | 0.04900 | 0.02379 | 0.07877 |
| CR4 EDT spread | 64.64 | 66.19 | 57.14 | 58.34 |
| CR4 Ts spread | 5.564 | 5.740 | 5.919 | 5.484 |
| CR4 C50 spread | 0.65362 | 0.67188 | 0.55846 | 0.66600 |
| CR4 D50 spread | 0.029841 | 0.030218 | 0.024943 | 0.027882 |

The remaining SOFA deficit is **0.435 ms** in CR4 Ts spread.
The continuous backs at common spacing retain all eight SOFA
leads in CR4 in each series of 56. They lose both plotted
clarity spreads in each series. Switching models between
references would hide this trade-off.

### How stable are the leads?

- The four consecutive groups of 28 give 14, 13, 14 and 14
  plot leads on the room curves. The second group loses CR4
  D50 spread by 0.000063. Only **8 of 112** individual runs
  lead on all fourteen plot curves. The corresponding SOFA
  count is 12.
- Dropping any one of the eight blocks of 14 seeds from the
  full series retains all fourteen plotted leads. The smallest
  remaining CR2 EDT spread advantage is 0.26 ms. For CR4 D50
  spread the minimum is 0.00020.
- The full CR2 EDT spread advantage is 0.49 ms with a ray
  standard error of 0.33 ms. The CR4 D50 spread advantage is
  0.00038 with a standard error of 0.00024. These standard errors
  measure variation across ray seeds only.
- Ten of fourteen plotted leads clear the [rounding bounds](wave-spacing.md#reading-uncertainty).
  Only four survive every single band omission. The primary score
  includes every band. Using sample deviations in place of the
  [population convention](plot-deviations.md) gives ten plot
  leads across the fourteen room curves.
- Averaging the predictions at each position before scoring
  gives 11 of 14 leads against each reference. For this
  ensemble, all three plotted CR2 spread leads disappear.

The seat geometry also matters. The [thin slit calculation](cr4-slit.md)
leads on only three of eight plotted CR4 curves. Agreement with
the 50 published comparisons depends on the specified seat
model. It does not resolve the actual geometry of the gaps.

## Reproduction

Follow the [wave spacing](wave-spacing.md#reproduction) and
[seat panel](cr4-tablets.md#reproduction) instructions. Keep
the original pressure folders for all 56 seeds. Set
`VALIDATION` to an empty folder outside the repository.
The 450 million subcell limit here reproduces the original
pressure records. The verified pressure differences then
supply the third subdivision and the modified wall and
backrest conditions. Use the same CUDA calibration and
synthesis backends for both captures.

```bash
export AURALIS_SYNTH_BACKEND=cuda AURALIS_CALIBRATION_BACKEND=cuda
export AURALIS_SUBGRID_MAX=450
mkdir -p "$VALIDATION"
seeds="1234 $(seq 57234 1000 112234)"
for unit in low mid high
do
    python -m benchmarks.bras.sources.driver_pressure CR2 cr2.svg "$VALIDATION/check2" "$CR2_SOFA" \
        $seeds --eyring-match --grid rot9 --unit "$unit" --cache-waves \
        --resonance --cr2-mesh "$MESH/source.obj"
    python -m benchmarks.bras.sources.driver_pressure CR4 cr4.svg "$VALIDATION/check4" "$CR4_SOFA" \
        $seeds --eyring-match --grid rot9 --unit "$unit" --cache-waves \
        --resonance --seat-rows raised
done
python -m benchmarks.treble.bras_repeat "$MESH" "$ROWS" "$CROSS" "$REPEAT" "$VALIDATION" \
    "$WALLS" "$FINE/fourth" "$PANELS" "$COMMON" cr2.svg cr4.svg \
    "$CR2_SOFA" "$CR4_SOFA" mp4.svg mp5.svg "$VALIDATION" --workers 4
```

The `bras_repeat` CSV files archive the new per-seed errors,
band averages and spectra. The limits file covers both series.
The following commands use the archived tables and the Python
standard library. Supply an optional folder containing the
same set of tables to check another export.

```bash
python -m benchmarks.treble.bras_coverage
python -m benchmarks.treble.bras_coverage --ddof 1
```

</details>

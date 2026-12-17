# Rows of seats in the CR4 wave model

With raised seat backs, the average of 14 runs gave smaller errors than Treble for all
four room means and all four measures of variation. The result depends on how the runs
are combined.

<details class="report">
<summary>Full study and data</summary>

With raised row backs in the wave model, the parameters averaged
at each position over fourteen runs give smaller errors than
Treble on all four published room means and all four published
spatial deviations. The result depends on the geometry, averaging
order and frequency range. The original engine defaults and the
[common room comparison](bras-comparison.md) are unchanged.

These are mean absolute errors over 17 bands against the published
measurement. The spread columns use population standard deviations.
EDT uses seconds, Ts milliseconds and C50 dB. D50 is a fraction.

| Metric | Mean Auralis | Mean Treble | Spread Auralis | Spread Treble |
|---|---:|---:|---:|---:|
| EDT | 0.13283 | 0.22001 | 0.06002 | 0.06619 |
| Ts | 8.930 | 16.790 | 5.380 | 5.740 |
| C50 | 0.858 | 0.995 | 0.643 | 0.672 |
| D50 | 0.04190 | 0.04900 | 0.02959 | 0.03022 |

The [CR4 comparison](bras-comparison.md) shows a larger spread in
early decay time (EDT) and centre time (Ts) than the measurements
in several low bands. In the 100 Hz band the original model gives
42.8 ms for the standard deviation of Ts over ten source and receiver
pairs. The [Treble plot](https://docs.treble.tech/validation/rooms/CR4)
gives 14.0 ms for the measurement and 33.3 ms for the simulation.
Our analysis of the BRAS recordings gives 18.2 ms.

The BRAS room mesh represents the seating by an absorbing surface.
The [BRAS scene description](https://doi.org/10.14279/depositonce-6726.3)
also provides the number of seats in each row. This experiment asks
how much the missing geometry can change the spatial variation. We
keep all material coefficients, driver heights, receiver coordinates,
ray settings and the 355 Hz crossover from the [three-driver
experiment](driver-resonance.md). The source is independent of the
room measurements. Some of the original BRAS material estimates
already include a fit to measured decay.

## Geometry and assumptions

We use the main floor only. The balcony remains as in the original
model. Each side of the main aisle has 22 rows. The counts in
`CR4_ModelSimplifications.pdf` give 430 main-floor seats per side.
The last row has two blocks of six between pillars.

1. Intersect the seating surface with vertical planes parallel to
   the front edge of each half. The projected depth of the patch
   divided by 22 gives a pitch of 0.842 m. Put each plane at the
   centre of its strip.
2. Divide the horizontal length of the front edge by the 17 seats
   in the first row. Allow this width of 0.525 m per seat in every
   row. Centre the runs on the intersections. Keep the two separate
   blocks at the back. This gives 46 runs and 451.6 m of frontage.
3. Add a thin rigid sheet per run. Use the 0.500 m characteristic
   depth in `mat_CR4.txt` as a length scale. The **raised** case
   spans 0.5 to 1 m above the local surface. The **floor** control
   spans 0 to 0.5 m. The **patch** case keeps the original mesh.

These heights are assumptions. The depth is not a measured backrest
height. Neither approximation resolves the gaps between chairs,
desktops or the thickness of the panels. The panels keep more than
0.24 m vertical clearance from all direct paths for all three driver
heights. The original seating patch still carries the full absorption.
The added 225.8 m² of one-sided surface has zero assigned absorption.
The change can still alter which surfaces the sound reaches.

Only the wave calculation sees the added geometry. The image sources,
rays and analytical tail use the original room. The variants share
the same dominant wall axes to within 0.00001°. The wave grid spacing
is about 72 mm. The geometry subdivision uses factor two and reports
the same subgrid limit as the original calculation. A thin sheet
occupies grid cells, so the geometry has numerical thickness.
The high bands can change near the crossover where the solvers blend.

## Spread across the ten positions

Take the population standard deviation of each third octave over
ten pairs. Compare this with the measured standard deviation and
average the absolute errors over 17 bands. Then average those errors
over fourteen seeds. Smaller is better. EDT uses seconds, Ts uses
milliseconds, C50 uses dB and D50 is a fraction.

### Published measurement curves

| Metric | Treble | Patch | Raised | Floor |
| --- | ---: | ---: | ---: | ---: |
| EDT | 0.0662 | 0.0822 | 0.0609 | 0.0622 |
| Ts | 5.740 | 7.237 | 6.031 | 8.054 |
| C50 | 0.672 | 0.539 | 0.639 | 0.694 |
| D50 | 0.0302 | 0.0261 | 0.0291 | 0.0309 |

### Reanalysis of the SOFA recordings

| Metric | Treble | Patch | Raised | Floor |
| --- | ---: | ---: | ---: | ---: |
| EDT | 0.0583 | 0.0707 | 0.0564 | 0.0570 |
| Ts | 5.484 | 6.842 | 5.579 | 6.279 |
| C50 | 0.666 | 0.509 | 0.619 | 0.611 |
| D50 | 0.0279 | 0.0227 | 0.0259 | 0.0279 |

With the raised rows, three of the four errors are smaller than
Treble's against either reference. Ts still favours Treble. Below
355 Hz the raised model reduces the plotted EDT spread error
from 0.1294 to 0.0725 s and the Ts spread error from 12.009 to
8.404 ms. Above 355 Hz Treble retains a smaller error for both.
The original patch gives the lowest C50 and D50 spread errors
of the three Auralis geometries against the plot.

In individual runs, the raised model improves the plotted spread
over Treble in ten of fourteen runs for EDT, four for Ts, ten
for C50 and eight for D50. If the plot shows sample deviations,
rescale both dashed curves by $\sqrt{9/10}$ for comparison with
population values. Under that interpretation Treble also leads
on EDT when averaging the errors.

### The 100 Hz band

The entries here are standard deviations, before scoring. The first
two columns show two analyses of the same BRAS measurements.

| Metric | Plot | SOFA | Treble | Patch | Raised | Floor |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| EDT | 0.3358 | 0.3981 | 0.5235 | 0.6972 | 0.4061 | 0.3858 |
| Ts | 14.041 | 18.245 | 33.270 | 42.773 | 18.602 | 32.689 |
| C50 | 1.249 | 1.570 | 2.049 | 2.633 | 2.287 | 2.888 |
| D50 | 0.0706 | 0.0847 | 0.1116 | 0.1306 | 0.1159 | 0.1389 |

The gap under the rows matters. Moving the same panels to the
floor removes most of the reduction in Ts spread at 100 Hz.
The improvement does not extend to every low band. At 160 Hz
the raised model increases the spread error over the patch by
0.142 s for EDT and 4.24 ms for Ts.

## Averaging the predictions at each position

Here we first average the predicted parameter at each position and
frequency, then compute the spatial deviation. The two groups
contain seven seeds each. The other Auralis columns use all fourteen.
They share a wave solution within each geometry. These groups test
variation in ray tracing and synthesis on the same positions.

| Metric | Treble | Patch | Raised 1 | Raised 2 | Raised | Floor |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Plot EDT | 0.0662 | 0.0787 | 0.0563 | 0.0527 | 0.0600 | 0.0622 |
| Plot Ts | 5.740 | 6.392 | 5.642 | 5.201 | 5.380 | 7.406 |
| Plot C50 | 0.672 | 0.531 | 0.669 | 0.609 | 0.643 | 0.697 |
| Plot D50 | 0.0302 | 0.0262 | 0.0308 | 0.0291 | 0.0296 | 0.0314 |
| SOFA EDT | 0.0583 | 0.0763 | 0.0623 | 0.0581 | 0.0660 | 0.0659 |
| SOFA Ts | 5.484 | 5.884 | 5.119 | 4.692 | 4.872 | 5.565 |
| SOFA C50 | 0.666 | 0.500 | 0.645 | 0.592 | 0.623 | 0.616 |
| SOFA D50 | 0.0279 | 0.0221 | 0.0272 | 0.0248 | 0.0257 | 0.0277 |

The raised model improves on all four plotted deviations with
fourteen seeds. Against SOFA, Treble retains the lower EDT error.
The first seven seeds alone trail Treble on plotted D50. The
repeat series improves on all four with both references.

### Sensitivity to one seed or one band

Drop each seed in turn from the raised model and recompute the
averages at each position. The range over these fourteen omissions
stays below the plotted Treble error for every metric under the
population convention.

| Metric | Treble | All 14 | Lowest error | Highest error |
|---|---:|---:|---:|---:|
| EDT | 0.06619 | 0.06002 | 0.05826 | 0.06102 |
| Ts | 5.740 | 5.380 | 5.287 | 5.492 |
| C50 | 0.67188 | 0.64252 | 0.62939 | 0.65305 |
| D50 | 0.03022 | 0.02959 | 0.02895 | 0.03009 |

With the sample convention the Ts errors for all fourteen runs
combined are 5.443 ms for Auralis and 5.445 ms for Treble. Only
six of the fourteen omissions preserve the advantage.

The ranking is more sensitive to frequency coverage. With the
population convention, omit each of the 17 bands in turn from
the score on the averaged predictions. The lead survives 14
omissions for EDT, 16 for Ts, 16 for C50 and 13 for D50. Dropping
100 Hz reverses both time comparisons. The full-band results do
not establish an advantage at every frequency or position.

## Room means and errors at individual positions

For each seed take the mean across the ten positions, then the
absolute difference from the published BRAS mean. Average the errors
across bands and seeds.

| Metric | Treble | Patch | Raised | Floor |
| --- | ---: | ---: | ---: | ---: |
| EDT | 0.2200 | 0.1228 | 0.1415 | 0.1606 |
| Ts | 16.790 | 10.320 | 9.308 | 11.324 |
| C50 | 0.995 | 0.835 | 0.872 | 0.966 |
| D50 | 0.0490 | 0.0406 | 0.0432 | 0.0458 |

The following table compares the simulations with individual SOFA
recordings. Each entry is the mean over seeds of the RMS error
across positions and bands. The publication lacks the individual
Treble predictions needed for this comparison.

| Metric | Patch | Raised | Floor |
| --- | ---: | ---: | ---: |
| EDT | 0.4243 | 0.3966 | 0.4495 |
| Ts | 28.017 | 27.640 | 29.822 |
| C50 | 2.742 | 2.726 | 2.860 |
| D50 | 0.1231 | 0.1224 | 0.1270 |

The four room mean errors stay below Treble's for all three
layouts after averaging the errors. With raised rows, every seed
improves the plotted EDT and Ts means. Thirteen seeds improve C50
and thirteen improve D50. The raised model also reduces all four
paired errors compared with the patch. The floor control increases
all four. The effects of the unknown backrest dimensions and the
missing balcony geometry remain open.

## Reproduction

Use the [resonance run](driver-resonance.md#reproduction) for
`OUT/4rot9`, the CUDA settings, `cr4.svg` and `CR4_SOFA`.
The original OBJ provides the seating footprint. The script does
not need the PDF or any photograph at runtime. Use a fresh
directory outside the repository for `ROWS`.

```bash
seeds="1234 2234 3234 4234 5234 6234 7234 8234 9234 10234 11234 12234 13234 14234"
for layout in raised floor
do
    for unit in low mid high
    do
        python -m benchmarks.bras.sources.driver_pressure CR4 cr4.svg "$ROWS/$layout" "$CR4_SOFA" $seeds \
            --eyring-match --grid rot9 --unit "$unit" --cache-waves --resonance \
            --seat-rows "$layout"
    done
done
python -m benchmarks.bras.seating.cr4_row_scores "$OUT/4rot9" "$ROWS" cr4.svg "$CR4_SOFA" --workers 4
```

Compare the two files written under `ROWS` with `benchmarks/treble/data/`.

- `cr4_rows.csv` contains both measurement references, both
  conventions for the chart standard deviations, individual seeds
  and the averages by position. The `omit-` rows drop the seed
  in their label. The band column distinguishes all
  17 bands, the six below 355 Hz and the eleven above it.
- `cr4_rows_bands.csv` gives the population deviations, means and
  errors at each frequency. The error columns average individual
  seed errors. Taking differences between averaged columns can give
  a smaller value when errors have opposite signs.

</details>

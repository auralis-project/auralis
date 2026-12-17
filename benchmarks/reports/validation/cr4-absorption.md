# Absorption on the CR4 seat backs

Moving some absorption from the seats to the raised backs improved the mean decay time.
It also made the variation in clarity between seats harder to predict.

<details class="report">
<summary>Full study and data</summary>

Moving some of the seating absorption to the raised backs
improves mean decay time but increases the plotted C50 spread
error. It also loses the EDT spread lead against the recordings.
The rigid backs remain the control for the [overall room
comparison](bras-comparison.md).

## Holding the absorption area fixed

The [raised rows](cr4-rows.md) represent seats on the main
floor by thin vertical sheets. In that study the sheets are
rigid and the absorption stays on the sloping patch below them.
Here we distribute the same equivalent absorption area over all
exposed surfaces of that assembly. The rule uses the surface
areas alone. We leave the balcony unchanged.

The row counts in `CR4_ModelSimplifications.pdf` give 860
main floor seats, 52 on the sides of the balcony, 192 in the
outer sections at the back and 68 in the centre. This totals
1172, whereas `mat_CR4.txt` states 1192. The difference is
unresolved. We keep the 860 main floor seats from the row
counts and use the mesh footprint of the balcony as supplied.

The main floor patch has area $F=396.318$ m². The backs have
area $B=225.792$ m² on one side. Each back has air on both
sides. For a tabulated absorption coefficient $\alpha$ set

$$
\alpha_{\mathrm{shared}}=\frac{F}{F+2B}\alpha=0.46741\alpha.
$$

This conserves the sum of area times absorption at every
tabulated frequency. The BRAS description gives a combined
seating coefficient. It does not supply independent coefficients
for the floor under a seat and the two faces of a back.
Equal absorption per unit area is a modelling assumption.

Only the wave solver sees this change. The geometry, image
sources, rays, analytical tail, source and receiver positions
stay fixed. The wave solver uses the [same resonant wall
fit](driver-resonance.md) in both cases. Some input coefficients
already include BRAS estimates from measured decays. No room
measurement enters the redistribution or the wall fit.

### Discrete filters

For each case, evaluate the diffuse absorption of its wall
filter and multiply by the corresponding exposed area.
The values below are equivalent absorption areas in m² at the
six nominal third octaves below the 355 Hz crossover.
The table column interpolates the published octave data
linearly in frequency, as in the wall fit. Grid labels give
points per wavelength at 532.5 Hz.

| Hz | Table | Rigid 9 | Shared 9 | Rigid 18 | Shared 18 |
|---|---:|---:|---:|---:|---:|
| 100 | 46.86 | 45.36 | 45.57 | 44.94 | 45.17 |
| 125 | 35.67 | 42.73 | 42.98 | 42.69 | 42.93 |
| 160 | 52.31 | 50.74 | 50.68 | 51.19 | 51.10 |
| 200 | 71.34 | 70.72 | 70.66 | 70.93 | 70.86 |
| 250 | 95.12 | 92.91 | 93.59 | 92.57 | 93.22 |
| 315 | 100.27 | 100.18 | 100.45 | 100.28 | 100.55 |

The largest difference between the two layouts on either grid
is 0.74% or less relative to the rigid case. Their common
error against the table can be much larger, especially at
125 Hz. The calculation uses geometric areas. It does not
account for how much energy strikes each surface, shading
between rows, or the grid approximation to thin sheets.

## Comparisons

Use the [common wave spacing](wave-spacing.md) as the primary
comparison. This gives 18 points in CR4 and nine in CR2. A
second CR4 run uses nine points as a resolution check. Use
three subdivisions per axis, the original grid anchor and
fourth order walls throughout. The coarser grid reports more
than 64 small air pockets, leaving some closed. Both layouts
use the same geometry on each grid.

Compare both layouts using the original source interpolation
and, separately, [interpolated driver coherence](driver-coherence.md).
The same 56 seeds are used in each case. We average per-run
mean absolute errors over 17 bands. The spatial deviations
use the population convention over the same ten positions.
The plot and recording scores share the published Treble
prediction. Only their measurement reference changes.

### Main grid

All four means and two spreads improve on Treble against the
plots with either seating model. The gain column shows
the change in error from rigid to shared, expressed as a gain
so that a positive number indicates improvement. The final
column gives the standard error of this change over seeds.
Use the original source interpolation.

| Plot error | Treble | Rigid | Shared | Gain | Standard error |
|---|---:|---:|---:|---:|---:|
| EDT mean (ms) | 220.01 | 118.16 | 112.20 | 5.96 | 0.09 |
| Ts mean (ms) | 16.790 | 10.481 | 9.807 | 0.674 | 0.003 |
| C50 mean (dB) | 0.995 | 0.811 | 0.831 | -0.0193 | 0.0002 |
| D50 mean | 0.04900 | 0.03727 | 0.03790 | -0.000628 | 0.000009 |
| EDT spread (ms) | 66.19 | 59.21 | 63.35 | -4.14 | 0.13 |
| Ts spread (ms) | 5.740 | 5.100 | 4.949 | 0.152 | 0.003 |
| C50 spread (dB) | 0.672 | 0.738 | 0.749 | -0.0113 | 0.0002 |
| D50 spread | 0.03022 | 0.03151 | 0.03141 | 0.000100 | 0.000009 |

C50 spread increases from 4.002 to 4.063 dB at 200 Hz.
At 250 Hz it increases from 3.501 to 3.598 dB. Both moves
increase the error. Across the six bands below 355 Hz the mean
absolute error rises from 1.076 to 1.108 dB. Over the other
eleven bands the change is less than 0.001 dB.

The plotted C50 spread deficit exceeds the [rounding
bound](plot-deviations.md#effect-of-rounding-on-the-comparison)
of 0.015 dB for both layouts. The much smaller D50 deficit is
within the corresponding bound of 0.015. A small standard
error over ray seeds cannot resolve that uncertainty.

Against SOFA the EDT spread error rises from 56.78 to
60.72 ms, crossing Treble's 58.34 ms. The C50 spread lead
falls from 0.01537 to 0.00417 dB. In the second group of
28 seeds alone, shared absorption trails by 0.00872 dB.
These losses occur even though all four mean errors against
SOFA decrease.

### Resolution and source checks

Each count below covers the eight CR4 curves over all 56 runs.

| Points | Source | Rigid plot | Shared plot | Rigid SOFA | Shared SOFA |
|---|---|---:|---:|---:|---:|
| 9 | Linear | 7 | 6 | 7 | 6 |
| 9 | Coherence | 6 | 6 | 7 | 6 |
| 18 | Linear | 6 | 6 | 8 | 7 |
| 18 | Coherence | 6 | 6 | 8 | 7 |

With nine points, sharing absorption increases the plotted
Ts spread error from 5.677 to 5.961 ms for the original
source. This reverses the direction of its effect on the
finer grid. Both nine point layouts improve on Treble for
plotted C50 and D50 spread but trail on EDT spread.

At 18 points the combined change gives a plotted C50 spread
error of 0.752 dB and a D50 spread error of 0.03079. Neither
closes the gap. Jointly with CR2 this gives 12 of 14 leads
against the plots and 13 against SOFA. The rigid control has
12 and 14 respectively. No combination across resolutions
enters those counts.

### Errors at individual positions

The SOFA recordings allow a comparison at each source and
receiver pair. The published Treble curves give only the mean
and spread, so this check compares Auralis with the recordings
directly.

For a band and seed, let $x$ and $y$ be the predicted and
measured values at the ten positions. Let $s_x,s_y$ be their
population deviations. Compute the Pearson correlation within
each band and seed, then weight it by $s_x s_y$. This measures
whether spatial changes agree after removing the room means.
It gives more weight to bands with larger variation in both
the predictions and the recordings. A band with no variation
contributes zero weight.

The archived position bounds $L$ and $U$ use the same mean bias
and the squared difference or sum of the two deviations.
Let $E$ be the paired RMS error. Average the squares of all
three over seeds. Expanding the squared differences gives
the weighted correlation

$$
r=\frac{\langle U^2+L^2-2E^2\rangle}
         {\langle U^2-L^2\rangle}.
$$

This calculation needs no estimate of the missing Treble
positions. The RMS columns below average $E$ over seeds.

Use the original interpolation at 18 points per wavelength.

| Metric | Rigid RMS | Shared RMS | Rigid correlation | Shared correlation |
|---|---:|---:|---:|---:|
| EDT (s) | 0.3891 | 0.3929 | 0.141 | 0.125 |
| Ts (ms) | 24.702 | 24.679 | 0.468 | 0.467 |
| C50 (dB) | 2.733 | 2.743 | 0.401 | 0.399 |
| D50 | 0.12433 | 0.12427 | 0.420 | 0.418 |

The correlations decrease slightly in every case. The EDT
correlation is low even for the rigid control that leads on
all eight aggregate errors against SOFA. Agreement in room
mean and spread gives limited information about the pattern
across individual source and receiver pairs.

## Reproduction

Start from the [common spacing study](wave-spacing.md#reproduction).
Keep the GPU settings and set `SEATS` to an empty folder outside
the repository. The large grid has 182.3 million air cells.
The 10000 limit below is in millions of geometry subcells.

```bash
for ppw in 9 18
do
    mkdir -p "$SEATS/$ppw"
    for unit in low mid high
    do
        AURALIS_SUBGRID_MAX=10000 python -m benchmarks.bras.seating.cr4_absorption cr4.svg "$CR4_SOFA" \
            "$ROWS" "$CROSS" "$SEATS/$ppw" "$unit" "$ppw" \
            > "$SEATS/$ppw/CR4-000-$unit.log" 2>&1
    done
done
python -m benchmarks.bras.seating.cr4_absorption_scores "$ROWS" "$CROSS" "$REPEAT" "$FINE/fourth" \
    "$COMMON" "$SEATS" cr4.svg "$CR4_SOFA" "$SEATS" --workers 4
python -m benchmarks.bras.seating.seating_summary
```

The first two steps regenerate the three `cr4_absorption` tables.
The last command reads the archived tables from `benchmarks/treble/data/`
using the Python standard library. To check a fresh run, give it
a directory containing the new tables and the `wave_spacing` and
`driver_coherence` tables from the two source comparisons.
Add `--ddof 1` for the alternative sample deviation convention.

In the summary a positive margin means smaller error than
Treble. A positive change means smaller error with shared
absorption. To get its standard error take the sample deviation
of the 56 paired differences divided by the square root of 56.
This only describes the variation with ray seed. The source,
wave field for each layout and measured responses stay fixed.

To check the material calculations without a room simulation,
run the following from the repository root.

```bash
python - <<'PY'
import numpy as np
from auralis.engine.project import build_scene
from benchmarks.bras.seating.cr4_absorption import filter_areas
from benchmarks.bras.rooms.room_curves import FREQ, chart_inputs

base, manifest, _ = chart_inputs("CR4")
scene = build_scene(manifest, str(base))
for ppw in (9, 18):
    print(filter_areas(scene, ppw, np.array(FREQ[:6])).T)
PY
```

</details>

# Gaps between seat backs in CR4

Modelling each backrest and the gaps between seats improved all eight published CR4
curves over the original 56 seeds. In the second group of 28 seeds it improved seven.

<details class="report">
<summary>Full study and data</summary>

With a separate backrest for each seat and flow through the gaps,
the nine-point wave grid leads on all eight published CR4 curves
over the original 56 ray seeds. It leads on seven in the second
group of 28. Against the BRAS recordings it leads on seven over
56 seeds. The [independent repeat](bras-repeat.md) keeps the
same settings for new seeds.

## What the wave grid sees

The [raised rows](cr4-rows.md) use 46 continuous rigid sheets
on the main floor. The BRAS panorama `CR4_Overview1.jpg` shows
separate backs and folded writing tablets. In a foreground row
a gap spans roughly 40 to 45 pixels for a pitch of about 480 to
520 pixels. With the 525 mm pitch from the room description,
we assume a 45 mm gap. This is a scale estimate from a perspective
view. The photograph gives no calibrated dimensions.

- **Slots** splits each run into its original seat count. Take half
  a gap off each end of each seat. Keep 860 rigid backs from
  0.5 to 1 m above the local seating patch, about 480 mm wide.
  These sheets have 206.44 m² of one-sided area.
- **Folded** adds a second vertical sheet 125 mm behind each back,
  on the side facing away from the stage. It spans 0.75 to 1 m
  above the patch. We use a quarter of the original 500 mm depth
  for the separation and half for the height. These are assumptions.
  The total one-sided area is 309.66 m².

All direct paths clear the panels by more than 240 mm vertically.
The balcony stays unchanged. All seating absorption remains on
the original patch. The ray, image and tail calculations retain
the original room. The source, bounds, crossover, fourth order
wall closure and three geometry subdivisions follow the
[wave spacing study](wave-spacing.md).

A gap drawn in the mesh can disappear from the wave grid. We
voxelise just the panels using the same wall rotation, spacing and
origin. At the nearest grid level to the middle of the backs,
count horizontal air-to-air edges crossing each internal gap.
There are 814 such gaps, excluding the ends of runs. **None**
has a direct crossing on either grid. This check says nothing
about paths around the upper and lower edges.

We also sample horizontal lines across the middle of the folded
tablets. The table counts seats by the number of air nodes
between the back and the tablet on each line.

| Points | Cell width | No air | One node | Two nodes |
|---|---:|---:|---:|---:|
| 9 | 71.86 mm | 854 | 6 | 0 |
| 18 | 35.93 mm | 0 | 221 | 639 |

## Flow and its control

On the coarse grid we test transmission through the backs alone.
Both sheets could connect the same pair of air cells on that
grid. On the fine grid we test the folded geometry with both
layers. This changes two things at once across the grids, so use
the controls **within** each grid to isolate the effect of flow.

For each internal opening integrate the overlap with grid faces
in the vertical plane. Correct for the horizontal angle of the
row, neglecting the small change in elevation across the gap.
Find the nearest air cells on each side along the grid x axis.
For opening area $A$, distance $L$ between cell centres and
spacing $h$, add a symmetric pressure link of weight $A/(Lh)$
in units of an ordinary face. This approximates a uniform plug
of air. It neglects edge flow, losses in the slit, the compliance
of the panels and the true sheet thickness. The numerical length
depends on the grid. A [separate static check](cr4-slit.md)
quantifies this effect.

| Grid | Nominal gap area | Links at 2h | Links at 3h | Terminals | Peak weight |
|---|---:|---:|---:|---:|---:|
| 9 | 18.315 m² | 3,124 | 7,474 | 21,196 | 0.3131 |
| 18 | 27.4725 m² | 15,346 | 26,447 | 81,713 | 0.5939 |

The fine grid already contains air at four small pieces near
the ends of the apertures. The code reports and skips them,
about 0.00022 m². The coarse room still reports the limit on
64 small air pockets, as in the original coarse calculation.
The new links are separate from that pocket search.

Adding a link also changes its two terminals to the second order
stencil. **Zero** keeps exactly those terminals with zero conductance.
**Open** uses the plug weights. A test with two sealed boxes checks
that only the latter transmits sound through the partition.

## Spatial variation

Here are mean absolute errors of the population standard deviations
against the published plot. Each score averages all 17 third octaves
for each seed, then the 56 errors. The last two columns count
smaller errors across all four means and four spreads in CR4.
Every case leads on all four means against both references.

| Grid and case | EDT (ms) | Ts (ms) | C50 (dB) | D50 | Plot | SOFA |
|---|---:|---:|---:|---:|---:|---:|
| Treble | 66.19 | 5.740 | 0.67188 | 0.030218 | | |
| 9 continuous | 72.56 | 5.677 | 0.60768 | 0.029950 | 7 | 7 |
| 9 folded | 72.92 | 6.975 | 0.58505 | 0.027076 | 6 | 6 |
| 9 slots | 71.88 | 5.593 | 0.60732 | 0.029772 | 7 | 7 |
| 9 zero | 71.83 | 5.632 | 0.60723 | 0.029770 | 7 | 7 |
| 9 open | 65.54 | 5.531 | 0.65542 | 0.029773 | 8 | 7 |
| 18 continuous | 59.21 | 5.100 | 0.73754 | 0.031507 | 6 | 8 |
| 18 folded | 69.93 | 5.254 | 0.75311 | 0.030616 | 5 | 7 |
| 18 zero | 70.00 | 5.263 | 0.75298 | 0.030588 | 5 | 7 |
| 18 open | 63.35 | 5.063 | 0.67398 | 0.030746 | 6 | 7 |

On the coarse grid the main improvement from opening the slots
is in EDT spread. Relative to zero flow, its error falls by
6.29 ms with a paired ray standard error of 0.28 ms. C50 spread
error increases by 0.0482 dB. The D50 change is below 0.00001.
The two clarity scores already favoured Auralis with continuous
backs at this resolution. On the fine grid flow reduces C50
spread error by 0.0790 dB. Treble still leads by 0.0021 dB.

For nine points with open slots the plotted EDT spread lead
is 0.65 ms, smaller than the ray standard error of 1.18 ms.
The D50 advantage changes from 0.000953 in the first 28 runs to
a deficit of 0.000063 in the next 28. Only five plot leads clear
the [rounding bounds](wave-spacing.md#reading-uncertainty).
Two survive every single band omission. The full comparison keeps
all bands.

Against SOFA the nine-point open model loses on Ts spread by
0.383 ms. Its nominal EDT spread lead is only 0.003 ms.
The paired RMS error for EDT at the actual positions rises
from 0.374 s with zero flow to 0.423 s with flow. The
[spread-weighted spatial correlation](cr4-absorption.md) is
only 0.087 with flow. A good match of the spread does not imply
an accurate prediction at individual seats.

## Reproduction

Start with the [wave spacing captures](wave-spacing.md#reproduction).
Keep the same CUDA backends. Set `PANELS` to an empty folder
outside the repository. Keep the logs alongside the pressure
differences. Each wave change must agree for two different seeds.

```bash
export AURALIS_SYNTH_BACKEND=cuda AURALIS_CALIBRATION_BACKEND=cuda
export AURALIS_SUBGRID_MAX=10000
mkdir -p "$PANELS"/{9,18,slots,open,zero,flow,shut}
python -m benchmarks.bras.seating.cr4_panel_grid "$FINE/fourth" "$COMMON"
for unit in low mid high
do
    args=(cr4.svg "$CR4_SOFA" "$ROWS" "$CROSS")
    for run in 9 18 slots
    do
        ppw=9
        layout=folded
        if [ "$run" = 18 ]; then ppw=18; fi
        if [ "$run" = slots ]; then layout=slots; fi
        dest="$PANELS/$run"
        python -m benchmarks.bras.seating.cr4_tablets "${args[@]}" "$dest" "$unit" "$ppw" "$layout" \
            > "$dest/CR4-000-$unit.log" 2>&1
    done
    for run in open zero flow shut
    do
        ppw=9
        flags=()
        case "$run" in flow|shut) ppw=18 ;; esac
        case "$run" in open|flow) flags=(--transmit) ;; esac
        dest="$PANELS/$run"
        python -m benchmarks.bras.seating.cr4_panel_links "${args[@]}" "$dest" "$unit" "$ppw" "${flags[@]}" \
            > "$dest/CR4-000-$unit.log" 2>&1
    done
done
python -m benchmarks.bras.seating.cr4_tablet_scores "$ROWS" "$CROSS" "$REPEAT" "$FINE/fourth" \
    "$COMMON" "$PANELS" cr4.svg "$CR4_SOFA" "$PANELS" --workers 4
```

The three `cr4_tablets` CSV files in `benchmarks/treble/data/` hold the per-run
errors, band results and sensitivity checks. The archived continuous
backrest controls reproduce the wave spacing tables exactly.

</details>

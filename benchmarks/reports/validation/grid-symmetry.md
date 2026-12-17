# Which end of the room anchors the grid?

Starting the grid from the opposite side changes which seat and wall details fit inside
each cell. Averaging the two grids improved some auditorium predictions but worsened
others.

<details class="report">
<summary>Full study and data</summary>

The original wave grid lines up with the lower bounds of the scene
in the wall frame. Reversing this choice changes which seat and
wall details fall inside each cell. Symmetric averages improve some
CR4 errors but lose ground on CR2 spatial variation.

## Placement

For each axis let `L` be the span of the scene and probe bounds,
and `dx` the wave spacing. Rounding the span up to a whole number
of cells leaves a length `s = ceil(L/dx)*dx - L`. Keep the two
margin cells on each side. Move the origin towards lower
coordinates by zero, half of `s` or all of `s` on all axes
together. The last placement aligns with the upper bounds.

| Room | Full x shift (cells) | Full y shift | Full z shift |
|---|---:|---:|---:|
| CR2 | 0.3131 | 0.1158 | 0.6410 |
| CR4 | 0.9103 | 0.0254 | 0.4089 |

This tests one path between opposite anchors. The
[half cell experiment](room-offsets.md) moves each selected axis
by exactly half a cell, independent of the room dimensions.

Keep the [wall study](wall-grids.md) settings and both ray series.
**Ends** averages the two endpoints. **Simpson** weights the lower,
centred and upper predictions by 1, 4 and 1, divided by six.
A discrete grid can change abruptly, so the usual smoothness
assumption for Simpson's rule may fail. Average parameters per
position and seed before scoring the means and population deviations.
The transfer comparison averages relative levels in dB per frequency.

## Results

The entries count smaller mean absolute errors than Treble over
17 bands and 28 seeds. CR2 has six curves and CR4 has eight.

| Wall order | Anchor | CR2 plot | CR4 plot | CR2 SOFA | CR4 SOFA |
|---|---|---:|---:|---:|---:|
| Second | Lower | 5 | 7 | 6 | 7 |
| Second | Centred | 4 | 8 | 4 | 8 |
| Second | Upper | 3 | 7 | 5 | 7 |
| Second | Ends | 4 | 7 | 4 | 8 |
| Second | Simpson | 5 | 8 | 5 | 8 |
| Fourth | Lower | 6 | 7 | 6 | 7 |
| Fourth | Centred | 3 | 8 | 4 | 8 |
| Fourth | Upper | 3 | 7 | 5 | 8 |
| Fourth | Ends | 4 | 8 | 4 | 7 |
| Fourth | Simpson | 4 | 8 | 5 | 8 |

With fourth order walls, the Simpson average reduces the plotted
CR4 EDT spread error from 75.86 to 61.33 ms. Treble gives 66.19 ms.
In CR2 the same average raises the Ts spread error from 3.662 to
3.843 ms and the C50 spread error from 0.469 to 0.554 dB.
Treble gives 3.742 ms and 0.515 dB.

For CR2, the fourth order lower grid and both fourth order averages
beat Treble on both transfer functions in every run against both
references at both frequency steps. The smallest pooled correlation
leads are 0.00314, 0.00038 and 0.00266 respectively. Both upper grids
lose at least one correlation comparison. The second order Simpson
average also loses one or more, despite its 13 room curve wins.

## Reproduction

Start with the [wall captures](wall-grids.md#reproduction) and
the centred captures in `SHIFT`. Set `MIRROR` to an empty folder
outside the repository. Keep the same environment for the runs.

```bash
export AURALIS_SUBGRID_MAX=450
mkdir -p "$MIRROR/second" "$MIRROR/fourth"
for room in CR2 CR4
do
    if [ "$room" = CR2 ]
    then
        folder="$MESH"
        sofa="$CR2_SOFA"
        chart=cr2.svg
    else
        folder="$ROWS"
        sofa="$CR4_SOFA"
        chart=cr4.svg
    fi
    for unit in low mid high
    do
        python -m benchmarks.bras.grids.room_offsets "$room" "$chart" "$sofa" "$folder" "$CROSS" \
            "$MIRROR/second" "$unit" upper > "$MIRROR/second/$room-upper-$unit.log" 2>&1
        for axes in centred upper
        do
            python -m benchmarks.bras.grids.wall_grids "$room" "$chart" "$sofa" "$folder" "$CROSS" \
                "$MIRROR/fourth" "$unit" "$axes" > "$MIRROR/fourth/$room-$axes-$unit.log" 2>&1
        done
    done
done
python -m benchmarks.bras.grids.grid_symmetry CR2 "$MESH" "$CROSS" "$SHIFT" "$WALLS" "$MIRROR" \
    cr2.svg "$CR2_SOFA" "$MIRROR" --plots mp4.svg mp5.svg --workers 4
python -m benchmarks.bras.grids.grid_symmetry CR4 "$ROWS" "$CROSS" "$SHIFT" "$WALLS" "$MIRROR" \
    cr4.svg "$CR4_SOFA" "$MIRROR" --workers 4
for suffix in "" "_bands"
do
    cat "$MIRROR/grid_symmetry_CR2$suffix.csv" > "$MIRROR/grid_symmetry$suffix.csv"
    tail -n +2 "$MIRROR/grid_symmetry_CR4$suffix.csv" >> "$MIRROR/grid_symmetry$suffix.csv"
done
python -m benchmarks.bras.grids.offset_summary "$MIRROR" --study grid_symmetry
```

Omit the folder to read the archived tables in `benchmarks/treble/data/`.
Use `--ddof 1` for the alternate sample convention.
The band table gives population statistics, mean absolute errors
and the RMS error across paired positions averaged over seeds.

</details>

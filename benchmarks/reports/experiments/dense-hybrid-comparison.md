# Dense hybrid comparison

This test uses 1.2 million rays and a 15 cm receiver. Mean clarity errors were 0.860 dB
in the seminar room and 1.096 dB in the auditorium.

<details class="report">
<summary>Settings, tests and results</summary>

The `--dense` option of `benchmarks/bras/rooms/room_curves.py` repeats the
[Wave and rendering options](../validation/solver-options.md) comparison with 13.5 grid points per wavelength,
all candidate planes, a 0.15 m receiver and 1.2 million rays.
The mean curve errors on CR2 are 0.186 s for EDT, 11.28 ms for Ts and
0.860 dB for C50. On CR4 they are 0.275 s, 20.56 ms, 1.096 dB and
0.053 for D50. The denser configuration improves all four CR4 mean
curves but still trails the published comparison there. On CR2 all
three mean curve errors increase. Neither experiment establishes
superiority over the other engine.

With `--dense --ppw 18`, only the grid resolution changes from the previous
dense case. The first two columns compare mean curves against the plotted
BRAS reference. The last column compares the individual responses with the
original recordings using the same analysis on both sides.

| Quantity | Published Treble | Auralis at 18 | Auralis by position |
|---|---:|---:|---:|
| CR2 EDT (s) | .141 | .205 | .271 |
| CR2 Ts (ms) | 13.01 | 11.66 | 19.23 |
| CR2 C50 (dB) | .858 | .838 | 1.945 |
| CR4 EDT (s) | .220 | .302 | .392 |
| CR4 Ts (ms) | 16.79 | 22.51 | 26.33 |
| CR4 C50 (dB) | .995 | 1.028 | 2.148 |
| CR4 D50 | .0490 | .0478 | .0979 |

The three smaller Auralis errors differ from the published comparison by
less than the change from reanalysing the recordings. EDT increases in
both rooms as the resolution goes from 13.5 to 18. Higher grid resolution
alone does not close the gap. These are separate fixed configurations.
Selecting the lowest error per metric would give an unrealizable result.

</details>

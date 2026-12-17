# Directional energy by octave

Reflections can arrive from different directions at different frequencies. With
`hrtf_octave_moments`, the binaural renderer keeps a separate directional distribution
for each octave.

<details class="report">
<summary>Settings, tests and results</summary>

Set `hrtf_octave_moments=True` with binaural output, an HRTF file and
`late_anisotropy=True`. This enables covariance rendering. It cannot
assign a direction to extra energy from the turbulence shadow floor.
Disable that floor for this experiment. Native tracing requires CPU
2.10 or CUDA 2.12, including emulation.

Each ray contributes to 18 directional sums per octave and time bin in
one trace. The renderer normalizes each band by its own energy. This
preserves the distinction between simultaneous arrivals from opposite
directions when their spectra differ.

Run `python -m benchmarks.validation.rendering.octave_check HEAD.sofa` with the FABIAN head.
The test reserves one fifth of the directions before reconstruction.
For each of 1,195 pairs it compares both assignments of the louder
arrival in each octave from 500 Hz to 8 kHz. The reference sums the
two measured ear powers. The table gives mean absolute interaural
level difference (ILD) error in dB. This isolates the directional
model from the stochastic trace and the synthesis of a waveform.

| Power contrast (dB) | Broadband | By octave |
| ---: | ---: | ---: |
| 0 | 0.517 | 0.517 |
| 6 | 2.347 | 0.612 |
| 12 | 3.847 | 0.774 |
| 24 | 4.949 | 0.650 |

Run `python -m benchmarks.validation.rendering.spatial_check CR2 bands --octaves --seeds 1234 1235 1236`.
Repeat with fresh folders and the scene path for CR3 and CR4.
Both variants use entropy reconstruction and perceptual mixing.
The table averages absolute errors over the three paired seeds.
The broadband controls reproduce the nine `mixed_entropy` rows in the
[paired runs](complex-binaural-covariance.md#paired-room-runs)
to the precision stored in `benchmarks/validation/rendering/data/spatial_rooms.csv`. The nine
additional rows use `mixed_entropy_octaves`.

| Room | Full ILD (dB) | By octave | Late IACC | By octave | Late coherence | By octave |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| CR2 | 0.96571 | 0.96402 | 0.03751 | 0.03746 | 0.08314 | 0.08296 |
| CR3 | 1.40111 | 1.40006 | 0.05878 | 0.05841 | 0.10081 | 0.10030 |
| CR4 | 1.14050 | 1.14060 | 0.14768 | 0.14725 | 0.17868 | 0.17772 |

Late coherence and late IACC errors decrease slightly in all three
rooms. Full ILD error changes by less than 0.002 dB. IACC error in the
500 to 1000 ms window increases in every room. These small differences
give no evidence of an audible benefit in the measured rooms.

## Angular resolution of the measured head

Set `hrtf_sector_scale` to 2 or 4 for finer binaural covariance
integration. Both settings enable covariance and require a measured
head and directional moments. The default 1 leaves the renderer choice
unchanged. Scale 1 uses eight Gauss-Legendre heights and 18 azimuths.
The scale multiplies both counts, giving 144, 576 or 2,304 sectors.
The tracer supplies the same moments at every scale. The Ambisonics
grid stays fixed.

Each sector accumulates ear powers and complex cross spectra from the
measured directions it contains. Empty sectors contribute no power.
The head caches only the last grid and transform length. For 2,048
samples, the four real spectra per sector take about 4.5, 18 or 72 MiB
respectively. With `hrtf_entropy=True` the dual penalty also decreases
as the sector count grows. The finest grid can need more Newton steps
for inconsistent moments. The solver allows up to 640 steps and still
requires the largest absolute gradient component to fall below 1e-7.

For each scale run both commands on the measured FABIAN head.

```bash
python -m benchmarks.validation.rendering.diffuse_check HEAD.npz --sector-scale 4
python -m benchmarks.validation.rendering.octave_check HEAD.npz --sector-scale 4
```

The first test holds out 2,390 directions as above. Each entry gives
the mean absolute ILD error in dB followed by the mean absolute complex
coherence error. All columns use entropy reconstruction.

| Arrivals | 144 sectors | 576 sectors | 2,304 sectors |
|---:|---:|---:|---:|
| 1 | .685 / .312 | .338 / .165 | .185 / .081 |
| 2 | .575 / .220 | .323 / .124 | .345 / .077 |
| 8 | .353 / .158 | .310 / .138 | .308 / .132 |
| 32 | .272 / .098 | .269 / .097 | .270 / .097 |

For the second test, the ILD error with octave moments at 24 dB
contrast falls from .650 to .351 to .229 dB. At equal power the
intermediate grid gives the smallest error, .298 dB against .517
and .382 dB. See `benchmarks/validation/rendering/data/sector_head.csv` and
`benchmarks/validation/rendering/data/sector_contrast.csv`.

The room comparison uses the full second-order plane set, entropy,
octave moments and frame energy weighting. Repeat for all three scales
and rooms in separate output folders. For CR3 and CR4 add the path to
the scene descriptions with `--scenes`.

```bash
python -m benchmarks.validation.rendering.spatial_check CR2 fine --second-order --sector-scale 4 --seeds 1234 1235 1236
```

Each entry gives mean absolute error in late IACC followed by full
ILD error in dB over five speakers and three seeds.

| Room | 144 sectors | 576 sectors | 2,304 sectors |
|---|---:|---:|---:|
| CR2 | .03872 / 1.0130 | .03873 / 1.0128 | .03872 / 1.0128 |
| CR3 | .04903 / 1.4557 | .04909 / 1.4551 | .04908 / 1.4552 |
| CR4 | .12882 / 1.1626 | .12910 / 1.1624 | .12885 / 1.1621 |

All 45 scale-one WAV files match the earlier second-order runs byte
for byte. The omnidirectional channels match across the three scales.
Finer sectors change the average late IACC error by less than .0003
in each room. In CR4 the early IACC error drops from .06486 to .06425
at the finest scale. The large gains on isolated arrivals do not
carry over to these room averages. See `benchmarks/validation/rendering/data/sector_rooms.csv`
for all seeds and listening windows.

## Direction over a synthesis frame

Set `hrtf_frame_energy=True` to weight the directional moments by the
energy contributing to each binaural frame. This option enables covariance
rendering and defaults to off. It needs a measured head and directional
moments. It works with either mixing model and with entropy reconstruction.

At 44.1 kHz with the 256-sample head filters, synthesis frames overlap
every 1024 samples, about 23.2 ms. A direction sampled at a frame centre
can come from a silent bin even though the same frame contributes to a
strong reflection. The new option integrates the linear interpolation
weights of the echogram under the squared sine window. Each bin contributes
its energy times that integral to the average of the smoothed directional
moments. A frame with zero energy uses an isotropic distribution. With
`hrtf_octave_moments=True` the calculation runs independently per octave.
Otherwise it uses the sum of octave energies. The sample envelope and
the random sequence stay the same.

Run `python -m benchmarks.validation.rendering.frame_check HEAD.npz bursts.csv` with the measured
FABIAN head. The check removes the most lateral direction on each side
from the head used for synthesis. For each held-out direction and octave,
one arrival moves from bin 46 to bin 69 in 1 ms steps. The test averages
ear power over eight matched noise seeds before computing ILD. The
reference uses the held-out ear powers under the same octave mask.
Both methods use entropy reconstruction.

| Octave | Centre ILD error (dB) | Weighted ILD error (dB) |
| ---: | ---: | ---: |
| 500 Hz | 1.47 | .86 |
| 1 kHz | 2.06 | 1.29 |
| 2 kHz | 2.56 | 1.62 |
| 4 kHz | 6.51 | 1.45 |
| 8 kHz | 10.84 | 1.26 |

Across 240 cases the mean absolute ILD error falls from 4.69 to 1.30 dB.
The louder ear differs from the reference in ten cases with centre
sampling and none with weighting. These are isolated stochastic arrivals.
See `benchmarks/validation/rendering/data/frame_bursts.csv`.

Run `python -m benchmarks.validation.rendering.spatial_check CR2 frames --frames --seeds 1234 1235 1236`.
Use a fresh output folder per room and supply `--scenes` for CR3 and CR4.
All runs use the measured head, entropy reconstruction and octave moments.
Each row compares centre sampling with energy weighting over five sources
and three seeds. Mixed runs apply the perceptual transition.

| Room | Mixed | Early IACC error | Late IACC error | Full ILD error (dB) |
| --- | --- | ---: | ---: | ---: |
| CR2 | No | .11690 / .11808 | .03877 / .03872 | 1.01490 / 1.01301 |
| CR3 | No | .13116 / .12565 | .04941 / .04947 | 1.46049 / 1.46194 |
| CR4 | No | .06844 / .07005 | .14305 / .14218 | 1.15039 / 1.15149 |
| CR2 | Yes | .11123 / .11116 | .03746 / .03743 | .96402 / .96430 |
| CR3 | Yes | .12050 / .12050 | .05841 / .05820 | 1.40006 / 1.39937 |
| CR4 | Yes | .06440 / .06440 | .14725 / .14695 | 1.14060 / 1.13992 |

For each mixing choice, late IACC error falls in seven of nine paired
runs. Changes in each room mean stay below .001 for late IACC and
.002 dB for full ILD. Early IACC error increases in CR2 and CR4 without
mixing. These results do not establish an audible improvement in rooms.
See `benchmarks/validation/rendering/data/frame_rooms.csv` for all 36 runs.

## First reflections after 80 ms

The late window can contain distinct reflections. Test the first bounce
on all planes with `all_first_order=True` and keep the usual 48 planes
for the second bounce. Use the same entropy, octave and frame weighting
as in the previous comparison without perceptual mixing. Keep the
published materials and the same three seeds. Each entry below gives
mean absolute error with 48 planes followed by all first reflections.

| Room | Early IACC | Late IACC | IACC 80 to 200 ms | Late coherence | Full ILD (dB) |
|---|---:|---:|---:|---:|---:|
| CR2 | .11808 / .11808 | .03872 / .03872 | .05361 / .05361 | .08298 / .08298 | 1.013 / 1.013 |
| CR3 | .12565 / .12259 | .04947 / .04947 | .06089 / .06089 | .09575 / .09575 | 1.462 / 1.463 |
| CR4 | .07005 / .06682 | .14218 / .13682 | .17190 / .16369 | .17381 / .16491 | 1.151 / 1.158 |

In CR4 a wood panel behind the listener at x = 23.55 m gives a
first reflection 87.16 to 87.38 ms after the direct sound for LS3,
LS4, LS5 and LS7. The visibility test finds no such path for LS6.
The panel ranks 176th by area. No additional first reflection falls
in the late window for the other two rooms.

For each visible path, sum both ears' squared octave pressures within
2.5 ms of its geometric delay and divide by their total from 80 ms
onward. Average the fractions across the four sources, three seeds
and octaves from 500 Hz to 4 kHz. The share rises from 3.38% to 7.00%
against 7.01% measured. The window includes other energy. Its timing
cannot establish that all measured energy there comes from this panel.
The agreement also hides source differences. For LS7 the share reaches
6.69% against 8.86% measured.

CR4 late IACC error decreases for each seed. The 200 to 500 ms error
stays at .07766 and full ILD error increases slightly. Across all five
sources and 500 Hz to 4 kHz, mean late IACC rises from .113 to .122
against .310 measured. Recovering a missing reflection accounts for
only part of the gap.

Run the commands below for each room. Supply the scene descriptions
folder with `--scenes` to each command if it is outside the default
location. Use a fresh simulation folder for each room and variant.

```bash
python -m benchmarks.validation.rendering.spatial_check CR4 control --frames --seeds 1234 1235 1236
python -m benchmarks.validation.rendering.spatial_check CR4 expanded --first-order --seeds 1234 1235 1236
python -m benchmarks.validation.rendering.late_reflections CR4 control expanded cr4.csv
```

The last command reads cached responses and checks both late and
80 to 200 ms mean IACC errors against the original reports to within
$10^{-10}$. See `benchmarks/validation/rendering/data/late_reflections.csv` for the individual
octaves and `benchmarks/validation/rendering/data/late_reflection_rooms.csv` for the room scores.
Empty share fields indicate no extra late first reflection.
Plane indices start at zero. The benchmark interpolates the correlation
by padding the real spectrum, which doubles the original Nyquist term.
The bound columns give the maximum normalized amplitude of the extra
cosine across the two windows. The sum of both bounds stays below
$10^{-7}$ in every comparison. Published scores retain the original
interpolation.

## Extending the second bounce to all planes

Keep the same binaural inputs, 48-plane control for the second bounce,
and all planes for the first bounce. Set `max_planes` to the scene
triangle count to include every extracted plane at both orders. The
image order stays at two. Each pair of numbers gives the mean absolute
error before and after extending the second bounce, over the same five
sources and three seeds.

| Room | Early IACC | Late IACC | IACC 80 to 200 ms | Late coherence | Full ILD (dB) |
|---|---:|---:|---:|---:|---:|
| CR2 | .11808 / .11808 | .03872 / .03872 | .05361 / .05361 | .08298 / .08298 | 1.013 / 1.013 |
| CR3 | .12259 / .12817 | .04947 / .04903 | .06089 / .06048 | .09575 / .09532 | 1.463 / 1.456 |
| CR4 | .06682 / .06486 | .13682 / .12882 | .16369 / .15412 | .16491 / .15285 | 1.158 / 1.163 |

In CR4 late IACC error decreases for each seed. Of the 42 additional
second reflections, 28 arrive at least 80 ms after direct sound. The
earliest extra late path for LS4 and LS5 falls at 86.03 ms. Its energy
window overlaps the first reflection discussed above. The two window
shares cannot be added. In the 500 Hz through 4 kHz octaves, mean late
IACC across the five sources rises from .122 to .137 against .310
measured. The 200 to 500 ms error stays at .07766. In CR3 early IACC
error increases. These results leave the default plane limit unchanged.

Run the following on each room using the preceding first-order output
as `expanded`. Use the same scene descriptions folder for all commands.

```bash
python -m benchmarks.validation.rendering.spatial_check CR4 both --second-order --seeds 1234 1235 1236
python -m benchmarks.validation.rendering.late_reflections CR4 expanded both order2.csv --order 2
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -m benchmarks.validation.rendering.second_order_check CR4 times.csv
```

In `benchmarks/validation/rendering/data/second_reflections.csv`, the plane column lists both
zero-based indices in source-to-receiver order for the earliest extra
late path. See `benchmarks/validation/rendering/data/second_rooms.csv` for the room scores.
The order column indicates the highest order using all reflectors.

## When does the late correlation gap appear?

Compare the same second-order runs with separate scattering decisions per
octave. Keep the ray count per octave fixed. Separate tracing uses seven
times as many paths. The table gives mean absolute errors over seven octaves,
five sources and three seeds, with shared paths first.

| Room | Early IACC | Late IACC | IACC 80 to 200 ms | Full ILD (dB) |
|---|---:|---:|---:|---:|
| CR2 | .11808 / .11825 | .03872 / .03903 | .05361 / .05367 | 1.013 / 1.018 |
| CR3 | .12817 / .12798 | .04903 / .05133 | .06048 / .06267 | 1.456 / 1.445 |
| CR4 | .06486 / .06203 | .12882 / .12718 | .15412 / .15019 | 1.163 / 1.161 |

CR4 late IACC error drops for all three seeds. In CR2 and CR3 it rises
on average. The extra cost has no consistent benefit across these rooms.

To locate the gap in CR4, find the lag of maximum absolute correlation
over the entire late response for each source and octave. Shift the right
ear by that lag and multiply it by the left ear sample by sample. Apply the
sign of the peak and the same normalization as for the whole late response.
Sum by left-ear time after onset. This preserves cross-boundary products.
The signed contributions add to late IACC. An independent peak search
in each interval would lose this property.

The following means use 500 Hz through 4 kHz in CR4. The last column
gives the fraction of late energy in both ears from 80 to 200 ms.

| Paths | Late IACC | 80 to 200 ms | 200 to 500 ms | After 500 ms | Energy fraction |
|---|---:|---:|---:|---:|---:|
| Measured | .31002 | .24944 | .05841 | .00216 | 61.35% |
| Shared | .13666 | .10308 | .03037 | .00322 | 56.05% |
| Separate | .14408 | .11120 | .03036 | .00252 | 56.16% |

About 84% of the difference between the measured and shared mean IACC
comes from 80 to 200 ms. The contribution after 500 ms differs by only
.00106. This split locates the discrepancy in time. It cannot identify
a particular reflection or separate errors in arrival direction and energy.

Reuse the preceding `both` folder. Repeat for each room with the same
scene descriptions folder. The replay checks the sum of the contributions
within $10^{-12}$ and the recorded mean late IACC error within $10^{-10}$.

```bash
python -m benchmarks.validation.rendering.spatial_check CR4 separate --second-order --octave-scattering --seeds 1234 1235 1236
python -m benchmarks.validation.rendering.late_structure CR4 both separate cr4.csv
```

See `benchmarks/validation/rendering/data/late_structure_rooms.csv` for the scores and
`benchmarks/validation/rendering/data/late_structure4.csv` for the CR4 contributions. The final digit
selects the room. Positive lag means the left ear lags the right ear.

## Third reflections through finite mirrors

With `ism_order=3` and at least 100 planes at the second bounce, the
engine bounds possible neighbours of the first and last reflectors before
building the image chains. The default order stays at two.

Mirror the source in the first plane. Any second hit must lie beyond
the first plane inside the cone from that image through the finite patch.
Bound the patch by a rectangle in its plane. For each of the four side
planes and the depth test, reject a second patch only if all its vertices
lie outside that half-space. Allow 20 mm on the bounds for the 5 mm hit
tolerance and numerical error. Repeat from the receiver through the last
plane. Both tests must admit the middle patch. The solver still checks
the actual intersections and occlusions in the original path order.

The table gives median search time in seconds per source on Arm, with
one BLAS thread, five sources and a cap of 361 planes. Both searches
use final-leg culling. Serialized events match byte for byte in all
15 pairs. These timings exclude waveform rendering and the wave solver.

| Room | Planes | Previous | With cones | Speedup |
|---|---:|---:|---:|---:|
| CR2 | 100 | .299 | .056 | 5.36× |
| CR3 | 361 | 14.177 | 1.373 | 10.33× |
| CR4 | 361 | 11.653 | .703 | 16.58× |

With all 1,450 planes in CR4, the median search takes 7.10 s. For LS7,
the bounds admit 21,948,163 of the 3,048,625,000 possible triples before
amplitude and intersection tests. All 46 events across the three orders
match a separate search without cones partitioned by first reflector.
Across the five sources, 75 of 120 third reflections arrive from 80 to
200 ms after direct sound and ten arrive later. The path count uses zero
air loss. The listening runs below use the original air losses.

Use all planes for both listening runs. Increasing the order also removes
purely specular third reflections from the stochastic tracer. The table
gives mean absolute errors over seven octaves, five sources and three
seeds, with order two first. Both CR4 runs report the same stability
limit on the parquet wall filter in the wave solver.

| Room | Early IACC | Late IACC | IACC 80 to 200 ms | Full ILD (dB) |
|---|---:|---:|---:|---:|
| CR2 | .11808 / .11615 | .03872 / .03871 | .05361 / .05360 | 1.013 / 1.016 |
| CR3 | .12817 / .12844 | .04903 / .04953 | .06048 / .06141 | 1.456 / 1.460 |
| CR4 | .06486 / .06241 | .12882 / .11840 | .15412 / .13778 | 1.163 / 1.173 |

The CR4 errors in all three IACC columns decrease for each seed. In the
500 Hz through 4 kHz octaves, mean late IACC increases from .13666 to
.15781 against .31002 measured. The contribution from 80 to 200 ms
increases from .10308 to .12411. Full ILD error rises in all three rooms
on average. The benefit depends on the room and metric.

Use the preceding second-order folder as `both`. Repeat for each room
with the same scene descriptions folder. The plane cap applies only
to the timing comparison.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python -m benchmarks.validation.rendering.second_order_check CR4 times.csv --order 3 --max-planes 361
python -m benchmarks.validation.rendering.second_order_check CR4 paths.csv --third-paths
export OMP_NUM_THREADS=4
python -m benchmarks.validation.rendering.spatial_check CR4 third --third-order --seeds 1234 1235 1236
python -m benchmarks.validation.rendering.late_structure CR4 both third contributions.csv --third-order
```

The first two commands save the timings and path counts for CR4.
See `benchmarks/validation/rendering/data/third_structure4.csv` for the contributions in CR4.
The last digit gives the room number. Use 2 for CR2 and 3 for CR3.
See `benchmarks/validation/rendering/data/third_structure_rooms.csv` for the paired errors.

## Searching from both ends of a path

For two reflections, mirror the source through the first plane and the
receiver through the last plane. Each image must lie inside the other
endpoint's cone. For three reflections, group candidates by middle plane
and reflect the opposite image through that plane before each cone test.
The tests use the same padding as the finite mirrors above. Candidates
still pass through the normal intersection, amplitude and occlusion checks
in the original order.

The solver uses both bounds for more than 8,192 combinations at the last
expansion of order two, or at order three when the neighbour test also
applies. With the default 48 planes and order two the search is unchanged.
At order three each simulation worker can reuse neighbour masks for
repeated source and receiver positions. These masks depend only on
geometry. Each worker keeps at most 32 MiB of mask data and releases
it on a change of scene or plane list. A new simulation starts empty.

The table gives total image search time in seconds for two sources and
five receivers per room, including the first pair. It uses all planes,
native CPU ray casting, the manifest air losses and spherical reflection
coefficients. The previous search uses final-leg culling for large
expansions and the finite mirror neighbour test at order three. The
middle timing uses both endpoint bounds with no reuse. The last timing
also reuses masks at order three. Speedup compares both bounds at order
two and both bounds with reuse at order three against the previous search.

| Room | Planes | Order | Previous | Both bounds | With reuse | Speedup |
|---|---:|---:|---:|---:|---:|---:|
| CR2 | 100 | 2 | .173 | .099 | n/a | 1.75× |
| CR3 | 361 | 2 | .798 | .184 | n/a | 4.34× |
| CR4 | 1,450 | 2 | 5.250 | .591 | n/a | 8.88× |
| CR2 | 100 | 3 | .776 | .467 | .443 | 1.75× |
| CR3 | 361 | 3 | 14.563 | 3.343 | 2.924 | 4.98× |
| CR4 | 1,450 | 3 | 75.849 | 14.541 | 10.333 | 7.34× |

These are single passes on Arm with one BLAS thread. They exclude the
wave solver, stochastic tracing and rendering. The benchmark rotates
execution order and verifies identical serialized events in every pair.
As a separate check, repeat the measured-head GPU runs above with seed
1234 at orders two and three on all planes. All 30 WAV files match the
previous runs byte for byte and all six score reports match exactly.

Run both commands for each room. Each output file lists the time and
event count for each source and receiver pair.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 AURALIS_GPU=0
python -m benchmarks.performance.mirror_check CR4 2 mirror42.csv
python -m benchmarks.performance.mirror_check CR4 3 mirror43.csv
```

## Cost of the previous full image search

Above 65,536 candidate combinations in the final expansion, this baseline
tests the last intersection one plane at a time before constructing
full image chains. It restores the original path order for validation.
Earlier expansions keep every eligible parent since a later reflection
can change the point of intersection. The search still considers every
candidate pair.

The timing command compares the original expansion with this test on
the same complete plane list. It alternates execution order across the
five sources. The table shows median seconds per source on an Arm
Neoverse V2 CPU with native ray casting. It excludes scene setup,
directivity and rendering, and uses zero air attenuation. The last
column counts additional second reflections across all five sources
relative to the 48-plane limit on the second bounce.

| Room | Planes | Full expansion (s) | With early rejection (s) | Extra paths |
|---|---:|---:|---:|---:|
| CR2 | 100 | .0192 | .0193 | 0 |
| CR3 | 361 | .1487 | .1041 | 19 |
| CR4 | 1450 | 2.9631 | .6610 | 42 |

CR2 stays below the threshold and uses the same algorithm in both runs.
All 15 serialized event lists agree byte for byte. A separate CR4 LS7
run at seed 1234 also reproduced the complete three-channel WAV from
the previous implementation. The 4.48-fold speedup in CR4 applies
to the full image search alone.

## Trace cost

Use an older build with the same library filename in a separate folder.
For example, run the following command on an Arm host with CUDA.

```bash
python -m benchmarks.performance.octave_trace_check previous auralis/lib/linux-aarch64/libauralis_cuda.so
```

The check rotates the order of three variants after a warm-up. It uses
100,000 rays, up to 40 bounces and 400 time bins in a 6 × 5 × 4 m room.
The table reports median trace time in milliseconds over nine repeats.
It excludes scene construction and waveform synthesis. The CPU runs
use one thread. The GPU is a GB200.

| Backend | Previous | Current broadband | Current by octave |
| --- | ---: | ---: | ---: |
| CUDA | 4.87 | 4.84 | 15.10 |
| CPU | 1323 | 1323 | 1677 |
| CUDA emulation | 2032 | 2021 | 4073 |

The previous versions were CPU 2.9 and CUDA 2.11. The echogram,
broadband direction sums, fourth moments and statistics agreed exactly
within each backend in all three variants. A second check with
`--rays 3000 --repeats 3` also compared the array bits, including signed
zeros.

## CUDA accumulation and geometry traversal

The CUDA tracer now aligns each bounding volume node on a 16-byte
boundary. For each fixed-point deposit it finds the first affected
counter and shifts the mantissa once. Up to two integer additions carry
the same bits as the previous three-counter loop. The scale, rounding,
overflow checks and order of ray intersections stay the same.

For a paired check, save the previous CUDA 2.12 library in a separate
directory before rebuilding. Both libraries must support octave moments.
Run the command below for CR2, CR3 and CR4.

```bash
python -m benchmarks.performance.octave_trace_check previous auralis/lib/linux-aarch64/libauralis_cuda.so \
    --room CR2 --paired --rays 300000 --repeats 4
```

This benchmark uses the room geometry, surface coefficients, air and
ten source and receiver positions of each fitted manifest. It uses
omnidirectional rays to isolate tracing. It rotates the four variants
after a warm-up and compares the bits of every echogram, direction sum
and fourth moment, including the per-octave arrays. It also checks the
statistics. All 30 pairs agreed.

The table gives the mean of the ten per-pair median times in milliseconds
on a GB200. Each room ran on its own GPU.

| Room | Broadband before | After | By octave before | After |
| --- | ---: | ---: | ---: | ---: |
| CR2 | 286.23 | 264.83 | 524.53 | 377.20 |
| CR3 | 168.49 | 135.72 | 193.07 | 151.93 |
| CR4 | 317.56 | 260.40 | 346.36 | 284.89 |

The gain depends on geometry and ray paths. The figures exclude
scene construction, the wave solver and waveform synthesis. As a
separate check, run `python -m benchmarks.performance.ensemble_check 4 --room CR2 --mode survey --repeats 1`
with `AURALIS_SYNTH_BACKEND=cuda`. Set `AURALIS_CUDA_LIB` to each
library in turn. Repeat for CR3 and CR4. For each room the two builds
gave the same digest of the ten directional renders, histograms,
directional moments and acoustic parameters.

On CR2 the digest also agreed for the hybrid solver. Repeat the
command without `--mode survey` and set `AURALIS_CALIBRATION_BACKEND=cuda`
alongside the CUDA synthesis backend.

</details>

# A material resonance in the wave solver

A peak in material absorption can disappear when fitting a smooth wall filter. The
optional resonant fit changes the predicted decay in opposite directions in CR3 and
CR4.

<details class="report">
<summary>Full study and data</summary>

Use `engine={"fdtd_resonant_wall_fit": True}` to allow a peak in
the discrete absorption fit. The option is off by default. It includes
the [signed wall fit](solver-options.md#discrete-wall-fits-and-grid-resolution)
and uses the same absorption data. It affects the wave solver only.
Materials with a physical model or prescribed admittance keep their
own boundary conditions.

## Matching the material data

The two relaxation branches of the signed fit can smooth out peaks
in a material table. In CR2 at 500 Hz the total equivalent absorption
area from the fitted filters exceeds the table value by about 12%.
At 250 Hz it falls short by about 8%. The following areas in m²
sum each material's surface area times its diffuse absorption.
The grid has nine points per wavelength at 1065 Hz.

| Hz | Material tables | Signed fit | With resonance |
|---|---:|---:|---:|
| 125 | 15.381 | 16.331 | 15.635 |
| 250 | 16.548 | 15.272 | 16.722 |
| 400 | 13.401 | 13.473 | 12.914 |
| 500 | 11.303 | 12.654 | 11.932 |
| 630 | 11.328 | 11.960 | 11.471 |
| 1000 | 11.400 | 11.080 | 11.478 |

For each material, try adding one damped section with admittance

$$
Y(s) = a s / (s^2 + b s + \omega_0^2).
$$

The candidates use the material band centres inside the wave
solver's fitting range. For each centre frequency $f_0$, take
$\omega_0 = 2 \pi f_0$. With $h$ the median spacing of adjacent
centres in octaves, the damping coefficient
$b = \omega_0 (2^{h/2} - 2^{-h/2})$ spans one material band.
Only positive section gains are allowed. The section describes
a feature of the table. Absorption alone cannot identify a
physical resonator or determine the reflection phase.

For each centre, refit the constant term, two relaxation amplitudes
and section gain by least squares on the real part of the discrete
admittance. Use the same 66 pairs of relaxation rates, 48 log-spaced
frequency samples, linear interpolation and inverse Paris formula
as the signed fit. Keep a section only if it reduces the RMS error
in diffuse absorption including the reactive part of the admittance.
A flat table needs no extra section. The additional state and the
coefficient search can increase runtime and memory use.

Check the explicit drive at Nyquist and the DC residue of the
candidate. Test the real part of the discrete admittance at 8192
frequencies with and without the section. These checks do not
prove room stability.
The solver's instability checks remain active. A rejected signed
fit keeps the standard fit with a warning. A failed section fit
keeps the signed fit with a warning. No simulated or measured room
response enters the coefficient search.

## The same options in two rooms

We use the [three source heights](driver-heights.md), the uncorrelated
energy model and the [matched Eyring tail](driver-tail.md). The
`rot9` configuration uses the dominant wall axes, nine points per
wavelength, smoothed directional apertures, second-order wall closure
and the optional resonance. The geometry sets the rotation, about
0.086° in CR2 and less than 0.000001° in CR4. Both rooms use
third-order images on all planes. The transitions stay at 710 Hz
in CR2 and 355 Hz in CR4. The geometry subdivision factor is three
in CR2 and two in CR4 at the default subgrid limit.

The references are the [CR2](https://docs.treble.tech/validation/rooms/CR2)
and [CR4](https://docs.treble.tech/validation/rooms/CR4) plots and
our analysis of the original BRAS recordings. Some material inputs
already use BRAS fitted estimates. The comparison is not blind.
Both seed series use the same positions and coefficients. They
test variation in ray tracing and synthesis on these two scenes.

For each seed we average the ten positions, then take the mean
absolute error over 17 third octaves. The tables average those
errors. EDT uses seconds, Ts milliseconds and C50 dB. D50 is a
fraction. The [fourth CR2 panel](bras-comparison.md#the-fourth-cr2-panel)
stays separate because its labels disagree.
Wins count seeds with a smaller error than the single published
Treble curve.

### Published measurement means

| Curve | Treble | First seven | Next seven | All 14 | Wins |
|---|---:|---:|---:|---:|---:|
| CR2 EDT | 0.1414 | 0.1301 | 0.1286 | 0.1294 | 14/14 |
| CR2 Ts | 13.0065 | 7.2182 | 7.2012 | 7.2097 | 14/14 |
| CR2 C50 | 0.8584 | 0.6824 | 0.6807 | 0.6816 | 14/14 |
| CR4 EDT | 0.2200 | 0.1184 | 0.1273 | 0.1228 | 14/14 |
| CR4 Ts | 16.7900 | 10.4624 | 10.1774 | 10.3199 | 14/14 |
| CR4 C50 | 0.9952 | 0.8533 | 0.8172 | 0.8353 | 14/14 |
| CR4 D50 | 0.0490 | 0.0415 | 0.0397 | 0.0406 | 14/14 |

### Reanalysed SOFA means

| Curve | Treble | First seven | Next seven | All 14 | Wins |
|---|---:|---:|---:|---:|---:|
| CR2 EDT | 0.1429 | 0.1307 | 0.1295 | 0.1301 | 14/14 |
| CR2 Ts | 16.5971 | 8.9372 | 8.8394 | 8.8883 | 14/14 |
| CR2 C50 | 0.7474 | 0.4833 | 0.4887 | 0.4860 | 14/14 |
| CR4 EDT | 0.2228 | 0.1275 | 0.1349 | 0.1312 | 14/14 |
| CR4 Ts | 20.7847 | 8.2768 | 7.6390 | 7.9579 | 14/14 |
| CR4 C50 | 1.6115 | 0.6208 | 0.5604 | 0.5906 | 14/14 |
| CR4 D50 | 0.0788 | 0.0267 | 0.0240 | 0.0254 | 14/14 |

The same configuration has smaller errors on all seven means in
each of the fourteen runs, with either reference. The runs share
the wave responses. They do not test uncertainty in the materials
or positions. Omitting three adjacent bands can reverse the lead
on the published CR2 EDT and C50 and CR4 C50 and D50 in individual
runs. The advantage holds for both Ts curves and CR4 EDT across
these omissions.

For spatial spread the results differ. With population standard
deviations, the CR2 C50 spread error against the plot is 0.588 dB
for Auralis and 0.515 dB for Treble. CR4 EDT spread errors are
0.082 s and 0.066 s respectively. The paired SOFA errors for EDT
are 0.308 s in CR2 and 0.424 s in CR4 for Auralis. The published
means alone cannot establish a ranking at each position.

## CR2 transfer functions

We use the same pressures as for the mean curves. Compare relative
levels from 40 to 200 Hz with the two published measurements as in
the [grid study](driver-grid.md). Each cell for a plotted pair gives
mean absolute error in dB, RMS error in dB and Pearson correlation.
The final column gives mean absolute error in dB against the other
eight recordings. There are fourteen seeds for `rot9` and seven
for the finer `rot18` grid.

| 1 Hz spacing | LS1 to MP4 | LS2 to MP5 | Other eight |
|---|---:|---:|---:|
| Treble | 4.830 / 6.479 / 0.489 | 4.951 / 7.043 / 0.525 |  |
| rot9 | 4.442 / 5.966 / 0.525 | 4.726 / 6.539 / 0.561 | 4.494 |
| rot18 | 4.299 / 5.819 / 0.557 | 4.336 / 6.168 / 0.605 | 4.294 |

| 0.25 Hz spacing | LS1 to MP4 | LS2 to MP5 | Other eight |
|---|---:|---:|---:|
| Treble | 4.905 / 6.445 / 0.487 | 4.939 / 7.044 / 0.538 |  |
| rot9 | 4.566 / 6.063 / 0.510 | 4.660 / 6.543 / 0.564 | 4.483 |
| rot18 | 4.319 / 5.713 / 0.566 | 4.272 / 6.067 / 0.615 | 4.268 |

Every seed improves all three scores on both pairs at both frequency
spacings. This also holds against the SOFA recordings. For MP5 we use
LS2 as in the article. Its recording matches the measured spectrum.
The plot title says LS1. Using LS1 instead raises the mean absolute
error of `rot9` to 6.382 dB at 1 Hz spacing, above the published
simulation error. The measurement identifies the recorded source,
but cannot resolve which source Treble simulated.

## Controls

These rows use the first seven seeds and the published room
means. Within each row only the material resonance option changes.
The CR4 control uses the input axes as in the matched tail study.

| Grid | Metric | Signed | With resonance |
|---|---|---:|---:|
| CR2 rot9 | EDT | 0.1415 | 0.1301 |
| CR2 rot18 | EDT | 0.1466 | 0.1411 |
| CR2 rot9 | Ts | 9.0319 | 7.2182 |
| CR2 rot18 | Ts | 9.3276 | 8.5340 |
| CR2 rot9 | C50 | 0.6895 | 0.6824 |
| CR2 rot18 | C50 | 0.7438 | 0.7414 |
| CR4 base9 | EDT | 0.1254 | 0.1184 |
| CR4 base9 | Ts | 10.9893 | 10.4633 |
| CR4 base9 | C50 | 0.8482 | 0.8532 |
| CR4 base9 | D50 | 0.0410 | 0.0415 |

The resonance reduces the RMS error in equivalent absorption area
from 0.729 to 0.286 m² for CR2 at nine points per wavelength. Some
bands get worse, including 400 Hz. In CR4 the resonance reduces the
EDT and Ts errors but slightly increases the C50 and D50 errors
against the plots. With and without grid rotation, CR4 EDT errors
agree to four decimal places over the first seven seeds.

The finer CR2 grid improves the transfer scores but gives only a
small EDT lead over Treble against the plot. Against the SOFA mean
it trails at 0.1440 s versus 0.1429 s. The ranking depends on the
grid and reference.

### Initial material estimates

These independent controls use the initial BRAS material estimates
with inference disabled, the manifest seed, a single source height,
the matched Eyring tail and otherwise standard room settings.
We average absolute errors across ten pairs in the three octaves
centred at 125, 250 and 500 Hz around and below the 355 Hz transition.
Each cell gives the signed fit followed by the resonance option.

| Room | T30 (s) | EDT (s) | Ts (ms) | C50 (dB) |
|---|---:|---:|---:|---:|
| CR3 | .372 / .411 | .408 / .413 | 31.35 / 31.34 | 2.231 / 2.247 |
| CR4 | .248 / .228 | .301 / .290 | 18.29 / 18.38 | 1.760 / 1.737 |

Both runs in each room rejected the signed fit for one material and
kept its standard fit. The changes in CR3 and CR4 have opposite signs
for T30 and EDT. Across the four octaves centred at 500 Hz through
4 kHz, the change in mean EDT error is below 0.001 s for both rooms.
These controls have no published Treble reference.

## Reproduction

Follow the [grid study](driver-grid.md#reproduction) for the BRAS
data, CUDA settings and source spectra. Keep the output folder
outside the repository. Set `CR2_SOFA` and `CR4_SOFA` to the two
original Dodecahedron recording files. Use the published room SVGs
and both light-theme CR2 transfer plots.

```bash
export AURALIS_SUBGRID_MAX=450
export AURALIS_SYNTH_BACKEND=cuda AURALIS_CALIBRATION_BACKEND=cuda
for run in 2rot9 2rot18 4rot9 4base9
do
    room=${run%rot*}
    room=${room%base*}
    grid=${run#?}
    sofa="$CR2_SOFA"
    if [ "$room" = 4 ]; then sofa="$CR4_SOFA"; fi
    seeds="1234 2234 3234 4234 5234 6234 7234"
    if [ "$grid" = rot9 ]; then seeds="$seeds 8234 9234 10234 11234 12234 13234 14234"; fi
    for unit in low mid high
    do
        python -m benchmarks.bras.sources.driver_pressure "CR$room" "cr$room.svg" "$OUT/$run" "$sofa" \
            $seeds --eyring-match --grid "$grid" --unit "$unit" --cache-waves --resonance
    done
done
python -m benchmarks.bras.sources.driver_resonance "$OUT" cr2.svg cr4.svg "$CR2_SOFA" "$CR4_SOFA" \
    mp4.svg mp5.svg --workers 4
```

The scorer checks every driver against its stored pressure, checks
the engine settings, and compares the reference arrays with the
original recordings. The tables in `benchmarks/treble/data/` use these files.

- `driver_resonance.csv` includes the mean and spatial spread errors,
  the paired SOFA error and the errors below and above the crossover.
  The margin columns give the range of Treble error minus Auralis
  error when omitting three consecutive bands.
- `driver_resonance_transfer.csv` covers both frequency spacings,
  all ten recordings and both interpretations of the MP5 plot.
- `driver_resonance_fit.csv` gives equivalent absorption areas for
  third-octave centres up to 1.5 times the crossover.

Repeat the following control for CR3 and CR4, setting
`fdtd_resonant_wall_fit` first to false and then to true.
Use a different output file for each run.

```bash
engine='{"eyring_tail":true,"eyring_match":true,"fdtd_signed_wall_fit":true,
         "fdtd_resonant_wall_fit":true}'
python -m benchmarks.bras.rooms.room_protocol CR3 "$OUT/initial3.json" --workers 5 --initial --engine "$engine"
```

</details>

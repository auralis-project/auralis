# Radiation of the three source units

The tests separate the direction of radiation from the phase between the three speaker
units. All three source models improved the three transfer scores at both CR2
positions. The source label at MP5 remains uncertain.

<details class="report">
<summary>Full study and data</summary>

The [room comparison](bras-comparison.md) found a larger error than
Treble on the spatial variation of C50 below 710 Hz in CR2. Above
710 Hz, the variation of centre time was harder to predict. CR4 has
larger errors on the variation of both time metrics in both ranges.

The [reference experiment](driver-resonance.md) uses three independent
omnidirectional drivers with their measured power fractions. Here we
test two assumptions separately. The polar run changes how the mid
and high units radiate. The covariance run tests the effect of phase
between units using the original omnidirectional simulations.

All configurations use the same material tables, positions, wave
settings and fourteen ray seeds. The source inputs are the three
ITA dodecahedron spectra in the
[BRAS source descriptions](https://doi.org/10.14279/depositonce-6726.3).
No room response enters the source calculation. The room tables
already contain some fitted materials. These are sensitivity tests
on two known rooms.

## Polar radiation

Use the vertical axis of the BRAS room manifests. For each of the
181 polar angles, average squared pressure over azimuth, then sum
the three third octaves in each octave. Use the resulting table
in the image and ray calculations. Each table has unit spherical
mean per octave, so the subsequent [power mix](driver-heights.md)
applies the source spectrum only once. The low unit remains
omnidirectional. The wave solver uses a monopole because the
unit-power table gives a first-order weight of one.

The range of the resulting gain over polar angles is 1.16 dB at
1 kHz for the mid unit. For the high unit it is 2.32 dB at 2 kHz
and 2.45 dB at 4 kHz. Azimuth averaging discards the orientation of
the individual faces. This test also leaves the wave-band angular
pattern unresolved.

## Driver covariance

For each third octave let $u$ contain the three complex pressures
in a given direction. The low unit has the same value in every
direction. Form the matrix

$$
C = \frac{\langle u u^H \rangle}{\mathrm{tr}(\langle u u^H \rangle)}.
$$

The brackets denote a spherical average with sine weights on the
one-degree polar grid. Its diagonal gives the three power fractions.
At 160 Hz, the low and mid fractions are 0.918 and 0.082. At 200 Hz
they are 0.263 and 0.737. The corresponding low to mid cross terms
are $-0.036 + 0.216i$ and $0.199 - 0.282i$.

Let $z$ contain the analytic signals for the three band responses
at the receiver. Use the original propagation delays and common
broadband onset. The mean instantaneous energy over a common phase
is $z^T C \overline{z}/2$. Compute it twice, once using just the
diagonal (envelope control) and once using the full matrix.
This separates the change from squared real pressure to envelope
energy from the effect of the cross terms.

For the transfer functions use the complex Fourier coefficients
directly and interpolate matrices linearly in log frequency.
Omitting the cross terms recovers the independent power spectrum.
The matrices describe the source at the band centres. They cannot
recover phase within a third octave or the launch direction of
every path. The experiment assumes the supplied unit phases share
a common reference.

## Spatial variation

Compare population standard deviations over the ten positions.
Each entry is the mean absolute difference over 17 third octaves,
averaged over seeds. Smaller errors are better.

### Against the published measurements

| Metric | Treble | Omni | Polar | Envelope | Covariance |
|---|---:|---:|---:|---:|---:|
| CR2 EDT (s) | 0.0520 | 0.0493 | 0.0493 | 0.0492 | 0.0516 |
| CR2 Ts (ms) | 3.742 | 3.853 | 3.852 | 3.837 | 3.938 |
| CR2 C50 (dB) | 0.515 | 0.588 | 0.586 | 0.586 | 0.569 |
| CR4 EDT (s) | 0.0662 | 0.0822 | 0.0817 | 0.0824 | 0.0850 |
| CR4 Ts (ms) | 5.740 | 7.237 | 7.173 | 7.218 | 7.428 |
| CR4 C50 (dB) | 0.672 | 0.539 | 0.540 | 0.535 | 0.542 |
| CR4 D50 | 0.0302 | 0.0261 | 0.0262 | 0.0259 | 0.0253 |

In CR2 the covariance model reduces the C50 spread error below
710 Hz from 0.901 to 0.865 dB. The envelope control gives 0.898 dB
and Treble gives 0.737 dB. Only one seed out of fourteen improves
the full-band C50 spread error over Treble with the covariance model.

In CR4 the polar model reduces the Ts spread error above 355 Hz
from 4.634 to 4.523 ms. Below 355 Hz the change is from 12.009 to
12.031 ms. In that range the covariance model gives 12.524 ms and
Treble gives 9.011 ms. The two source changes leave the same four
spread curves behind Treble.

### Against the SOFA recordings

| Metric | Treble | Omni | Polar | Envelope | Covariance |
|---|---:|---:|---:|---:|---:|
| CR2 EDT (s) | 0.0519 | 0.0468 | 0.0468 | 0.0466 | 0.0434 |
| CR2 Ts (ms) | 3.930 | 3.635 | 3.636 | 3.619 | 3.342 |
| CR2 C50 (dB) | 0.488 | 0.569 | 0.568 | 0.567 | 0.550 |
| CR4 EDT (s) | 0.0583 | 0.0707 | 0.0703 | 0.0709 | 0.0735 |
| CR4 Ts (ms) | 5.484 | 6.842 | 6.779 | 6.824 | 7.035 |
| CR4 C50 (dB) | 0.666 | 0.509 | 0.508 | 0.502 | 0.462 |
| CR4 D50 | 0.0279 | 0.0227 | 0.0225 | 0.0225 | 0.0216 |

With the covariance model all fourteen seeds improve the spread
of CR2 EDT and Ts over the published simulation when using this
reference. Against the plots the corresponding counts are nine
and two. The apparent spread gains do not imply smaller errors at
individual positions. For example, CR2 Ts RMS error for the paired
recordings increases from 21.216 to 21.558 ms. The covariance model
increases all seven paired RMS errors compared with the omni run.

## Room means and spectra

The following means use the same positions and pressures as the
spread scores. Each cell gives the mean absolute error against the
plotted BRAS mean.

| Metric | Treble | Omni | Polar | Envelope | Covariance |
|---|---:|---:|---:|---:|---:|
| CR2 EDT (s) | 0.1414 | 0.1294 | 0.1293 | 0.1295 | 0.1340 |
| CR2 Ts (ms) | 13.006 | 7.210 | 7.247 | 7.285 | 7.314 |
| CR2 C50 (dB) | 0.858 | 0.682 | 0.690 | 0.686 | 0.660 |
| CR4 EDT (s) | 0.2200 | 0.1228 | 0.1230 | 0.1230 | 0.1232 |
| CR4 Ts (ms) | 16.790 | 10.320 | 10.937 | 10.300 | 10.013 |
| CR4 C50 (dB) | 0.995 | 0.835 | 0.901 | 0.844 | 0.858 |
| CR4 D50 | 0.0490 | 0.0406 | 0.0440 | 0.0410 | 0.0408 |

All seven errors remain smaller than Treble's after averaging
seeds. The original omni model also improves all seven on every
seed. With the polar model only 11 of 14 seeds improve the CR4 C50
mean and 12 improve D50. With covariance, 13 of 14 improve each
of CR2 EDT and CR4 C50. The other five improve in all runs.

For the CR2 transfer functions each cell gives mean absolute error
in dB, RMS error in dB and correlation against the plot from 40 to
200 Hz in 1 Hz steps.

| Model | LS1 to MP4 | LS2 to MP5 |
|---|---:|---:|
| Treble | 4.830 / 6.479 / 0.489 | 4.951 / 7.043 / 0.525 |
| Omni | 4.442 / 5.966 / 0.525 | 4.726 / 6.539 / 0.561 |
| Polar | 4.442 / 5.966 / 0.525 | 4.726 / 6.539 / 0.561 |
| Covariance | 4.413 / 6.010 / 0.523 | 4.811 / 6.643 / 0.555 |

Every seed improves all three scores on both pairs for all three
source models. This holds with the SOFA reference and on a 0.25 Hz
grid. The [MP5 source ambiguity](driver-resonance.md#cr2-transfer-functions)
still applies. We retain the original independent drivers in the
main comparison.

## Reproduction

First run the [resonance experiment](driver-resonance.md#reproduction).
Keep its environment, data paths and the two `rot9` folders under
`OUT`. Set `POLAR` to a separate, empty directory outside the
repository. Reuse the omnidirectional low driver unchanged. The
CR4 mesh uses subdivision factor two at the default subgrid cap
and emits the same warning as the original run.

```bash
seeds="1234 2234 3234 4234 5234 6234 7234 8234 9234 10234 11234 12234 13234 14234"
for room in 2 4
do
    run="${room}rot9"
    mkdir -p "$POLAR/$run"
    cp "$OUT/$run"/CR"$room"-*-low.json "$OUT/$run"/CR"$room"-*-low.npy "$POLAR/$run/"
    sofa="$CR2_SOFA"
    if [ "$room" = 4 ]; then sofa="$CR4_SOFA"; fi
    for unit in mid high
    do
        python -m benchmarks.bras.sources.driver_pressure "CR$room" "cr$room.svg" "$POLAR/$run" "$sofa" \
            $seeds --eyring-match --grid rot9 --unit "$unit" --cache-waves --resonance --polar
    done
done
python -m benchmarks.bras.sources.driver_radiation "$OUT" "$POLAR" cr2.svg cr4.svg "$CR2_SOFA" "$CR4_SOFA" \
    mp4.svg mp5.svg --workers 4
```

Compare the two CSV files written under `POLAR` with `benchmarks/treble/data/`.
The scorer checks driver settings, original measurement arrays and
stored pressures. The `radiation` field identifies each Auralis
model. It stays empty for the common Treble prediction.

- `driver_radiation.csv` includes the mean and spread errors for
  each seed. The last two columns split the spread errors at the
  same crossover as the reference experiment.
- `driver_radiation_transfer.csv` includes both frequency spacings,
  all ten SOFA recordings and the alternate MP5 plot title. The
  envelope control uses the same spectrum as the independent model.

</details>

# Complex binaural covariance

With a measured head, `hrtf_covariance` uses the directions of late reflections to
shape the sound at both ears. It models how the left and right signals vary together.

<details class="report">
<summary>Settings, tests and results</summary>

Set `hrtf_covariance=True` in the engine options with a measured HRTF,
binaural output and `late_anisotropy=True`. Leave `hrtf_late_power` and
`hrtf_spectral_coherence` off. The renderer integrates measured ear powers
and complex cross spectra over 144 solid angle sectors. It weights sectors
by the directional distribution from the ray moments, clipping negative
densities and normalizing the remaining power. The Hermitian matrix square
root colors two independent noise signals. Overlapping sine windows sum to
unit power. Energy matches the echogram in expectation. This replaces the
usual noise energy matching and diffuse head filter for the stochastic field.
It can affect early bins as well as late reverberation.

Mean absolute errors against measured BRAS binaural responses follow.
Each entry compares the default with covariance rendering.

| Room | Early IACC | Late IACC | Full ILD (dB) |
|---|---:|---:|---:|
| CR2 | .1041 / .1162 | .0433 / .0350 | 1.017 / 1.067 |
| CR3 | .1211 / .1390 | .0609 / .0444 | 1.399 / 1.447 |
| CR4 | .0591 / .0690 | .1523 / .1425 | 1.129 / 1.090 |

Late interaural correlation improves in all three rooms. Early correlation
gets worse in all three. No listening test has established a preference.
Run `python -m benchmarks.validation.rendering.spatial_check CR2 out_cr2_cov --covariance` and repeat
without the flag in a fresh directory. For CR3 and CR4 also supply
`--scenes` with the BRAS scene descriptions folder.

Use `hrtf_covariance_mixed=True` instead to retain the standard noise
until the estimated reflection density reaches one arrival per sample.
For a rectangular room the shell at time `t` gives an expected count of
`4 pi c^3 t^2 / (V fs)`. The engine approximates the volume by 85% of
the bounding box volume. Independent tails crossfade at constant expected
power from one to two arrivals per sample. This heuristic depends on sample
rate and can delay the transition substantially in large rooms. It computes
both tails. Use `--mixed` to reproduce the following results.

| Room | Early IACC | Late IACC | Full ILD (dB) |
|---|---:|---:|---:|
| CR2 | .1041 | .0347 | 1.024 |
| CR3 | .1211 | .0609 | 1.399 |
| CR4 | .0591 | .1523 | 1.129 |

The mixed option preserves the early scores to four decimals but gives
little change in the two larger rooms.

## Perceptual mixing

Use `hrtf_perceptual_mixing=True` in a closed room with a measured
head and directional moments. Keep `hrtf_covariance_mixed` off. Both
options mix independent tails and leave the deterministic events alone.

The fade starts 50.1 + 0.0117 V milliseconds after the direct flight time.
This is the 95th percentile model from
[Perceptual evaluation of physical predictors of the mixing time](https://pub.dega-akustik.de/DAGA_2010/data/articles/000278.pdf#page=2).
The renderer fades over one mean free flight time, 4 V / (S c) seconds.
It estimates the volume V in cubic metres and area S in square metres from
the convex hull. This keeps the timing independent of orientation and sample
rate. The hull can overestimate the volume of a concave room. The model
was developed for mostly rectangular rooms. Its percentile does not
predict listener preference for the rendered responses.

## Angular reconstruction

Set `hrtf_entropy=True` to reconstruct a positive angular density before
computing the complex ear covariance. This also enables covariance rendering.
Combine it with `hrtf_perceptual_mixing=True` to use it only in the late tail.
The tracer supplies spherical harmonic moments of degrees 1, 2 and 4.
The reconstruction leaves degree 3 unconstrained. It maximizes entropy
relative to the spherical quadrature weights, with a quadratic penalty
on the dual coefficients. The penalty weight is 1 / (4 π N) for N sectors
to keep the solution finite between grid directions.

Run `python -m benchmarks.validation.rendering.diffuse_check PATH` on the measured FABIAN head file
in NPZ format. The test withholds 2,390 directions from the head used
for synthesis. For a single arrival it tests each withheld direction.
For multiple incoherent arrivals it draws 256 mixtures per size with
uniform random power fractions on the simplex. The reference sums the
withheld ear powers and complex cross spectra. Results are mean absolute
errors over octaves from 500 Hz to 8 kHz. Each pair compares clipping
with entropy reconstruction.

| Arrivals | ILD (dB) | Complex coherence |
|---:|---:|---:|
| 1 | 6.047 / 0.685 | .623 / .312 |
| 2 | 3.824 / 0.575 | .428 / .220 |
| 8 | 1.363 / 0.353 | .226 / .158 |
| 32 | 0.422 / 0.272 | .106 / .098 |

These tests isolate angular reconstruction. In a room, the image sources
already carry directional HRTFs. Only the stochastic part uses the new
angular model.

## Paired room runs

The next table averages absolute errors over seeds 1234, 1235 and 1236.
Each run covers five sources at the measured head position. Entries
compare the standard renderer, covariance from the start, and covariance
with perceptual mixing. All three use the same material inputs. The
covariance columns here use clipping.

| Room | Early IACC | Late IACC | Full ILD (dB) |
|---|---:|---:|---:|
| CR2 | .1113 / .1174 / .1113 | .0390 / .0387 / .0375 | 1.000 / 1.009 / .966 |
| CR3 | .1205 / .1322 / .1205 | .0632 / .0503 / .0588 | 1.431 / 1.461 / 1.401 |
| CR4 | .0644 / .0733 / .0644 | .1481 / .1441 / .1477 | 1.117 / 1.153 / 1.140 |

Perceptual mixing keeps the mean early errors unchanged to four decimals.
Individual runs vary. The late error decreases against the standard
renderer in five of nine room and seed combinations. Full ILD improves
on average in CR2 and CR3 but gets worse in CR4. With mixing, switching
from clipping to entropy changes mean late IACC error by less than .0001
in every room. The improvement in the isolated arrival test does not
carry over to these room averages.

```bash
python -m benchmarks.validation.rendering.spatial_check CR2 paired --seeds 1234 1235 1236
python -m benchmarks.validation.rendering.spatial_check CR2 angular --seeds 1234 1235 1236 --entropy
```

Use a fresh directory per command. For CR3 and CR4 pass `--scenes` as
above. The second command compares entropy with and without perceptual
mixing. See `benchmarks/validation/rendering/data/spatial_rooms.csv` for these 45 runs, including
the errors in the 80–200, 200–500 and 500–1000 ms windows after onset.
The labels `mixed` and `mixed_entropy` in that file use perceptual mixing.

</details>

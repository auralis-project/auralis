# Decay before and after rendering

Does rendering change the decay time? This test follows the same sound from ray
energies to the final signal. It uses ten source and listener pairs per room with the
wave solver off.

<details class="report">
<summary>Settings, tests and results</summary>

Run `python -m benchmarks.validation.rendering.decay_check decay.csv --workers 5` for the two rooms.
The reference run of this check uses `AURALIS_SYNTH_BACKEND=cuda`.
The script checks octave absorption and scattering when building the scene.
It runs ten pairs per room with 1.2 million rays, a 0.15 m receiver and
all candidate planes. It disables the wave band to isolate the geometrical
path. The manifest case uses the BRAS fitted estimates. The chart case
replaces only the listed absorption curves with the published table.
In CR4, linoleum, white panels and wood panels keep their BRAS values.

The columns in `benchmarks/validation/rendering/data/decay_rooms.csv` give mean times in seconds.
Both fits use the same regression on the integrated energy decay.
T30 uses -5 to -35 dB and EDT uses -0.5 to -10 dB. The echogram includes
direct sound, deterministic reflections and stochastic energy. The rendered
response uses the omnidirectional channel and octave filters. Differences
between the two include filtering and interference.

The table gives the mean signed difference from measurements in seconds.
Each octave from 500 Hz through 4 kHz has equal weight. Positive values
mean that the simulation decays too slowly.

| Room | Materials | T30 echogram | T30 rendered | EDT echogram | EDT rendered |
| --- | --- | ---: | ---: | ---: | ---: |
| CR2 | Manifest | +0.058 | +0.062 | +0.089 | +0.063 |
| CR2 | Chart | +0.032 | +0.043 | +0.064 | +0.040 |
| CR4 | Manifest | +0.229 | +0.249 | +0.199 | +0.186 |
| CR4 | Chart | +0.275 | +0.309 | +0.247 | +0.243 |

At 1 kHz in CR4 with the chart, T30 is 2.530 s in the echogram and
2.497 s after rendering. The measured value is 2.092 s. Most of the
difference is already present in the geometrical simulation. This check
cannot separate errors in the scene inputs from errors in propagation.

</details>

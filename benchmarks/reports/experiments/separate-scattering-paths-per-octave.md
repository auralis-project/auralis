# Separate scattering paths per octave

By default all seven octaves share a ray path. With `octave_scattering`, each band gets
its own paths. Changing the scattering in one band then leaves the others alone.

<details class="report">
<summary>Settings, tests and results</summary>

Set `engine={"octave_scattering": True}` in a simulation or use
`BakeConfig(octave_scattering=True)`. The default shares a path across the seven
octaves. A diffuse or specular bounce then depends on the mean scattering across
bands. This can change the energy in one octave when only the other six change.

The option traces each octave with its own losses, scattering and source directivity.
Each octave starts with the same random seed. The image sources and wave solver
stay unchanged. The option applies to point receivers, grids and moving sources.
Each band uses `n_rays` paths. The trace statistics count all seven batches.
The time estimate charges the full broadband cost for each path, so it can be high.

## Reflection from one floor

Run `python -m benchmarks.validation.rendering.scattering_check floor.csv --cuda` from an installed checkout.
Omit `--cuda` for the native CPU tracer. Only the floor reflects in an 8 by 8 by 4 m
box. The source and receiver are 2 m apart and both 1 m above the floor.
Scattering rises in equal steps from zero at 125 Hz to one at 8 kHz.
The test disables reflection-based scattering and excludes the direct path.
The reference combines the solid angle of the reflected receiver sphere with
a numerical integral of Lambertian reflection over the floor.

The table gives mean absolute relative energy error over seven octaves and three
seeds on CUDA. The raw energies are in `benchmarks/validation/rendering/data/scattering_floor.csv`.

| Path selection | Total paths per seed | Error |
|---|---:|---:|
| Shared | 2,000,000 | 24.42% |
| Separate, similar path count | 1,999,998 | 2.77% |
| Separate, same rays per octave | 14,000,000 | 0.74% |

## Room decay and clarity

The room runs keep the original materials and reflection-based scattering.
Run `benchmarks/bras/rooms/room_protocol.py` for CR1 and CR3 with and without
`--engine '{"octave_scattering":true}'`. For CR2 and CR4 use the chart and SOFA
inputs of [Wave and rendering options](../validation/solver-options.md) with `benchmarks/bras/rooms/room_curves.py` and repeat with
`--octave-scattering`. All runs used `--workers 5` on one GB200 per run.
Both CR4 runs reached the subgrid memory limit and used subdivision factor two.

Each entry gives the shared result followed by the separate result.
Errors are mean absolute differences from the recordings by position and octave
from 500 Hz through 4 kHz. CR1 has four pairs and the others have ten each.
See `benchmarks/validation/rendering/data/scattering_rooms.csv` for signed biases and further metrics.
To rebuild this table, pass all eight result files to
`python -m benchmarks.validation.rendering.scattering_check rooms.csv --rooms run_*.json`.
The elapsed times include the wave solver on a shared node.

| Room | T30 (ms) | EDT (ms) | C50 (dB) | Time (s) |
|---|---:|---:|---:|---:|
| CR1 | 354 / 349 | 378 / 357 | 1.798 / 1.717 | 21.1 / 24.2 |
| CR2 | 122 / 117 | 106 / 103 | .771 / .772 | 18.6 / 23.9 |
| CR3 | 131 / 144 | 140 / 153 | 1.241 / 1.236 | 20.6 / 26.4 |
| CR4 | 310 / 308 | 292 / 308 | 1.220 / 1.209 | 39.2 / 48.8 |

The CR4 T30 bias stays close to +0.31 s. The large improvement for one reflection
does not carry over to all rooms. The comparison with published Treble curves
uses errors on room means, which can hide errors at individual seats.

| Mean curve error | Published Treble | Shared | Separate |
|---|---:|---:|---:|
| CR2 EDT (s) | .141 | .166 | .166 |
| CR2 Ts (ms) | 13.01 | 8.65 | 8.55 |
| CR2 C50 (dB) | .858 | .780 | .778 |
| CR4 EDT (s) | .220 | .334 | .338 |
| CR4 Ts (ms) | 16.79 | 23.03 | 23.25 |
| CR4 C50 (dB) | .995 | 1.344 | 1.315 |
| CR4 D50 | .049 | .064 | .063 |

Auralis has smaller errors for CR2 Ts and C50. The published curves have smaller
errors for CR2 EDT and all four CR4 quantities. These data do not establish an
overall advantage for either engine across rooms.

</details>

(simulation-settings)=
# Choose a simulation mode

## Modes

| Use this mode | When you want to |
| --- | --- |
| `survey` | Check a scene quickly with rays and image sources. |
| `default` | Include a wave solver at low frequencies with an automatic crossover. |
| `advanced` | Set the crossover or response length yourself. |

Use the [room](materials.md) and [positions](sources-receivers.md) from the previous steps.
Check the estimated run time before starting a large job.

```python
sim = auralis.Simulation(room, [talker], [listener], mode="survey")
print(sim.estimate())
results = sim.run()
```

[Read the results](results.md) or [listen on headphones](listening.md).

## Main settings

<details>
<summary>Compare the settings and their defaults</summary>

| Setting | Default | Meaning |
|---|---|---|
| Transition frequency | automatic | Below it, the wave solver. Above it, the geometrical solver. |
| IR length | automatic | Length of the impulse responses, in seconds |
| Stop decay | automatic | Or ask for a response long enough for every band to decay by this many dB |
| Solvers | both | Both (hybrid), wave solver only, or geometrical only |
| Image source order | 2 | Reflection order of the image sources |
| Rays | 200 000 | Number of rays per source |
| Diffraction | on | Edge diffraction (UTD), one edge per path |
| Conformal correction | on | True wall positions in the wave grid (see {doc}`../engine/wave-solver`) |
| Open scene | automatic | Declare an object in free field, a street or an outdoor space. Image sources then use spherical-wave reflections (see {doc}`../engine/outdoor-ground`). |
| Temperature, humidity | 20 °C, 50 % | Air absorption and speed of sound |
| Head | Model | The head for binaural output (Model or FABIAN) |
| Ambisonic order | 2 | Order of the Ambisonics responses, 1 to 10 (4 to 121 channels). See {doc}`../engine/binaural-ambisonics`. |
| Speech level, speech effort, background noise | talker, normal, none | Used for the STI. See {doc}`results` |
| Size-dependent scattering | on | See {doc}`materials` |

</details>

## The transition frequency

In automatic mode, Auralis takes the highest transition frequency that a
compute budget allows, up to 1 kHz. The budget keeps the run time and the
memory reasonable. In a room, the transition never goes below the Schroeder
frequency, where the room modes start to overlap.

The grid step of the wave solver is about c / (13.5 fc). Twice the transition
frequency means eight times more cells and twice as many time steps. The
cost grows fast.

## Run time and memory

Call `sim.estimate()` before a large run. The estimate reports the time for
the pairs and the wave solver separately. The `memory` field includes the
estimated number of cells, the memory needed on the host and the GPU,
and the reason for a refusal if the grid is too large.

Auralis can compute the wave band for many receivers on one grid. For many
sources and few listeners it can also run the solver from the receiver
probes and use reciprocity. See {doc}`../engine/wave-solver` and
{doc}`../engine/large-scenes` for details.

# Simulation settings

## Modes

| Mode | What it does |
|---|---|
| Survey | Geometrical solver only (image sources and rays). Fast. The response length comes from the estimated reverberation time. |
| Default | Hybrid. The wave solver runs below a proposed transition frequency, the geometrical solver above. Needs a closed model or an open scene. |
| Advanced | Full control over every setting below. |

Start with Survey to check your model and your materials. Then use Default or
Advanced for the final results.

## Main settings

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
| Ambisonic order | 2 | Order of the Ambisonics responses, 1 to 5 (4 to 36 channels). See {doc}`../engine/binaural-ambisonics`. |
| Speech level, speech effort, background noise | talker, normal, none | Used for the STI. See {doc}`results` |
| Size-dependent scattering | on | See {doc}`materials` |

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

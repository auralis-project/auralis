# Simulation

```{eval-rst}
.. autoclass:: auralis.Simulation
   :no-members:
```

[Room](rooms.md) · [Source and Receiver](positions.md) · [Results](results.md) ·
[All functions](index.md)

```python
import auralis

room = auralis.Room.shoebox((7, 5, 3), materials="plaster")
source = auralis.Source((1, 2, 1.6), name="talker", directivity="voice")
receiver = auralis.Receiver((5, 2, 1.2), name="seat")
sim = auralis.Simulation(room, [source], [receiver], mode="survey")
results = sim.run()
print(results["talker", "seat"]["T30"])
```

| Parameter | Meaning |
| --- | --- |
| `room` | A {py:class}`~auralis.Room` with a material on every layer. |
| `sources`, `receivers` | Lists of [sources and receivers](positions.md) or XYZ positions in m. |
| `pairs` | List of `(source_name, receiver_name)` tuples. `None` selects all combinations. |
| `mode` | `"survey"` for rays, `"default"` for waves and rays, `"advanced"` for manual settings. |
| `transition_hz`, `ir_length` | Crossover in Hz and response length in seconds. Advanced mode only. |
| `temperature_c`, `humidity_percent` | Air temperature in °C and relative humidity in percent. |
| `open_scene` | `True` for outdoor propagation. `None` detects open meshes. |
| `ambisonic_order` | Order 1 to 10. Order 2 saves nine channels. |
| `head` | Default head for receivers. Use `"model"`, `"fabian"` or a head file. |
| `**settings` | [Mode settings](../user-guide/simulation-settings.md) or individual engine fields. |
| `engine` | A dict of [overrides](../reference/settings.md) applied last, e.g. `{"seed": 7}`. |

## Estimate and run

```{eval-rst}
.. automethod:: auralis.Simulation.estimate
```

`gpu=None` detects the GPU. Use `False` to estimate CPU time.
`gpus` takes a device count or `"auto"`. It only changes the estimate.

Returns a dict with `n_pairs`, `total_s`, `pairs_s`, `wave_s` and `ir_length_s`.
For wave runs, `memory` gives the grid size and memory in GB, `wave_runs` gives
the solve counts and `transition_hz` gives the crossover. Otherwise these three are `None`.

```python
cost = sim.estimate()
print(cost["n_pairs"], cost["total_s"])
```

```{eval-rst}
.. automethod:: auralis.Simulation.run
```

Returns {py:class}`~auralis.Results`. Each selected pair has one
{py:class}`~auralis.PairResult`. Check `results.meta["wave_failed"]` for pairs
that fell back to rays.

| Parameter | Meaning |
| --- | --- |
| `progress` | `True` prints stages, `False` hides them. A callback takes `(fraction, stage)`. |
| `keep_bake_results` | Keep events and energy curves in `pair.bake_result`. Uses more memory. |
| `pair_workers` | Maximum processes rendering pairs at once. Capped at the pair count. |
| `pair_gpus` | Visible GPU IDs for tracing pairs. Workers cycle through this list. |
| `source_gpus` | Visible GPU IDs for independent wave solves. One process per GPU. |
| `dg` | Use `auralis.engine.wave.dg.DGOptions` for a tetrahedral wave mesh. Requires a wave band. |

### Parallel runs

In a script, put the run inside a main guard. These four pairs use two workers
per GPU. The example uses `room` and `source` from above.

```python
if __name__ == "__main__":
    seats = [auralis.Receiver((x, 2, 1.2)) for x in (2, 3, 4, 5)]
    batch = auralis.Simulation(room, [source], seats, mode="survey")
    results = batch.run(pair_workers=4, pair_gpus=[0, 1])
```

- **Many pairs**. Set `pair_workers` to a positive integer. With `pair_gpus`,
  each listed GPU needs at least one pair and one worker. GPU tracing is required.
- **Many sources**. Use `sim.run(source_gpus=[0, 1])` with GPU FDTD and
  `wave_reciprocal=False` on `Simulation`. Each source uses one GPU for all
  its receivers. This excludes `"survey"` and `dg`.
- **One large grid**. Run `AURALIS_FDTD_GPUS=0,1 python scene.py` to divide
  one FDTD grid between two GPUs. Leave `source_gpus` unset. Using both raises
  `ValueError`.

GPU IDs start at zero within the devices visible to the process.
Use distinct IDs in each list. The source and pair lists are independent.

## Parameter sweeps

```{eval-rst}
.. automethod:: auralis.Simulation.sweep
```

`name` labels the study. Use `batch_positions=False` to run position changes separately.
[Study results and examples](studies.md)

## Manifests and settings

```{eval-rst}
.. automethod:: auralis.Simulation.from_manifest

.. automethod:: auralis.Simulation.manifest

.. autoproperty:: auralis.Simulation.mode

.. autoproperty:: auralis.Simulation.config
```

## Installation

```{eval-rst}
.. autofunction:: auralis.info
```

```python
info = auralis.info()
print(info["version"], info["native"]["available"], info["cuda"]["gpu_available"])
```

## Rigid sphere in free field

```python
import numpy as np
from auralis import rigid_sphere_response

angles = np.linspace(0, np.pi, 48)
pressure = rigid_sphere_response([250, 2300, 7750], angles, 0.0875, 0.30, 0.13)
```

Angles run from the source side to the shadow side.
The result includes the direct sound and the scattered field.

```{eval-rst}
.. autofunction:: auralis.rigid_sphere_response
```

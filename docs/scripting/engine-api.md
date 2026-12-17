# auralis.engine

## Render one pair

```python
import numpy as np
from auralis.engine import BakeConfig, ReceiverDef, SourceDef, bake, make_shoebox

scene = make_shoebox((12, 8, 4), wall_material="brick",
                     floor_material="parquet", ceiling_material="acoustic_tile")
source = SourceDef("S1", np.array([2.0, 3.0, 1.5]))
listener = ReceiverDef("R1", np.array([8.0, 4.0, 1.2]))
config = BakeConfig(ambisonic_order=2, fdtd=True)
result = bake(scene, source, listener, config)
```

```{eval-rst}
.. autofunction:: auralis.engine.pipeline.bake

.. autofunction:: auralis.engine.pipeline.bake_pair
```

| Field | Content |
|---|---|
| `ir` | Binaural impulse response, shape (n, 2) |
| `fs` | Sample rate |
| `ambi` | Ambisonics response, shape (n, channels), when `ambisonic_order > 0` |
| `metrics` | Parameters from the echogram, levels G and SPL |
| `events` | The direct sound, image sources and diffraction paths |
| `hist_total` | The echogram, per octave band |
| `omni_parts` | The omni response of each solver before the crossover |
| `stats`, `timings` | What ran, and how long it took |

Pass a `progress(fraction, stage)` callback to follow a run. Returning
`False` stops the run with `KeyboardInterrupt`.

## Configuration

[All BakeConfig fields](../reference/settings.md)

```{eval-rst}
.. py:class:: auralis.engine.config.BakeConfig

   Use keyword arguments to override the defaults, e.g. ``BakeConfig(n_rays=50000)``.

.. autoclass:: auralis.engine.config.BakeResult
   :no-members:

.. autoclass:: auralis.engine.config.SourceDef
   :no-members:

.. autoclass:: auralis.engine.config.ReceiverDef
   :no-members:
```

## SceneData

```{eval-rst}
.. autoclass:: auralis.engine.geometry.SceneData
   :members: from_materials

.. autofunction:: auralis.engine.geometry.make_shoebox

.. autofunction:: auralis.engine.geometry.add_box

.. autofunction:: auralis.engine.geometry.box_triangles

.. autofunction:: auralis.engine.acoustics.materials.get_preset

.. autofunction:: auralis.engine.project.build_scene

.. autofunction:: auralis.engine.project.build_config
```

## Multiple receivers

```python
from auralis.engine import precompute_low_bands

receivers = [listener, ReceiverDef("R2", np.array([6.0, 2.0, 1.2]))]
low = precompute_low_bands(scene, source, receivers, config)
results = {r.name: bake(scene, source, r, config, low_band=low.get(r.name))
           for r in receivers}
```

Each entry in `low` holds the impulse response, solver details and crossover
frequency in Hz. A missing entry means the wave run failed for that receiver.
Using `low.get(r.name)` lets `bake` retry it.

```{eval-rst}
.. autofunction:: auralis.engine.pipeline.precompute_low_bands

.. autofunction:: auralis.engine.pipeline.source_low_bands

.. autofunction:: auralis.engine.pipeline.ensemble_low_bands

.. autofunction:: auralis.engine.pipeline.wave_plan

.. autofunction:: auralis.engine.pipeline.reciprocal_low_bands

.. autofunction:: auralis.engine.pipeline.estimate_max_time
```

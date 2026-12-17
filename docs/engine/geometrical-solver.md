# Geometrical solver

You hear a clap directly, then hear it reflected by nearby walls.
Later, many reflections blend into reverberation.

| Part of the sound | How Auralis models it |
| --- | --- |
| Early reflections | Mirror the source in each wall to find the delay and direction. |
| Sound around an edge | Trace paths that bend around the obstacle. |
| Late reverberation | Follow rays and collect the energy that reaches the listener. |

**Survey** uses this solver across the full range.
**Default** blends it with the [wave solver](wave-solver.md) at the [crossover](hybrid.md).

[Ray count and accuracy](../validation/exact-solutions.md#ray-count).

## Reflections

```{eval-rst}
.. autofunction:: auralis.engine.geometrical.ism.compute_image_sources
```

## Diffraction

```{eval-rst}
.. autofunction:: auralis.engine.geometrical.diffraction.compute_diffraction

.. autofunction:: auralis.engine.geometrical.diffraction.compute_double_diffraction
```

## Ray count

Use `n_rays` for the number of rays per source. Set `seed` to repeat a run.

```python
sim = auralis.Simulation(room, [source], [receiver], mode="survey",
                         engine={"n_rays": 200000, "seed": 7})
```

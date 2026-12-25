# Geometrical acoustics

| Contribution | Method |
| --- | --- |
| Early specular reflections | Image sources with path visibility checks |
| Edge diffraction | Diffracted paths around edges |
| Late reverberation | Stochastic ray tracing and energy accumulation |

Survey mode uses geometrical acoustics across the full band. Default mode uses
it above the [crossover](hybrid.md). See [ray convergence](../validation/exact-solutions.md#ray-count).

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

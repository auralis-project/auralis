# Joining the two bands

The crossover sets how much each solver contributes at each frequency.
The wave filter fades out as the ray filter fades in. Their gains add up to one.

![Wave and ray filter gains with a 500 Hz crossover](../figures/crossover.svg)

At **500 Hz** in this example, the gains are equal. When the two solvers agree,
the blend keeps the same amplitude.

In **Default** mode Auralis chooses the frequency. Use **Advanced** to set it
yourself.

```python
sim = auralis.Simulation(room, [source], [receiver], mode="advanced", transition_hz=500)
pair = sim.run()[0]
print(pair.transition_hz)
```

`pair.solver_omni["wave"]` and `pair.solver_omni["geo"]` hold the separate
responses before filtering. `pair.omni` holds the combined signal.

## Crossover filters

```{eval-rst}
.. autofunction:: auralis.engine.wave.fdtd.design_crossover

.. autofunction:: auralis.engine.wave.fdtd.fuse_low_high
```

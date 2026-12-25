# Crossover

A complementary pair of filters combines the pressure spectra of the wave and
geometrical solvers.

$$
P(f) = H_{\mathrm{LP}}(f)P_{\mathrm{wave}}(f)
     + [1-H_{\mathrm{LP}}(f)]P_{\mathrm{geo}}(f).
$$

![Filter gains for a 500 Hz transition](../figures/crossover.svg)

At the transition both gains are 0.5. Equal complex pressures reconstruct exactly.
A phase difference can reduce the combined magnitude.

## Transition frequency

Default mode estimates the transition. In advanced mode, specify it in Hz.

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

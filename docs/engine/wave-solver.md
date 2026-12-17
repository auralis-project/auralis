# Wave-based solver (FDTD)

In a room, bass can sound loud at one seat and weak at the next.
The wave solver tracks pressure on a grid to capture these differences.

![Room modes compared with the exact frequencies of a box](../figures/verification/box_modes.png)

The peaks are room modes. In a simple box, we can calculate where they
should fall and [check the solver](../validation/exact-solutions.md#wave-solver).

With a 500 Hz crossover, each grid cell is about **5 cm** wide at the default
resolution. A finer grid takes more memory. [Check the cost](large-scenes.md).

## Low frequencies

```{eval-rst}
.. autofunction:: auralis.engine.wave.fdtd.run_low_band
```

## Grid and surfaces

```{eval-rst}
.. autofunction:: auralis.engine.wave.fdtd.voxelize

.. autofunction:: auralis.engine.wave.fdtd.surface_taps
```

## Multiple sources

`wave_reciprocal=None` chooses the smaller number of solves. Use `False` to
solve from each source or `True` to solve from the listener probes.
{py:func}`~auralis.engine.pipeline.wave_plan` reports both counts.

[Grid settings](../reference/settings.md) · [Parallel runs](../scripting/python-api.md#parallel-runs)

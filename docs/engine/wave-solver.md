# Wave solver (FDTD)

The finite-difference time-domain solver discretizes the acoustic wave equation
on a Cartesian grid. For transition frequency $f_c$, sound speed $c$ and $N$
points per wavelength, the target spacing is

$$
h = \frac{c}{1.5\,N f_c}.
$$

With $c=343$ m/s, $N=9$ and $f_c=500$ Hz, $h$ is approximately 51 mm.

![Numerical and analytical eigenfrequencies of a rectangular room](../figures/verification/box_modes.png)

[Stability and dispersion](equations.md#stability-and-dispersion) ·
[Modal errors](../validation/exact-solutions.md#wave-solver) · [Memory](large-scenes.md)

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

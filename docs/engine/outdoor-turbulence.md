# Turbulence

Small changes in wind and temperature make distant sounds fluctuate.

- Dips from [ground reflections](outdoor-ground.md) become less pronounced.
- Some energy reaches listeners behind screens.
- The level changes over time.

Turbulence is **off by default**. `BakeConfig.turbulence` controls the first
two effects. Moving audio can use a separate time series for the third.

## Turbulence settings

```python
from auralis.engine.pipeline import BakeConfig

cfg = BakeConfig(turbulence={"mu2": 1e-6, "scale": 1.0})
cfg = BakeConfig(weather={"gradient": -0.1},
                 turbulence={"sigma_wind": 0.5, "scale": 2.0, "shadow_floor": True})
```

```{eval-rst}
.. autoclass:: auralis.engine.propagation.turbulence.Turbulence
   :no-members:
```

## Coherence and scattering

```{eval-rst}
.. autofunction:: auralis.engine.propagation.turbulence.coherence

.. autofunction:: auralis.engine.propagation.turbulence.spherical_correlation

.. autofunction:: auralis.engine.propagation.turbulence.mean_square_two_path

.. autofunction:: auralis.engine.propagation.turbulence.cross_section

.. autofunction:: auralis.engine.propagation.turbulence.scattered_floor
```

## Time series

```{eval-rst}
.. autofunction:: auralis.engine.propagation.turbulence.fluctuation_series

.. autofunction:: auralis.engine.propagation.turbulence.render_fluctuating
```

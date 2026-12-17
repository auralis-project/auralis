# Source directivity

## Presets

```python
from auralis.engine import get_directivity

pattern = get_directivity("cardioid")
print(pattern.amp(1.0))  # on-axis gain by octave
```

```{eval-rst}
.. autoclass:: auralis.engine.acoustics.directivity.Directivity
   :no-members:

.. autofunction:: auralis.engine.acoustics.directivity.get_directivity
```

## Cabinet geometry

Give the cabinet width, height and depth in metres. Each driver has a diameter,
two coordinates on the front panel and a frequency range in Hz.

```python
from auralis.engine.acoustics import radiator

drivers = [radiator.Driver("woofer", 0.088, 0.0, -0.026, (None, 3000.0)),
           radiator.Driver("tweeter", 0.0235, 0.0, 0.062, (3000.0, None))]
directivity, record, far = radiator.cabinet_directivity(
    0.151, 0.230, 0.142, drivers, dx=0.002, edge_radius=0.015, name="My monitor")
```

```{eval-rst}
.. autofunction:: auralis.engine.acoustics.radiator.cabinet_directivity

.. autofunction:: auralis.engine.acoustics.radiator.far_field

.. autofunction:: auralis.engine.acoustics.radiator.sphere_cap_far_field
```

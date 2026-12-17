# Outdoor ground

Sound reaches the listener along two paths, directly and by reflection
from the ground. At some frequencies the waves cancel, leaving a dip in level.

![Interference between direct sound and a ground reflection](../figures/verification/ground_effect.png)

Over grass, the dip often falls between **200 Hz and 1 kHz**.
Its position depends on the ground, the heights and the distance.

[Check the ground model](../validation/exact-solutions.md#reflections-and-diffraction).

## Ground classes

```python
from auralis.engine.propagation import ground

spec = ground.ground_spec("C")
```

```{eval-rst}
.. autofunction:: auralis.engine.propagation.ground.ground_spec
```

| Class | Flow resistivity (kPa·s/m²) | Ground |
|---|---|---|
| A | 12.5 | Very soft (snow or moss-like) |
| B | 31.5 | Soft forest floor (short, dense, heather-like or thick moss) |
| C | 80 | Uncompacted, loose ground (turf, grass, loose soil) |
| D | 200 | Normal uncompacted ground (forest floors, pasture field) |
| E | 500 | Compacted field and gravel (compacted lawns, park area) |
| F | 2000 | Compacted dense ground (gravel road, parking lot) |
| G | 20000 | Hard surface (dense asphalt, concrete, water) |

```{eval-rst}
.. autofunction:: auralis.engine.propagation.pe.ground_admittance
```

## Screens

Set `diffraction=True` for edge paths. Use `diffraction_order2=True` to include
paths over two parallel edges. A ground reflection can occur on either side
of the screen. [Engine settings](../reference/settings.md)

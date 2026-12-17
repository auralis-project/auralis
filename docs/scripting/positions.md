# Source and Receiver

```python
from auralis import Source, Receiver

talker = Source((1, 2, 1.6), name="talker", directivity="voice")
seat = Receiver((5, 2, 1.2), name="seat", azimuth_deg=180)
```

Both classes take `position=(x, y, z)` in metres with Z up. Names must be unique
within each list. Names start at `S1` and `R1` by default.

Use `forward=(x, y, z)` for a nonzero direction vector or set `azimuth_deg` and
`elevation_deg`. Combining the two forms raises `ValueError`. The default is +X.
An azimuth of 90° points along +Y.

## Source

```{eval-rst}
.. autoclass:: auralis.Source
   :no-members:
```

| Parameter | Meaning |
| --- | --- |
| `directivity` | `None` or `"omni"` for all directions, a preset or a `Directivity`. |
| `gain_db` | Level offset in dB. |
| `spl_1m` | On-axis sound pressure level at 1 m, in dB SPL. |
| `position_low` | Optional XYZ position for the wave solver, in metres. |

Use `auralis.engine.DIRECTIVITY_NAMES` to list presets. See
{py:func}`~auralis.engine.acoustics.directivity.get_directivity`.

## Receiver

```{eval-rst}
.. autoclass:: auralis.Receiver
   :no-members:
```

`head=None` inherits the simulation head. Choose `"model"` for a spherical head,
`"fabian"` for the installed measured head, or pass a head file path (`.npz`).
Orientation sets the direction the listener faces.

## Engine objects

```{eval-rst}
.. automethod:: auralis.Source.engine_def

.. automethod:: auralis.Receiver.engine_def
```

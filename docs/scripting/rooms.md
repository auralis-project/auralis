# Room and Material

## Room

```python
from auralis import Room

room = Room.shoebox((7, 5, 3), materials="plaster")
room.set_material("floor", "parquet")
print(room.volume, room.layer_areas)
```

```{eval-rst}
.. autoclass:: auralis.Room
   :no-members:
```

### Constructors

These methods return a `Room`. For files, see [formats and units](models.md).

```{eval-rst}
.. automethod:: auralis.Room.shoebox

.. automethod:: auralis.Room.from_file

.. automethod:: auralis.Room.from_model

.. automethod:: auralis.Room.from_manifest
```

### Layers

```{eval-rst}
.. autoproperty:: auralis.Room.layers

.. autoproperty:: auralis.Room.materials

.. autoproperty:: auralis.Room.missing_materials

.. automethod:: auralis.Room.set_material

.. automethod:: auralis.Room.set_materials

.. automethod:: auralis.Room.check_materials
```

Both setters update the room in place. An unknown layer raises `KeyError`.

### Geometry

```{eval-rst}
.. autoproperty:: auralis.Room.triangles

.. autoproperty:: auralis.Room.face_areas

.. autoproperty:: auralis.Room.area

.. autoproperty:: auralis.Room.layer_areas

.. autoproperty:: auralis.Room.bbox

.. autoproperty:: auralis.Room.is_closed

.. autoproperty:: auralis.Room.volume

.. automethod:: auralis.Room.reverberation_estimate
```

## Material

Each constructor returns a `Material`. Use one coefficient for every band or
seven values from 125 Hz to 8 kHz.

```python
from auralis import Material

wool = Material.porous(sigma=10000, thickness_mm=50, air_gap_mm=100)
room.set_material("ceiling", wool)
```

```{eval-rst}
.. autoclass:: auralis.Material
   :members: porous, from_library, from_entry, from_manifest_entry, entry, manifest_entry
```

[Search the material library](materials-library.md)

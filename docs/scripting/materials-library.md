# auralis.materials

## get() and search()

```python
from auralis import materials

for entry in materials.search("carpet", include_local=False):
    print(entry.id, entry.absorption)
```

```{eval-rst}
.. autofunction:: auralis.materials.get

.. autofunction:: auralis.materials.search

.. autofunction:: auralis.materials.all

.. autofunction:: auralis.materials.categories

.. autofunction:: auralis.materials.libraries

.. autofunction:: auralis.materials.reload
```

## LibraryMaterial

```{eval-rst}
.. autoclass:: auralis.materials.LibraryMaterial
   :members: absorption_full, to_dict
```

| Field | Content |
|---|---|
| `id`, `name` | Identifier and display name |
| `library`, `category` | Where it comes from, and its group |
| `absorption` | Seven random-incidence absorption values, 125 Hz to 8 kHz |
| `absorption_63` | The value at 63 Hz when the source gives one. The wave solver uses it. |
| `scattering` | One scattering value for all bands |
| `transmission` | Seven transmission values, zero unless the source gives them |
| `physical` | The physical model behind the values, when there is one (outdoor grounds) |
| `source`, `license`, `redistributable` | Where the data comes from and how you may share it |
| `clipped` | True when an absorption value was above 0.95 and was capped |


## Absorbers

```{eval-rst}
.. autofunction:: auralis.materials.porous_alpha

.. autofunction:: auralis.materials.perforated_alpha
```

Use {py:meth}`Material.porous <auralis.Material.porous>` to assign a porous layer
to a room.

## Local materials

Set `AURALIS_ODEON_MATERIALS` to the path of a licensed `Material.Li8` file.
Call `materials.reload()` after changing it. Keep local entries out of shared
results with `include_local=False`. [Data and licences](../reference/data-licences.md)

# auralis.io

## Read a file

```{eval-rst}
.. autofunction:: auralis.io.load_model
```

```python
from auralis.io import load_model

model = load_model("BRAS/CR2/CR2_RIR.obj", unit="m", up_axis="z")
print(model.layer_names, model.bounds)
print(model.check()["check"]["watertight"])
```

## Model

```{eval-rst}
.. autoclass:: auralis.io.Model
   :members: scale, bounds, triangles, face_areas, area_by_layer, check, is_closed,
      volume, to_obj
```

## Formats

| Extension | Reads | Layers come from | Needs |
|---|---|---|---|
| `.obj` | Triangles and polygons | `usemtl` names | Nothing |
| `.par` | Odeon room models: points, surfaces, constants and expressions | Odeon surface names | Nothing |
| `.dxf` | 3DFACE, MESH, polyface and polygon meshes, also inside blocks | CAD layers | `ezdxf` |
| `.3dm` | Rhino meshes, and the render meshes of Breps and extrusions | Rhino layers | `rhino3dm` |
| `.ifc` | Building elements, or the closed shell of one or more IfcSpaces | IFC class and material | `ifcopenshell` |
| `.skp` | SketchUp 2013 to 2020: faces of groups and components | SketchUp materials | `openskp` |

```{eval-rst}
.. autofunction:: auralis.io.supported_formats

.. autofunction:: auralis.io.read_model

.. autofunction:: auralis.io.write_obj
```

## Generate a room

```{eval-rst}
.. autofunction:: auralis.io.generate_room
```

```python
from auralis.io import generate_room
from auralis import Room

model = generate_room("l", lx=10, ly=8, lz=3, cut_x=4, cut_y=3)
room = Room.from_model(model, materials="plaster")
```

## auralis.io.roomgen

```{eval-rst}
.. autofunction:: auralis.io.roomgen.generate

.. autofunction:: auralis.io.roomgen.box

.. autofunction:: auralis.io.roomgen.inclined_box

.. autofunction:: auralis.io.roomgen.l_shape

.. autofunction:: auralis.io.roomgen.t_shape

.. autofunction:: auralis.io.roomgen.u_shape

.. autofunction:: auralis.io.roomgen.extruded_polygon
```

[Import guide](../user-guide/models.md) · [Data and licences](../reference/data-licences.md)

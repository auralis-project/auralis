(models)=
# Import a model

Start with the included BRAS seminar room. Replace its path with your own model
when you are ready.

```bash
auralis check BRAS/CR2/CR2_RIR.obj
```

Check the dimensions and the list of layers. For this file, expect **five layers**.
Auralis uses metres and a vertical Z axis. For centimetres or a different axis,
see [model readers and formats](../scripting/models.md).

```python
from auralis.io import load_model

model = load_model("BRAS/CR2/CR2_RIR.obj")
print(model.layer_names)
print(model.area_by_layer())
```

## Geometry checks

| Finding | Meaning |
|---|---|
| Open edge | An edge with only one face. The volume is not closed there. |
| Non-manifold edge | An edge shared by more than two faces. |
| Degenerate triangle | A triangle with no area. |
| Short edge | A very short feature edge. It can force a fine grid. |
| Overlapping faces | Two faces on top of each other. The solvers see one surface with an unclear material. |
| Small gap | A thin gap between surfaces that should touch. |

## Closed rooms and open scenes

For an indoor room, close unintended gaps and remove duplicate surfaces.
A watertight mesh has no open edges. Put the source and listener in the air volume.

For a street or an outdoor stage, pass `open_scene=True` to `Simulation`.
The wave solver uses absorbing boundaries so sound can leave the scene.

## Tips

A room that looks the right shape can still have the wrong scale.
Compare a known length, such as a door height, before you
[assign materials](materials.md).

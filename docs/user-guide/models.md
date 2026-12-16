# Models

Use `auralis check room.obj` to inspect the geometry before a simulation.
For supported file formats and import options, see {doc}`../scripting/models`.

## Geometry checks

| Finding | Meaning |
|---|---|
| Open edge | An edge with only one face. The volume is not closed there. |
| Non-manifold edge | An edge shared by more than two faces. |
| Degenerate triangle | A triangle with no area. |
| Short edge | A very short feature edge. It can force a fine grid. |
| Overlapping faces | Two faces on top of each other. The solvers see one surface with an unclear material. |
| Small gap | A thin gap between surfaces that should touch. |

A model is **watertight** when it has no open edge. The wave solver needs a
closed volume, or a model that you declare as an open scene (see below).

## Closed rooms and open scenes

The wave solver simulates the air inside a box of cells. It needs to know
where the air ends.

- A **closed room** has walls all around. The air is what is inside.
- An **open scene** is an object in free field, a street, or an open-air
  theatre. Set `open_scene=True` in `Simulation`. The solver then puts absorbing layers
  at the edges of its box (a perfectly matched layer, CPML). Sound leaves the
  model as it would outdoors.

If a model is not closed and not declared open, the wave solver is not
available. The geometrical solver always works.


## Tips

- Use metres and check the vertical axis after import.
- Give each surface a single material and remove duplicate faces.
- Keep sources and receivers inside the air volume, away from walls.

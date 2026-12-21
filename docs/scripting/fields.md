# Fields and moving scenes

## Reuse a simulation

Use the first source and receiver as templates. Grid coordinates are in metres.

```python
field = simulation.bake_field(source_grid, receiver_grid, ambisonic_order=2,
                              refine_steps=1, tolerance=0.2, validate=True)
field.save("room.npz")
audio = field.render(sources, receivers, signals, orientations)
```

Load with `auralis.AcousticField.load("room.npz")`. Give one mono signal per source
and one optional local-to-world xyzw quaternion per receiver. The output shape is
(receivers, samples, ACN/SN3D channels). Levels are unnormalized.

Interpolation aligns the direct and first reflected geometric paths separately.
Other paths and the wave band blend between nearby nodes. Check
`field.visibility_change(source, receiver)` for a change in visible paths.
Refinement adds grid points at such changes and above the relative L2 tolerance.
Validation records source xyz, receiver xyz, error and visibility flag in
`field.error_map`. Each check requires a simulation at the midpoint.

## Moving rooms

```python
from auralis import DynamicScene
from auralis.dynamic import Trajectory

scene = DynamicScene(simulation)
scene.move_layer(1.0, "door", translation=(1, 0, 0))
scene.add_room(2.0, simulation.room)
track = Trajectory([0, 2], [[2, 1, 1], [3, 1, 1]])
audio = scene.render(signals, receiver_track=track)
```

Use `source_tracks` for moving emitters. The first receiver gets stereo audio
with direct-path Doppler. Geometry blends between snapshots at emission time.
Each distinct room renders once and keeps its reverberation tail.
For fixed endpoints, editing a room key reuses up to 32 unchanged pair responses.
Add intermediate snapshots for rapid occlusions. Keep rooms fixed after adding them.

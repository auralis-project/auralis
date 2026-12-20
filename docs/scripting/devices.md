# Rigid devices

Install the `devices` extra for mesh and SOFA files. Coordinates are in metres,
with x forward, y left and z up. Use a closed mesh centred at the origin.

```python
import auralis as au

head = au.Device.from_mesh("head.stl")
head.add_microphone("left", [0, .13, 0])
head.add_microphone("right", [0, -.13, 0])
print(head.inspect())
drtf = head.compute_drtf(256, sample_rate=48000, distance=.5, max_hz=8000)
drtf.save("head.sofa")
```

## Choose a solver

| Solver | Use |
| --- | --- |
| `auto` | Exact for a smooth centred sphere, else BEM. `dx` selects FDTD. |
| `sphere` | Exact rigid sphere with shadow. Use `au.Device.sphere(.0875)` without a mesh. |
| `bem` | Rigid surfaces and sharp edges. Memory grows with the face count squared. |
| `fdtd` | Reciprocal wave run per microphone on a grid with spacing `dx` in metres. |
| `local` | Use a small wave grid and continue its outgoing field to the sources. |

For boundary elements aim for six triangles per wavelength or more.
`engine="gpu"` uses PyTorch for the dense solve or the CUDA library for FDTD.
Use `python -m benchmarks.device --engine gpu` to compare time, host memory and error.

Use `head.inspect(dx=.003, solver="local", distance=.5)` before a wave run.
Check the distance, curvature, grid cell, weights and effective position.
A flush port can use exterior air up to two cells away. Model any recess in the mesh.
A flush boundary element uses its face pressure.

## Reuse a response

```python
drtf = au.DRTF.load("head.sofa")
listener = au.Receiver([3, 2, 1.5], device=drtf, orientation=[0, 0, 0])
pair = au.Simulation(room, [source], [listener]).run()[0]
audio = pair.auralize(dry, which="device")
turned = drtf.render(pair, [90, 0, 0])
```

The room and device sample rates must match. Use yaw, pitch and roll in degrees.
The decoder needs enough directions for the saved Ambisonic order.
Filters include a common `drtf.latency_samples` delay. The microphone delays remain relative.
Use `drtf.compare(measured)` for level, delay and directional errors.

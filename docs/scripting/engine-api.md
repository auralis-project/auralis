# Engine API

Use the engine for raw echograms, moving sources or a custom simulation loop.
For a first room, use the [Python guide](python-api.md). The examples below use
engine defaults. High-level simulations use the defaults of their selected mode.

## Engine modules

<details>
<summary>Find a solver or module</summary>

The shared API is available from `auralis.engine`. For example, use
`from auralis.engine import BakeConfig, bake` to set up a simulation.
For a specific solver, use its package.

| Package under `auralis.engine` | Contents |
| --- | --- |
| `geometry` | Scenes, triangle meshes, planes and ray intersections |
| `wave` | Voxelization, wave grids, wall filters, FDTD, DG and crossover |
| `geometrical` | Image sources, ray tracing, diffraction and diffuse decay |
| `propagation` | Air, weather, ground effects, refraction and turbulence |
| `acoustics` | Materials, source models, levels and acoustic parameters |
| `rendering` | Impulse responses, motion, binaural audio and Ambisonics |
| `gpu` | Memory estimates, calibration and parallel runs |

`config` defines the inputs and results. `project` reads scene manifests.
`pipeline` combines the solvers. `native` loads the compiled libraries.

Older imports still work. For example, `auralis.engine.fdtd` and
`auralis.engine.wave.fdtd` refer to the same module and share its caches.

</details>

## Build a scene

A scene is a list of triangles with one material each.

**A box room:**

```python
from auralis.engine import make_shoebox, add_box

scene = make_shoebox((12.0, 8.0, 4.0), wall_material="brick",
                     floor_material="parquet", ceiling_material="acoustic_tile")
scene = add_box(scene, (3.0, 1.0, 1.1), (7.5, 0.5, 0.0), "concrete", "bar")
```

`add_box(scene, size, origin, material, name)` adds a solid box, for example a
counter or a stage.

**Your own triangles:**

```python
import numpy as np
from auralis.engine import SceneData, box_triangles, get_preset

tri_verts, faces = box_triangles((6.0, 4.0, 3.0))   # (12, 3, 3) triangle corners in metres
tri_mat = np.array([1 if f == "floor" else 0 for f in faces])   # material index per triangle
materials = [get_preset("plaster"), get_preset("carpet_heavy")]
own_scene = SceneData.from_materials(tri_verts, tri_mat, materials, ["walls", "floor"])
```

A material can be a preset name or a dictionary with `absorption` (seven
values from 125 Hz to 8 kHz) and `scattering`.

**An OBJ file:** use a manifest (see {doc}`manifests`), or load it with
`auralis.Room.from_file` and the high-level API.

## Sources and receivers

```python
from auralis.engine import SourceDef, ReceiverDef

source = SourceDef("S1", np.array([2.0, 3.0, 1.5]), directivity="speaker_2way",
                   forward=np.array([1.0, 0.0, 0.0]), gain_db=0.0)
listener = ReceiverDef("R1", np.array([8.0, 4.0, 1.2]),
                       forward=np.array([-1.0, 0.0, 0.0]))
```

- `directivity` is `None` (omni), a preset name or a `Directivity` object.
- `forward` is the front axis of the source, or the look direction of the
  listener.
- `spl_1m` is the source level at 1 m in dB (94 by default).

## Settings

`BakeConfig` holds all settings. The most useful ones:

```python
from auralis.engine import BakeConfig

config = BakeConfig(
    n_rays=200_000,         # rays per source
    ism_order=2,            # image source order
    fdtd=True,              # run the wave solver
    fdtd_fcross=0.0,        # transition frequency in Hz, 0 = automatic
    ambisonic_order=2,      # also make an Ambisonics response (0 = off)
    hrtf_path="",           # a measured head (.npz), "" = model head
    temperature_c=20.0,
    humidity_percent=50.0,
)
```

See {doc}`../reference/settings` for the full list.

## Run one pair

```python
from auralis.engine import bake

result = bake(scene, source, listener, config)
```

`result` is a `BakeResult`:

| Field | Content |
|---|---|
| `ir` | Binaural impulse response, shape (n, 2) |
| `fs` | Sample rate |
| `ambi` | Ambisonics response, shape (n, channels), when `ambisonic_order > 0` |
| `metrics` | Parameters from the echogram, levels G and SPL |
| `events` | The direct sound, image sources and diffraction paths |
| `hist_total` | The echogram, per octave band |
| `omni_parts` | The omni response of each solver before the crossover |
| `stats`, `timings` | What ran, and how long it took |

Pass a `progress(fraction, stage)` callback to follow a run. Returning
`False` stops the run with `KeyboardInterrupt`.

### Reflections and direction

`ism.compute_image_sources` checks each path from the receiver back to the
source. It keeps the same event order as the reference search. Set
`all_first_order=True` to use every patch for the first reflection only.
Use `spherical=True` for spherical waves at grazing angles.

`native.NativeEngine.trace` and `stochastic.trace_python` return energy by
band and time bin, three direction sums per bin and run statistics.
Pass `rbs=(tri_l, tri_w)` to use reflection-based scattering.
To collect more detail, pass zero-filled arrays for these arguments.

- `dirs4` has shape `(n_bins, 15)`. It stores energy-weighted fourth moments
  in the order given by `stochastic.MOMENT4_EXPONENTS`.
- `octave_moments` requires `dirs4`. Its shape is `(n_bins, N_BANDS, 18)`.
  Each band holds three direction sums followed by the 15 fourth moments.
  The native solver needs CPU 2.10 or CUDA 2.12 or later for this option.

`ir_synthesis.synthesize_ambisonic` uses world axes and returns one column
per channel, with `(order + 1) ** 2` channels. It encodes each early event
from its arrival direction. Late sound combines a plane wave in the mean
direction with diffuse energy. By default, the W channel matches the energy
over 41 bins. Use `match="expected"` to match it on average. With `late_coef`,
the first two directional orders follow the covariance of the late sound.

## Many receivers

<details>
<summary>Reuse a scene and build receiver grids</summary>

The wave solver builds one grid per source. With several receivers, compute
the wave band once and reuse it:

```python
from auralis.engine import precompute_low_bands

receivers = [listener, ReceiverDef("R2", np.array([6.0, 2.0, 1.2]))]
low = precompute_low_bands(scene, source, receivers, config)
results = {r.name: bake(scene, source, r, config, low_band=low.get(r.name))
           for r in receivers}
```

Each entry in `low` holds the impulse response, solver details and crossover
frequency in Hz. A missing entry means the wave run failed for that receiver.
Using `low.get(r.name)` lets `bake` retry it.

`pipeline.reciprocal_low_bands` runs the wave solver once per receiver probe.
It groups results by source name, then by receiver name. Use `domain_sources`
to keep the same grid when running a subset of sources. Sources outside the
air are omitted. Each call to `progress(k, n)` precedes run k of n.

<h3 id="receiver-grids">Receiver grids</h3>

`grid.grid_metrics` accepts points with shape `(P, 3)` in metres. Use
`rcv_radii` for one radius per point. For speech, `sti_mode="talker"` uses
the level of a talker at one metre. The `"source"` mode uses the source level
at each point. Most results have one row per point and one column per band.
`STI` and `SPL_dba` each have one value per point.

Use `grid.wave_band_points` to compute the wave band for all points at once.
The result includes one column per point in `ir`, the sample rate `fs` and
crossover `fc` in Hz, and a `missing` mask for points outside the air.
Pass the result to `grid_metrics` as `wave` to reuse it. The wave band affects
levels and speech estimates. Decay times and clarity use the energy curve.

</details>

## ISO 3382 parameters

<details>
<summary>Read octave parameters</summary>

Auralis computes the ISO 3382 parameters on the omni response, in true
octave bands. Do the same in a script:

```python
from auralis.engine.acoustics import rirmetrics

omni = result.ambi[:, 0]              # the W channel (needs ambisonic_order > 0)
m = rirmetrics.band_metrics(omni, result.fs)
print(m["T30"], m["C80"], m["Ts"])    # one value per octave band, Ts in ms
```

</details>

## Listen

<details>
<summary>Render and save audio</summary>

```python
from auralis.engine import fft_convolve, make_test_signal, write_wav

dry = make_test_signal(result.fs, "speechish", duration=4.0)   # or your own dry recording
wet = fft_convolve(dry, result.ir)       # a mono signal against the two ears: shape (n, 2)
write_wav("speech_in_room.wav", 0.9 * wet / abs(wet).max(), result.fs)
```

Your own recording must be dry, mono and at the sample rate `result.fs`
(48 kHz by default).

To decode an Ambisonics response for headphones:

```python
from auralis.engine.rendering.ambidecode import decode, decoder_filters

filters, latency = decoder_filters(2, result.fs)
binaural = decode(result.ambi, filters)[latency:]
```

</details>

## Moving sources

<details>
<summary>Render a moving source</summary>

```python
from auralis.engine import (MotionConfig, MovingSource, Trajectory,
                            render_moving)

times = np.linspace(0.0, 6.0, 33)
path = np.stack([np.full(33, 4.3), np.linspace(0.6, 7.4, 33), np.full(33, 1.5)], axis=1)
car = MovingSource("car", Trajectory(times, path))
motion = MotionConfig(base=BakeConfig(fs=48_000), doppler=True)
out, info = render_moving(scene, car, listener, dry, motion)
```

- `Trajectory(times, positions)` holds positions at increasing times. It can
  also hold the front axis over time (`forwards=`).
- `render_scene_moving(scene, [(source, signal), ...], listener, motion)`
  renders several sources together.
- `MotionConfig(wave=True)` adds the wave band.

The input is mono audio at `motion.base.fs` Hz. The output has two channels.
The solver updates early reflections at each hop and fades between late
responses at key frames. With `doppler=True` the direct path uses a variable
delay. You can pass wave responses as `low_keys` with the key times, stereo
responses, crossover frequency and sample rate.

</details>

## Wave band only

<details>
<summary>Set the wave grid, boundaries and walls</summary>

```python
config = BakeConfig(fdtd=True, fdtd_fcross=300.0, wave_only=True, ambisonic_order=1)
```

The response is the wave band through the low-pass of the crossover. Bands
above the transition have no parameters.

<h3 id="low-level-wave-settings">Low-level wave settings</h3>

`auralis.engine.wave.fdtd.run_low_band` returns the response and an `FdtdInfo` object.
The response uses the 1/d amplitude convention. It has `round(duration * fs)`
samples for a duration in seconds and a sample rate in Hz. A single position
gives a vector. A list of positions gives one column per receiver.

Set `transfer_freqs` to a list of frequencies in Hz to get the complex transfer
function. Each row represents the nearest FFT bin. Each column represents one
receiver. See `info.transfer_freqs` for the actual frequencies.

<h4 id="id1">Sources and receivers</h4>

- Use `src_axis` and `src_first_order` for a source pattern
  `a(f) + (1 - a(f)) cos(theta)`. This requires a second run with a dipole.
  The transfer function ignores this pattern.
- Set `src_surface` to a material name or index to make that surface vibrate
  in a closed room. The source position marks the air inside the room.
- Use `rcv_patterns` with an omnidirectional point source and impulse responses.
  Give each receiver either `None` or a pair of an axis and one coefficient
  per band. The solver samples one grid step on each side along the axis.
  If either point falls outside the air, the receiver stays omnidirectional.
  The solver warns and lists that receiver in `info.rcv_omni`.
- With `missing_rcv_ok=True`, receivers outside the air get a zero response.
  See `info.missing` for their indices.

<h4 id="grid-and-boundaries">Grid and boundaries</h4>

- `domain_box` sets the lower and upper corners. Keep the source and receivers
  inside. Surfaces extend through the absorbing layer to avoid edge diffraction.
- `domain_points` sets the points that the box must contain along with the source.
  The default is the receiver list. Extra probes inside the margin can then
  move without changing the box.
- `align_grid` rotates the scene about the vertical axis to reduce the grid size.
  The default follows `AURALIS_FDTD_ALIGN`.
- `subcell_openings` connects air pockets through gaps smaller than a cell
  in closed rooms. It defaults to on. Set `AURALIS_FDTD_SUBCELL=0` to disable it.
- `subsonic_hz` sets the high-pass cutoff for closed rooms. It defaults to 16 Hz.
  Set it to zero to disable the filter.

<h4 id="walls">Walls</h4>

- `conformal_aniso` also adjusts faces parallel to the wall when cells share volume.
  Set `AURALIS_FDTD_CONFORMAL_ANISO=1` to enable it. An explicit domain box
  enables it unless the variable is set to zero.
- `smooth_apertures` spreads the extra opening area over eight smoothing passes.
- `signed_wall_fit` fits a passive wall filter with signed coefficients from
  absorption data. `resonant_wall_fit` also allows one resonance.
- `wall_order4` extends the fourth-order stencil to the walls. The solver fits
  the filters to the reflection of this stencil. For a fourth-order grid this
  is on by default except with isotropic conformal walls or
  `AURALIS_FDTD_WALL_ORDER4=0`.

</details>

## A vibrating surface

<details>
<summary>Drive a surface</summary>

```python
source = SourceDef("panel", np.array([0.5, 1.1, 0.95]), surface="panel_material")
config = BakeConfig(fdtd=True, wave_only=True)
```

`surface` is the name of a material of the scene. Every surface with that
material vibrates. The position only marks the air of the room. This source
needs `wave_only=True` and a closed room.

</details>

## Hardware checks

<details>
<summary>Check the native libraries and GPUs</summary>

```python
from auralis.engine import native_available, gpu_available
print(native_available(), gpu_available())
```

Set `AURALIS_GPU=0` to force the CPU, for example in tests.

</details>

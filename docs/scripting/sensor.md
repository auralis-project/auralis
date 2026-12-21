# Streaming and microphones

## PyTorch

Install PyTorch for the target device. Use a baked field and a relative DRTF
at the same sample rate.

```python
from auralis import AcousticSensor

sensor = AcousticSensor(field, device=drtf, batch_size=4096, block_size=256,
                        device_id="cuda:0", cuda_graph=True)
audio = sensor.step(sources, receivers, rotations, dry)
sensor.reset(3)
```

All inputs are float32 tensors or DLPack objects on that device.
Each row holds two positions in metres, a unit XYZW local-to-world rotation
and a mono block. Output shape is (batch, microphones, block).
Send zeros to drain the tail. Reset clears the selected environments, including all source histories.

By default the nearest field nodes and device direction apply to the whole block.
Use `neighbors=2` for inverse-distance interpolation with fractional direct
delays. Reflections keep their baked delays. The DRTF uses the source direction
for all arrivals in this mode. Rendering is inference only.

Use `directional=True` with `neighbors=1` for first-order Ambisonic decoding.
This rotates the reflected sound with the listener too.

`AcousticSensor.shards(["cuda:0", "cuda:1"], 4096, field=field, device=drtf)`
returns one sensor per GPU. Feed each shard its local batch.

## Multiple sources and spatial decoding

```python
sensor = AcousticSensor(field, drtf, batch_size=512, num_sources=2, block_size=320,
                        ambisonic_order=2, hybrid=True, interpolation="simplex",
                        device_id="cuda:0", cuda_graph=True)
audio = sensor.step(sources, receivers, rotations, dry)
sensor.reset(done_mask)
```

Use sources (B, S, 3), dry audio (B, S, T), receivers (B, 3) and rotations (B, 4).
Keep each source in its slot. Send silence for inactive slots. Output sums the sources.

Choose an order from 1 to 10 supported by the field and the device directions.
Use `neighbors=2` for inverse-distance weights on arbitrary grids. Simplex mode
requires uniform Cartesian grids in xyz order and clamps positions to their bounds.
Both modes align travel times before mixing and restore the target delay.
Stay inside the grid. Inverse-distance queries beyond the FFT delay range return silence.
Full-length FFTs use more memory than the default renderer.
Set `crossfade=False` to skip the one-block fade between poses.

With `hybrid=True`, a dense interpolated DRTF filters the recorded direct sound.
Ambisonics handles the remainder, including unresolved wave energy.
Both paths retain the common device latency and relative microphone delays.
For fields without path records, set `direct_window=(4, 10)` to estimate the direct
pulse. This example keeps four samples on each side of the arrival and fades to
zero at ten. Early reflections inside the window may leak into the estimate.

## Microphone electronics

```python
from auralis import Microphone

mic = Microphone(sensitivity_dbv_pa=-38, self_noise_dba=25,
                 clipping_spl=120, adc_bits=16, sample_rate=48000)
unit = mic.variant(sensitivity_std_db=0.5, clock_std_ppm=10, seed=7)
volts = unit.record(pressure_pa, incidence_deg=0, seed=8)
```

Record a full mono signal in pascals. Clock drift changes its length.
Use omni, cardioid, hypercardioid or figure8 for `directivity`.
The optional `frequency_response` CSV has two columns without a header,
frequency in Hz and relative gain in dB. The filter uses zero phase.
Self noise is white with an A-weighted level. ADC output stays in volts.

# Directional wave probes

Plan a 10 cm radius device for a 2 kHz wave band and a one-second recording.

```python
import auralis as au

plan = au.wave_probe_plan(.10, 2000, 48000, angular_deg=45, memory_bytes=256_000_000)
order = plan["order"]
engine = {key: plan[key] for key in ("fdtd_ppw", "wave_ambi_radius")}
engine["wave_ambi_order"] = order
```

Pass `engine`, `ambisonic_order=order`, `mode="advanced"` and
`transition_hz=plan["transition_hz"]` to a binaural simulation.
Use the scene sound speed in m/s as `speed_of_sound` in the plan.
Set `grid_spacing_m` to hold the grid fixed. Compare it with `target_dx_m`.
The memory budget covers probe recordings and the Ambisonic response per listener.

Orders 1 and 2 use pressure differences. Orders 3 to 10 sample two spheres.
Keep the entire sphere in air and free of sources. The outer radius is in metres.
A zero radius selects order times wavelength divided by 2π at the transition.
A small sphere loses high degrees at low frequencies.

Run `python -m benchmarks.wave_probes` for the plane-wave error and storage at each order.

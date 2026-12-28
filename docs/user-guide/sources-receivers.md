(sources-and-receivers)=
# Place sources and listeners

Positions are in metres, with Z pointing up. In a 7 m long room, put the talker
near one end and turn the listener to face the talker.

```python
import auralis

talker = auralis.Source((1.5, 2.5, 1.6), name="talker", directivity="voice",
                        azimuth_deg=0)
listener = auralis.Receiver((5, 2.5, 1.2), name="listener", azimuth_deg=180)
```

## Sources

The talker faces along +X. Use `azimuth_deg` to turn from +X towards +Y.
Use `elevation_deg` for tilt, from −90° down to +90° up.

- `directivity` controls how sound varies with angle. See [patterns](../engine/directivity-from-geometry.md).
- `spl_1m` sets the on-axis level at one metre in dB SPL.
- `gain_db` changes the level in dB.
- `position_low` gives a separate position for a low-frequency driver.

## Receivers

At 180° the listener looks along −X. You can also use `forward=(-1, 0, 0)`.
Set `head` on a receiver to override the simulation head model.
For multiple channels, see [Microphone arrays](microphone-arrays.md).

[Choose a simulation mode](simulation-settings.md) or [move the listener](../engine/moving-sources.md).

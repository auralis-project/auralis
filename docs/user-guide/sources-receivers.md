# Sources and receivers

## Sources

A source has a position, a direction and a sound power.

| Setting | Meaning |
|---|---|
| Position | x, y, z in metres |
| Azimuth, elevation | The direction the source faces. Azimuth turns from +X towards +Y. Elevation goes from -90 (down) to +90 (up). |
| Directivity | How the level changes with the angle from the front axis |
| Gain | A level change in dB |

Pass `directivity` to `auralis.Source` to select a radiation pattern.
Use `spl_1m` to set the on-axis level at one metre in dB SPL.
For the low frequencies you can give `position_low` in metres.
See {doc}`../engine/directivity-from-geometry` for measured and computed patterns.

## Receivers

Use `auralis.Receiver` with a position in metres. Give a look direction
as a vector with `forward` or in degrees with `azimuth_deg` and
`elevation_deg`. The default direction is +X. The receiver uses the
simulation head model unless you give it a different `head`.

See {doc}`../scripting/python-api` for a full example and
{doc}`../engine/moving-sources` for trajectories.

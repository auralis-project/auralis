# Microphone arrays

Use one receiver per microphone. Each column of `rir` holds one impulse
response, in microphone order. The shape is `(samples, microphones)`.

## Linear array

Four omnidirectional microphones spaced 4 cm apart along the Y axis.

```python
import numpy as np
import auralis as au

room = au.Room.shoebox((7, 5, 3), materials="plaster")
source = au.Source((1, 1, 1.5))
mics = [au.Receiver((4, 2 + i * 0.04, 1.5)) for i in range(4)]

results = au.Simulation(room, [source], mics, mode="survey",
                        engine={"n_rays": 2000, "ism_order": 1}).run()
rir = np.column_stack([results[i].response("omni") for i in range(len(mics))])
```

Here, `"omni"` uses the Ambisonic W channel at each position.
Render a dry mono recording without peak normalization.

```python
audio = au.auralize(rir, "speech.wav", fs=results.fs, normalize=False)
```

## Circular array

For a ring with a radius of 5 cm, replace `mics` above.

```python
angles = np.arange(4) * np.pi / 2
mics = [au.Receiver((4 + 0.05 * np.cos(a), 2 + 0.05 * np.sin(a), 1.5))
        for a in angles]
```

## Microphones on a robot

Use a [rigid device](../scripting/devices.md) to include scattering by the robot.
For a receiver with device filters, `pair.response("device")` returns one
channel per microphone decoded from the Ambisonic field.

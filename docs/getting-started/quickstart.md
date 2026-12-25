(your-first-simulation-in-5-minutes)=
# First simulation

A rectangular room measures 7 × 5 × 3 m. A directional source and a receiver
are 3.56 m apart. Survey mode uses image sources and ray tracing.

## Python

After [installation](installation.md), run the following script.

```python
import auralis

room = auralis.Room.shoebox((7.0, 5.0, 3.0), materials={
    "floor": "parquet", "ceiling": "acoustic_tile", "walls": "plaster"})
talker = auralis.Source((1.5, 2.5, 1.6), directivity="voice")
listener = auralis.Receiver((5.0, 2.0, 1.2), azimuth_deg=180)

sim = auralis.Simulation(room, [talker], [listener], mode="survey")
results = sim.run()
print(results[0].table(["T30", "C50", "D50", "STI"]))
results.save("first_room")
```

Open `first_room/parameters.csv` to see the results by frequency.
T30 is the estimated reverberation time in seconds. C50 is the early-to-late energy ratio in dB.
The file `first_room/S1__R1.wav` is the binaural impulse response.

## Binaural output

Add this to the script and run it again. Listen to `speech_in_room.wav` on headphones.

```python
from auralis.engine import make_test_signal

pair = results["S1", "R1"]
dry = make_test_signal(pair.fs, "speechish", duration=4.0)
pair.auralize(dry, path="speech_in_room.wav")
```

## On the command line

Read the acoustic parameters from the saved omnidirectional response.

```bash
auralis params first_room/S1__R1_omni.wav
```

[Notebook](../tutorials/01_first_room.ipynb) · [Solver settings](../user-guide/simulation-settings.md)

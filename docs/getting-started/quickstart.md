(your-first-simulation-in-5-minutes)=
# Your first simulation

Build a small room, place a talker and a listener, and save a stereo response.
Survey mode uses rays and runs on a CPU.

## Install

[Install Auralis](installation.md) once. Run the examples from the repository root.

## In Python

Save this as `first_room.py` and run `python first_room.py`.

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
**T30** estimates how long the room rings. **C50** compares early and late sound.
The file `first_room/S1__R1.wav` is the binaural impulse response.

## Hear the room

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

## Next steps

- [Try the notebook](../tutorials/01_first_room.ipynb) to plot the same room.
- [Import a model](../user-guide/models.md) to work with your own geometry.
- [Choose a simulation mode](../user-guide/simulation-settings.md) to include low frequencies.
- [Use the CLI](../scripting/cli.md) to run a saved scene.

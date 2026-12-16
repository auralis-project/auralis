(listening)=
# Listen to a room

An impulse response tells you how the room changes a sound.
Use the [simulation results](simulation-settings.md) to hear a test signal.

```python
from auralis.engine import make_test_signal

pair = results[0]
dry = make_test_signal(pair.fs, "speechish", duration=4.0)
pair.auralize(dry, path="room.wav")
pair.save_wav("listener.wav")
```

Play **room.wav** on headphones. **listener.wav** contains the impulse response alone.

## Use your own recording

Replace `dry.wav` with a dry mono recording. Use the response saved above.

```bash
auralis auralize listener.wav dry.wav -o room.wav
```

Keep the playback level fixed when comparing positions.
See [head models and Ambisonics](../engine/binaural-ambisonics.md) for playback options.

# Listening

Choose a source and receiver pair after a run. Save the binaural impulse
response or use it to hear a dry recording in the room.

```python
pair = results[0]
pair.save_wav("listener.wav")
pair.auralize("dry.wav", path="room.wav")
```

You can also use a saved response from the command line.

```bash
auralis auralize listener.wav dry.wav -o room.wav
```

Listen on headphones so each ear receives its own channel. Use the same
playback level when comparing positions. See {doc}`../engine/binaural-ambisonics`
for head models and Ambisonic decoding.

(results)=
# Read the results

Select a source and receiver from the [simulation](simulation-settings.md).

```python
pair = results["talker", "listener"]
print(pair.table(["T30", "C50", "STI"]))
results.save("meeting_room")
```

- **T30** tells you how long the room rings. A blank value can mean the response was too short.
- **C50** compares early and late energy. Higher values mean a larger share arrives early.
- **STI** is one speech intelligibility score for the whole signal.

Open `meeting_room/parameters.csv` to compare positions. Use the
[binaural response](listening.md) to listen.

## Parameters

The octave results use the omnidirectional response, from 125 Hz to 8 kHz.

<details>
<summary>All parameters, units and frequency bands</summary>

| Parameter | Unit | Meaning |
|---|---|---|
| T20, T30 | s | Reverberation time from the decay between -5 and -25 dB (T20) or -5 and -35 dB (T30) |
| EDT | s | Early decay time, from the first 10 dB of the decay |
| C50, C80 | dB | Clarity: early energy (first 50 or 80 ms) against late energy |
| D50 | 0 to 1 | Definition: share of the energy in the first 50 ms |
| Ts | ms | Centre time of the energy |
| G | dB | Strength: level against the same source at 10 m in free field |
| SPL | dB | Sound pressure level for the source's power and gains |
| J_LF | 0 to 1 | Early lateral energy fraction |
| L_J | dB | Late lateral sound level |
| STI | 0 to 1 | Speech transmission index (IEC 60268-16) |

Some details:

- A value can be empty when it is not defined, for example a T30 when the
  response does not decay by 35 dB.
- **STI** uses the full response, the speech level at the listener and the
  background noise of the settings. The ratings follow the standard: below
  0.30 bad, 0.30 to 0.45 poor, 0.45 to 0.60 fair, 0.60 to 0.75 good, above
  0.75 excellent.
- **J_LF and L_J** come from the directions of the geometrical solver's
  energy.
- **G and SPL** in the low bands come from the wave band when it ran. Above,
  they come from the geometrical solver.
- With the wave solver, the **63 Hz band** is also given, from the wave band
  alone.

</details>

## Speech intelligibility

Use `sti_mode="talker"` for speech at a normal or raised level. In this mode
the listener level is the talker level at one metre plus G minus 20 dB.
Use `sti_mode="source"` for a loudspeaker. The source level, gain and
directivity then determine the speech level at the receiver. Background noise
affects intelligibility in both modes.

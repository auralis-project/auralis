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

Use the keys below with `pair[key]`. Octave values run from 125 Hz to 8 kHz.
A missing value is `None`. Wave runs also report `pair["band63"]`.

| Key | Unit | Meaning |
| --- | --- | --- |
| `T20`, `T30` | s | Reverberation time estimated from a 20 or 30 dB decay. |
| `EDT` | s | Early decay time from the first 10 dB. |
| `C50`, `C80` | dB | Ratio of early to late energy at 50 or 80 ms. |
| `D50` | 0 to 1 | Fraction of energy in the first 50 ms. |
| `Ts_ms` | ms | Centre time of the energy. |
| `decay_range_db` | dB | Decay reached at the end of the response. |
| `G_db` | dB | Strength relative to the source at 10 m in free field. |
| `SPL_db` | dB | Sound pressure level per octave. |
| `SPL_dba`, `SPL_dbc`, `SPL_dbz` | dB | Overall level with A, C or Z weighting. |
| `JLF` | 0 to 1 | Early lateral energy fraction. |
| `LJ_db` | dB | Late lateral sound level. |
| `STI` | 0 to 1 | Speech transmission index for the full response. |

{py:func}`auralis.parameters` measures decay times, clarity, definition, centre time and
decay range on a WAV file or an array.

## Speech intelligibility

Use `sti_mode="talker"` for speech at a normal or raised level. In this mode
the listener level is the talker level at one metre plus G minus 20 dB.
Use `sti_mode="source"` for a loudspeaker. The source level, gain and
directivity then determine the speech level at the receiver. Background noise
affects intelligibility in both modes.

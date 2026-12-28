# Results and audio

## Results

```python
from auralis import Results

results = Results.load("first_room")
pair = results["S1", "R1"]  # or results[0]
print(pair["T30"])
print(results.table(["C50", "STI"]))
```

```{eval-rst}
.. autoclass:: auralis.Results
   :members: keys, fs, ir_scale, table, plot, save, load
```

## PairResult

[Parameter keys and units](../user-guide/results.md#parameters)

[Multi-channel microphone output](../user-guide/microphone-arrays.md)

```python
ir = pair.response("omni")
pair.save_wav("seat.wav")
wet = pair.auralize("speech.wav", path="listening.wav")
```

```{eval-rst}
.. autoclass:: auralis.PairResult
   :members: table, response, save_wav, auralize, plot
```

## Measure a response

```{eval-rst}
.. autofunction:: auralis.parameters
```

Returns a dict of octave values. Undefined values are `None`.

```python
import auralis

metrics = auralis.parameters("first_room/S1__R1_omni.wav")
print(metrics["T30"], metrics["C80"])
```

## Apply a response

```{eval-rst}
.. autofunction:: auralis.auralize
```

```python
import auralis

wet = auralis.auralize("first_room/S1__R1.wav", "speech.wav", path="listening.wav")
```

## Inspect a hybrid pair

Use a pair from a live hybrid run. Start at the highest transition you want to test.

```python
report = pair.crossover()
lower = pair.crossover(1700)  # Hz, for a run at 2300 Hz
```

The grid stays fixed. `wave` and `geo` are the filtered mono responses.
Their sum is `omni`. The inputs stay in `pair.solver_omni`.

Where the low-pass gain is 10 to 90%, `level_db` and `phase_deg` compare the
raw wave signal to the geometric signal at each `frequency_hz`.
`energy_db` compares total energy in that range. Undefined values are NaN.

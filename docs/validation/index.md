(validation-against-bras)=
# Validation

| Check | What it measures |
| --- | --- |
| [BRAS measurements](bras-results.md) | Room decay, clarity, levels and object spectra. |
| [Treble comparison](bras-repeat.md) | Which prediction is closer on 50 published tests. |
| [Solver accuracy](exact-solutions.md) | Numerical error against known solutions. |

```{toctree}
:hidden:
:maxdepth: 1

BRAS measurements <bras-results>
Treble comparison <bras-repeat>
Solver accuracy <exact-solutions>
Data and licences <../reference/data-licences>
```

## Compare a recording

Use the same microphone channel for both responses. For a simulated pair,
`pair.omni` contains the omnidirectional pressure response.

```python
from auralis import parameters

measured = parameters("microphone.wav")
predicted = parameters("first_room/S1__R1_omni.wav")
print(measured["T30"], predicted["T30"])
```

{py:func}`auralis.parameters` returns octave values from 125 Hz to 8 kHz.
[Data and licences](../reference/data-licences.md)

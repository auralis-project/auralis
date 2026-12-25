# Auralis

Auralis computes acoustic impulse responses between sources and receivers in
rooms and outdoor scenes. Each pair yields a pressure response, a spatial
recording and acoustic parameters by octave band.

[Installation](getting-started/installation.md) ·
[First simulation](getting-started/quickstart.md) ·
[Python API](scripting/index.md)

(what-you-can-do-with-it)=
## Simulation

```python
import auralis as au

room = au.Room.shoebox((7, 5, 3), materials="plaster")
source = au.Source((1.5, 2.5, 1.6))
receiver = au.Receiver((5, 2, 1.2))

pair = au.Simulation(room, [source], [receiver]).run()[0]
print(pair.table(["T30", "C50", "D50"]))
```

Coordinates are in metres. The table reports reverberation time (s), clarity (dB)
and the fraction of energy arriving within 50 ms.

(two-solvers-in-one-engine)=
## Numerical methods

| Frequency range | Method | Reference |
| --- | --- | --- |
| Below the transition | Finite differences in the time domain | [Grid and stability](engine/wave-solver.md) |
| Above the transition | Image sources, ray tracing and diffraction | [Geometrical acoustics](engine/geometrical-solver.md) |
| Overlap | Complementary linear-phase filters | [Crossover](engine/hybrid.md) |

See the [governing equations](engine/equations.md), [analytical tests](validation/exact-solutions.md)
and [BRAS measurements](validation/bras-results.md).

```{toctree}
:hidden:

Getting started <getting-started/index>
User guide <user-guide/index>
API reference <scripting/index>
Acoustics <engine/index>
Validation <validation/index>
```

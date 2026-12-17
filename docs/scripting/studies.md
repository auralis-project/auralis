# Vary and Study

## Vary

Pass one or two variations to {py:meth}`Simulation.sweep <auralis.Simulation.sweep>`.
Two variations run every combination. This example uses the [simulation](python-api.md)
with a receiver named `seat`.

```python
from auralis import Vary

positions = Vary.receiver_position("seat", x=[3, 4, 5])
study = sim.sweep(positions)
print(study.values("C80"))  # three rows, seven octave bands
```

```{eval-rst}
.. autoclass:: auralis.Vary
   :members: material, thickness, flow_resistivity, scattering, source_position,
      receiver_position, transition, label, value_label, axis_values, axis_label,
      parse, from_dict, to_dict
```

## Study

```{eval-rst}
.. autoclass:: auralis.Study
   :members: variants, variant_labels, variant_simulation, estimate, run
```

## StudyResults

```{eval-rst}
.. autoclass:: auralis.StudyResults
   :members: labels, reuse_summary, parameters, values, table, plot, save, load, to_dict
```

## Position arrays

```{eval-rst}
.. autofunction:: auralis.study.line

.. autofunction:: auralis.study.grid
```

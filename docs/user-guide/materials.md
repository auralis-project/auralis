(materials)=
# Assign materials

Use one material per layer. Start by finding a floor finish.

```bash
auralis materials carpet
```

```python
import auralis

room = auralis.Room.shoebox((7, 5, 3), materials={
    "floor": "carpet_heavy",
    "ceiling": "acoustic_tile",
    "walls": "plaster",
})
print(room.missing_materials)
```

An empty list means every layer has a material.
See [material data](../scripting/materials-library.md) for porous layers and panels.

## What a material holds

| Value | Meaning |
|---|---|
| Absorption α | The share of energy absorbed, per octave band from 125 Hz to 8 kHz. From 0 to 0.95. |
| α at 63 Hz | Optional. Used only by the wave solver. |
| Scattering s | The share of reflected energy sent in random directions. One value, or one value per octave band. |
| Physical model | Optional. A porous layer, a resonant panel, a stack of layers, a perforated panel or a measured complex impedance. |


Auralis caps library absorption values at 0.95.

## Scattering

Scattering sends part of the reflected energy in random directions. It matters
for the late part of the response.

Auralis computes the scattering due to the **size** of each surface by
default. A small surface scatters more at low frequencies than a large one. So
the scattering value of a material should only describe its roughness. Use
about 0.05 for a smooth wall and higher values for rough or structured
surfaces.

## How the two solvers use a material

<details>
<summary>Reflection, phase and wall filters</summary>

The two solvers do not need the same data.

**The geometrical solver** uses α and s per octave band. With a physical model
or a measured table, it also uses the complex reflection factor on its image
sources. This gives the right phase for early reflections.

**The wave solver** works in the time domain. It needs a wall filter that
behaves like the material at every frequency, with the right phase.

- If the material has a physical model, Auralis uses it directly.
- If the material has only α values, Auralis looks for a physical model with
  the same α. It tries a porous layer, a resistive screen and a panel. The
  model must stay inside physical limits. If no model fits, Auralis keeps a plain
  fit of α. Hard surfaces (α at most 0.2) keep the plain fit.

In both cases the filter is fitted on the grid itself and checked for
passivity. A passive wall can absorb energy but never create it. Auralis
repairs a filter that is not passive and prints a message when it does.

An α value alone says nothing about the phase. When phase matters (a resonant
panel, a thin absorber), a physical model gives a better wave band.

</details>

Next, [place a source and listener](sources-receivers.md).

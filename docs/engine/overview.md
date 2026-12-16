# Overview

A run starts with a scene and ends with a sound you can play or measure.

![From a 3D model to an impulse response](../figures/engine_overview.svg)

## Why two solvers

Waves capture the way bass builds up in a room. Rays can follow thousands of
reflections at higher frequencies without a fine grid.

## The steps of a run

1. Place the source and listener. Assign [materials](../user-guide/materials.md).
2. Compute the [wave](wave-solver.md) and [ray](geometrical-solver.md) responses.
3. [Join the bands](hybrid.md) and [measure the response](../user-guide/results.md).
4. [Listen](../user-guide/listening.md) by applying the response to a dry recording.


<details class="report">
<summary>Solver comparison, hardware and references</summary>

| Band | Solver | Captures |
|---|---|---|
| Below the transition frequency fc | Wave-based solver (FDTD) | Modes, interference, diffraction, the phase of wall reflections |
| Above fc | Geometrical acoustics | Specular and diffuse reflections, edge diffraction, air absorption |

## Hardware

Both solvers run on NVIDIA GPUs with CUDA. They also run on the CPU with a C++
library, and in pure Python as a last resort. The engine always says which one
it uses. If it has to fall back to slower code, it prints a message.

## Design rules

These rules guide every change to the engine.

- **Measure before you change.** A change must show a measured gain.
- **Never fit to the target.** Materials and settings come from the input
  data, never from the measurements used for validation.
- **No silent fallback.** When something degrades, the engine says so.
- **Stay exact against references.** Every faster code path must give the
  same numbers as the reference code, bit for bit where possible.

## Equations and references

Every scheme of the engine is written out, as the code implements it, in
{doc}`equations`. The methods, the data and the standards are listed in
{doc}`../reference/bibliography`.

</details>

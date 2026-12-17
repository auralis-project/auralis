# Overview

A run starts with a scene and ends with a sound you can play or measure.

![From a 3D model to an impulse response](../figures/engine_overview.svg)

## Waves and rays

Waves capture the way bass builds up in a room. Rays can follow thousands of
reflections at higher frequencies without a fine grid.

## The steps of a run

1. Place the source and listener. Assign [materials](../user-guide/materials.md).
2. Compute the [wave](wave-solver.md) and [ray](geometrical-solver.md) responses.
3. [Join the bands](hybrid.md) and [measure the response](../user-guide/results.md).
4. [Listen](../user-guide/listening.md) by applying the response to a dry recording.

{py:meth}`Simulation.run <auralis.Simulation.run>` · [Equations](equations.md)

# Acoustics

The [simulation pipeline](overview.md) computes the response for each source and
receiver. The [equations](equations.md) use the time convention $e^{+j\omega t}$.

| Model | Topics |
| --- | --- |
| Wave propagation | [FDTD](wave-solver.md), [domain decomposition](large-scenes.md) |
| Geometrical acoustics | [Reflections and diffraction](geometrical-solver.md), [crossover](hybrid.md) |
| Radiation and reception | [Directivity](directivity-from-geometry.md), [spatial audio](binaural-ambisonics.md) |
| Moving sources | [Delay and Doppler shift](moving-sources.md) |
| Outdoor propagation | [Ground](outdoor-ground.md), [weather](outdoor-weather.md), [turbulence](outdoor-turbulence.md) |

[Notation](../reference/glossary.md) · [Bibliography](../reference/bibliography.md)

```{toctree}
:hidden:

Overview <overview>
Wave solver <wave-solver>
Ray tracing <geometrical-solver>
Crossover <hybrid>
Directivity <directivity-from-geometry>
Motion <moving-sources>
Spatial audio <binaural-ambisonics>
Outdoor sound <outdoor-ground>
Weather <outdoor-weather>
Turbulence <outdoor-turbulence>
GPUs and large scenes <large-scenes>
Equations <equations>
Glossary <../reference/glossary>
References <../reference/bibliography>
```

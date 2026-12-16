# Acoustics

Start with the [engine overview](overview.md) for a diagram of the signal path.
Use the [glossary](../reference/glossary.md) for symbols and units.

## How sound travels

- [Low frequencies](wave-solver.md) use a grid to capture interference and room modes.
- [High frequencies](geometrical-solver.md) use image sources and ray tracing.
- [The crossover](hybrid.md) combines both into a single impulse response.

## Sources and listeners

- [Source directivity](directivity-from-geometry.md) describes how a speaker radiates.
- [Moving sources and listeners](moving-sources.md) introduce time shifts and Doppler effects.
- [Binaural sound and Ambisonics](binaural-ambisonics.md) preserve direction for playback.

## Outdoor sound

Follow a reflection from the [ground](outdoor-ground.md), see how
[weather bends paths](outdoor-weather.md), or study
[fluctuations caused by turbulence](outdoor-turbulence.md).

## Technical details

See [GPUs and large scenes](large-scenes.md), [equations](equations.md)
and [references](../reference/bibliography.md).


```{toctree}
:hidden:
:titlesonly:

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

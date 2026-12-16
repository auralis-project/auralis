# Acoustics

Auralis combines waves and rays into one impulse response.
[See how a run works](overview.md) or look up a [term](../reference/glossary.md).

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

## How sound travels

At low frequencies, [waves](wave-solver.md) form room modes.
At high frequencies, [rays](geometrical-solver.md) trace reflections.

![Filter gains. Both reach 0.5 at 500 Hz.](../figures/crossover.svg)

In this example, both filters pass half the amplitude at 500 Hz.
[How the crossover works](hybrid.md)

## Sources and listeners

[Speaker directivity](directivity-from-geometry.md) · [Motion](moving-sources.md) ·
[Headphones and Ambisonics](binaural-ambisonics.md)

## Outdoor sound

[Ground reflections](outdoor-ground.md) · [Wind and temperature](outdoor-weather.md) ·
[Turbulence](outdoor-turbulence.md)

## Technical details

[Large scenes](large-scenes.md) · [Equations](equations.md) ·
[References](../reference/bibliography.md)

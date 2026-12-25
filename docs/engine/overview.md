# Simulation pipeline

For a fixed source and receiver, the impulse response $h(t)$ maps the dry signal
$x(t)$ to the received signal $y(t)$ by convolution.

$$
y(t) = \int_0^\infty h(\tau)\,x(t-\tau)\,\mathrm{d}\tau .
$$

![From a 3D model to an impulse response](../figures/engine_overview.svg)

## Solver selection

| Mode | Low frequencies | High frequencies |
| --- | --- | --- |
| `survey` | Geometrical | Geometrical |
| `default` | FDTD | Geometrical |
| `advanced` | Configurable | Configurable |

The [crossover](hybrid.md) combines the two responses before
[parameter extraction](../user-guide/results.md) and [auralization](../user-guide/listening.md).
For time-dependent propagation, see [motion](moving-sources.md).

{py:meth}`Simulation.run <auralis.Simulation.run>` · [Equations](equations.md)

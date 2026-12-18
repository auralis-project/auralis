# Solver accuracy

These checks use known physical solutions or independent numerical references.
For measured rooms, see [BRAS](bras-results.md).

## Wave solver

![Simulated peaks and exact room modes](../figures/verification/box_modes.png)

| Check | Error |
| --- | --- |
| Free field at 4 m | 0.07 dB and 8 mm up to the crossover |
| Rigid box modes at 10 cm grid spacing | −5.6% by default, 0.7% with anisotropic correction |
| Impedance plane | 0.44 dB up to 500 Hz |
| Helmholtz resonance through a slot | −2.7% |

## Reflections and diffraction

| Check | Error |
| --- | --- |
| Ground reflection | 0.23 dB for image sources, 0.77 dB for waves up to 400 Hz |
| Edge diffraction against boundary elements | 0.75 dB |
| Image sources and radiosity | 0.17 dB for C50 and 5.5% for EDT |

## Ray count

![Variation in room parameters as the ray count changes](../figures/convergence/rays.png)

At 200,000 rays, random variation in T30 was below 1% in this test.
Geometry and materials can contribute larger errors.

[Reference calculations][reports]

[reports]: https://github.com/auralis-project/auralis/tree/main/benchmarks/reports/validation

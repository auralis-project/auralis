# Rigid sphere and screen

Run from the repository root with the native libraries.

```bash
python -m benchmarks.rigid_sphere sphere.csv --engine gpu
```

Use `--engine native` for CPU. This selects the wave solver. Rays run on CPU.

One reciprocal solve covers 48 directions at 300 mm from the centre.
The microphone is at 130 mm. The sphere radius and screen half-width are 87.5 mm.
Each grid uses the highest requested crossover for the wave run (`wave_hz`).

Each row covers one band and visibility group. `level_db` compares energy to free field.
`relative_error` is the complex L2 error divided by the analytical sphere response norm.
The screen has no reference. `silent` counts zero impulse responses.
The nominal wave grid band ends at 1.5 times `wave_hz`. Timings repeat for reused solves.

To check the upper band on the 320-triangle sphere, run

```bash
AURALIS_SUBGRID_MAX=2500 python -m benchmarks.rigid_sphere fine.csv --engine gpu --shape 2 \
    --dx-mm 3 2.5 2 1.5 --cross-hz 1700 2300 7750
```

This raises the subgrid limit to keep three subdivisions per axis.
Allow up to 10 GB of host RAM for the subgrid alone.

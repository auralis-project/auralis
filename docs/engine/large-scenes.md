# CPU and GPU settings

## Estimate memory

```python
cost = sim.estimate(gpus=2)
print(cost["memory"], cost["total_s"])
```

`gpus=2` estimates a grid shared by two devices. The estimate does not reserve them.
In survey mode, `memory` is `None` because there is no wave grid.

## Select devices

| Work | Setting | Effect |
| --- | --- | --- |
| Many pairs | `sim.run(pair_workers=4)` | Render up to four pairs concurrently. |
| GPU ray tracing | `sim.run(pair_workers=2, pair_gpus=[0, 1])` | Assign one worker per GPU. |
| Independent sources | `sim.run(source_gpus=[0, 1])` | Run one direct wave solve per GPU at a time. |
| Large grid | `AURALIS_FDTD_GPUS=0,1` | Share each wave grid across two GPUs. |
| CPU only | `AURALIS_GPU=0` | Disable GPU use. |

[Parallel examples and restrictions](../scripting/python-api.md#parallel-runs)

## Memory limits

If a grid is too large, lower `transition_hz` in advanced mode or share the grid
across GPUs. Halving the crossover reduces the number of grid cells by about eight.
For an automatic crossover, Auralis can lower the frequency to fit.

[Environment variables](../reference/environment.md)

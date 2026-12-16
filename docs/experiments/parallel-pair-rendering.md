# Parallel pair rendering

Use `pair_workers` to render several source and listener pairs at once. Each worker
needs its own memory. Starting the workers can cost more than it saves on small runs.

<details class="report">
<summary>Settings, tests and results</summary>

Use `sim.run(pair_workers=5)` inside an importable Python script guarded by
`if __name__ == "__main__":`. The parent computes the wave band and delivers
progress in source and receiver order. Each worker keeps a separate scene
and CUDA context. Account for memory per process and limit CPU threads per
worker. Small runs may lose time to process startup.

With a working Auralis CUDA library and a compatible CuPy installation,
`AURALIS_SYNTH_BACKEND=cuda` selects batched double precision FFTs for the
air absorption subbands and a CUDA kernel for directional Ambisonic
mixing up to order two. Its products and sums round separately in the
same order as CPU mixing. The default is `cpu`. This setting is independent
of the solver used for ray tracing. The CUDA filters require GPU access.

Run `python -m benchmarks.performance.ensemble_accuracy` to compare both filters with identical
CUDA tracing. On CR2, CR3 and CR4, all 30 pairs had identical echograms,
direction moments and reported acoustic parameter dictionaries. The maximum
absolute sample difference divided by the peak of each reference signal
was below 3.8e-16 across binaural, omni and Ambisonic outputs. CUDA filtered
samples can differ in their last bits.

## Ten pairs on one GPU

Run `python -m benchmarks.performance.ensemble_check 1` and repeat with five workers, then
with five workers and CUDA filters. Add `--mode survey` for the second row.
Each invocation runs three times with the same two CR2 sources and five
receivers. The table shows wall time in seconds averaged over the last two
runs, including process startup and returning full bake results.

| Mode | Serial CPU filters | Five CPU filter workers | Five CUDA filter workers |
|---|---:|---:|---:|
| Hybrid | 36.98 | 21.91 | 12.21 |
| Survey | 37.34 | 18.39 | 8.38 |

The final column uses the CUDA filters and directional mixing together
(`cuda+mix` in the CSV). A separate run with only the filters on CUDA
gave 13.28 and 8.31 seconds. The output hashes agree across these two
CUDA configurations. The small Survey timing difference is within the
variation between repeats.

The runs used one GB200, 32 available CPU cores and one OpenBLAS thread.
The serial run used four OpenMP and six synthesis threads. The parallel
runs used two OpenMP threads per worker and three CPU synthesis threads
or six with CUDA filters. Other jobs shared the node. These are indicative
timings for this scene. The check compares hashes of the audio, ray
histograms, directional moments and acoustic parameters. The hashes
match for serial and parallel rendering with CPU filters.

## Independent FDTD sources on several GPUs

```python
if __name__ == "__main__":
    results = sim.run(source_gpus=[0, 1], pair_workers=5)
```

The list uses ordinals within `CUDA_VISIBLE_DEVICES`. Each device runs
one direct FDTD source at a time, with all its receivers on the same grid.
Spawned processes keep the parent device list unchanged. Pair workers use
the normal rendering device. Each GPU must hold a complete wave grid.
This mode requires direct FDTD runs. If reciprocity would reduce the number
of runs, benchmark it before forcing `wave_reciprocal=False`. Leave
`AURALIS_FDTD_GPUS` unset. That variable splits a single grid across GPUs.
Keep CUDA initialization inside the main guard so children can select
their device first. The reported wave time spans the first submission
to the last completed wave solve in each group and can overlap rendering.

For a throughput check, `--sources 8` adds six evenly spaced sources between
the two CR2 positions. These extra positions have no measurement scores.
All runs below used 32 CPU cores, GPU tracing and GPU wave solves, with one
cold run per configuration. Other jobs shared the node. Use
`python -m benchmarks.performance.ensemble_check 1 --sources 8 --repeats 1` for the first row.
For the next two rows set both CUDA backends, change the worker count to
five and add `--source-gpus 0 1` for the final row.

| Eight sources, five receivers | Elapsed (s) | Speedup |
|---|---:|---:|
| Serial, one GPU, CPU filters and calibration | 171.05 | 1.00 |
| Five workers, one GPU | 40.55 | 4.22 |
| Five workers, two GPUs for direct wave runs | 31.91 | 5.36 |

The two CUDA rendering configurations produced identical output digests.
The serial CPU filter output has a different digest. The roundoff comparison
above is for the original measured positions only.

</details>

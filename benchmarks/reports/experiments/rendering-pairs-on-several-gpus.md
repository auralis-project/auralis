# Rendering pairs on several GPUs

The wave calculation and the rendering of source and listener pairs can use separate
groups of GPUs. The example assigns two GPUs to sources and four to rendering.

<details class="report">
<summary>Settings, tests and results</summary>

```python
if __name__ == "__main__":
    results = sim.run(source_gpus=[0, 1], pair_workers=4, pair_gpus=[0, 1, 2, 3])
```

The example distributes direct wave solves over two GPUs. Four processes
share the queue of source and receiver pairs. Each process traces rays on
its assigned GPU and uses that device for CUDA synthesis when enabled.
Pair rendering also works without a wave band. Omit `source_gpus` for Survey.

The entries of `pair_gpus` are distinct ordinals in the visible device list.
Use at least one pair and one worker per requested device. Extra workers
cycle through the list. Each worker needs its own memory for the scene,
trace buffers and synthesis. Even a single explicit device starts a child
process. Keep CUDA initialization inside the main guard. If GPU tracing is
unavailable, the call raises an error.

## Timing on CR2

Run the following command with both `AURALIS_CALIBRATION_BACKEND=cuda`
and `AURALIS_SYNTH_BACKEND=cuda`. The reference run used four visible
GB200 GPUs, 32 CPU cores, one OpenBLAS thread, two OpenMP threads and six
synthesis threads per process.

```bash
python -m benchmarks.performance.ensemble_check 4 --sources 8 --repeats 2 --source-gpus 0 1
```

Add `--pair-gpus 0 1 2 3` for the second row. For the third, also set
the worker count to eight and use `--source-gpus 0 1 2 3`. Both runs
include worker startup and full results for the same 40 pairs.

| Wave GPUs | Rendering GPUs | Workers | First run (s) | Second run (s) |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 1 | 4 | 32.59 | 30.57 |
| 2 | 4 | 4 | 24.71 | 22.81 |
| 4 | 4 | 8 | 21.60 | 19.66 |

Distributing pair rendering reduced mean elapsed time by 25% with
four workers. Increasing both wave parallelism and worker count reduced
it by 35% from the first row. The three configurations gave the same
digest in all six runs. Timings on a shared node can vary.

## Reusing event filters

Within a pair, the binaural or stereo pass and the Ambisonic pass use the
same reflection filters. The renderer retains up to 32 MiB of filter arrays
and at most 4,096 entries for the second pass. It also reuses the fractional
delay phase ramp across the channels of each Ambisonic arrival.

Use the same CUDA and thread settings as above. Repeat for CR3 and CR4.

```bash
python -m benchmarks.performance.ensemble_check 4 --mode survey --repeats 1 --room CR2 --pair-gpus 0 1 2 3
```

These single runs include worker startup and ten pairs per room. The
first column omits `--pair-gpus`. The two last columns isolate the change
to filter and delay reuse with four rendering GPUs.

| Room | One GPU before (s) | Four GPUs before (s) | Four GPUs after (s) |
| --- | ---: | ---: | ---: |
| CR2 | 10.46 | 8.78 | 8.74 |
| CR3 | 22.20 | 21.95 | 16.32 |
| CR4 | 23.10 | 22.43 | 18.76 |

All three digests agree within each room. CR2 shows little timing change
from reuse. Survey treats the non-watertight meshes of CR3 and CR4 as open
scenes. Both use longer reflection filters and report a filter length cap
of 341 ms. These timings do not describe the closed-room validation setup.

</details>

# Source and receiver batches on tetrahedral meshes

Each source or listener uses only a few nearby mesh weights. Storing those weights
together lets the solver handle many positions without a full vector for each one.

<details class="report">
<summary>Settings, tests and results</summary>

Pressure interpolation stores only the nonzero weights for each source
and receiver. The first call caches padded cell bounds, six doubles per
cell. Below 32 points each point scans the bounds of all cells. Only candidate
cells need a barycentric test. The test averages traces on shared faces
in the original cell order. Continuous residual modes accumulate these
weights directly at the mesh nodes. The static solve still needs a dense
right-hand side per distinct point.

The first two tables record the original comparison of dense and sparse
scans before the addition of the slab index below. Run the following
checks on one CPU thread. The times below are medians
of three repetitions after a warm-up on an Arm Neoverse V2 CPU. The cold column
includes rebuilding the bounds on each repetition. All comparisons
check the sparse indices, row offsets and weights byte for byte.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 AURALIS_GPU=0
for room in CR2 CR3 CR4
do
    python -m benchmarks.validation.mesh.dg_ports "$room" "$room.csv"
done
python -m benchmarks.validation.mesh.dg_port_wave short.csv
python -m benchmarks.validation.mesh.dg_port_wave full.csv --full-rate
```

The first seven points are the room sources and microphones. Larger
batches add points sampled uniformly by mesh volume with a fixed seed.
The cut meshes use closer outer layers and split wall crossings.
The table gives interpolation times in milliseconds. The last column
gives the size of the old dense temporary in decimal MB. This size
does not measure peak resident memory.

| Room | Points | Dense (ms) | Cold (ms) | Warm (ms) | Dense MB |
| --- | ---: | ---: | ---: | ---: | ---: |
| CR2 | 7 | 9.16 | 3.17 | .48 | 6.4 |
| CR3 | 7 | 13.57 | 4.51 | .63 | 9.7 |
| CR4 | 7 | 11.38 | 3.84 | .56 | 8.3 |
| CR2 | 512 | 650 | 34.7 | 32.3 | 471 |
| CR3 | 512 | 969 | 46.2 | 42.4 | 713 |
| CR4 | 512 | 823 | 41.2 | 38.6 | 604 |

## Pressure response cost

The second check starts with the prepared CR2 mesh of 28,759 cells.
Each timed call assembles the operators, solves for 42 continuous modes
with blended mass, optionally adds static residual modes and computes
all filtered pressure samples. Mesh generation, ray tracing and binaural
rendering are outside the timing. The short run covers 100 ms at 8 kHz.
The longer run covers one second at 48 kHz. Times are in seconds.

| Rate | Sources | Receivers | Residual modes | Dense | Sparse |
| --- | ---: | ---: | --- | ---: | ---: |
| 8 kHz | 2 | 5 | Off | .728 | .717 |
| 8 kHz | 2 | 5 | On | .765 | .744 |
| 8 kHz | 8 | 56 | On | 1.123 | .912 |
| 8 kHz | 8 | 504 | Off | 1.420 | .785 |
| 48 kHz | 2 | 5 | Off | .749 | .741 |
| 48 kHz | 2 | 5 | On | .786 | .747 |
| 48 kHz | 8 | 56 | On | 1.793 | 1.587 |
| 48 kHz | 2 | 254 | Off | 1.640 | 1.312 |

Pressure samples match bit for bit in all eight runs. The large gains
in interpolation matter most when there are many probes. With just
two sources and five receivers, small timing differences can be noise.
See `benchmarks/validation/mesh/data/dg_ports.csv` and `benchmarks/validation/mesh/data/dg_port_wave.csv`.

A separate CUDA comparison uses the baseline of the partition tip
room check, including projected wall areas and plane matching.
The low bands match byte for byte before and after the change on
all 30 source and microphone pairs in CR2, CR3 and CR4.

## Packed bounds for microphone arrays

At 32 points or more, the solver builds a reusable index of 16 slabs
along each coordinate axis. A bit records each cell whose padded bounds
touch a slab. Intersecting three masks gives candidate cells for a point.
The solver checks the original bounds and barycentric weights in cell
order. It divides large batches into blocks and splits dense candidate
sets before unpacking them. A single point with many candidates can
still use a direct scan.

The table gives median times in milliseconds for 512 points over seven
repetitions on one Arm Neoverse V2 CPU thread. Cold times include building
the cell bounds and any index. Warm times reuse both. The last column
counts extra array bytes for slab masks and slab boundaries.

| Room | Scan cold | Indexed cold | Scan warm | Indexed warm | Extra bytes |
|---|---:|---:|---:|---:|---:|
| CR2 | 34.98 | 7.73 | 32.48 | 4.06 | 172,968 |
| CR3 | 46.25 | 11.50 | 41.93 | 6.29 | 261,384 |
| CR4 | 40.00 | 9.97 | 39.88 | 5.88 | 221,736 |

The pressure check repeats the CR2 experiment above with the sparse
scan as reference. The large array extends the 504 receivers to 4096
with another volume-weighted sample. Each call includes assembly,
the 42-mode solve and filtered pressure output. It excludes meshing,
ray tracing and binaural rendering. The table gives median seconds for
eight sources at 8 kHz over 100 ms without residual modes. Each variant
runs three times after warm-up. CUDA runs use one B200 each.

| Receivers | CPU scan | CPU indexed | CUDA scan | CUDA indexed |
|---|---:|---:|---:|---:|
| 504 | 0.714 | 0.687 | 0.704 | 0.670 |
| 4096 | 1.313 | 1.094 | 1.185 | 0.962 |

All 18 pressure comparisons match byte for byte within each backend.
On the shared node small differences can be noise. With two sources
and 254 receivers at 48 kHz, CUDA time changes from 0.912 to 0.905 s.
See `benchmarks/validation/mesh/data/dg_slabs.csv` and `benchmarks/validation/mesh/data/dg_slab_wave.csv` for all
sizes. To repeat the checks, use separate output paths for CPU and CUDA.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for room in CR2 CR3 CR4
do
    AURALIS_GPU=0 python -m benchmarks.validation.mesh.dg_slabs "$room" "$room.csv"
done
for device in cpu gpu
do
    opts=()
    if [ "$device" = gpu ]
    then
        unset AURALIS_GPU
        opts=(--cuda)
    else
        export AURALIS_GPU=0
    fi
    python -m benchmarks.validation.mesh.dg_port_wave "$device.csv" --scan "${opts[@]}"
    python -m benchmarks.validation.mesh.dg_port_wave "${device}48.csv" --scan --full-rate "${opts[@]}"
    python -m benchmarks.validation.mesh.dg_port_wave "${device}array.csv" --scan --array "${opts[@]}"
done
```

</details>

# CUDA free-field calibration

With CuPy, CUDA can run the empty reference grid used for wave calibration. This
setting is independent of the room calculation. The default uses the CPU.

<details class="report">
<summary>Settings, tests and results</summary>

Set `AURALIS_CALIBRATION_BACKEND=cuda` with CuPy to run the empty FDTD
reference grid on CUDA. This is separate from the room solve and from
the synthesis backend. The default is `cpu`. The two implementations
preserve the order of the reference stencil, including rounding of
products before addition. The final receiver dot products and Wiener
filter use the same host operations. Cache entries are backend specific.

Run `python -m benchmarks.performance.calibration_check 9 13.5 22.5` with one GPU. Each row
uses a different grid, a 100 Hz crossover, a 3.5 s target duration and
fourth order in the interior. All complex filters and effective bands
were array equal. The first CUDA call includes initialization.

| Points per wavelength | CPU (s) | CUDA (s) |
|---|---:|---:|
| 9 | 6.747 | .894 |
| 13.5 | 22.120 | .162 |
| 22.5 | 105.177 | .329 |

Calibration is usually cached after the first source. For both CR2 sources
together at 22.5 points per wavelength, the entire wave precomputation
fell from 100.74 s to 4.85 s in separate runs. At 27 it fell from 198.01 s
to 5.85 s. The room solve ran on a GPU in all four cases. The reported
acoustic errors above agreed for both calibration methods. The speedup
depends on how much of the run the empty grid takes.

</details>

# Benchmarks

Run these commands from the repository root. Each study is a Python module.

## Check the published scores

The comparison uses the tables in [treble/data](treble/data). It needs only the Python
standard library. It does not run a simulation or download recordings.

```bash
python -m benchmarks.treble.bras_coverage
python -m benchmarks.treble.bras_comparison comparison.csv
cmp comparison.csv benchmarks/treble/data/bras_comparison.csv
```

The first command reports the results against the published curves and the recordings.
The next two commands rebuild the original table and compare it with the saved copy.
See [the repeated comparison](reports/validation/bras-repeat.md) for the seed groups
and the inputs needed to rerun the simulations.

## Find a study

| Folder | Contents |
| --- | --- |
| [bras/rooms](bras/rooms) | Room protocols, geometry and coupled rooms |
| [bras/sources](bras/sources) | Driver models and directivity |
| [bras/grids](bras/grids) | Grid spacing, offsets and sensitivity |
| [bras/seating](bras/seating) | CR4 rows, seats and absorption |
| [bras/objects](bras/objects) | RS1, RS5, RS6 and RS7 |
| [treble](treble) | Comparisons and shared score tables |
| [reports](reports/validation/index.md) | Measurement protocols, experiments and raw comparisons |
| [performance](performance) | CPU and GPU timings and memory use |
| [validation](validation) | Solver, mesh, rendering and outdoor checks |

[BRAS](../BRAS/README.md) holds the scenes, manifests and reference runs.
Keep new runs in a separate output folder. Some studies need local BRAS recordings
or a measured head.

Run the benchmark tests with `AURALIS_GPU=0 python -m pytest tests/benchmarks -q`.

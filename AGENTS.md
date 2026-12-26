# AGENTS.md

Notes for coding assistants that work on Auralis or use it.

## What Auralis is

Auralis simulates the sound of a room or an open scene (a street, outdoor ground, weather) and
renders it for listening. It is a hybrid engine:

- a wave solver (FDTD) below a transition frequency, for modes, interference and diffraction,
- image sources and ray tracing above it,
- a crossover that joins both into one impulse response, rendered binaural or Ambisonics.

It is validated against BRAS, the room acoustics benchmark of TU Berlin. It has a Python API,
an `auralis` command, and an MCP server for AI assistants.

## Install

Auralis supports Linux only. Install from a clone for development.
The distribution is named `auralis-acoustics`.
The Python import and command are both `auralis`.

```bash
git clone https://github.com/auralis-project/auralis.git
cd auralis
pip install -e ".[dev,mcp]"
auralis info
```

The install builds the native libraries when it finds a C++ compiler, and the GPU library when
it finds `nvcc`. `auralis info` says what it found. To build them by hand, build all three:

```bash
bash native/build.sh                  # CPU library
bash native/build_cuda.sh             # GPU library (needs nvcc)
bash native/build_cuda.sh --emulate   # CPU copy of the GPU code, used by the tests
```

The libraries go to `auralis/lib/linux-<arch>/`. If one is older than the others, the engine
warns about the version mismatch and falls back to slower code. Rebuild them after any change
in `native/`.

Optional extras: `formats` (model readers), `plot`, `notebooks`, `docs`, `mcp` (the MCP
server, Python 3.10 or later).

## Run the tests

This is the selection that runs on every push:

```bash
AURALIS_GPU=0 python -m pytest tests -q -m "not slow"
```

- `AURALIS_GPU=0` turns every GPU path off. Tests must pass without a GPU.
- Tests must pass without the local data folders. A test that needs one skips with a
  reason (see `tests/test_bras_data_checks.py`).
- Set `AURALIS_REFERENCE` to a second checkout to compare its ray and hybrid results with
  `python -m pytest tests/test_engine_layout.py -q`.
- `pytest tests` runs everything, slow tests included (about 20 minutes on 4 cores).

## Layout

| Path | What it holds |
|---|---|
| `auralis/` | The package. `room.py`, `simulation.py`, `results.py`: the high-level API. `cli.py`: the `auralis` command. |
| `auralis/engine/` | Configuration, scene loading, simulation pipeline and native bindings. |
| `auralis/engine/geometry/` | Scene geometry, ray intersections and surfaces. |
| `auralis/engine/wave/` | FDTD, DG, voxelization, wall filters and crossover. |
| `auralis/engine/geometrical/` | Image sources, ray tracing and diffraction. |
| `auralis/engine/propagation/` | Air, weather and ground effects. |
| `auralis/engine/acoustics/` | Materials, directivity, metrics and parameters. |
| `auralis/engine/rendering/` | Impulse responses, binaural audio, Ambisonics and motion. |
| `auralis/engine/gpu/` | Memory estimates, calibration and parallel runs. |
| `auralis/io/` | Model readers (OBJ, Odeon .Par, DXF, 3DM, IFC, SketchUp) and the geometry check. |
| `auralis/materials/` | The built-in material library. |
| `auralis/mcp/` | The MCP server (`auralis mcp`). |
| `native/` | C++ and CUDA sources of the native libraries, and their build scripts. |
| `BRAS/` | The benchmark harnesses against the BRAS measurements. One folder per scene, each with a README and its reference run. |
| `benchmarks/` | BRAS studies, Treble comparisons, performance and validation. |
| `tools/` | Utilities for models, audio and examples. |
| `tests/` | pytest tests. |
| `docs/` | The Read the Docs site (Sphinx and MyST). |
| `examples/` | Notebooks and scripts. |

Local data folders are not in the repository: `data_bras/` (BRAS measurements), `data_hrtf/`
(measured head), `data_odeon/` and `data_materials/` (licensed or unclear licences).

## Code style

- English everywhere: code, comments, docstrings, messages, CLI help and docs.
- A file starts with a one-line header. No banner or long module docstring.
- Docstrings are short but say what a function does, its units and its edge cases.
- Comments explain why, not what.
- No internal references in the code, comments or messages: no dates, names, journal entries
  or plan item numbers.
- Lines up to 100 characters. Match the style of the file you edit.
- Docs pages use plain English: short sentences, no semicolons, no long dashes.
- A new user-visible feature gets a section in `docs/`. The docs build must stay free of
  warnings: `sphinx-build -b html docs docs/_build/html`.

## Rules that matter

1. **Never fit to the measurements.** Materials and settings come from source data (BRAS
   material files, data sheets, physical models), never from the curves a test compares
   against. A good score reached by tuning on the target has no value.
2. **Loud fallbacks.** A fallback prints a warning. A silent fallback hides bugs.
3. **Bit for bit.** A refactor of the engine must give identical arrays and dicts.
   Prove it with a test that compares the old and new paths exactly. The published BRAS
   numbers must not move.
4. **New behaviour behind an option.** A change of engine behaviour that is not a pure bug fix
   goes behind an option, off by default, with its measured effect on the BRAS rooms.
5. **No licensed data in the repository.** Never copy anything from `data_odeon/` or
   `data_materials/` into the repo, a package, a test, a screenshot or a doc page. They are
   for local use only. `data_bras/` and `data_hrtf/` stay out of the repo too.
6. **Native libraries move together.** A new native function bumps the ABI version in the
   three libraries and in `auralis/engine/native.py`. Never bypass the version guard. Every
   ctypes function that takes a pointer declares its `argtypes`.
7. **No personal paths or account names** in any file of the repository. It is public.
8. **Measure first.** Justify an engine change with a number from a test or a benchmark.

## Run a simulation

Python:

```python
import auralis

room = auralis.Room.shoebox((7.0, 5.0, 3.0), materials={
    "floor": "parquet", "ceiling": "acoustic_tile", "walls": "plaster"})
talker = auralis.Source((1.5, 2.5, 1.6), name="talker", directivity="voice")
listener = auralis.Receiver((5.0, 2.0, 1.2), name="listener", azimuth_deg=180)

sim = auralis.Simulation(room, [talker], [listener], mode="survey")
print(sim.estimate())
results = sim.run()
print(results["talker", "listener"]["T30"])   # 7 octaves, 125 Hz to 8 kHz
results.save("first_room")
```

Modes: `survey` (rays only, fast on a CPU), `default` (wave solver below an automatic
transition, rays above), `advanced` (every setting as given). Small fast runs for tests:
`engine={"n_rays": 2000, "ism_order": 1}`.

Command line:

```bash
auralis materials carpet
auralis check model.obj
auralis estimate BRAS/CR2/cr2_dodecahedron_fitted31_dir_omni.json --mode survey
auralis run BRAS/CR2/cr2_dodecahedron_fitted31_dir_omni.json --mode survey -o cr2_survey
auralis params cr2_survey/LS1__MP1_omni.wav
auralis auralize cr2_survey/LS1__MP1.wav dry.wav -o wet.wav
```

From an AI assistant: `auralis mcp --root FOLDER` serves the same tools over the Model
Context Protocol. See `docs/scripting/mcp.md`.

## Documentation

- <https://auralis.readthedocs.io>, built from `docs/`.
- `docs/scripting/python-api.md` and `docs/scripting/cli.md` for scripting.
- `docs/validation/` and `BRAS/*/README.md` for the validation and how to reproduce it.

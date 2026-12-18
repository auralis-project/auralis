# Installation

Use Python 3.9 or later in a fresh virtual environment. The package named
`auralis` on PyPI belongs to a different project.

## Linux x86_64 CPU wheel

Download the `auralis_acoustics` file ending in `linux_x86_64.whl` from
[GitHub Releases](https://github.com/auralis-project/auralis/releases).
Run `python -m pip install path/to/file.whl` with the downloaded file.
The wheel includes the CPU library.

## From source

Build from source for CUDA, development or other platforms. To install a specific release,
add `--branch v0.1.0` to `git clone` before the URL, using the tag you want.

```bash
git clone https://github.com/auralis-project/auralis.git
cd auralis
python -m pip install -e .
```

## Check the installation

```bash
auralis info
```

Look for the version and the list of native libraries. The Python engine works
without them. A C++ compiler speeds up CPU runs. For a build log, run
`python -m pip install -v -e .`.

[Run your first simulation](quickstart.md) or [connect an MCP client](../scripting/mcp.md).

## Requirements

| Part | Needs |
|---|---|
| Engine | Python 3.9 or later |
| Building the CPU library | A C++17 compiler (g++, clang or MSVC) |
| GPU library | An NVIDIA GPU and the CUDA Toolkit (nvcc 11.8 or later) |

## Optional parts

From a clone, run `python -m pip install -e ".[notebooks]"` for the notebook extra.
For a wheel, use `python -m pip install "path/to/file.whl[notebooks]"`.

| Extra | Installs | Used for |
|---|---|---|
| `dxf` | ezdxf | Reading DXF models |
| `rhino` | rhino3dm | Reading Rhino 3DM models |
| `ifc` | ifcopenshell | Reading IFC models |
| `skp` | openskp | Reading SketchUp models (Python 3.10 or later) |
| `formats` | All four readers | |
| `plot` | matplotlib | `plot()` on results |
| `mcp` | The MCP Python SDK | `auralis mcp`, for AI assistants (Python 3.10 or later) |
| `notebooks` | Jupyter, matplotlib, pandas | The tutorials |
| `dev` | pytest | The tests |
| `docs` | Sphinx and its extensions | Building this documentation |

## The GPU library

<details>
<summary>Check CUDA and choose a GPU build</summary>

The install looks for `nvcc` on your `PATH`, in `CUDA_HOME` and in
`CUDA_PATH`. These variables change what it builds:

| Variable | Effect |
|---|---|
| `AURALIS_BUILD_CUDA` | `1`: the GPU library is required, the install fails without it. `0`: do not build it. Not set: build it when `nvcc` is found. |
| `AUR_CUDA_ARCH` | The GPU architecture, for example `sm_89` |
| `AURALIS_BUILD_EMU` | `1`: also build the CPU copy of the GPU code. The tests use it. |
| `CXX` | The C++ compiler for the CPU library |

nvcc asks the GPU it sees for its architecture. If no GPU is visible at build
time, set it yourself:

```bash
AUR_CUDA_ARCH=sm_89 pip install -e .    # RTX 40 series, RTX 2000 Ada
AUR_CUDA_ARCH=sm_86 pip install -e .    # RTX 30 series
```

If your system nvcc is too old for your GPU, install a recent one in a separate
conda environment and put it first in your `PATH`:

```bash
conda create -n auralis-cuda -c nvidia/label/cuda-12.4.1 cuda-nvcc cuda-cudart-dev
conda activate auralis-cuda
pip install -e .
```

</details>

## Build the libraries by hand

<details>
<summary>Build the CPU, CUDA and emulation libraries</summary>

You can also build the libraries with the scripts in `native/`:

```bash
bash native/build.sh
bash native/build_cuda.sh
bash native/build_cuda.sh --emulate
```

- `build.sh` builds the CPU library (`libauralis`).
- `build_cuda.sh` builds the GPU library (`libauralis_cuda`).
- `build_cuda.sh --emulate` builds a CPU copy of the GPU code for the tests.

On Windows, use `native\build.bat` and `native\build_cuda.bat`.

The libraries go to `auralis/lib/<platform>/`, for example
`auralis/lib/linux-x86_64/`. Build all three together. If one library is older
than the others, the engine sees a version mismatch. It then prints a warning
and falls back to slower code.

</details>

## Run the tests

```bash
pip install -e ".[dev,mcp,dxf,rhino,ifc]" h5py
AURALIS_GPU=0 pytest tests -m "not slow"
```

This is the selection that runs on every push. `pytest tests` runs everything,
including the slow tests (about 20 minutes on 4 cores). Some tests need data
that is not in the repository, for example measurements or licensed libraries.
They are skipped when the data is missing.

## Optional data

Some features use data that you download separately. See
{doc}`../reference/data-licences` for what each folder holds and its licence.

| Folder | Content | Used for |
|---|---|---|
| `data_bras/` | BRAS measurements | Comparing with measurements |
| `data_hrtf/` | The FABIAN measured head | Binaural output with a real head |
| `data_odeon/` | Odeon material library and recordings | Local use only, with an Odeon licence |

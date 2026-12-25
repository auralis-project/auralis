# Native builds

Run these commands from a [source checkout](installation.md#from-source).
The CPU backend needs a C++17 compiler. CUDA builds also require `nvcc`.

## CUDA

The installer searches `PATH`, `CUDA_HOME` and `CUDA_PATH` for `nvcc`.
Set the architecture explicitly if the build host cannot query the GPU.

```bash
AURALIS_BUILD_CUDA=1 AUR_CUDA_ARCH=sm_89 python -m pip install -v -e .
```

| Variable | Effect |
| --- | --- |
| `AURALIS_BUILD_CUDA` | Require CUDA with `1`, disable it with `0`. Unset enables detection. |
| `AUR_CUDA_ARCH` | Target architecture, e.g. `sm_86` or `sm_89` |
| `AURALIS_BUILD_EMU` | Set to `1` for CPU emulation of the GPU kernels |
| `CXX` | C++ compiler |

## Manual build

```bash
bash native/build.sh
bash native/build_cuda.sh
bash native/build_cuda.sh --emulate
```

On Windows use `native/build.bat` and `native/build_cuda.bat`.
Rebuild all three libraries in `auralis/lib/<platform>/` after a native change.
The engine warns on incompatible versions and selects a slower backend.

## Tests

```bash
python -m pip install -e ".[dev,mcp,dxf,rhino,ifc]" h5py
AURALIS_GPU=0 python -m pytest tests -m "not slow"
```

## Documentation

Use Python 3.12. Sphinx resolves Python signatures, equations and references.
Zensical builds the site in `docs/_build/html`.

```bash
python -m pip install -r docs/requirements.txt
sphinx-build -W -b html docs docs/_build/html
```

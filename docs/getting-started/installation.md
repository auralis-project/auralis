# Installation

Requires Linux and Python 3.9 or later.

```bash
python -m pip install auralis-acoustics
auralis info
```

Use `import auralis` in Python. The command `pip install auralis` installs
an unrelated [text-to-speech project](https://pypi.org/project/auralis/).

## Linux CPU wheel

Download the `manylinux` wheel for x86_64 from
[GitHub Releases](https://github.com/auralis-project/auralis/releases).
The wheel includes the native CPU library.

```bash
python -m pip install ./auralis_acoustics-*.whl
```

## From source

Use a source build for CUDA, development or other Linux architectures.

```bash
git clone https://github.com/auralis-project/auralis.git
cd auralis
python -m pip install -e .
```

The installer builds the CPU library with a C++17 compiler and the GPU library
with CUDA Toolkit 11.8 or later. See [native builds](native.md) for compiler settings.

## Verification

```bash
auralis info
```

Check the version and detected libraries before the [first simulation](quickstart.md).

## Optional dependencies

Install extras from the repository, for example `python -m pip install -e ".[devices]"`.

| Extra | Function |
| --- | --- |
| `devices` | Mesh import and SOFA files |
| `sensor` | Streaming with PyTorch |
| `formats` | DXF, Rhino, IFC and SketchUp readers |
| `plot`, `notebooks` | Figures and Jupyter tutorials |
| `mcp` | MCP server (Python 3.10+) |
| `dev`, `docs` | Tests and documentation (Python 3.12 for the site) |

Individual readers are available as `dxf`, `rhino`, `ifc` and `skp` (Python 3.10+).
[Measurement data and licences](../reference/data-licences.md) are separate.

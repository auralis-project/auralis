# Getting started

Start with Python 3.9 or later and a CPU. The MCP server needs Python 3.10 or later.

1. [Install Auralis](installation.md) and check which libraries are available.
2. [Run your first simulation](quickstart.md) in a simple room.
3. [Listen to the result](../user-guide/listening.md) or
   [connect an MCP client](../scripting/mcp.md).

## Learn with a notebook

Install the notebook tools with `pip install -e ".[notebooks]"` in the repository.
Open the files in `examples/notebooks/` to change the examples.

- [Build a room](../tutorials/01_first_room.ipynb) and plot its response.
- [Model a seminar room](../tutorials/02_bras_seminar_room.ipynb) from BRAS.
- [Change a material](../tutorials/03_materials_and_wave_solver.ipynb) and test the wave solver.
- [Analyse a recording](../tutorials/04_impulse_response_parameters.ipynb) without a room model.

If a command fails, see [Troubleshooting](../reference/troubleshooting.md).


```{toctree}
:hidden:
:titlesonly:

Installation <installation>
First simulation <quickstart>
MCP setup <../scripting/mcp>
Tutorials <tutorials>
Troubleshooting <../reference/troubleshooting>
```

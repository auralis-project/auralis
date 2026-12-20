# API reference

```{toctree}
:hidden:
:maxdepth: 1

Room and Material <rooms>
Source and Receiver <positions>
Simulation <python-api>
Results and audio <results>
Devices <devices>
Spatial fields <fields>
Microphones and sensors <sensor>
Wave probes <wave-probes>
Vary and Study <studies>
Model readers <models>
Material library <materials-library>
Engine functions <api-reference>
Engine settings <../reference/settings>
Environment <../reference/environment>
Command line <cli>
Physics checks <validation>
MCP tools <mcp-tools>
JSON manifests <manifests>
```

## Python

| Function or class | Use |
| --- | --- |
| {py:meth}`Room.shoebox <auralis.Room.shoebox>` | Build a rectangular room. |
| {py:meth}`Room.from_file <auralis.Room.from_file>` | Import a mesh. |
| {py:meth}`Room.set_material <auralis.Room.set_material>` | Assign a finish to a layer. |
| {py:meth}`Material.porous <auralis.Material.porous>` | Model an absorber and an air gap. |
| {py:class}`~auralis.Source`, {py:class}`~auralis.Receiver` | Place a source and a listener. |
| {py:class}`~auralis.Simulation` | Choose a mode and the pairs to render. |
| {py:meth}`Simulation.estimate <auralis.Simulation.estimate>` | Estimate time and memory. |
| {py:meth}`Simulation.run <auralis.Simulation.run>` | Compute impulse responses. |
| {py:meth}`Simulation.sweep <auralis.Simulation.sweep>` | Compare designs. |
| {py:class}`~auralis.Results`, {py:class}`~auralis.PairResult` | Read parameters and audio. |
| {py:meth}`PairResult.auralize <auralis.PairResult.auralize>` | Listen in the room. |
| {py:meth}`Results.save <auralis.Results.save>` | Export WAV, CSV and JSON files. |
| {py:meth}`Results.load <auralis.Results.load>` | Open a saved run. |
| {py:class}`~auralis.Vary`, {py:class}`~auralis.Study` | Set up a parameter sweep. |
| {py:class}`~auralis.StudyResults` | Read each variant or compare all variants. |
| {py:func}`auralis.parameters` | Measure a recorded or simulated response. |
| {py:func}`auralis.auralize` | Apply an impulse response to a recording. |
| {py:func}`auralis.info` | Check libraries and GPU availability. |

[Model readers](models.md) · [Material library](materials-library.md) ·
[Engine functions](api-reference.md) · [Engine settings](../reference/settings.md)

## Other interfaces

[Command line](cli.md) · [MCP tools](mcp-tools.md) · [JSON manifests](manifests.md) ·
[Environment variables](../reference/environment.md)

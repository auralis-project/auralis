# API reference

Choose how to run Auralis. All three interfaces use the same engine.

- [Python](python-api.md) for scripts, notebooks and repeated runs.
- [Command line](cli.md) for models, saved responses and batch jobs.
- [MCP tools](mcp-tools.md) for a connected client. [Set up the server](mcp.md) first.

## Look up a method or setting

| I need | Reference |
| --- | --- |
| Classes, arguments and return values | [Python signatures](api-reference.md) |
| Geometry and units | [Model readers](models.md) |
| Absorption data and presets | [Material library](materials-library.md) |
| A scene in a JSON file | [Manifests](manifests.md) |
| Raw responses and solver access | [Engine API](engine-api.md) |
| All solver options | [BakeConfig](../reference/settings.md) |
| Runtime controls | [Environment variables](../reference/environment.md) |


```{toctree}
:hidden:
:titlesonly:

Python <python-api>
Command line <cli>
MCP tools <mcp-tools>
Python signatures <api-reference>
Model readers <models>
Material library <materials-library>
Manifests <manifests>
Engine API <engine-api>
Engine settings <../reference/settings>
Environment <../reference/environment>
```

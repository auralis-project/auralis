(ai-assistants-mcp)=
# Set up MCP

Connect a client to Auralis using the Model Context Protocol (MCP).
The server runs locally. Choose a working folder for models, simulations and audio.

## Install

From the repository root, use Python 3.10 or later.

```bash
python -m pip install -e ".[mcp]"
auralis mcp --root ./auralis-work --check
```

Check the reported folder and tool list. If the SDK is missing, install the
extra in the same environment as the `auralis` command.

## Connect an assistant

Choose a stdio server in your client. Replace the sample paths with absolute
paths. Find the executable with `command -v auralis` on Linux or macOS,
or `where auralis` on Windows.

```json
{
  "mcpServers": {
    "auralis": {
      "command": "/path/to/venv/bin/auralis",
      "args": ["mcp", "--root", "/path/to/auralis-work"]
    }
  }
}
```

Your client starts the server. Restart the client after editing the configuration.

<details>
<summary>Claude Code and Claude Desktop</summary>

**Claude Code:**

```bash
claude mcp add auralis -- /path/to/venv/bin/auralis mcp --root /path/to/auralis-work
```

Add `--scope project` to save it in the `.mcp.json` file of the current project.

**Claude Desktop:** open the configuration file. It is
`~/Library/Application Support/Claude/claude_desktop_config.json` on macOS and
`%APPDATA%\Claude\claude_desktop_config.json` on Windows. Add the server, then
restart the app.

</details>

## An example session

Try this request in your client.

> Build a 7 × 5 × 3 m room with carpet, an acoustic ceiling and plaster walls.
> Put a talker at one end and a listener at the other. Run a survey, report
> the reverberation time and STI, and save a speech sample for headphones.

Check the output folder with `list_files`.
See the [tool calls for this example](mcp-tools.md#an-example-session).

## Start the server

<details>
<summary>Manual startup and command options</summary>

```bash
auralis mcp --root ~/auralis-work
```

`python -m auralis.mcp --root ~/auralis-work` does the same. You do not
usually start it yourself: the assistant starts it from its configuration.

| Option | Meaning |
|---|---|
| `--root FOLDER` | The working folder. Required. Models, rooms, runs and sounds live here. |
| `--local-materials` | Also offer the local Odeon material library. Off by default. See below. |
| `--check` | Print the setup and exit |

</details>

## Tools

[Look up a tool or resource](mcp-tools.md#tools), including materials and audio inputs.

## Runs

[Track a simulation](mcp-tools.md#runs) or read a completed run.

## Safety

- Every path is relative to the working folder. An absolute path is accepted
  only inside it. A path that leaves it, also through a symbolic link, is
  refused.
- Engine settings that name a file must point inside the working folder too.
  A measured head is given by name (`"fabian"`, when installed) or as a file
  inside the working folder.
- The server prints nothing on its standard output except the protocol. The
  messages of the engine go to the standard error, which most clients keep in
  a log.

**Licensed materials.** What a tool returns goes to the assistant, and so to
its provider. The local Odeon library is licensed for local research use, so
it is off by default. `--local-materials` turns it on. Check first that your
licence allows it.

## Troubleshooting

| Problem | What to do |
|---|---|
| The client says the server failed to start | Run the same command in a terminal with `--check`. Use the full path of `auralis`. |
| "the MCP Python SDK is not installed" | `pip install -e ".[mcp]"` in the environment of the `auralis` command |
| A path is refused | Put the file in the working folder, and give its path relative to it |
| A run is `interrupted` | The server stopped during the run. Start the run again. |
| A run is slow | `estimate_run` first. Use `survey` mode on a CPU. |

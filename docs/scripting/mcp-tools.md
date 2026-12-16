# MCP tools

[Set up the server](mcp.md) and call `server_info` to check the available tools.
All file paths refer to the working folder.

## Tools

| Tool | What it does |
|---|---|
| `server_info` | Version, working folder, GPU, modes, directivities, heads. Call it first. |
| `list_files` | Files of the working folder |
| `read_docs` | The list of documentation pages, or one page |
| `load_model` | Read a model file: layers, areas, closure, volume |
| `check_model` | Check a model for gaps and other geometry errors |
| `search_materials`, `get_material` | Search the material library, or read one material |
| `build_room` | A room from a shoebox or a model file, with a material per layer, sources and receivers |
| `update_room` | Change the materials, sources, receivers or air of a room |
| `list_rooms`, `describe_room` | The saved rooms. A room's layers, volume, warnings and Sabine and Eyring estimates. |
| `generate_room` | A parametric room from the room generator, when it is installed |
| `estimate_run` | Rough run time and memory before a run |
| `run_simulation` | Start a run of a room or a manifest, in `survey` or `default` mode. It returns a run id at once, or waits with `wait=true`. |
| `run_status`, `list_runs`, `cancel_run` | Follow, list and stop runs |
| `get_results` | Parameters per pair: T20, T30, EDT, C50, C80, D50, Ts, G, SPL per octave, STI and overall levels |
| `measure_ir` | The parameters of any impulse response WAV of the working folder |
| `auralize` | Convolve a dry sound with a response and write a WAV file |

A room is saved as `rooms/NAME.json`. A run writes `runs/RUN_ID/`: its job,
its status, its log and a `results/` folder. That folder is the one of
`auralis run` and `Results.save`, so `auralis.Results.load` reads it.

A material in `build_room` is one of:

- a library id or name, for example `"auralis:plaster"` or `"carpet_heavy"`,
- seven absorption values, 125 Hz to 8 kHz:
  `{"absorption": [0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1], "scattering": 0.2}`,
- a porous layer from its physical data:
  `{"porous": {"sigma": 10000, "thickness_mm": 50, "air_gap_mm": 100}}`.

The dry sound of `auralize` is a mono WAV of the working folder, or a synthetic
signal: `speechish`, `clicks`, `sweep` or `noise_bursts`.

**Resources.** Clients that show resources also get:

| Resource | Content |
|---|---|
| `auralis://materials` | The material library as JSON, with the licence of each library |
| `auralis://docs` | The list of documentation pages |
| `auralis://docs/SECTION/PAGE` | One page, for example `auralis://docs/scripting/python-api` |

The documentation pages are there when Auralis runs from a clone.

## Runs

A run starts in its own process. The server stays responsive, and an error in
the engine cannot stop it. One run goes at a time: a second
`run_simulation` is refused while the first is going.

With `wait=true`, the tool waits for the end of the run, up to `timeout_s`
seconds (600 by default). Clients that track progress get a progress
notification with the current stage. Otherwise, the assistant calls
`run_status` until the state is `done`, then `get_results`.

`survey` mode runs on a CPU in seconds to minutes. `default` mode adds the wave
solver. It is much faster on a GPU. Ask the assistant to call `estimate_run`
first for a large model.

`run_simulation` also runs an engine manifest of the working folder (see
{doc}`manifests`), with `manifest` instead of `room`. Mode `manifest` keeps the
engine settings of the file, as the BRAS benchmark does. Mode `survey` or
`default` uses the settings of that mode with the air of the manifest.

## An example session

You type: "Make a 7 by 5 by 3 m meeting room with a carpet, an acoustic
ceiling and plaster walls. Put a talker at one end and a listener at the
other. What is the reverberation time and the STI? I want to hear it."

The assistant calls:

1. `search_materials` with `"carpet"`, `"acoustic tile"` and `"plaster"`, and
   picks the ids.
2. `build_room`:

   ```json
   {"name": "meeting", "shoebox": [7, 5, 3],
    "materials": {"floor": "auralis:carpet_heavy", "ceiling": "auralis:acoustic_tile",
                  "walls": "auralis:plaster"},
    "sources": [{"name": "talker", "position": [1.5, 2.5, 1.6], "directivity": "voice"}],
    "receivers": [{"name": "listener", "position": [5.5, 2.0, 1.2], "azimuth_deg": 180}]}
   ```

   The answer gives the volume, the layer areas and the Sabine and Eyring
   estimates.
3. `run_simulation` with `{"room": "meeting", "mode": "survey", "wait": true}`.
   The answer holds the run id and the state `done`.
4. `get_results` with the run id and `["T30", "EDT", "C50", "STI"]`.
5. `auralize` with the run id and `"signal": "speechish"`. It writes
   `runs/RUN_ID/auralized/talker__listener_binaural_speechish.wav`.

Then you open that file in the working folder and listen with headphones.

# Auralis Studio

A comprehensive graphical user interface for the [Auralis](https://github.com/auralis-project/auralis) room acoustics simulator, featuring interactive 3D visualization of rooms, sources, and receivers.

## Features

- **3D Visualization**: Interactive Three.js viewport showing the room geometry, source positions, and receiver positions with orientation indicators
- **Room Creation**: Create shoebox rooms with custom dimensions and per-layer materials, or import OBJ models
- **Material Library**: Browse and search 167+ acoustic materials from the built-in library
- **Source Configuration**: Place sources with adjustable position, directivity pattern, gain, and SPL
- **Receiver Configuration**: Place listeners with adjustable position, head model, and orientation
- **Simulation Controls**: Choose between survey, default, and advanced modes with full parameter control
- **Cost Estimation**: Estimate run time and memory before running
- **Results Visualization**: View T30, EDT, C80, D50, STI and other ISO 3382 parameters
- **Impulse Response Plots**: Interactive charts of impulse responses and Schroeder decay curves
- **Audio Playback**: Listen to binaural auralizations directly in the browser
- **Windows Compatible**: Runs on Windows, Linux, and macOS

## Quick Start

### Windows

Double-click `launcher/run_gui.bat` or run from a command prompt:

```batch
gui\launcher\run_gui.bat
```

### Linux / macOS

```bash
bash gui/launcher/run_gui.sh
```

### Manual

```bash
# Install dependencies
pip install -e ".[dev]"  # from the repo root
pip install fastapi uvicorn python-multipart

# Start the server
python -m gui
```

The browser will open automatically at `http://127.0.0.1:8000`.

## Usage

1. **Create a Room**: Click "+ New" in the Room panel. Choose a shoebox room with custom dimensions and materials, or import an OBJ file.
2. **Add Sources**: Click "+ Add" in the Sources panel. Set position, directivity, and level.
3. **Add Receivers**: Click "+ Add" in the Receivers panel. Set position and orientation.
4. **Configure Simulation**: Go to the Simulation tab. Choose a mode (survey is fastest, default is hybrid wave+ray).
5. **Estimate** (optional): Click "Estimate Cost" to see expected run time and memory.
6. **Run**: Click "Run Simulation" and watch the progress bar.
7. **View Results**: Go to the Results tab. See acoustic parameters, plot impulse responses, and play binaural audio.

## 3D Viewport Controls

- **Left-drag**: Rotate the view
- **Right-drag**: Pan
- **Scroll**: Zoom
- **Click** on a source or receiver to select and edit it
- **Toolbar**: Switch between perspective, top, front, and side views; toggle grid and axes

## Configuration

Environment variables:

| Variable | Default | Description |
|---|---|---|
| `AURALIS_GUI_HOST` | `127.0.0.1` | Server host |
| `AURALIS_GUI_PORT` | `8000` | Server port |
| `AURALIS_GUI_NO_BROWSER` | unset | Set to `1` to skip opening the browser |

## Architecture

```
gui/
  backend/
    main.py       FastAPI server wrapping the auralis Python API
    models.py     Pydantic request/response models
  frontend/
    index.html    Single-page application
    css/style.css Dark theme stylesheet
    js/api.js     REST API client
    js/scene3d.js Three.js 3D visualization
    js/app.js     Main application logic
  launcher/
    run_gui.bat   Windows launcher
    run_gui.sh    Linux/macOS launcher
  __main__.py     Server entry point
```

The backend wraps the Auralis Python API with a REST interface. The frontend is a vanilla JavaScript single-page application using Three.js for 3D rendering and Chart.js for result plots. No build step is required.

## Requirements

- Python 3.9 or later
- Auralis (installed from the parent repository)
- FastAPI, uvicorn, python-multipart
- A modern web browser with WebGL support (Chrome, Firefox, Edge, Safari)

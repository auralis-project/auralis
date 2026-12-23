# -*- coding: utf-8 -*-
"""FastAPI backend for the Auralis GUI: wraps the auralis Python API."""
from __future__ import annotations

import json
import os
import sys
import tempfile
import threading
import time
from pathlib import Path
from typing import Optional

import numpy as np
from fastapi import FastAPI, HTTPException, UploadFile, File, BackgroundTasks
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import FileResponse, JSONResponse
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel

# Add the auralis package to the path
_AURALIS_ROOT = Path(__file__).resolve().parent.parent.parent
if str(_AURALIS_ROOT) not in sys.path:
    sys.path.insert(0, str(_AURALIS_ROOT))

import auralis
from auralis.engine.acoustics.materials import PRESET_NAMES
from auralis.engine.acoustics.directivity import DIRECTIVITY_NAMES

from .models import (
    Vec3, MaterialCreate, RoomShoeboxCreate, RoomImportCreate,
    LayerMaterialUpdate, SourceCreate, SourceUpdate,
    ReceiverCreate, ReceiverUpdate, SimulationCreate,
    SimulationRunRequest, AuralizeRequest,
)

app = FastAPI(title="Auralis GUI", version="0.1.0")

app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],
    allow_credentials=True,
    allow_methods=["*"],
    allow_headers=["*"],
)

# ---------------------------------------------------------------------------
# Session state: holds the current room, sources, receivers, simulation, results
# ---------------------------------------------------------------------------

class SessionState:
    def __init__(self):
        self.room: Optional[auralis.Room] = None
        self.sources: dict[str, auralis.Source] = {}
        self.receivers: dict[str, auralis.Receiver] = {}
        self.simulation: Optional[auralis.Simulation] = None
        self.results: Optional[auralis.Results] = None
        self.simulation_status: str = "idle"
        self.simulation_progress: float = 0.0
        self.simulation_message: str = ""
        self.simulation_error: Optional[str] = None
        self.lock = threading.Lock()

    def reset(self):
        with self.lock:
            self.room = None
            self.sources = {}
            self.receivers = {}
            self.simulation = None
            self.results = None
            self.simulation_status = "idle"
            self.simulation_progress = 0.0
            self.simulation_message = ""
            self.simulation_error = None


state = SessionState()

# ---------------------------------------------------------------------------
# Info endpoints
# ---------------------------------------------------------------------------

@app.get("/api/info")
def get_info():
    """Auralis version, engine info, available materials and directivities."""
    info = auralis.info()
    try:
        from auralis import materials as lib
        library_materials = [
            {"id": m.id, "name": m.name, "category": m.category, "library": m.library}
            for m in lib.search("")
        ]
    except Exception:
        library_materials = []
    return {
        "auralis": info,
        "preset_materials": PRESET_NAMES,
        "directivities": DIRECTIVITY_NAMES,
        "library_materials": library_materials,
        "modes": ["survey", "default", "advanced"],
        "heads": ["model", "fabian"],
        "bands_hz": [125, 250, 500, 1000, 2000, 4000, 8000],
    }


@app.get("/api/materials")
def list_materials(query: str = ""):
    """Search the material library."""
    try:
        from auralis import materials as lib
        results = []
        for m in lib.search(query):
            results.append({
                "id": m.id,
                "name": m.name,
                "category": m.category,
                "library": m.library,
                "absorption": list(m.absorption) if hasattr(m, "absorption") else None,
                "scattering": m.scattering if hasattr(m, "scattering") else None,
                "description": m.description if hasattr(m, "description") else "",
            })
        return {"materials": results}
    except Exception as e:
        # Fall back to engine presets
        results = []
        q = query.casefold()
        for name in PRESET_NAMES:
            if q in name.casefold():
                mat = auralis.room.preset_material(name)
                results.append({
                    "id": f"auralis:{name}",
                    "name": name,
                    "category": "preset",
                    "library": "auralis",
                    "absorption": list(mat.absorption),
                    "scattering": mat.scattering,
                    "description": "",
                })
        return {"materials": results}


@app.get("/api/materials/{material_id}")
def get_material(material_id: str):
    """Get details of one material."""
    try:
        mat = auralis.Material.from_library(material_id)
        return {
            "id": material_id,
            "name": mat.name,
            "absorption": list(mat.absorption),
            "scattering": mat.scattering,
            "transmission": mat.transmission,
        }
    except Exception as e:
        raise HTTPException(status_code=404, detail=str(e))


# ---------------------------------------------------------------------------
# Room endpoints
# ---------------------------------------------------------------------------

@app.post("/api/room/shoebox")
def create_shoebox(req: RoomShoeboxCreate):
    """Create a shoebox room."""
    with state.lock:
        try:
            room = auralis.Room.shoebox(
                tuple(req.size),
                materials=req.materials,
                origin=tuple(req.origin),
                split_walls=req.split_walls,
                name=req.name,
            )
            state.room = room
            state.sources = {}
            state.receivers = {}
            state.simulation = None
            state.results = None
            return room_to_dict(room)
        except Exception as e:
            raise HTTPException(status_code=400, detail=str(e))


@app.post("/api/room/import")
async def import_room(file: UploadFile = File(...), materials_json: str = "{}"):
    """Import a room from an OBJ file."""
    with state.lock:
        try:
            suffix = Path(file.filename).suffix or ".obj"
            with tempfile.NamedTemporaryFile(delete=False, suffix=suffix) as tmp:
                content = await file.read()
                tmp.write(content)
                tmp_path = tmp.name
            try:
                mats = json.loads(materials_json)
                room = auralis.Room.from_file(tmp_path, materials=mats or None)
                state.room = room
                state.sources = {}
                state.receivers = {}
                state.simulation = None
                state.results = None
                return room_to_dict(room)
            finally:
                os.unlink(tmp_path)
        except Exception as e:
            raise HTTPException(status_code=400, detail=str(e))


@app.get("/api/room")
def get_room():
    """Get the current room."""
    with state.lock:
        if state.room is None:
            raise HTTPException(status_code=404, detail="No room loaded")
        return room_to_dict(state.room)


@app.put("/api/room/material")
def set_layer_material(req: LayerMaterialUpdate):
    """Set the material of a room layer."""
    with state.lock:
        if state.room is None:
            raise HTTPException(status_code=404, detail="No room loaded")
        try:
            state.room.set_material(req.layer, req.material)
            return room_to_dict(state.room)
        except Exception as e:
            raise HTTPException(status_code=400, detail=str(e))


@app.delete("/api/room")
def delete_room():
    """Clear the current room and all associated data."""
    state.reset()
    return {"ok": True}


def room_to_dict(room: auralis.Room) -> dict:
    """Serialize a Room to a dict for the frontend."""
    vertices = room.vertices.tolist()
    faces = room.faces.tolist()
    face_layer = room.face_layer.tolist()
    bbox_min, bbox_max = room.bbox
    materials = {}
    for layer in room.layer_names:
        mat = room._materials.get(layer)
        if mat is not None:
            materials[layer] = {
                "name": mat.name,
                "absorption": list(mat.absorption),
                "scattering": mat.scattering if isinstance(mat.scattering, float) else list(mat.scattering),
            }
        else:
            materials[layer] = None
    layer_areas = room.layer_areas
    return {
        "name": room.name,
        "vertices": vertices,
        "faces": faces,
        "face_layer": face_layer,
        "layer_names": room.layer_names,
        "materials": materials,
        "missing_materials": room.missing_materials,
        "bbox": {"min": bbox_min.tolist(), "max": bbox_max.tolist()},
        "area": room.area,
        "volume": room.volume,
        "is_closed": room.is_closed,
        "layer_areas": layer_areas,
        "n_triangles": len(room.faces),
        "n_vertices": len(room.vertices),
    }


# ---------------------------------------------------------------------------
# Source endpoints
# ---------------------------------------------------------------------------

@app.post("/api/sources")
def create_source(req: SourceCreate):
    """Add a source to the scene."""
    with state.lock:
        try:
            kwargs = {"name": req.name, "directivity": req.directivity,
                      "gain_db": req.gain_db, "spl_1m": req.spl_1m}
            if req.forward is not None:
                kwargs["forward"] = tuple(req.forward)
            elif req.azimuth_deg is not None or req.elevation_deg is not None:
                kwargs["azimuth_deg"] = req.azimuth_deg
                kwargs["elevation_deg"] = req.elevation_deg
            src = auralis.Source(tuple(req.position), **kwargs)
            state.sources[req.name] = src
            return source_to_dict(src)
        except Exception as e:
            raise HTTPException(status_code=400, detail=str(e))


@app.get("/api/sources")
def list_sources():
    """List all sources."""
    with state.lock:
        return {"sources": [source_to_dict(s) for s in state.sources.values()]}


@app.get("/api/sources/{name}")
def get_source(name: str):
    with state.lock:
        if name not in state.sources:
            raise HTTPException(status_code=404, detail=f"Source '{name}' not found")
        return source_to_dict(state.sources[name])


@app.put("/api/sources/{name}")
def update_source(name: str, req: SourceUpdate):
    """Update a source."""
    with state.lock:
        if name not in state.sources:
            raise HTTPException(status_code=404, detail=f"Source '{name}' not found")
        try:
            old = state.sources[name]
            kwargs = {"name": name}
            kwargs["position"] = tuple(req.position) if req.position is not None else tuple(old.position)
            kwargs["directivity"] = req.directivity if req.directivity is not None else old.directivity
            kwargs["gain_db"] = req.gain_db if req.gain_db is not None else old.gain_db
            kwargs["spl_1m"] = req.spl_1m if req.spl_1m is not None else old.spl_1m
            if req.forward is not None:
                kwargs["forward"] = tuple(req.forward)
            elif req.azimuth_deg is not None or req.elevation_deg is not None:
                kwargs["azimuth_deg"] = req.azimuth_deg
                kwargs["elevation_deg"] = req.elevation_deg
            else:
                kwargs["forward"] = tuple(old.forward)
            src = auralis.Source(**kwargs)
            state.sources[name] = src
            return source_to_dict(src)
        except Exception as e:
            raise HTTPException(status_code=400, detail=str(e))


@app.delete("/api/sources/{name}")
def delete_source(name: str):
    with state.lock:
        if name not in state.sources:
            raise HTTPException(status_code=404, detail=f"Source '{name}' not found")
        del state.sources[name]
        return {"ok": True}


def source_to_dict(src: auralis.Source) -> dict:
    return {
        "name": src.name,
        "position": src.position.tolist(),
        "directivity": src.directivity,
        "gain_db": src.gain_db,
        "spl_1m": src.spl_1m,
        "forward": src.forward.tolist(),
    }


# ---------------------------------------------------------------------------
# Receiver endpoints
# ---------------------------------------------------------------------------

@app.post("/api/receivers")
def create_receiver(req: ReceiverCreate):
    """Add a receiver to the scene."""
    with state.lock:
        try:
            kwargs = {"name": req.name, "head": req.head}
            if req.forward is not None:
                kwargs["forward"] = tuple(req.forward)
            elif req.azimuth_deg is not None or req.elevation_deg is not None:
                kwargs["azimuth_deg"] = req.azimuth_deg
                kwargs["elevation_deg"] = req.elevation_deg
            rcv = auralis.Receiver(tuple(req.position), **kwargs)
            state.receivers[req.name] = rcv
            return receiver_to_dict(rcv)
        except Exception as e:
            raise HTTPException(status_code=400, detail=str(e))


@app.get("/api/receivers")
def list_receivers():
    """List all receivers."""
    with state.lock:
        return {"receivers": [receiver_to_dict(r) for r in state.receivers.values()]}


@app.get("/api/receivers/{name}")
def get_receiver(name: str):
    with state.lock:
        if name not in state.receivers:
            raise HTTPException(status_code=404, detail=f"Receiver '{name}' not found")
        return receiver_to_dict(state.receivers[name])


@app.put("/api/receivers/{name}")
def update_receiver(name: str, req: ReceiverUpdate):
    """Update a receiver."""
    with state.lock:
        if name not in state.receivers:
            raise HTTPException(status_code=404, detail=f"Receiver '{name}' not found")
        try:
            old = state.receivers[name]
            kwargs = {"name": name}
            kwargs["position"] = tuple(req.position) if req.position is not None else tuple(old.position)
            kwargs["head"] = req.head if req.head is not None else old.head
            if req.forward is not None:
                kwargs["forward"] = tuple(req.forward)
            elif req.azimuth_deg is not None or req.elevation_deg is not None:
                kwargs["azimuth_deg"] = req.azimuth_deg
                kwargs["elevation_deg"] = req.elevation_deg
            else:
                kwargs["forward"] = tuple(old.forward)
            rcv = auralis.Receiver(**kwargs)
            state.receivers[name] = rcv
            return receiver_to_dict(rcv)
        except Exception as e:
            raise HTTPException(status_code=400, detail=str(e))


@app.delete("/api/receivers/{name}")
def delete_receiver(name: str):
    with state.lock:
        if name not in state.receivers:
            raise HTTPException(status_code=404, detail=f"Receiver '{name}' not found")
        del state.receivers[name]
        return {"ok": True}


def receiver_to_dict(rcv: auralis.Receiver) -> dict:
    return {
        "name": rcv.name,
        "position": rcv.position.tolist(),
        "head": rcv.head,
        "forward": rcv.forward.tolist(),
    }


# ---------------------------------------------------------------------------
# Simulation endpoints
# ---------------------------------------------------------------------------

@app.post("/api/simulation/prepare")
def prepare_simulation(req: SimulationCreate):
    """Create the simulation object (does not run it)."""
    with state.lock:
        if state.room is None:
            raise HTTPException(status_code=400, detail="No room loaded")
        if not state.sources:
            raise HTTPException(status_code=400, detail="No sources defined")
        if not state.receivers:
            raise HTTPException(status_code=400, detail="No receivers defined")
        try:
            kwargs = {
                "mode": req.mode,
                "temperature_c": req.temperature_c,
                "humidity_percent": req.humidity_percent,
                "ambisonic_order": req.ambisonic_order,
                "head": req.head,
            }
            if req.transition_hz is not None:
                kwargs["transition_hz"] = req.transition_hz
            if req.ir_length is not None:
                kwargs["ir_length"] = req.ir_length
            if req.open_scene is not None:
                kwargs["open_scene"] = req.open_scene
            if req.engine:
                kwargs["engine"] = req.engine
            sim = auralis.Simulation(
                state.room,
                list(state.sources.values()),
                list(state.receivers.values()),
                **kwargs,
            )
            state.simulation = sim
            return {
                "ok": True,
                "mode": sim.mode,
                "n_sources": len(sim.sources),
                "n_receivers": len(sim.receivers),
            }
        except Exception as e:
            raise HTTPException(status_code=400, detail=str(e))


@app.get("/api/simulation/estimate")
def estimate_simulation():
    """Estimate run time and memory."""
    with state.lock:
        if state.simulation is None:
            raise HTTPException(status_code=400, detail="No simulation prepared")
        try:
            est = state.simulation.estimate()
            return est
        except Exception as e:
            raise HTTPException(status_code=400, detail=str(e))


@app.post("/api/simulation/run")
def run_simulation(req: SimulationRunRequest, background_tasks: BackgroundTasks):
    """Run the simulation in the background."""
    with state.lock:
        if state.simulation is None:
            raise HTTPException(status_code=400, detail="No simulation prepared")
        if state.simulation_status == "running":
            raise HTTPException(status_code=409, detail="Simulation already running")
        state.simulation_status = "running"
        state.simulation_progress = 0.0
        state.simulation_message = "Starting..."
        state.simulation_error = None
    background_tasks.add_task(_run_simulation_task, req.pair_workers)
    return {"ok": True, "status": "running"}


def _run_simulation_task(pair_workers: int):
    """Background task that runs the simulation."""
    try:
        def progress_callback(frac, stage):
            with state.lock:
                state.simulation_progress = float(frac)
                state.simulation_message = str(stage)

        with state.lock:
            sim = state.simulation
        results = sim.run(progress=progress_callback, pair_workers=pair_workers)
        with state.lock:
            state.results = results
            state.simulation_status = "done"
            state.simulation_progress = 1.0
            state.simulation_message = "Complete"
    except Exception as e:
        with state.lock:
            state.simulation_status = "error"
            state.simulation_error = str(e)
            state.simulation_message = f"Error: {e}"


@app.get("/api/simulation/status")
def simulation_status():
    """Get the simulation run status."""
    with state.lock:
        return {
            "status": state.simulation_status,
            "progress": state.simulation_progress,
            "message": state.simulation_message,
            "error": state.simulation_error,
        }


# ---------------------------------------------------------------------------
# Results endpoints
# ---------------------------------------------------------------------------

@app.get("/api/results")
def get_results():
    """Get all results."""
    with state.lock:
        if state.results is None:
            raise HTTPException(status_code=404, detail="No results available")
        return results_to_dict(state.results)


@app.get("/api/results/{source_name}/{receiver_name}")
def get_pair_result(source_name: str, receiver_name: str):
    """Get results for one source-receiver pair."""
    with state.lock:
        if state.results is None:
            raise HTTPException(status_code=404, detail="No results available")
        try:
            pair = state.results[source_name, receiver_name]
            return pair_to_dict(pair, include_ir=False)
        except KeyError:
            raise HTTPException(status_code=404, detail=f"Pair {source_name}->{receiver_name} not found")


@app.get("/api/results/{source_name}/{receiver_name}/ir")
def get_pair_ir(source_name: str, receiver_name: str, which: str = "omni", max_points: int = 2000):
    """Get the impulse response data for plotting."""
    with state.lock:
        if state.results is None:
            raise HTTPException(status_code=404, detail="No results available")
        try:
            pair = state.results[source_name, receiver_name]
            data = pair.response(which)
            data = np.asarray(data)
            if data.ndim == 2:
                data = data[:, 0]
            n = len(data)
            step = max(1, n // max_points)
            indices = np.arange(0, n, step)
            t = indices / pair.fs
            return {
                "t": t.tolist(),
                "amplitude": data[indices].tolist(),
                "fs": pair.fs,
                "duration": n / pair.fs,
                "which": which,
            }
        except KeyError:
            raise HTTPException(status_code=404, detail=f"Pair {source_name}->{receiver_name} not found")
        except Exception as e:
            raise HTTPException(status_code=400, detail=str(e))


@app.get("/api/results/{source_name}/{receiver_name}/decay")
def get_pair_decay(source_name: str, receiver_name: str):
    """Get Schroeder decay curves per octave band."""
    with state.lock:
        if state.results is None:
            raise HTTPException(status_code=404, detail="No results available")
        try:
            pair = state.results[source_name, receiver_name]
            from auralis.engine.acoustics import rirmetrics as rm
            omni = np.asarray(pair.omni, dtype=np.float64)
            bands_hz = [125.0, 250.0, 500.0, 1000.0, 2000.0, 4000.0, 8000.0]
            bands = rm.octave_split(omni, pair.fs, bands_hz)
            t = np.arange(bands.shape[1]) / pair.fs
            step = max(1, len(t) // 500)
            curves = {}
            for lab, x in zip(["125", "250", "500", "1k", "2k", "4k", "8k"], bands):
                db = rm.schroeder_db(x)
                curves[lab] = {
                    "t": t[::step].tolist(),
                    "db": db[::step].tolist(),
                }
            return {"curves": curves}
        except KeyError:
            raise HTTPException(status_code=404, detail=f"Pair {source_name}->{receiver_name} not found")
        except Exception as e:
            raise HTTPException(status_code=400, detail=str(e))


@app.get("/api/results/{source_name}/{receiver_name}/wav/{which}")
def download_pair_wav(source_name: str, receiver_name: str, which: str = "binaural"):
    """Download a WAV file of a pair's response."""
    with state.lock:
        if state.results is None:
            raise HTTPException(status_code=404, detail="No results available")
        try:
            pair = state.results[source_name, receiver_name]
            with tempfile.NamedTemporaryFile(delete=False, suffix=".wav") as tmp:
                tmp_path = tmp.name
            pair.save_wav(tmp_path, which=which)
            return FileResponse(
                tmp_path,
                media_type="audio/wav",
                filename=f"{source_name}__{receiver_name}_{which}.wav",
            )
        except KeyError:
            raise HTTPException(status_code=404, detail=f"Pair {source_name}->{receiver_name} not found")
        except Exception as e:
            raise HTTPException(status_code=400, detail=str(e))


@app.post("/api/results/auralize")
def auralize_pair(req: AuralizeRequest):
    """Auralize a dry WAV file with a pair's impulse response."""
    with state.lock:
        if state.results is None:
            raise HTTPException(status_code=404, detail="No results available")
        try:
            pair = state.results[req.source_name, req.receiver_name]
            output_path = req.output_path or tempfile.mktemp(suffix=".wav")
            pair.auralize(req.dry_wav_path, path=output_path, which=req.which, normalize=req.normalize)
            return FileResponse(
                output_path,
                media_type="audio/wav",
                filename=f"auralized_{req.source_name}__{req.receiver_name}.wav",
            )
        except KeyError:
            raise HTTPException(status_code=404, detail=f"Pair not found")
        except Exception as e:
            raise HTTPException(status_code=400, detail=str(e))


def results_to_dict(results: auralis.Results) -> dict:
    pairs = []
    for p in results.pairs:
        pairs.append(pair_to_dict(p, include_ir=False))
    return {
        "meta": _jsonable(results.meta),
        "pairs": pairs,
        "n_pairs": len(results.pairs),
        "fs": results.fs,
    }


def pair_to_dict(pair: auralis.PairResult, include_ir: bool = False) -> dict:
    d = {
        "source": pair.source,
        "receiver": pair.receiver,
        "fs": pair.fs,
        "duration": len(pair.omni) / pair.fs if pair.omni is not None else 0,
        "parameters": _jsonable(pair.parameters),
        "transition_hz": pair.transition_hz,
        "engine_used": pair.engine_used,
        "has_ambisonic": pair.ambisonic is not None,
    }
    if include_ir and pair.omni is not None:
        d["omni_length"] = len(pair.omni)
    return d


def _jsonable(x):
    if isinstance(x, dict):
        return {k: _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_jsonable(v) for v in x]
    if isinstance(x, np.ndarray):
        return x.tolist()
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating,)):
        return float(x)
    if x is None or isinstance(x, (str, int, float, bool)):
        return x
    return str(x)


# ---------------------------------------------------------------------------
# Reverberation estimate endpoint
# ---------------------------------------------------------------------------

@app.get("/api/room/reverb-estimate")
def get_reverb_estimate():
    """Get Sabine and Eyring reverberation time estimates."""
    with state.lock:
        if state.room is None:
            raise HTTPException(status_code=404, detail="No room loaded")
        try:
            return state.room.reverberation_estimate()
        except Exception as e:
            raise HTTPException(status_code=400, detail=str(e))


# ---------------------------------------------------------------------------
# Serve the frontend
# ---------------------------------------------------------------------------

_FRONTEND_DIR = Path(__file__).resolve().parent.parent / "frontend"

if _FRONTEND_DIR.exists():
    app.mount("/static", StaticFiles(directory=str(_FRONTEND_DIR)), name="static")

    @app.get("/")
    def serve_index():
        return FileResponse(str(_FRONTEND_DIR / "index.html"))

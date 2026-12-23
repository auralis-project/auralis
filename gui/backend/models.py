# -*- coding: utf-8 -*-
"""Pydantic models for the Auralis GUI API."""
from __future__ import annotations

from typing import Optional
from pydantic import BaseModel, Field


class Vec3(BaseModel):
    x: float
    y: float
    z: float

    def to_list(self):
        return [self.x, self.y, self.z]


class MaterialCreate(BaseModel):
    name: str
    absorption: list[float] = Field(description="7 octave values 125Hz-8kHz, or 1 value")
    scattering: float = 0.1
    transmission: float = 0.0


class RoomShoeboxCreate(BaseModel):
    name: str = "room"
    size: list[float] = Field(description="[lx, ly, lz] in metres")
    origin: list[float] = [0.0, 0.0, 0.0]
    materials: dict[str, str] = Field(description="{layer: material_name}")
    split_walls: bool = False


class RoomImportCreate(BaseModel):
    name: str = "imported"
    path: str
    materials: dict[str, str] = {}


class LayerMaterialUpdate(BaseModel):
    layer: str
    material: str


class SourceCreate(BaseModel):
    name: str
    position: list[float]
    directivity: Optional[str] = None
    gain_db: float = 0.0
    spl_1m: float = 94.0
    azimuth_deg: Optional[float] = None
    elevation_deg: Optional[float] = None
    forward: Optional[list[float]] = None


class SourceUpdate(BaseModel):
    position: Optional[list[float]] = None
    directivity: Optional[str] = None
    gain_db: Optional[float] = None
    spl_1m: Optional[float] = None
    azimuth_deg: Optional[float] = None
    elevation_deg: Optional[float] = None
    forward: Optional[list[float]] = None


class ReceiverCreate(BaseModel):
    name: str
    position: list[float]
    head: Optional[str] = None
    azimuth_deg: Optional[float] = None
    elevation_deg: Optional[float] = None
    forward: Optional[list[float]] = None


class ReceiverUpdate(BaseModel):
    position: Optional[list[float]] = None
    head: Optional[str] = None
    azimuth_deg: Optional[float] = None
    elevation_deg: Optional[float] = None
    forward: Optional[list[float]] = None


class SimulationCreate(BaseModel):
    room_name: str = "room"
    mode: str = "survey"
    transition_hz: Optional[float] = None
    ir_length: Optional[float] = None
    temperature_c: float = 20.0
    humidity_percent: float = 50.0
    ambisonic_order: int = 2
    head: str = "model"
    open_scene: Optional[bool] = None
    engine: dict = {}


class SimulationRunRequest(BaseModel):
    pair_workers: int = 1


class AuralizeRequest(BaseModel):
    source_name: str
    receiver_name: str
    dry_wav_path: str
    output_path: Optional[str] = None
    which: str = "binaural"
    normalize: bool = True

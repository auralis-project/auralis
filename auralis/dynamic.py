"""Render moving endpoints and time-varying scene geometry."""

import pickle
from collections import OrderedDict
from copy import copy
from dataclasses import replace
from hashlib import blake2b

import numpy as np
from scipy.signal import fftconvolve
from scipy.spatial.transform import Rotation

from .engine.pipeline import bake_pair
from .engine.presets import receiver_radii
from .engine.project import build_scene
from .engine.rendering.motion import (
    MotionConfig,
    MovingReceiver,
    MovingSource,
    Trajectory,
    render_scene_moving,
)
from .room import Room
from .simulation import _choose_engine

__all__ = ["DynamicScene", "Trajectory"]


class DynamicScene:
    """Room snapshots at emission times in seconds. Keep each room fixed after adding it."""

    def __init__(self, simulation):
        self.simulation = simulation
        self._rooms = {0.0: simulation.room}
        self._cache = OrderedDict()

    def add_room(self, time, room):
        """Set a geometry key at a nonnegative time, replacing any key at that time."""
        if not isinstance(room, Room) or not np.isfinite(time) or time < 0:
            raise ValueError("Expected a Room and a finite nonnegative time in seconds")
        self._rooms[float(time)] = room

    def move_layer(
        self, time, layer, translation=(0, 0, 0), orientation=(0, 0, 0, 1), pivot=(0, 0, 0)
    ):
        """Pose a layer relative to the original room, in m and xyzw about a pivot."""
        room = copy(self.simulation.room)
        mask = room.face_layer == room.layer_names.index(layer)
        if not mask.any():
            raise ValueError("The moving layer is empty")
        rotation = Rotation.from_quat(orientation)
        shift, pivot = np.asarray(translation, float), np.asarray(pivot, float)
        if not np.isfinite([shift, pivot]).all() or shift.shape != (3,) or pivot.shape != (3,):
            raise ValueError("Use three finite coordinates for translation and pivot")
        # A door and its frame can share vertices before the door moves.
        indices, inverse = np.unique(room.faces[mask], return_inverse=True)
        moved = rotation.apply(room.vertices[indices] - pivot) + pivot + shift
        room.faces = room.faces.copy()
        room.faces[mask] = len(room.vertices) + inverse.reshape(-1, 3)
        room.vertices = np.vstack((room.vertices, moved))
        self.add_room(time, room)

    def _weights(self, times):
        keys = sorted(self._rooms)
        groups = {}
        for i, t in enumerate(keys):
            weights = np.interp(times, keys, np.arange(len(keys)) == i)
            if np.any(weights):
                room = self._rooms[t]
                groups[room] = groups.get(room, 0.0) + weights
        return groups

    def _stationary(self, manifest, sources, receiver, x, cfg):
        # A door edit changes just one key. Keep other IRs, including their late tails.
        cfg = replace(cfg, normalize=False)
        common = blake2b(pickle.dumps((manifest, receiver, cfg)), digest_size=32).digest()
        scene = None
        total = None
        for source, signal in zip(sources, x):
            key = (common, pickle.dumps(source))
            if key not in self._cache:
                if scene is None:
                    scene = build_scene(manifest, "")
                    radius = receiver_radii([receiver], scene.tri_verts, cfg.rcv_radius)
                pair = bake_pair(scene, source, receiver, cfg, rcv_radius=radius[receiver.name])
                self._cache[key] = pair.ir
                if len(self._cache) > 32:
                    self._cache.popitem(last=False)
            self._cache.move_to_end(key)
            audio = fftconvolve(signal[:, None], self._cache[key], axes=0)
            total = audio if total is None else total + audio
        return total

    def render(
        self,
        signals,
        *,
        source_tracks=None,
        receiver_track=None,
        hop=2048,
        reverb_dt=0.75,
        doppler=True,
    ):
        """Render (sources, samples) at the simulation rate for the first receiver.

        Tracks are Trajectory objects. A missing track uses the static pose.
        Return two-channel audio with its tail. Room keys blend at emission.
        """
        sim = self.simulation
        x = np.atleast_2d(np.asarray(signals, float))
        if x.ndim != 2 or x.shape[0] != len(sim.sources) or not x.shape[1]:
            raise ValueError("Provide one nonempty mono signal per source")
        if not isinstance(hop, int) or hop < 1 or not 0 < reverb_dt < np.inf:
            raise ValueError("Use a positive integer hop and positive reverb interval")
        tracks = [None] * len(sim.sources) if source_tracks is None else source_tracks
        if len(tracks) != len(sim.sources):
            raise ValueError("Provide one trajectory or None per source")
        sources = []
        for source, track in zip(sim.sources, tracks):
            s = source.engine_def()
            if track is not None:
                s = MovingSource(s.name, track, s.gain_db, s.directivity)
            sources.append(s)
        receiver = sim.receivers[0].engine_def()
        if receiver_track is not None:
            receiver = MovingReceiver(receiver.name, receiver_track)
        times = np.arange(x.shape[1]) / sim.config.fs
        renders = []
        # Repeated geometry needs only one solve, even after an intervening change.
        for room, weights in self._weights(times).items():
            snapshot = copy(sim)
            snapshot.room = room
            manifest = snapshot.manifest()
            cfg = snapshot._config_of(manifest)
            _choose_engine(cfg)
            if receiver_track is None and all(track is None for track in tracks):
                renders.append(self._stationary(manifest, sources, receiver, x * weights, cfg))
                continue
            scene = build_scene(manifest, "")
            if cfg.wave_only:
                raise ValueError("DynamicScene needs the geometric band")
            mc = MotionConfig(
                base=replace(cfg, fdtd=False, normalize=False),
                wave=cfg.fdtd,
                hop=hop,
                doppler=doppler,
                reverb_dt=reverb_dt,
            )
            inputs = list(zip(sources, x * weights))
            audio, _ = render_scene_moving(scene, inputs, receiver, mc)
            renders.append(audio)
        total = np.zeros((max(map(len, renders)), 2))
        for audio in renders:
            total[: len(audio)] += audio
        return total

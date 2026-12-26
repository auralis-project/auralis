# -*- coding: utf-8 -*-
"""Auralis: hybrid wave and ray acoustics of rooms and open scenes (engine: auralis.engine)."""

import sys as _sys

if _sys.platform != "linux":
    raise ImportError("Auralis requires Linux")

__version__ = "0.1.0"

_LAZY = {
    "Material": "room", "Room": "room",
    "Source": "simulation", "Receiver": "simulation", "Simulation": "simulation",
    "PairResult": "results", "Results": "results", "parameters": "results",
    "auralize": "results",
    "info": "_info",
    "Device": "device", "DRTF": "drtf",
    "AcousticSensor": "sensor", "Microphone": "microphone",
    "AcousticField": "field", "DynamicScene": "dynamic",
    "wave_probe_plan": "wave_probes",
    "rigid_sphere_response": "sphere",
    "Study": "study", "StudyResults": "study", "Vary": "study",
}

__all__ = ["__version__"] + sorted(_LAZY)


def __getattr__(name):
    mod = _LAZY.get(name)
    if mod is None:
        raise AttributeError("module 'auralis' has no attribute '%s'" % name)
    import importlib
    value = getattr(importlib.import_module("." + mod, __name__), name)
    globals()[name] = value
    return value


def __dir__():
    return sorted(set(globals()) | set(_LAZY))

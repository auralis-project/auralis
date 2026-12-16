"""Keep older engine imports working without preloading the solvers."""
from importlib import import_module
from importlib.machinery import ModuleSpec
import sys

ALIASES = {
    "air": "propagation.air",
    "ambidecode": "rendering.ambidecode",
    "bands": "acoustics.bands",
    "conformal": "wave.conformal",
    "convolve": "rendering.convolve",
    "coupled": "geometrical.coupled",
    "curved_rays": "propagation.curved_rays",
    "dense": "wave.dense",
    "dg": "wave.dg",
    "dg_cut": "wave.dg_cut",
    "diffraction": "geometrical.diffraction",
    "diffuse": "rendering.diffuse",
    "directivity": "acoustics.directivity",
    "eyring": "geometrical.eyring",
    "fdtd": "wave.fdtd",
    "gpu_calibration": "gpu.calibration",
    "gpu_modal": "gpu.modal",
    "gpu_noise": "gpu.noise",
    "gpuplan": "gpu.plan",
    "gridnative": "wave.gridnative",
    "ground": "propagation.ground",
    "hrtf": "rendering.hrtf",
    "hrtf_sofa": "rendering.hrtf_sofa",
    "ir_synthesis": "rendering.ir_synthesis",
    "ism": "geometrical.ism",
    "late_field": "rendering.late_field",
    "level": "acoustics.level",
    "materials": "acoustics.materials",
    "matinfer": "acoustics.matinfer",
    "memory": "gpu.memory",
    "metrics": "acoustics.metrics",
    "motion": "rendering.motion",
    "octave_fir": "rendering.octave_fir",
    "office": "acoustics.office",
    "parallel_wave": "gpu.parallel",
    "parameters": "acoustics.parameters",
    "pe": "propagation.pe",
    "poromat": "acoustics.poromat",
    "radiator": "acoustics.radiator",
    "rbs": "geometrical.rbs",
    "reflection": "acoustics.reflection",
    "refraction": "propagation.refraction",
    "rirmetrics": "acoustics.rirmetrics",
    "slabs": "wave.slabs",
    "speech": "acoustics.speech",
    "stochastic": "geometrical.stochastic",
    "subcell": "wave.subcell",
    "turbulence": "propagation.turbulence",
    "wall_fit": "wave.wall_fit",
    "waterhouse": "geometrical.waterhouse",
    "wavio": "rendering.wavio",
    "weather": "propagation.weather",
}


class _EngineAliases:
    """Resolve old module paths only after normal imports have failed."""

    def find_spec(self, fullname, path=None, target=None):
        package, _, name = fullname.rpartition(".")
        if package == __package__ and name in ALIASES:
            return ModuleSpec(fullname, self)
        return None

    def create_module(self, spec):
        return None

    def exec_module(self, module):
        name = module.__name__
        target = ALIASES[name.rsplit(".", 1)[1]]
        # Both names must share the same caches and module state.
        sys.modules[name] = import_module("." + target, __package__)


def install():
    package = sys.modules[__package__]
    for name, target in ALIASES.items():
        loaded = sys.modules.get(__package__ + "." + target)
        if loaded is not None:
            setattr(package, name, loaded)
            sys.modules[__package__ + "." + name] = loaded
    if not any(isinstance(finder, _EngineAliases) for finder in sys.meta_path):
        sys.meta_path.append(_EngineAliases())

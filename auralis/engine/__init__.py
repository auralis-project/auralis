"""Auralis engine: hybrid wave and geometrical acoustics, with optional C++ and CUDA kernels."""

from . import _compat
from .propagation.air import air_attenuation_db_per_m, air_energy_factor, speed_of_sound
from .acoustics.bands import CENTERS, LABELS, N_BANDS
from .rendering.convolve import fft_convolve, make_test_signal, normalize_peak, resample_linear
from .geometry import (
    NumpyRaycaster, SceneData, add_box, box_triangles, extract_planes, make_shoebox,
)
from .geometrical.ism import AcousticEvent, compute_direct, compute_image_sources
from .acoustics.materials import PRESET_NAMES, PRESETS, build_tables, get_preset
from .acoustics.metrics import compute_metrics, events_to_hist, format_report
from .geometrical.diffraction import (
    DiffEdge, compute_diffraction, compute_double_diffraction, double_coefficient, extract_edges,
    fresnel_F, utd_coefficient,
)
from .wave.fdtd import (
    FdtdInfo, design_crossover, fit_admittance, fuse_low_high, make_sponge, run_low_band, voxelize,
)
from .acoustics.level import (
    band_energies, dba_total, level_stats, spl1m_from_power, spl_bands, strength_g,
)
from .acoustics.reflection import (
    alpha_random, band_R_mag, build_admittance_table, event_reflection_spectrum,
    fit_admittance_random, invert_paris, paris_alpha_real, refl_coeff,
)
from .acoustics.directivity import (
    Directivity, DIRECTIVITY_NAMES, DIRECTIVITY_PRESETS, as_directivity, cone, get_directivity,
)
from .rendering.motion import (
    MotionConfig, MovingReceiver, MovingSource, Trajectory, render_moving, render_scene_moving,
)
from .pipeline import (
    BakeConfig, BakeResult, ReceiverDef, SourceDef, bake, bake_pair, ensemble_low_bands,
    estimate_max_time, gpu_available, native_available, precompute_low_bands, reciprocal_low_bands,
    source_low_bands, wave_plan,
)
from .rendering.ir_synthesis import synthesize_binaural, synthesize_mono
from .geometrical.stochastic import trace_python
from .rendering.wavio import read_wav, write_wav


_compat.install()

__all__ = [
    "air_attenuation_db_per_m", "air_energy_factor", "speed_of_sound",
    "CENTERS", "LABELS", "N_BANDS",
    "fft_convolve", "make_test_signal", "normalize_peak", "resample_linear",
    "FdtdInfo", "design_crossover", "fit_admittance", "fuse_low_high",
    "make_sponge", "run_low_band",
    "band_energies", "dba_total", "level_stats", "spl1m_from_power",
    "spl_bands", "strength_g",
    "alpha_random", "band_R_mag", "build_admittance_table",
    "event_reflection_spectrum", "fit_admittance_random", "invert_paris",
    "paris_alpha_real", "refl_coeff",
    "voxelize",
    "DiffEdge", "compute_diffraction", "compute_double_diffraction", "double_coefficient",
    "extract_edges", "fresnel_F", "utd_coefficient",
    "Directivity", "DIRECTIVITY_NAMES", "DIRECTIVITY_PRESETS",
    "as_directivity", "cone", "get_directivity",
    "MotionConfig", "MovingReceiver", "MovingSource", "Trajectory",
    "render_moving", "render_scene_moving",
    "NumpyRaycaster", "SceneData", "add_box", "box_triangles",
    "extract_planes", "make_shoebox",
    "AcousticEvent", "compute_direct", "compute_image_sources",
    "PRESET_NAMES", "PRESETS", "build_tables", "get_preset",
    "compute_metrics", "events_to_hist", "format_report",
    "BakeConfig", "BakeResult", "ReceiverDef", "SourceDef", "bake",
    "estimate_max_time", "native_available", "gpu_available",
    "precompute_low_bands", "source_low_bands", "bake_pair",
    "ensemble_low_bands", "reciprocal_low_bands", "wave_plan",
    "synthesize_binaural", "synthesize_mono",
    "trace_python", "read_wav", "write_wav",
]

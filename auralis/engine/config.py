"""Describe sources, receivers, simulation settings and results."""
from __future__ import annotations

from dataclasses import InitVar, dataclass, field
from typing import List, Optional

import numpy as np

from .acoustics.directivity import Directivity
from .geometrical.ism import AcousticEvent


@dataclass
class SourceDef:
    """A sound source. Positions in metres; gain_db applies to every path and to the wave band."""
    name: str
    position: np.ndarray
    gain_db: float = 0.0
    #: Position of the low-frequency driver of a multi-way source (e.g. the
    #: 3-way BRAS dodecahedron), used by the wave band. None = position.
    position_low: "Optional[np.ndarray]" = None
    spl_1m: float = 94.0        # source level, dB SPL at 1 m (omni)
    dry_path: Optional[str] = None
    # Directivity: None/'omni', a DIRECTIVITY_PRESETS name, or a Directivity object.
    # `forward` is the source's front axis (default -Z, the Blender speaker convention).
    directivity: Optional[object] = None
    forward: np.ndarray = field(default_factory=lambda: np.array([0.0, 0.0, -1.0]))
    # A vibrating surface instead of a point: the name of the scene material whose surfaces
    # move with one normal velocity (a panel, a flush-mounted loudspeaker), with the volume
    # velocity of the unit point source. Wave band only (BakeConfig.wave_only). `position`
    # is then a point inside the air volume.
    surface: str = ""


@dataclass
class ReceiverDef:
    """A listener: position (m) and the head's forward and up axes."""
    name: str
    position: np.ndarray
    forward: np.ndarray = field(default_factory=lambda: np.array([0.0, 1.0, 0.0]))
    up: np.ndarray = field(default_factory=lambda: np.array([0.0, 0.0, 1.0]))


@dataclass
class BakeConfig:
    """Settings of a bake: geometrical solver, wave solver, synthesis and air."""
    n_rays: int = 200_000
    max_bounces: int = 200
    ism_order: int = 2
    complex_reflection: bool = True   # complex R(theta, f) on speculars
    # Point-source (spherical-wave) reflection on the image sources and on the ground paths
    # around diffracting edges: ground effect and screens outdoors. Physical materials then
    # use their exact admittance. None: on in an open scene (test rays escape), off in a
    # closed room, where it changes almost nothing.
    spherical_reflection: Optional[bool] = None
    output_layout: str = "binaural"   # "binaural" (headphones) | "stereo"
    hrtf_path: str = ""               # measured HRTF .npz ('' = model)
    stereo_base_deg: float = 30.0     # half-angle of the speaker base
    bin_dt: float = 0.001            # echogram bin width (s)
    max_time: Optional[float] = None  # IR length (s); None = auto (Eyring)
    fs: int = 48_000
    temperature_c: float = 20.0
    humidity_percent: float = 50.0
    # Speed of sound with humidity (Cramer 1993). False = the dry formula 331.3 + 0.606 T.
    air_cramer: bool = True
    # Air absorption inside each octave of the late noise (air.air_subbands). Without it an
    # octave decays at the rate of its centre frequency. With air_above_8k, the decay per
    # third octave above 4 kHz follows ISO 9613-1.
    air_in_band: bool = True
    # Air absorption above 8 kHz (ISO 9613-1). Without it the top band carries the 8 kHz
    # absorption up to Nyquist, about a third of the true value at 16 kHz. On: the late noise
    # above the top band centre decays at the rate of each frequency, and every event loses
    # the missing absorption over its path length.
    air_above_8k: bool = True
    pressure_kpa: float = 101.325
    energy_cap: float = 1e-6         # ray energy below which the roulette starts
    seed: int = 1234
    n_threads: int = 0
    engine: str = "auto"             # auto | gpu | native | python
    rcv_radius: float = 0.3          # radius (m) of the tracer's receiver sphere
    normalize: bool = True
    max_planes: int = 48
    diffraction: bool = True         # UTD edge diffraction (1st order)
    max_edges: int = 64
    # Paths over two parallel edges: a thick screen, a wall top, two screens in a row. Behind a
    # thick screen no single edge has a path at all. Uniform double diffraction is within
    # 0.8 dB of an exact solution for thick screens and 2-5 dB for two screens. Off by default:
    # over rows of seats (BRAS RS7) the second order alone makes the result worse, as those
    # need more orders. None: on with the open-scene paths, like spherical_reflection.
    diffraction_order2: Optional[bool] = False
    fdtd: bool = False               # low-frequency wave solver
    fdtd_fcross: float = 0.0         # Hz; 0 = auto (budget + Schroeder)
    # Largest wave grid (cells). 0 = from the free memory of the GPUs or host that will run
    # it. A positive value is a fixed limit and turns that check off.
    fdtd_max_cells: int = 0
    fdtd_order: int = 4              # 2 | 4 (interior stencil)
    fdtd_absorber: str = "cpml"      # cpml | sponge (open scenes)
    fdtd_budget_gcell: float = 40.0  # auto-mode budget (Gcells)
    fdtd_fcross_max: float = 1000.0  # auto crossover ceiling (Hz)
    fdtd_conformal: bool = True      # cut FV cells (true volumes/areas)
    ambisonic_order: int = 0         # 0 = off; 1-10: BakeResult.ambi (ACN/SN3D)
    # Conformal cells plus tangential face apertures, volume kept in the cut layer: exact box
    # modes and converged T20. Off by default: worse in the closed BRAS rooms.
    fdtd_conformal_aniso: bool = False
    # Reflection-based scattering (Christensen & Rindel 2005, rbs.py): the materials'
    # scattering plus that of the surfaces' finite size, per reflection. Image sources keep
    # only their specular share, so nothing is counted twice.
    rbs_scattering: bool = True
    # The echogram is an ensemble mean. The tail noise turns it into one response.
    # tail_seed "fixed": the same noise for every source and receiver, so animated keys
    # cross-fade without beating. "position": the seed also depends on the positions, so two
    # positions get independent responses, as beyond the correlation length of a diffuse field.
    tail_seed: str = "position"
    # tail_match "window": the noise energy follows the echogram over 41 ms windows, which
    # removes most of the natural fluctuation of a diffuse field. "expected": it follows the
    # echogram in expectation only, so each response keeps the fluctuations of a Gaussian
    # diffuse field (Schroeder 1962) and the spread of EDT and T30 between positions.
    tail_match: str = "expected"
    # Late field with the tracer's directional spread, not only its mean direction (degree-4
    # moments of the arrival directions per bin). The binaural tail gets the interaural
    # coherence of that distribution, and the ambisonic channels of degrees 1 and 2 its
    # covariance. W and the echogram do not change. Not used by animated renders and receiver
    # maps. Needs the native tracer's moment output: without it a warning is printed and the
    # mean direction is used.
    late_anisotropy: bool = True
    # Directional source in the wave band too: a first-order pattern of the same power, two
    # FDTD runs. An omni wave band sends too much of a directional loudspeaker's energy into
    # the scene (about 3 dB at 250-315 Hz for a QSC K8).
    fdtd_source_directivity: bool = True
    # Rotate the wave grid along the scene (smallest horizontal box). A street at an angle to
    # the axes then takes half the cells. Off by default to keep the validated grids.
    fdtd_align: bool = False
    # Corners ((x, y, z), (x, y, z)) of the wave domain, or None (the geometry's box). The
    # geometry is cut there and goes on through the absorbing layer: a terrain larger than the
    # box acts as an infinite ground, with no edge to diffract.
    fdtd_box: Optional[tuple] = None
    # Wave grid points per wavelength at 1.5 x the transition. Grazing reflections over a long
    # ground need more: the second-order cells next to a wall (unless fdtd_wall_order4) give a
    # reflection 15-36 % too strong at 0.1 rad grazing and 13-18 points per wavelength (the
    # error falls as dx^2).
    fdtd_ppw: float = 9.0
    # Fourth-order stencil up to the walls instead of second order within two cells of them.
    # A rigid face is then an exact image plane, grazing paths keep the interior accuracy, and
    # the scheme is reciprocal and conserves energy. None: on at order 4 with the anisotropic
    # correction or the staircase (open scenes), off with the default isotropic correction of
    # closed rooms, where it would lengthen the decay (fdtd.resolve_wall_order4).
    # AURALIS_FDTD_WALL_ORDER4=0 turns it off. True / False force it.
    fdtd_wall_order4: Optional[bool] = None
    # Materials given by alpha only get the physical model (porous layer, resistive screen,
    # panel) that reproduces their alpha, for the wave band and the complex reflections
    # (matinfer, applied by project.build_scene). The rays keep the tabulated alpha.
    infer_materials: bool = True
    # Half spacing (m) of the wave band's two ear probes, which have no head between them.
    # 0 = from the head: the spacing whose diffuse coherence matches the HRTF set (FABIAN
    # 0.167 m), else Kuhn's low-frequency sphere limit 1.5 a (0.131 m).
    wave_ear_half: float = 0.0
    # The head in the wave band (binaural). "ears": the two probes above, no head and no level
    # difference between the ears. "hrtf": first-order ambisonics captured around the listener
    # (centre and +- one cell along the head's front, left and up), decoded through the HRTF
    # set, so the head's shadow and delay come from the HRTFs. "hrtf2": second order
    # (19 probes, adding the 12 diagonals in the head's three planes).
    wave_head: str = "ears"
    # The wave band alone: the IR is the FDTD band through the crossover's low-pass, G and
    # SPL come from its energy, and the ISO 3382 parameters are its own. Octaves whose upper
    # edge lies above the transition hold no result. Needs fdtd, else an error is raised.
    wave_only: bool = False
    # Air absorption in the wave band, which otherwise propagates in lossless air: each
    # arrival at time t is attenuated over the distance c t (air.apply_air_to_ir). In a
    # reverberation chamber this is 4 to 12 % of the absorption at 250 Hz-1 kHz.
    wave_air: bool = True
    # Refraction by the weather in an open scene (refraction.py): a weather.SoundSpeedProfile,
    # or a dict with "gradient" (dc/dz, 1/s) or "temperature_gradient" (K/m), a wind
    # ("wind_speed" m/s at "wind_height" m, towards "wind_toward_deg", CCW from +X), and
    # "pe_hz", the crossover to the parabolic equation. Curved rays replace the direct sound
    # and the flat-ground reflections, and the parabolic equation gives their low band at long
    # range. None: straight paths. Ignored, with a message, in a closed room.
    weather: Optional[object] = None
    # Atmospheric turbulence in an open scene (turbulence.py): a turbulence.Turbulence or a dict
    # ("mu2", "mu2_wind" or "sigma_t" K, "sigma_wind" m/s; "scale" m; "spectrum" "gaussian" or
    # "von_karman"; "half_separation"; "shadow_floor"; "cn2", "cv2", "ground_image_energy").
    # The exact paths lose part of their coherence with the direct sound (Clifford and
    # Lataitis), the lost share is rendered as noise, and with shadow_floor the energy
    # scattered into the shadow of a screen or of upward refraction joins the echogram.
    # None: no turbulence. Ignored, with a message, in a closed room.
    turbulence: Optional[object] = None
    # Geometrical solver alone (no wave band): scale its diffuse echogram per octave by
    # Waterhouse's interior factor 1 / (1 + S c / (8 V f)) and by the interference gain of the
    # walls, edges and corners near the receiver (waterhouse.py). The direct sound and image
    # sources are kept. The IR, G, SPL and every echogram metric follow. Ignored when the wave
    # band runs, and in an open scene.
    waterhouse: bool = False
    # Wave band of an ensemble (ensemble_low_bands): the direct path runs each source (twice
    # when directional), the reciprocal one each receiver probe, with a source at the probe
    # and every source position recorded. None: the path with fewer runs (the direct one on a
    # tie). True / False: reciprocal / direct.
    wave_reciprocal: Optional[bool] = None
    fdtd_wall_frame: bool = False
    fdtd_refine_openings: bool = False
    fdtd_refine_max_cells: int = 120_000_000
    wave_ambi_order: int = 0  # world-frame pressure derivatives for the low band
    hrtf_smooth: bool = False
    hrtf_late_power: bool = False
    hrtf_spectral_coherence: bool = False
    hrtf_covariance: bool = False
    hrtf_covariance_mixed: bool = False
    hrtf_perceptual_mixing: bool = False
    hrtf_entropy: bool = False
    hrtf_octave_moments: bool = False
    all_first_order: bool = False  # keep small reflectors for the first bounce
    octave_scattering: bool = False  # trace n_rays per octave with separate bounce decisions
    eyring_tail: bool = False  # replace the stochastic tail after mixing in a closed room
    coupled_tail: Optional[dict] = None  # plane normal, offset_m and opening_m2
    hrtf_frame_energy: bool = False
    hrtf_sector_scale: int = 1
    fdtd_smooth_apertures: bool = False  # directional apertures with eight volume sweeps
    fdtd_signed_wall_fit: bool = False  # fit discrete passive poles to absorption tables
    eyring_match: bool = False  # match the octave energy of traced rays over the fade
    fdtd_resonant_wall_fit: bool = False  # allow one peak in a signed absorption fit
    # Keep optional array geometry out of the default serialized solver settings.
    wave_ambi_radius: InitVar[float] = 0.0

    def __post_init__(self, wave_ambi_radius):
        if wave_ambi_radius:
            self.wave_ambi_radius = float(wave_ambi_radius)


@dataclass
class BakeResult:
    """Output of bake(): the IR, the echograms, the early events, metrics and run stats."""
    ir: np.ndarray                   # (n, 2) binaural IR
    fs: int
    hist: np.ndarray                 # stochastic echogram (NB, n_bins)
    hist_total: np.ndarray           # stochastic + deterministic
    dirs: np.ndarray                 # (n_bins, 3)
    events: List[AcousticEvent]
    metrics: dict
    stats: dict
    engine_used: str
    timings: dict
    config: BakeConfig
    ir_scale: float = 1.0
    ambi: Optional[np.ndarray] = None   # (n, (order+1)^2) ACN/SN3D, same scale as ir
    # omni components before the crossover (ambisonics + wave band only):
    # {"geo": W of the geometrical solver, "wave": centre-probe low band, "fc": Hz}
    omni_parts: Optional[dict] = None
    # late_anisotropy: the tracer's degree-4 directional moments (n_bins, 15), with the source
    # gain; used relative to their own energy
    dirs4: Optional[np.ndarray] = None

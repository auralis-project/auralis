"""Scene geometry and surface queries."""
from ..acoustics.bands import N_BANDS
from ..acoustics.materials import build_tables, get_preset
from .scene import SceneData, _quad, box_triangles, make_shoebox, add_box
from .raycaster import NumpyRaycaster
from .surfaces import Plane, extract_planes, surface_dims, distance_to_surfaces

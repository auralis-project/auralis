"""Build unit-power polar patterns from the BRAS mid and high driver measurements."""
from functools import lru_cache
from pathlib import Path
import sys

import numpy as np

from auralis.engine.bands import CENTERS
from auralis.engine.directivity import Directivity


def polar_table(theta, spectra, frequencies):
    """Average squared pressures by polar degree and octave, preserving spherical power."""
    theta, spectra, frequencies = map(np.asarray, (theta, spectra, frequencies))
    if (theta.ndim != 1 or frequencies.ndim != 1 or spectra.shape != (len(theta), len(frequencies))
            or not np.isfinite(spectra).all() or not np.isfinite(frequencies).all()
            or np.any(frequencies <= 0) or np.any(np.diff(frequencies) <= 0)
            or not np.array_equal(np.unique(theta), np.arange(181))):
        raise ValueError("Expected finite spectra at all polar angles from 0 to 180 degrees")
    ring = theta.astype(int)
    counts = np.bincount(ring)
    if counts[0] != 1 or counts[-1] != 1 or np.any(counts[1:-1] != counts[1]):
        raise ValueError("Unequal azimuth sampling")
    table = []
    for fc in CENTERS:
        selected = (frequencies >= fc/np.sqrt(2)) & (frequencies < fc*np.sqrt(2))
        if selected.sum() != 3:
            raise ValueError("Expected three driver bands per octave")
        power = np.sum(abs(spectra[:, selected])**2, axis=1)
        table.append(np.bincount(ring, weights=power) / counts)
    mean = Directivity(table).mean_q()
    if not np.all(np.isfinite(mean) & (mean > 0)):
        raise ValueError("Missing radiated power")
    # Driver power enters once, in the third-octave energy mix.
    return np.asarray(table) / mean[:, None]


@lru_cache(maxsize=1)
def patterns():
    """Return the two measured polar tables. The low driver is omnidirectional."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "BRAS"))
    from bras_dodeca_check import F3, unit_spectra
    theta, mid, high, _ = unit_spectra()
    if len(theta) != 64442:
        raise ValueError("Expected the complete one-degree source grid")
    return {"mid": polar_table(theta, mid, F3), "high": polar_table(theta, high, F3)}


def source(unit):
    """Use the positive vertical axis of the BRAS dodecahedron manifest."""
    return dict(directivity=Directivity(patterns()[unit], name=unit), forward=[0., 0., 1.])

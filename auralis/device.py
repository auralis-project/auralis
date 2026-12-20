"""Rigid microphone arrays in free field, with reciprocal wave and boundary solves."""

import itertools
import warnings

import numpy as np

from .drtf import DRTF, unit_vectors
from .engine.wave.exterior import panel_data, rigid_mesh_response, solid_angles
from .sphere import rigid_sphere_response


def _mesh_sphere(mesh):
    """Recognize a centred spherical shell only when no physical crease is present."""
    if np.max(mesh.face_adjacency_angles) >= np.deg2rad(15):
        return None
    r = np.linalg.norm(mesh.vertices, axis=1)
    if np.ptp(r) <= 1e-5 * r.mean():
        return float(r.mean())
    return None


def _surface_geometry(mesh):
    """Estimate signed normal curvature from nearby face normals across smooth edges."""
    centres = mesh.triangles_center
    normals = mesh.face_normals
    pairs = mesh.face_adjacency
    sharp = mesh.face_adjacency_angles >= np.deg2rad(15)
    edge_face = np.zeros(len(centres), bool)
    edge_face[pairs[sharp]] = True
    i, j = pairs[~sharp].T
    delta = centres[j] - centres[i]
    change = normals[j] - normals[i]
    # Fit the normal variation per metre in the face neighbourhood. Ignore sharp joins.
    numerator = np.einsum("ij,ij->i", change, delta)
    denominator = np.einsum("ij,ij->i", delta, delta)

    def totals(x):
        return np.bincount(np.r_[i, j], np.tile(x, 2), minlength=len(centres))

    curvature = totals(numerator) / np.maximum(totals(denominator), 1e-30)
    return curvature, edge_face


def _taps(vox, point):
    """Air-only trilinear stencil and its centre of pressure in metres."""
    u = (point - vox.origin) / vox.dx
    corners = np.array(list(itertools.product((0, 1), repeat=3)))
    cells = np.floor(u).astype(int) + corners
    weights = np.prod(np.maximum(0.0, 1 - abs(u - cells)), axis=1)
    keep = vox.air[tuple(cells.T)] & (weights > 0)
    if not keep.any():
        return None
    weights = weights[keep] / weights[keep].sum()
    effective = vox.origin + vox.dx * (weights @ cells[keep])
    return cells[keep], weights, effective


class Device:
    """An isolated rigid body centred at the origin, in metres."""

    def __init__(self, triangles):
        import trimesh

        t = np.asarray(triangles, float)
        if t.ndim != 3 or t.shape[1:] != (3, 3) or not len(t) or not np.isfinite(t).all():
            raise ValueError("Provide finite triangles of shape (faces, 3, 3)")
        mesh = trimesh.Trimesh(t.reshape(-1, 3), np.arange(t.size // 3).reshape(-1, 3))
        if not mesh.is_watertight or not mesh.is_winding_consistent or mesh.volume == 0:
            raise ValueError("Use a closed device mesh with consistent face winding")
        mesh.fix_normals(multibody=True)
        self.triangles = np.asarray(mesh.triangles)
        panel_data(self.triangles)
        self.radius = _mesh_sphere(mesh)
        self._curvature, self._edge_face = _surface_geometry(mesh)
        self.extent = float(np.linalg.norm(mesh.vertices, axis=1).max())
        self.microphones = {}

    @classmethod
    def from_mesh(cls, path, scale=1.0):
        """Read a closed device, e.g. STL or OBJ. Use scale=.001 for millimetres."""
        import trimesh

        if not np.isfinite(scale) or scale <= 0:
            raise ValueError("Use a positive scale")
        return cls(trimesh.load(str(path), force="mesh").triangles * scale)

    @classmethod
    def sphere(cls, radius):
        """An exact sphere of the given radius in metres, without a mesh."""
        if not np.isfinite(radius) or radius <= 0:
            raise ValueError("Use a positive sphere radius in metres")
        obj = cls.__new__(cls)
        obj.triangles = None
        obj.radius = obj.extent = float(radius)
        obj.microphones = {}
        return obj

    def add_microphone(self, name, position):
        """Register a port in metres. Call inspect before solving to check its placement."""
        p = np.asarray(position, float)
        if not isinstance(name, str) or not name or name in self.microphones:
            raise ValueError("Use a unique, nonempty microphone name")
        if p.shape != (3,) or not np.isfinite(p).all():
            raise ValueError("Use three finite coordinates in metres")
        self.microphones[name] = p.copy()

    def _scene(self):
        from .engine.geometry import SceneData

        if self.triangles is None:
            raise ValueError("The grid and boundary solvers require a triangle mesh")
        rigid = {k: np.zeros(7) for k in ("absorption", "scattering", "transmission")}
        return SceneData.from_materials(
            self.triangles, np.zeros(len(self.triangles), np.int32), [rigid], ["rigid"]
        )

    def _surface(self, p, sphere):
        if sphere:
            length = np.linalg.norm(p)
            return length - self.radius, -1, p / max(length, 1e-15)
        from trimesh.triangles import closest_point

        nearest = closest_point(self.triangles, np.broadcast_to(p, (len(self.triangles), 3)))
        distance = np.linalg.norm(nearest - p, axis=1)
        face = int(distance.argmin())
        d = float(distance[face])
        if d > 1e-9 and solid_angles(p[None], self.triangles).sum() > 2 * np.pi:
            d = -d
        normal = panel_data(self.triangles)[1][face]
        if not self._edge_face[face]:
            # The centre of the fitted osculating sphere lies behind the face.
            normal = normal + self._curvature[face] * (nearest[face] - self.triangles[face].mean(0))
            normal /= np.linalg.norm(normal)
        return d, face, normal

    def inspect(self, dx=None, distance=0.3, solver="auto"):
        """Report signed surface distance and effective port position, in metres.

        With dx in metres, check the exterior FDTD cells on a fixed cubic domain.
        Only exterior air within two cell widths of a port may supply its stencil.
        """
        if not self.microphones:
            raise ValueError("Add at least one microphone")
        if solver not in ("auto", "sphere", "bem", "fdtd", "local"):
            raise ValueError("Use auto, sphere, bem, fdtd or local")
        if solver == "sphere" and self.radius is None:
            raise ValueError("The mesh is not a smooth sphere centred at the origin")
        if solver in ("fdtd", "local") and dx is None:
            raise ValueError("The wave solver needs a grid spacing in metres")
        if dx is not None and solver not in ("auto", "fdtd", "local"):
            raise ValueError("Grid spacing is only used for FDTD")
        sphere = self.radius is not None and solver in ("auto", "sphere") and dx is None
        if not sphere and self.triangles is None:
            raise ValueError("Use a mesh for this solver")
        vox = None
        if dx is not None:
            from .engine.gpu.memory import host_available
            from .engine.wave.voxelization import voxelize

            if not np.isfinite(dx) or dx <= 0 or not np.isfinite(distance) or distance <= 0:
                raise ValueError("Use positive distance and spacing")
            if (
                distance
                <= max(self.extent, *(np.linalg.norm(p) for p in self.microphones.values()))
                + 3 * dx
            ):
                raise ValueError("Provide at least three cells between the device and sources")
            if solver == "local":
                distance = self._local_radius(dx, distance) + 5 * dx
            cells = (2 * np.ceil(distance / dx) + 33) ** 3
            available = host_available()
            if available is not None and 16 * cells > available:
                raise MemoryError("Not enough host memory to voxelize this grid. Increase dx")
            box = np.array([[-distance] * 3, [distance] * 3])
            vox = voxelize(self._scene(), dx, box[1], margin_cells=16, box=box)
        report = {}
        for name, p in self.microphones.items():
            d, face, normal = self._surface(p, sphere)
            curvature = 1 / self.radius if sphere else self._curvature[face]
            crease = False if sphere else bool(self._edge_face[face])
            row = {
                "position": p.copy(),
                "distance_m": d,
                "effective": p.copy(),
                "face": face,
                "curvature_per_m": curvature,
                "sharp_edge": crease,
                "normal": normal,
                "cell": None,
                "reason": None,
            }
            report[name] = row
            if d < -max(1e-9, self.extent * 1e-7):
                row.update(
                    reason="Inside the solid. Model the recessed opening in the mesh.",
                    effective=None,
                )
            elif vox is not None:
                row["cell"] = vox.index_of(p)
                for step in np.arange(0.0, 2.01, 0.125):
                    q = p + step * dx * normal
                    if not vox.air[vox.index_of(q)]:
                        continue
                    taps = _taps(vox, q)
                    if taps is not None and np.linalg.norm(taps[2] - p) <= 2 * dx:
                        cells, weights, effective = taps
                        row.update(injection=q, cells=cells, weights=weights, effective=effective)
                        break
                else:
                    row.update(reason="No connected exterior air within two cells", effective=None)
            elif not sphere and d <= 1e-9:
                row["effective"] = self.triangles[face].mean(axis=0)
        return report

    def _local_radius(self, dx, distance):
        extent = max(self.extent, *(np.linalg.norm(p) for p in self.microphones.values()))
        radius = extent + 4 * dx
        if radius + 5 * dx >= distance:
            raise ValueError("Increase distance or reduce dx for a local domain")
        return radius

    def compute_drtf(
        self,
        directions=256,
        sample_rate=48000,
        engine="native",
        *,
        solver="auto",
        distance=0.30,
        taps=512,
        speed_of_sound=343.0,
        dx=None,
        max_hz=None,
    ):
        """Return relative FIRs for point sources at distance metres, using one common delay.

        Auto selects the exact sphere when available, otherwise dense BEM. Supply dx
        in metres for reciprocal FDTD. max_hz limits the simulated bandwidth.
        """
        if solver == "auto":
            solver = "fdtd" if dx is not None else "sphere" if self.radius else "bem"
        if engine not in ("native", "gpu"):
            raise ValueError("Use native or gpu")
        if not isinstance(taps, (int, np.integer)) or taps < 16:
            raise ValueError("Use at least 16 taps")
        fs, c = int(sample_rate), float(speed_of_sound)
        if fs <= 0 or not np.isfinite([c, distance]).all() or c <= 0 or distance <= self.extent:
            raise ValueError("Use positive rates and a source distance outside the device")
        limit = fs / 2 if max_hz is None else float(max_hz)
        if not 0 < limit <= fs / 2:
            raise ValueError("Use a positive bandwidth at or below Nyquist")
        if solver in ("local", "fdtd") and dx is not None and limit * dx * 9 > c:
            raise ValueError("Reduce dx or max_hz to resolve the wave band")
        rows = self.inspect(dx, distance, solver)
        for name, row in rows.items():
            if row["reason"]:
                raise ValueError(f"{name}: {row['reason']}")
        pos = np.stack(list(self.microphones.values()))
        radii = np.linalg.norm(pos, axis=1)
        if radii.max() >= distance:
            raise ValueError("Sources must lie beyond the microphones")
        units = unit_vectors(directions)
        sources = units * distance
        latency = int(np.ceil(radii.max() * fs / c)) + 4
        if 2 * latency >= taps:
            raise ValueError("Increase taps to hold the microphone delays")
        bins = np.fft.rfftfreq(taps, 1 / fs)
        f = bins[bins <= limit]
        if len(f) < 2:
            raise ValueError("Increase taps to resolve the requested bandwidth")
        if solver == "sphere":
            if engine == "gpu":
                warnings.warn("The exact sphere uses CPU special functions", stacklevel=2)
            result = []
            for p, r in zip(pos, radii):
                angle = np.arccos(np.clip(units @ p / r, -1, 1))
                result.append(
                    rigid_sphere_response(f, angle, self.radius, distance, max(r, self.radius), c)
                )
            pressure = np.stack(result, axis=1)
        elif solver == "bem":
            faces = np.array([v["face"] if v["distance_m"] <= 1e-9 else -1 for v in rows.values()])
            edge = np.linalg.norm(self.triangles - np.roll(self.triangles, 1, axis=1), axis=2)
            if edge.max() * limit * 6 > c:
                warnings.warn(
                    "Fewer than six boundary elements per wavelength at max_hz", stacklevel=2
                )
            pressure = rigid_mesh_response(self.triangles, sources, pos, faces, f, c, engine)
        else:
            pressure = self._wave(
                rows, sources, fs, taps, limit, dx, distance, c, engine, f, solver == "local"
            )
        # Cancel centre propagation once for all channels, retaining inter-microphone phase.
        pressure *= distance * np.exp(2j * np.pi * f * (distance / c - latency / fs))
        h = np.fft.irfft(pressure, n=taps)
        return DRTF(units, h, fs, pos, list(rows), latency, distance)

    def _wave(self, rows, sources, fs, taps, limit, dx, distance, c, engine, f, local):
        from .engine.wave.fdtd import run_low_band
        from .engine.wave.radiation import propagate, sampling_sphere

        scene = self._scene()
        probes = sources
        if local:
            radius = self._local_radius(dx, distance)
            probes, weights, order = sampling_sphere(radius, 2 * np.pi * limit / c)
            distance = radius + 5 * dx
        if (distance + self.extent) / c >= taps / fs:
            raise ValueError("Increase taps to capture propagation to the source grid")
        box = np.array([[-distance] * 3, [distance] * 3])
        spectra = []
        for name, row in rows.items():
            if not np.array_equal(row["injection"], row["position"]):
                warnings.warn(
                    f"{name}: using exterior grid position {row['injection']}", stacklevel=3
                )
            wave, info = run_low_band(
                scene,
                row["injection"],
                probes,
                fs,
                taps / fs,
                limit,
                c,
                ppw=c / (1.5 * limit * dx),
                engine=engine,
                domain_box=box,
            )
            if not info.is_open or info.missing or info.engine != engine:
                raise RuntimeError(f"Unexpected exterior wave run: {info}")
            pressure = np.fft.rfft(wave.T)[:, : len(f)]
            if local:
                pressure = propagate(probes, pressure, sources, weights, order, 2 * np.pi * f / c)
            spectra.append(pressure)
        return np.stack(spectra, axis=1)

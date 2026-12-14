"""Data contracts of the viewers (P7-M1).

Every object keeps the numbers the analysis produced, in its own unit, plus a ``source`` record (file path and
SHA-256, or the producing call) so that a picture can be traced back to the data. Display conversions (Bohr ->
Angstrom, truncation of a colour range) are done by the plotting layer and written into the scene parameters.

Lengths are stored in Bohr unless the attribute name says otherwise; values are in atomic units unless a unit is
given. Indices of atoms, CPs, paths, basins and orbitals are 1-based, as in Multiwfn.
"""
from __future__ import annotations

import hashlib
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from . import _elements

BOHR_TO_ANGSTROM = 0.529177210903  # b2a of define.f90
BONDCRIT = 1.15  # define.f90:465, bonded if distance < bondcrit * (covr_i + covr_j) (plot.f90:240)


def file_source(path, kind: str) -> dict:
    p = Path(path)
    digest = hashlib.sha256()
    with p.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return {"kind": kind, "path": str(p.resolve()), "sha256": digest.hexdigest()}


def call_source(kind: str, **params) -> dict:
    return {"kind": kind, "call": {k: _plain(v) for k, v in params.items()}}


def _plain(v):
    if isinstance(v, np.ndarray):
        return v.tolist()
    if isinstance(v, (np.integer, np.floating)):
        return v.item()
    if isinstance(v, (list, tuple)):
        return [_plain(x) for x in v]
    if isinstance(v, dict):
        return {k: _plain(x) for k, x in v.items()}
    return v


def element_symbol(z: int) -> str:
    return _elements.SYMBOLS[z] if 0 <= z < len(_elements.SYMBOLS) else "??"


def vdw_radius_bohr(z: int) -> float:
    return _elements.VDWR_ANGSTROM[z] / BOHR_TO_ANGSTROM


def cov_radius_bohr(z: int) -> float:
    return _elements.COVR_ANGSTROM[z] / BOHR_TO_ANGSTROM


# ---------------------------------------------------------------------------------------------------- molecule


@dataclass
class Molecule:
    """Atoms (and optionally a cell). ``xyz_bohr`` is (n, 3); ``cell_bohr`` rows are the cell vectors."""

    Z: np.ndarray
    xyz_bohr: np.ndarray
    cell_bohr: np.ndarray | None = None
    source: dict = field(default_factory=dict)

    def __post_init__(self):
        self.Z = np.asarray(self.Z, dtype=int).reshape(-1)
        self.xyz_bohr = np.asarray(self.xyz_bohr, dtype=float).reshape(-1, 3)
        if self.cell_bohr is not None:
            self.cell_bohr = np.asarray(self.cell_bohr, dtype=float).reshape(3, 3)

    @property
    def natoms(self) -> int:
        return len(self.Z)

    @property
    def symbols(self) -> list[str]:
        return [element_symbol(int(z)) for z in self.Z]

    def labels(self) -> list[str]:
        """Atom labels as the original prints them: symbol followed by the 1-based index."""
        return [f"{s}{i + 1}" for i, s in enumerate(self.symbols)]

    def bonds(self, bondcrit: float = BONDCRIT) -> list[tuple[int, int]]:
        """0-based atom pairs bonded by the rule of plot.f90:240 (Bq atoms never bond)."""
        n = self.natoms
        if n < 2:
            return []
        r = np.array([cov_radius_bohr(int(z)) for z in self.Z])
        d = np.linalg.norm(self.xyz_bohr[:, None, :] - self.xyz_bohr[None, :, :], axis=-1)
        crit = (r[:, None] + r[None, :]) * bondcrit
        i, j = np.nonzero(np.triu(d < crit, k=1))
        keep = (self.Z[i] != 0) & (self.Z[j] != 0)
        return list(zip(i[keep].tolist(), j[keep].tolist()))

    @classmethod
    def from_wavefunction(cls, w) -> "Molecule":
        cell = None
        c = w.cell
        if int(c["dims"]) > 0:
            cell = np.asarray(c["vectors_bohr"], dtype=float).reshape(3, 3)
        return cls(np.asarray(w.Z), np.asarray(w.coords_bohr), cell, {"kind": "wavefunction", "path": str(w.path)})

    @classmethod
    def from_cube_dict(cls, cube: dict, source: dict | None = None) -> "Molecule":
        atoms = cube["atoms"]
        return cls(np.array([int(a["Z"]) for a in atoms], dtype=int),
                   np.array([np.asarray(a["xyz_bohr"], dtype=float) for a in atoms]).reshape(-1, 3),
                   None, source or {"kind": "cube"})

    @classmethod
    def load(cls, path) -> "Molecule":
        """Atoms of a wavefunction, cube or any structure file the core library reads."""
        import openmtf

        p = str(path)
        if p.lower().endswith((".cub", ".cube")):
            return cls.from_cube_dict(openmtf.read_cube(p), file_source(p, "cube"))
        mol = cls.from_wavefunction(openmtf.load(p))
        mol.source = file_source(p, "wavefunction")
        return mol


# ---------------------------------------------------------------------------------------------------- 1D / 2D


@dataclass
class Curve:
    """A function along a line. ``x_bohr`` is the position along the line, ``y`` the values."""

    x_bohr: np.ndarray
    y: np.ndarray
    xyz_bohr: np.ndarray | None = None
    y_label: str = "Value (a.u.)"
    marks_bohr: list[float] = field(default_factory=list)  # positions of the two end atoms (plot.f90:913)
    source: dict = field(default_factory=dict)

    @classmethod
    def read_line_txt(cls, path) -> "Curve":
        """line.txt of `openmtf line` / main function 3: X, Y, Z (Angstrom), position (Angstrom), value.

        The original writes (and draws) the position of the i-th point (1-based) as i*step (0123dim.f90:247, 411)
        although the point lies (i-1)*step from the start, while it marks the atoms at their true distance
        (0123dim.f90:168). openMTF uses the true distance (i-1)*step, so curve and atom marks agree; the curve is
        one step to the left of the original's picture."""
        data = np.loadtxt(path, ndmin=2)
        if data.shape[1] != 5:
            raise ValueError(f"{path}: expected 5 columns (x y z position value), found {data.shape[1]}")
        pos = data[:, 3] / BOHR_TO_ANGSTROM
        if len(pos) > 1:
            pos = pos - (pos[1] - pos[0])
        return cls(pos, data[:, 4], data[:, :3] / BOHR_TO_ANGSTROM, source=file_source(path, "line.txt"))

    @classmethod
    def from_line_result(cls, result: dict, molecule: Molecule | None = None, atoms=None, source=None) -> "Curve":
        """The dictionary of ``Wavefunction.line``; with ``atoms`` (1-based pair) the two atoms are marked."""
        pts = np.asarray(result["points"], dtype=float)
        org = np.asarray(result["org"], dtype=float)
        x = np.linalg.norm(pts - org, axis=1)
        marks = []
        if molecule is not None and atoms is not None:
            direction = np.asarray(result["end"], dtype=float) - org
            direction /= np.linalg.norm(direction)
            marks = [float((molecule.xyz_bohr[a - 1] - org) @ direction) for a in atoms]
        return cls(x, np.asarray(result["values"], dtype=float), pts, marks_bohr=marks,
                   source=source or {"kind": "Wavefunction.line"})


@dataclass
class PlaneField:
    """Values on a plane: ``values[i, j]`` at ``origin + i*v1 + j*v2`` (Bohr)."""

    values: np.ndarray
    origin_bohr: np.ndarray
    v1_bohr: np.ndarray
    v2_bohr: np.ndarray
    x0_bohr: float = 0.0  # in-plane coordinate of the origin along v1 (plane.txt keeps the original's offsets)
    y0_bohr: float = 0.0
    label: str = "Value (a.u.)"
    source: dict = field(default_factory=dict)

    def __post_init__(self):
        self.values = np.asarray(self.values, dtype=float)
        self.origin_bohr = np.asarray(self.origin_bohr, dtype=float)
        self.v1_bohr = np.asarray(self.v1_bohr, dtype=float)
        self.v2_bohr = np.asarray(self.v2_bohr, dtype=float)

    @property
    def shape(self) -> tuple[int, int]:
        return self.values.shape

    @property
    def x_bohr(self) -> np.ndarray:
        return self.x0_bohr + np.arange(self.shape[0]) * np.linalg.norm(self.v1_bohr)

    @property
    def y_bohr(self) -> np.ndarray:
        return self.y0_bohr + np.arange(self.shape[1]) * np.linalg.norm(self.v2_bohr)

    @property
    def normal(self) -> np.ndarray:
        n = np.cross(self.v1_bohr, self.v2_bohr)
        return n / np.linalg.norm(n)

    def project(self, xyz_bohr) -> tuple[np.ndarray, np.ndarray]:
        """In-plane coordinates (n, 2) in Bohr and signed distances from the plane of 3D points."""
        r = np.asarray(xyz_bohr, dtype=float).reshape(-1, 3) - self.origin_bohr
        e1 = self.v1_bohr / np.linalg.norm(self.v1_bohr)
        e2 = self.v2_bohr / np.linalg.norm(self.v2_bohr)
        xy = np.stack([r @ e1 + self.x0_bohr, r @ e2 + self.y0_bohr], axis=1)
        return xy, r @ self.normal

    def points_bohr(self) -> np.ndarray:
        i, j = np.meshgrid(np.arange(self.shape[0]), np.arange(self.shape[1]), indexing="ij")
        return self.origin_bohr + i[..., None] * self.v1_bohr + j[..., None] * self.v2_bohr

    def gradient(self) -> tuple[np.ndarray, np.ndarray]:
        """In-plane gradient of the sampled values by central differences (display use only)."""
        gx, gy = np.gradient(self.values, np.linalg.norm(self.v1_bohr), np.linalg.norm(self.v2_bohr))
        return gx, gy

    @classmethod
    def read_plane_txt(cls, path) -> "PlaneField":
        """plane.txt of `openmtf plane` / main function 4 (post-processing option -6), lengths in Angstrom.

        Six columns (planes by atoms/points/vectors, plesel 4-7): X, Y, Z, plane X, plane Y, value. The original
        writes the plane coordinates as i*d1, j*d2 with 1-based i, j (0123dim.f90:1776) while its map is drawn at
        (i-1)*d1 (plot.f90:1198), so the map coordinates are taken one step lower, as in the original's picture.
        Four columns (XY/XZ/YZ planes, plesel 1-3): X, Y, Z, value; the map axes are the two Cartesian axes in the
        plane, at their true coordinates. Points run with the first plane index outermost."""
        data = np.loadtxt(path, ndmin=2)
        if data.shape[1] not in (4, 6):
            raise ValueError(f"{path}: expected 6 (x y z X Y value) or 4 (x y z value) columns, found {data.shape[1]}")
        xyz = data[:, :3] / BOHR_TO_ANGSTROM
        step = np.linalg.norm(xyz[1:] - xyz[:-1], axis=1) if len(xyz) > 1 else np.zeros(0)
        if not len(step):
            raise ValueError(f"{path}: a plane needs at least 2 points in each direction")
        # rows of the inner index have equal steps; the first different step starts the next row
        jumps = np.nonzero(np.abs(step - step[0]) > 1e-4 * max(step[0], 1e-12) + 2e-5)[0]
        n2 = int(jumps[0]) + 1 if len(jumps) else len(data)
        if len(data) % n2 or n2 < 2 or len(data) // n2 < 2:
            raise ValueError(f"{path}: cannot split {len(data)} points into rows (inner count {n2})")
        n1 = len(data) // n2
        org = xyz[0]
        v2 = xyz[1] - org
        v1 = xyz[n2] - org
        if data.shape[1] == 6:
            x0 = data[0, 3] / BOHR_TO_ANGSTROM - np.linalg.norm(v1)
            y0 = data[0, 4] / BOHR_TO_ANGSTROM - np.linalg.norm(v2)
            values = data[:, 5]
        else:
            e1 = v1 / np.linalg.norm(v1)
            e2 = v2 / np.linalg.norm(v2)
            x0, y0 = float(org @ e1), float(org @ e2)
            values = data[:, 3]
        return cls(values.reshape(n1, n2), org, v1, v2, float(x0), float(y0), source=file_source(path, "plane.txt"))

    @classmethod
    def from_plane_result(cls, result: dict, source=None) -> "PlaneField":
        """The dictionary of ``Wavefunction.plane``. For XY/XZ/YZ planes (type 1-3) the map axes carry the true
        Cartesian coordinates, as in the original; for the other plane types they start at 0."""
        n1, n2 = int(result["n1"]), int(result["n2"])
        values = np.asarray(result["values"], dtype=float).reshape(n1, n2)
        org = np.asarray(result["org"], dtype=float)
        v1 = np.asarray(result["v1"], dtype=float)
        v2 = np.asarray(result["v2"], dtype=float)
        x0 = y0 = 0.0
        if int(result.get("type", 0)) in (1, 2, 3):
            x0 = float(org @ (v1 / np.linalg.norm(v1)))
            y0 = float(org @ (v2 / np.linalg.norm(v2)))
        return cls(values, org, v1, v2, x0, y0, source=source or {"kind": "Wavefunction.plane"})


@dataclass
class Scatter:
    """One or two sets of (x, y) points, e.g. sign(lambda2)rho versus RDG."""

    x: np.ndarray
    y: np.ndarray
    x_label: str = "Function 1 value"  # plot.f90:982-990
    y_label: str = "Function 2 value"
    x2: np.ndarray | None = None
    y2: np.ndarray | None = None
    source: dict = field(default_factory=dict)

    @classmethod
    def read_columns(cls, path, xcol: int = 4, ycol: int = 5, **labels) -> "Scatter":
        """Two columns (1-based) of a text table, e.g. output.txt of `openmtf weak --scatter` (x, y, z, f1, f2)."""
        data = np.loadtxt(path, ndmin=2)
        return cls(data[:, xcol - 1], data[:, ycol - 1], source=file_source(path, "table"), **labels)


@dataclass
class Matrix:
    """A matrix drawn as a colour map; ``values[i, j]`` with i along x."""

    values: np.ndarray
    x_range: tuple[float, float] | None = None
    y_range: tuple[float, float] | None = None
    x_label: str = ""
    y_label: str = ""
    label: str = ""
    source: dict = field(default_factory=dict)

    @classmethod
    def read_txt(cls, path) -> "Matrix":
        return cls(np.loadtxt(path, ndmin=2), source=file_source(path, "matrix"))


# ---------------------------------------------------------------------------------------------------- 3D


@dataclass
class Volume:
    """Grid data: ``values[i, j, k]`` at ``origin + i*axes[0] + j*axes[1] + k*axes[2]`` (Bohr)."""

    values: np.ndarray
    origin_bohr: np.ndarray
    axes_bohr: np.ndarray
    molecule: Molecule | None = None
    label: str = ""
    source: dict = field(default_factory=dict)

    def __post_init__(self):
        self.values = np.asarray(self.values, dtype=float)
        self.origin_bohr = np.asarray(self.origin_bohr, dtype=float).reshape(3)
        self.axes_bohr = np.asarray(self.axes_bohr, dtype=float).reshape(3, 3)

    @property
    def shape(self) -> tuple[int, int, int]:
        return self.values.shape

    @property
    def orthogonal(self) -> bool:
        a = self.axes_bohr
        n = np.linalg.norm(a, axis=1)
        cos = [abs(a[0] @ a[1]) / (n[0] * n[1]), abs(a[0] @ a[2]) / (n[0] * n[2]), abs(a[1] @ a[2]) / (n[1] * n[2])]
        return max(cos) < 1e-8

    def index_to_bohr(self, ijk) -> np.ndarray:
        """Cartesian positions (Bohr) of fractional grid indices (n, 3)."""
        return self.origin_bohr + np.asarray(ijk, dtype=float).reshape(-1, 3) @ self.axes_bohr

    @classmethod
    def from_cube_dict(cls, cube: dict, source=None, label="") -> "Volume":
        mol = Molecule.from_cube_dict(cube, source)
        return cls(cube["values"], cube["origin"], cube["axes"], mol, label or cube.get("title1", "").strip(),
                   source or {"kind": "cube"})

    @classmethod
    def read_cube(cls, path, mo_select: int = 1) -> "Volume":
        import openmtf

        src = file_source(path, "cube")
        if mo_select != 1:
            src["mo_select"] = mo_select
        return cls.from_cube_dict(openmtf.read_cube(str(path), mo_select), src)

    @classmethod
    def from_grid_result(cls, result: dict, molecule: Molecule | None = None, source=None) -> "Volume":
        """The dictionary of ``Wavefunction.grid``."""
        return cls(result["values"], result["origin"], result["vectors"], molecule, source=source or {"kind": "Wavefunction.grid"})


@dataclass
class Mesh:
    """A triangulated surface: vertices (n, 3) in Bohr, 0-based triangles (m, 3), optional vertex values."""

    vertices_bohr: np.ndarray
    triangles: np.ndarray
    values: np.ndarray | None = None
    label: str = ""
    source: dict = field(default_factory=dict)

    def __post_init__(self):
        self.vertices_bohr = np.asarray(self.vertices_bohr, dtype=float).reshape(-1, 3)
        self.triangles = np.asarray(self.triangles, dtype=np.int64).reshape(-1, 3)
        if self.values is not None:
            self.values = np.asarray(self.values, dtype=float).reshape(-1)

    @classmethod
    def from_surface(cls, s, label: str = "", keep_eliminated: bool = False) -> "Mesh":
        """Vertices, triangles and mapped values of an ``openmtf.Surface`` after ``analyze``.

        Triangles that touch an eliminated vertex are dropped unless ``keep_eliminated``."""
        verts = np.asarray(s.vertices, dtype=float)
        tri = np.asarray(s.triangles, dtype=np.int64)  # 0-based vertex indices
        vals = np.asarray(s.vertex_values, dtype=float) if len(s.vertex_values) else None
        if not keep_eliminated:
            elim = np.asarray(s.eliminated_triangles, dtype=bool)
            if elim.size == len(tri):
                tri = tri[~elim]
        return cls(verts, tri, vals, label, {"kind": "Surface", "area_bohr2": float(s.area), "volume_bohr3": float(s.volume)})


CP_TYPE_NAMES = {1: "(3,-3)", 2: "(3,-1)", 3: "(3,+1)", 4: "(3,+3)"}


@dataclass
class Topology:
    """Critical points (Bohr), their types 1..4 = (3,-3), (3,-1), (3,+1), (3,+3), and paths (list of (n, 3))."""

    cps_bohr: np.ndarray
    cp_types: np.ndarray
    paths_bohr: list[np.ndarray] = field(default_factory=list)
    source: dict = field(default_factory=dict)

    def __post_init__(self):
        self.cps_bohr = np.asarray(self.cps_bohr, dtype=float).reshape(-1, 3)
        self.cp_types = np.asarray(self.cp_types, dtype=int).reshape(-1)
        self.paths_bohr = [np.asarray(p, dtype=float).reshape(-1, 3) for p in self.paths_bohr]

    @classmethod
    def from_topology(cls, t) -> "Topology":
        return cls(np.asarray(t.cps), np.asarray(t.cp_types), list(t.paths), {"kind": "Topology", "function": int(t.function)})

    @classmethod
    def read_files(cls, cps_txt=None, paths_txt=None) -> "Topology":
        """CPs.txt (count; index, x, y, z in Bohr, type) and paths.txt (count; per path: header, npt, points in Bohr)."""
        cps = np.zeros((0, 3))
        types = np.zeros(0, dtype=int)
        source = {"kind": "topology files"}
        if cps_txt is not None:
            lines = Path(cps_txt).read_text().split("\n")
            n = int(lines[0].split()[0])
            rows = np.array([[float(v) for v in lines[1 + i].split()[1:5]] for i in range(n)]).reshape(-1, 4)
            cps, types = rows[:, :3], rows[:, 3].astype(int)
            source["cps"] = file_source(cps_txt, "CPs.txt")
        paths = []
        if paths_txt is not None:
            tokens = Path(paths_txt).read_text().split("\n")
            npath = int(tokens[0].split()[0])
            k = 1
            for _ in range(npath):
                while "Path index" not in tokens[k]:
                    k += 1
                npt = int(tokens[k + 1].split()[0])
                pts = np.array([[float(v.replace("D", "E")) for v in tokens[k + 2 + m].split()[:3]] for m in range(npt)])
                paths.append(pts)
                k += 2 + npt
            source["paths"] = file_source(paths_txt, "paths.txt")
        return cls(cps, types, paths, source)


@dataclass
class Basins:
    """Basin assignment of a grid (labels, 0 = unassigned, -1 = boundary/out) with attractors (Bohr)."""

    labels: np.ndarray
    origin_bohr: np.ndarray
    axes_bohr: np.ndarray
    attractors_bohr: np.ndarray
    attractor_values: np.ndarray | None = None
    grid_values: np.ndarray | None = None
    source: dict = field(default_factory=dict)

    def __post_init__(self):
        self.labels = np.asarray(self.labels, dtype=np.int64)
        if self.grid_values is not None:
            self.grid_values = np.asarray(self.grid_values, dtype=float)
        self.origin_bohr = np.asarray(self.origin_bohr, dtype=float).reshape(3)
        self.axes_bohr = np.asarray(self.axes_bohr, dtype=float).reshape(3, 3)
        self.attractors_bohr = np.asarray(self.attractors_bohr, dtype=float).reshape(-1, 3)

    @classmethod
    def from_basins(cls, b) -> "Basins":
        vals = np.asarray(b.attractor_values, dtype=float) if len(b.attractor_values) else None
        return cls(np.asarray(b.labels), np.asarray(b.grid_origin), np.asarray(b.grid_vectors), np.asarray(b.attractors),
                   vals, np.asarray(b.grid_values), {"kind": "Basins", "function": int(b.function)})

    def volume(self, basin: int) -> Volume:
        """Indicator grid of one basin (1 inside, 0 outside), for an isosurface at 0.5."""
        return Volume((self.labels == basin).astype(float), self.origin_bohr, self.axes_bohr, label=f"basin {basin}",
                      source=dict(self.source, basin=basin))

"""Shared scientific-data loading and mesh extraction for the P7-R prototypes."""
from __future__ import annotations

import hashlib
import os
import sys
from pathlib import Path

import numpy as np
from skimage.measure import marching_cubes

BOHR_TO_ANGSTROM = 0.529177210903
CPK_COLORS = {
    1: (0.85, 0.85, 0.85),
    6: (0.45, 0.45, 0.45),
    7: (0.20, 0.35, 0.95),
    8: (0.95, 0.15, 0.15),
    9: (0.20, 0.75, 0.20),
    15: (1.00, 0.55, 0.10),
    16: (0.95, 0.80, 0.10),
    17: (0.15, 0.70, 0.15),
}
SYMBOLS = {
    1: "H", 6: "C", 7: "N", 8: "O", 9: "F", 15: "P", 16: "S", 17: "Cl",
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def load_line(path: Path) -> dict:
    data = np.loadtxt(path)
    if data.ndim != 2 or data.shape[1] != 5:
        raise ValueError(f"{path}: expected five columns, got {data.shape}")
    return {
        "path": str(path),
        "sha256": sha256(path),
        "xyz_angstrom": data[:, :3],
        "position_angstrom": data[:, 3],
        "values": data[:, 4],
    }


def load_cube(path: Path, pythonpath: str | None = None) -> dict:
    configured = pythonpath or os.environ.get("OPENMTF_PYTHONPATH")
    if configured:
        sys.path.insert(0, configured)
    import openmtf

    cube = openmtf.read_cube(str(path))
    values = np.asarray(cube["values"], dtype=float)
    atoms = []
    for atom in cube["atoms"]:
        z = int(atom["Z"])
        atoms.append({
            "Z": z,
            "symbol": SYMBOLS.get(z, f"Z{z}"),
            "xyz_bohr": np.asarray(atom["xyz_bohr"], dtype=float),
            "color": CPK_COLORS.get(z, (0.6, 0.6, 0.6)),
        })
    return {
        "path": str(path),
        "sha256": sha256(path),
        "title1": cube["title1"],
        "title2": cube["title2"],
        "shape": values.shape,
        "origin": np.asarray(cube["origin"], dtype=float),
        "axes": np.asarray(cube["axes"], dtype=float),
        "values": values,
        "atoms": atoms,
    }


def isosurface_meshes(cube: dict, isovalue: float = 0.02) -> dict[str, dict]:
    values = cube["values"]
    # skimage uses (z, y, x) index order; openMTF cube arrays are (x, y, z).
    volume = np.transpose(values, (2, 1, 0))
    spacing = (
        float(np.linalg.norm(cube["axes"][2])),
        float(np.linalg.norm(cube["axes"][1])),
        float(np.linalg.norm(cube["axes"][0])),
    )
    meshes = {}
    for name, level in (("positive", isovalue), ("negative", -isovalue)):
        vertices, faces, normals, _ = marching_cubes(volume, level=level, spacing=spacing)
        index_to_bohr = cube["axes"][[2, 1, 0]]
        vertices_bohr = cube["origin"] + vertices @ index_to_bohr
        meshes[name] = {
            "vertices_bohr": vertices_bohr,
            "vertices_angstrom": vertices_bohr * BOHR_TO_ANGSTROM,
            "faces": faces,
            "normals": normals,
        }
    return meshes


def bonds(cube: dict, cutoff_bohr: float = 2.2) -> list[tuple[int, int]]:
    result = []
    atoms = cube["atoms"]
    for i in range(len(atoms)):
        for j in range(i + 1, len(atoms)):
            distance = float(np.linalg.norm(atoms[i]["xyz_bohr"] - atoms[j]["xyz_bohr"]))
            if distance <= cutoff_bohr:
                result.append((i, j))
    return result


def data_manifest(line: dict, cube: dict, isovalue: float) -> dict:
    return {
        "schema_version": 1,
        "line": {
            "path": line["path"],
            "sha256": line["sha256"],
            "points": len(line["values"]),
            "x_unit": "angstrom",
            "y_unit": "atomic_unit",
            "x_range": [float(line["position_angstrom"].min()), float(line["position_angstrom"].max())],
            "y_range": [float(line["values"].min()), float(line["values"].max())],
        },
        "cube": {
            "path": cube["path"],
            "sha256": cube["sha256"],
            "shape": list(cube["shape"]),
            "origin_bohr": cube["origin"].tolist(),
            "axes_bohr": cube["axes"].tolist(),
            "value_range": [float(cube["values"].min()), float(cube["values"].max())],
            "atoms": [
                {"index": i + 1, "Z": atom["Z"], "symbol": atom["symbol"],
                 "xyz_bohr": atom["xyz_bohr"].tolist()}
                for i, atom in enumerate(cube["atoms"])
            ],
        },
        "isovalue": isovalue,
        "positive_color": "#2ca02c",
        "negative_color": "#1f77b4",
    }

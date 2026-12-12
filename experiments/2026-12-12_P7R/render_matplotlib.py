#!/usr/bin/env python3
"""Matplotlib candidate: headless static line and isosurface exports."""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from render_common import bonds, data_manifest, isosurface_meshes, load_cube, load_line


def render_line(line: dict, out: Path) -> dict:
    started = time.monotonic()
    fig, ax = plt.subplots(figsize=(16, 10), dpi=100)
    ax.plot(line["position_angstrom"], line["values"], color="#1f77b4", linewidth=2.0)
    ax.axhline(0.0, color="#666666", linewidth=0.8, linestyle="--")
    ax.set_xlabel("Position (Angstrom)", fontsize=18)
    ax.set_ylabel("Value (a.u.)", fontsize=18)
    ax.tick_params(labelsize=14)
    ax.grid(True, color="#dddddd", linewidth=0.6)
    fig.tight_layout()
    fig.savefig(out / "line.png", dpi=100)
    fig.savefig(out / "line.svg")
    plt.close(fig)
    return {"seconds": time.monotonic() - started}


def render_isosurface(cube: dict, meshes: dict, out: Path, isovalue: float) -> dict:
    started = time.monotonic()
    fig = plt.figure(figsize=(20, 20), dpi=100)
    ax = fig.add_subplot(111, projection="3d")
    for name, color in (("positive", "#2ca02c"), ("negative", "#1f77b4")):
        mesh = meshes[name]
        collection = Poly3DCollection(
            mesh["vertices_angstrom"][mesh["faces"]],
            facecolor=color,
            edgecolor="none",
            alpha=0.38,
        )
        ax.add_collection3d(collection)
    for i, j in bonds(cube):
        points = np.array([cube["atoms"][i]["xyz_bohr"], cube["atoms"][j]["xyz_bohr"]])
        ax.plot(points[:, 0], points[:, 1], points[:, 2], color="#555555", linewidth=3)
    for atom in cube["atoms"]:
        x, y, z = atom["xyz_bohr"]
        ax.scatter([x], [y], [z], s=260, color=[atom["color"]], edgecolor="black", linewidth=0.8)
        ax.text(x, y, z + 0.18, atom["symbol"], color="black", ha="center", fontsize=16)
    all_points = np.concatenate([mesh["vertices_bohr"] for mesh in meshes.values()])
    low, high = all_points.min(axis=0), all_points.max(axis=0)
    center = (low + high) / 2
    radius = float((high - low).max()) * 0.58
    ax.set_xlim(center[0] - radius, center[0] + radius)
    ax.set_ylim(center[1] - radius, center[1] + radius)
    ax.set_zlim(center[2] - radius, center[2] + radius)
    ax.set_box_aspect((1, 1, 1))
    ax.view_init(elev=22, azim=-58)
    ax.set_xlabel("X (Bohr)", fontsize=15)
    ax.set_ylabel("Y (Bohr)", fontsize=15)
    ax.set_zlabel("Z (Bohr)", fontsize=15)
    ax.tick_params(labelsize=11)
    ax.set_title(f"H2O MO 5 isosurface  ±{isovalue:g} a.u.", fontsize=20)
    fig.tight_layout()
    fig.savefig(out / "isosurface.png", dpi=100)
    plt.close(fig)
    return {"seconds": time.monotonic() - started}


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--pythonpath", default="")
    parser.add_argument("--isovalue", type=float, default=0.02)
    parser.add_argument("--cube-name", default="mo5.cub")
    args = parser.parse_args()
    out = args.out_dir / "matplotlib"
    out.mkdir(parents=True, exist_ok=True)
    line = load_line(args.data_dir / "line.txt")
    cube = load_cube(args.data_dir / args.cube_name, args.pythonpath)
    meshes = isosurface_meshes(cube, args.isovalue)
    (out / "manifest.json").write_text(json.dumps(data_manifest(line, cube, args.isovalue), indent=2) + "\n")
    result = {
        "backend": "matplotlib",
        "line": render_line(line, out),
        "isosurface": render_isosurface(cube, meshes, out, args.isovalue),
        "mesh_vertices": {name: len(mesh["vertices_bohr"]) for name, mesh in meshes.items()},
        "mesh_triangles": {name: len(mesh["faces"]) for name, mesh in meshes.items()},
        "files": {path.name: path.stat().st_size for path in out.iterdir() if path.is_file()},
    }
    (out / "result.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

#!/usr/bin/env python3
"""Plotly candidate: self-contained interactive HTML for line and isosurface views."""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np
import plotly.graph_objects as go
from render_common import bonds, data_manifest, isosurface_meshes, load_cube, load_line


def render_line(line: dict, out: Path) -> dict:
    started = time.monotonic()
    fig = go.Figure()
    fig.add_trace(go.Scatter(
        x=line["position_angstrom"], y=line["values"], mode="lines",
        line=dict(color="#1f77b4", width=3), name="H2O O–H line",
    ))
    fig.add_hline(y=0.0, line_dash="dash", line_color="#777777")
    fig.update_layout(
        title="H2O density along O–H line",
        xaxis_title="Position (Angstrom)", yaxis_title="Value (a.u.)",
        template="plotly_white", width=1600, height=1000,
    )
    fig.write_html(out / "line.html", include_plotlyjs=True, full_html=True)
    return {"seconds": time.monotonic() - started}


def render_isosurface(cube: dict, meshes: dict, out: Path, isovalue: float) -> dict:
    started = time.monotonic()
    fig = go.Figure()
    for name, color in (("positive", "#2ca02c"), ("negative", "#1f77b4")):
        mesh = meshes[name]
        vertices = mesh["vertices_angstrom"]
        faces = mesh["faces"]
        fig.add_trace(go.Mesh3d(
            x=vertices[:, 0], y=vertices[:, 1], z=vertices[:, 2],
            i=faces[:, 0], j=faces[:, 1], k=faces[:, 2],
            color=color, opacity=0.38, flatshading=False,
            name=f"{name} phase", showlegend=True,
        ))
    for i, j in bonds(cube):
        points = np.array([cube["atoms"][i]["xyz_bohr"], cube["atoms"][j]["xyz_bohr"]])
        fig.add_trace(go.Scatter3d(
            x=points[:, 0], y=points[:, 1], z=points[:, 2], mode="lines",
            line=dict(color="#555555", width=6), showlegend=False,
        ))
    for atom in cube["atoms"]:
        x, y, z = atom["xyz_bohr"]
        rgb = tuple(int(round(c * 255)) for c in atom["color"])
        fig.add_trace(go.Scatter3d(
            x=[x], y=[y], z=[z], mode="markers+text",
            marker=dict(size=10, color=f"rgb{rgb}", line=dict(color="black", width=1)),
            text=[atom["symbol"]], textposition="top center", showlegend=False,
        ))
    fig.update_layout(
        title=f"H2O MO 5 isosurface ±{isovalue:g} a.u.",
        scene=dict(
            xaxis_title="X (Bohr)", yaxis_title="Y (Bohr)", zaxis_title="Z (Bohr)",
            aspectmode="data",
            camera=dict(eye=dict(x=1.25, y=-1.55, z=1.05)),
        ),
        template="plotly_white", width=1400, height=1200,
    )
    fig.write_html(out / "isosurface.html", include_plotlyjs=True, full_html=True)
    return {"seconds": time.monotonic() - started}


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--pythonpath", default="")
    parser.add_argument("--isovalue", type=float, default=0.02)
    parser.add_argument("--cube-name", default="mo5.cub")
    args = parser.parse_args()
    out = args.out_dir / "plotly"
    out.mkdir(parents=True, exist_ok=True)
    line = load_line(args.data_dir / "line.txt")
    cube = load_cube(args.data_dir / args.cube_name, args.pythonpath)
    meshes = isosurface_meshes(cube, args.isovalue)
    (out / "manifest.json").write_text(json.dumps(data_manifest(line, cube, args.isovalue), indent=2) + "\n")
    result = {
        "backend": "plotly",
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

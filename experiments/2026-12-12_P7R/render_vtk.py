#!/usr/bin/env python3
"""VTK candidate: offscreen PNG export for line and isosurface views."""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np
import vtk
from render_common import bonds, data_manifest, isosurface_meshes, load_cube, load_line
from vtk.util.numpy_support import numpy_to_vtk


def save_window(window: vtk.vtkRenderWindow, path: Path) -> None:
    window.Render()
    image = vtk.vtkWindowToImageFilter()
    image.SetInput(window)
    image.SetInputBufferTypeToRGB()
    image.ReadFrontBufferOff()
    image.Update()
    writer = vtk.vtkPNGWriter()
    writer.SetFileName(str(path))
    writer.SetInputConnection(image.GetOutputPort())
    writer.Write()


def render_line(line: dict, out: Path) -> dict:
    started = time.monotonic()
    table = vtk.vtkTable()
    x = vtk.vtkDoubleArray()
    x.SetName("Position (Angstrom)")
    y = vtk.vtkDoubleArray()
    y.SetName("Value (a.u.)")
    for xv, yv in zip(line["position_angstrom"], line["values"]):
        x.InsertNextValue(float(xv))
        y.InsertNextValue(float(yv))
    table.AddColumn(x)
    table.AddColumn(y)
    chart = vtk.vtkChartXY()
    plot = chart.AddPlot(vtk.vtkChart.LINE)
    plot.SetInputData(table, 0, 1)
    plot.SetColor(31, 120, 181)
    plot.SetWidth(2.5)
    chart.GetAxis(1).SetTitle("Position (Angstrom)")
    chart.GetAxis(0).SetTitle("Value (a.u.)")
    chart.GetAxis(1).GetLabelProperties().SetFontSize(14)
    chart.GetAxis(0).GetLabelProperties().SetFontSize(14)
    chart.GetAxis(1).GetTitleProperties().SetFontSize(18)
    chart.GetAxis(0).GetTitleProperties().SetFontSize(18)
    chart.SetTitle("H2O density along O–H line")
    view = vtk.vtkContextView()
    view.GetScene().AddItem(chart)
    view.GetRenderWindow().SetOffScreenRendering(1)
    view.GetRenderWindow().SetSize(1600, 1000)
    save_window(view.GetRenderWindow(), out / "line.png")
    view.GetRenderWindow().Finalize()
    return {"seconds": time.monotonic() - started}


def vtk_isosurface(cube: dict, isovalue: float, color: tuple[float, float, float]) -> vtk.vtkActor:
    image = vtk.vtkImageData()
    nx, ny, nz = cube["shape"]
    image.SetDimensions(nx, ny, nz)
    image.SetOrigin(*cube["origin"])
    image.SetSpacing(*(np.linalg.norm(cube["axes"], axis=1)))
    scalars = numpy_to_vtk(np.ascontiguousarray(cube["values"].ravel(order="F")), deep=True)
    scalars.SetName("values")
    image.GetPointData().SetScalars(scalars)
    marching = vtk.vtkMarchingCubes()
    marching.SetInputData(image)
    marching.SetValue(0, isovalue)
    marching.ComputeNormalsOn()
    marching.Update()
    mapper = vtk.vtkPolyDataMapper()
    mapper.SetInputConnection(marching.GetOutputPort())
    mapper.ScalarVisibilityOff()
    actor = vtk.vtkActor()
    actor.SetMapper(mapper)
    actor.GetProperty().SetColor(*color)
    actor.GetProperty().SetOpacity(0.38)
    actor.GetProperty().SetInterpolationToPhong()
    return actor


def render_isosurface(cube: dict, out: Path, isovalue: float) -> dict:
    started = time.monotonic()
    renderer = vtk.vtkRenderer()
    renderer.SetBackground(1.0, 1.0, 1.0)
    renderer.AddActor(vtk_isosurface(cube, isovalue, (0.17, 0.63, 0.17)))
    renderer.AddActor(vtk_isosurface(cube, -isovalue, (0.12, 0.47, 0.71)))
    for atom in cube["atoms"]:
        sphere = vtk.vtkSphereSource()
        sphere.SetCenter(*atom["xyz_bohr"])
        sphere.SetRadius(0.28)
        mapper = vtk.vtkPolyDataMapper()
        mapper.SetInputConnection(sphere.GetOutputPort())
        actor = vtk.vtkActor()
        actor.SetMapper(mapper)
        actor.GetProperty().SetColor(*atom["color"])
        renderer.AddActor(actor)
    for i, j in bonds(cube):
        line = vtk.vtkLineSource()
        line.SetPoint1(*cube["atoms"][i]["xyz_bohr"])
        line.SetPoint2(*cube["atoms"][j]["xyz_bohr"])
        mapper = vtk.vtkPolyDataMapper()
        mapper.SetInputConnection(line.GetOutputPort())
        actor = vtk.vtkActor()
        actor.SetMapper(mapper)
        actor.GetProperty().SetColor(0.33, 0.33, 0.33)
        actor.GetProperty().SetLineWidth(3.0)
        renderer.AddActor(actor)
    axes = vtk.vtkAxesActor()
    axes.SetTotalLength(1.2, 1.2, 1.2)
    renderer.AddActor(axes)
    window = vtk.vtkRenderWindow()
    window.SetOffScreenRendering(1)
    window.SetSize(2000, 2000)
    window.AddRenderer(renderer)
    renderer.ResetCamera()
    camera = renderer.GetActiveCamera()
    camera.Azimuth(-58)
    camera.Elevation(22)
    camera.OrthogonalizeViewUp()
    renderer.ResetCameraClippingRange()
    save_window(window, out / "isosurface.png")
    window.Finalize()
    return {"seconds": time.monotonic() - started}


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--pythonpath", default="")
    parser.add_argument("--isovalue", type=float, default=0.02)
    parser.add_argument("--cube-name", default="mo5.cub")
    args = parser.parse_args()
    out = args.out_dir / "vtk"
    out.mkdir(parents=True, exist_ok=True)
    line = load_line(args.data_dir / "line.txt")
    cube = load_cube(args.data_dir / args.cube_name, args.pythonpath)
    meshes = isosurface_meshes(cube, args.isovalue)
    (out / "manifest.json").write_text(json.dumps(data_manifest(line, cube, args.isovalue), indent=2) + "\n")
    result = {
        "backend": "vtk",
        "line": render_line(line, out),
        "isosurface": render_isosurface(cube, out, args.isovalue),
        "mesh_vertices_reference": {name: len(mesh["vertices_bohr"]) for name, mesh in meshes.items()},
        "mesh_triangles_reference": {name: len(mesh["faces"]) for name, mesh in meshes.items()},
        "files": {path.name: path.stat().st_size for path in out.iterdir() if path.is_file()},
    }
    (out / "result.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

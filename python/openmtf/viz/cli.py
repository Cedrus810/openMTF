"""Command line of openmtf.viz (P7-M4): ``python3 -m openmtf.viz <view> ... -o out.png``.

Every run writes a scene file ``<output>.scene.json`` next to the output (``--no-scene`` to skip): the view, all
arguments, the identity (path, SHA-256) of every input file, the display parameters actually used and, for 3D views,
the camera. ``python3 -m openmtf.viz scene <file>.scene.json [-o other.png]`` reproduces the picture from it; when
an input file has changed since, a warning names it and the picture is made from the current file.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

from . import data as D

SCENE_SCHEMA = 1
VIEWS_2D = ("line", "plane", "scatter", "matrix")
VIEWS_3D = ("cube", "topo", "surface", "basin", "mol")


def _floats(text: str, n: int | None = None) -> list[float]:
    vals = [float(v) for v in text.replace(";", ",").split(",") if v.strip()]
    if n is not None and len(vals) != n:
        raise argparse.ArgumentTypeError(f"expected {n} comma-separated numbers, got {text!r}")
    return vals


def _ints(text: str) -> list[int]:
    out = []
    for part in text.split(","):
        part = part.strip()
        if "-" in part[1:]:
            a, b = part.split("-", 1)
            out += list(range(int(a), int(b) + 1))
        elif part:
            out.append(int(part))
    return out


def _is_wavefunction(path: str) -> bool:
    return not path.lower().endswith((".txt", ".cub", ".cube", ".dat"))


def _load_molecule(path: str | None):
    return D.Molecule.load(path) if path else None


# ---------------------------------------------------------------------------------------------------- views


def view_line(a, inputs):
    from .plot2d import plot_line

    if _is_wavefunction(a.input):
        import openmtf

        w = openmtf.load(a.input)
        mol = D.Molecule.from_wavefunction(w)
        kw = {"npts": a.npts}
        if a.atoms:
            kw["atoms"] = _ints(a.atoms)
        elif a.points:
            kw["points"] = np.array(_floats(a.points, 6)).reshape(2, 3)
        else:
            raise SystemExit("line from a wavefunction needs --atoms a,b or --points x1,y1,z1,x2,y2,z2 (Bohr)")
        if a.orbital:
            kw["orbital"] = a.orbital
        res = w.line(a.func, nthreads=a.nthreads, **kw)
        curve = D.Curve.from_line_result(res, mol, kw.get("atoms"), D.call_source("Wavefunction.line", func=a.func, **kw))
        inputs.append(D.file_source(a.input, "wavefunction"))
    else:
        curve = D.Curve.read_line_txt(a.input)
        inputs.append(curve.source)
    return plot_line(curve, unit=a.unit, log_y=a.log_y, x_range=a.x_range, y_range=a.y_range, vline=a.vline,
                     y_label=a.ylabel)


def view_plane(a, inputs):
    from .plot2d import plot_plane

    mol = None
    if _is_wavefunction(a.input):
        import openmtf

        w = openmtf.load(a.input)
        mol = D.Molecule.from_wavefunction(w)
        kw = {"n": _ints(a.n)}
        if a.atoms:
            kw["atoms"] = _ints(a.atoms)
        elif a.axis:
            kw["axis"], kw["at"] = a.axis, a.at
        elif a.points:
            kw["points"] = np.array(_floats(a.points, 9)).reshape(3, 3)
        else:
            raise SystemExit("plane from a wavefunction needs --atoms a,b,c, --axis xy|xz|yz [--at V] or --points")
        if a.orbital:
            kw["orbital"] = a.orbital
        res = w.plane(a.func, nthreads=a.nthreads, **kw)
        field = D.PlaneField.from_plane_result(res, D.call_source("Wavefunction.plane", func=a.func, **kw))
        inputs.append(D.file_source(a.input, "wavefunction"))
    else:
        field = D.PlaneField.read_plane_txt(a.input)
        inputs.append(field.source)
    if a.molecule:
        mol = _load_molecule(a.molecule)
        inputs.append(mol.source)
    topo = None
    if a.cps or a.paths:
        topo = D.Topology.read_files(a.cps, a.paths)
        inputs += [v for k, v in topo.source.items() if k in ("cps", "paths")]
    levels = None
    if a.levels:
        levels = a.levels if a.levels in ("elf", "general") else _floats(a.levels)
    return plot_plane(field, kind=a.kind, molecule=mol, topology=topo, unit=a.unit, levels=levels, vmin=a.vmin,
                      vmax=a.vmax, cmap=a.cmap, label_atoms=False if a.no_labels else (True if a.labels else None))


def view_scatter(a, inputs):
    from .plot2d import plot_scatter

    sc = D.Scatter.read_columns(a.input, a.xcol, a.ycol, x_label=a.xlabel, y_label=a.ylabel)
    inputs.append(sc.source)
    return plot_scatter(sc, x_range=a.x_range, y_range=a.y_range, ratio=a.ratio, marker_size=a.marker_size)


def view_matrix(a, inputs):
    from .plot2d import plot_matrix

    m = D.Matrix.read_txt(a.input)
    m.x_label, m.y_label, m.label = a.xlabel, a.ylabel, a.label
    inputs.append(m.source)
    return plot_matrix(m, cmap=a.cmap, vmin=a.vmin, vmax=a.vmax)


def _scene(a):
    from .scene3d import Scene

    return Scene(size_px=tuple(_ints(a.size)))


def view_cube(a, inputs):
    vol = D.Volume.read_cube(a.input, a.mo)
    inputs.append(vol.source)
    s = _scene(a)
    if not a.no_molecule and vol.molecule is not None and vol.molecule.natoms:
        s.add_molecule(vol.molecule, labels=a.labels)
    if a.color_by:
        cvol = D.Volume.read_cube(a.color_by)
        inputs.append(cvol.source)
        lo, hi = a.range or (float(cvol.values.min()), float(cvol.values.max()))
        s.add_colored_isosurface(vol, a.iso, cvol, lo, hi, cmap=a.cmap, opacity=a.opacity, colorbar=a.colorbar or "")
    else:
        s.add_isosurface(vol, a.iso, both_signs=not a.one_sign, style=a.style, opacity=a.opacity)
    return s


def view_mol(a, inputs):
    mol = D.Molecule.load(a.input)
    inputs.append(mol.source)
    return _scene(a).add_molecule(mol, labels=a.labels)


def view_topo(a, inputs):
    import openmtf

    w = openmtf.load(a.input)
    inputs.append(D.file_source(a.input, "wavefunction"))
    mol = D.Molecule.from_wavefunction(w)
    if a.cps or a.paths:
        topo = D.Topology.read_files(a.cps, a.paths)
        inputs += [v for k, v in topo.source.items() if k in ("cps", "paths")]
    else:
        t = openmtf.Topology(w, a.nthreads)
        t.select_function(a.func, a.orbital or 0, 1)
        t.search_nuclei()
        t.search_pairs()
        t.search_triangles()
        t.search_pyramids()
        t.generate_paths(1)
        if a.ring_paths:
            t.generate_paths(2)
        topo = D.Topology.from_topology(t)
        topo.source["searches"] = "nuclei, pairs, triangles, pyramids; paths (3,-1)->(3,-3)" + (
            ", (3,+1)->(3,+3)" if a.ring_paths else "")
    s = _scene(a)
    # after generating paths the original hides atoms and bonds (topology.f90:1570) and keeps atom labels
    if a.molecule_too or not topo.paths_bohr:
        s.add_molecule(mol)
    s.add_atom_labels(mol)
    s.add_topology(topo, labels=a.labels)
    return s


def _parse_extrema(text: str):
    """Minima and maxima of surfanalysis.txt: index, value (a.u.), position (Angstrom -> Bohr)."""
    out = {"minima": [], "maxima": []}
    cur = None
    for line in text.splitlines():
        if "Number of surface minima" in line:
            cur = "minima"
            continue
        if "Number of surface maxima" in line:
            cur = "maxima"
            continue
        parts = line.replace("*", " ").split()
        if cur and len(parts) == 7 and parts[0].isdigit():
            xyz = np.array([float(v) for v in parts[4:7]]) / D.BOHR_TO_ANGSTROM
            out[cur].append((int(parts[0]), float(parts[1]), xyz))
        elif cur and parts and not parts[0].isdigit() and not line.strip().startswith("#"):
            cur = None if "Number" not in line else cur
    return out


def view_surface(a, inputs):
    import openmtf

    w = openmtf.load(a.input)
    inputs.append(D.file_source(a.input, "wavefunction"))
    mol = D.Molecule.from_wavefunction(w)
    su = openmtf.Surface(w, a.nthreads)
    spec = a.surface.split(":")
    stype = int(spec[0])
    if stype == 1:
        su.set_surface(1, float(spec[1]) if len(spec) > 1 else 0.001)
    elif stype == 2:
        su.set_surface(2, float(spec[2]), int(spec[1]))
    elif stype in (5, 6):
        su.set_surface(stype, fragment=_ints(spec[1]))
    elif stype == 10:
        su.set_surface(10, float(spec[2]), cube=spec[1])
        inputs.append(D.file_source(spec[1], "cube"))
    else:
        raise SystemExit(f"--surface {a.surface}: types 1:ISO, 2:FUNC:ISO, 5:LIST, 6:LIST, 10:CUBE:ISO")
    if a.spacing:
        su.set_spacing(a.spacing)
    su.set_mapped(a.mapped)
    su.analyze(a.mapped != 0)
    mesh = D.Mesh.from_surface(su, f"mapped function {a.mapped}")
    s = _scene(a)
    if not a.no_molecule:
        s.add_molecule(mol)
    lo, hi = a.range if a.range else (None, None)
    if a.mapped == 0:
        mesh.values = None
    s.add_mesh(mesh, cmap=a.cmap, vmin=lo, vmax=hi, opacity=a.opacity, colorbar=a.colorbar or "Mapped value (a.u.)")
    if not a.no_extrema and a.mapped != 0:
        ext = _parse_extrema(su.extrema_txt()[1])  # (screen text, surfanalysis.txt text)
        # surface minima blue, maxima red, radius 0.15 Bohr (plot.f90:466-485)
        if ext["minima"]:
            s.add_points([e[2] for e in ext["minima"]], (0.0, 0.0, 1.0), 0.15,
                         labels=[f"{e[1]:.4f}" for e in ext["minima"]] if a.labels else None, name="minima",
                         layer="surface_minima", occlude_labels=True)
        if ext["maxima"]:
            s.add_points([e[2] for e in ext["maxima"]], (1.0, 0.0, 0.0), 0.15,
                         labels=[f"{e[1]:.4f}" for e in ext["maxima"]] if a.labels else None, name="maxima",
                         layer="surface_maxima", occlude_labels=True)
    return s


def view_basin(a, inputs):
    import openmtf

    if a.input.lower().endswith((".cub", ".cube")):
        cube = openmtf.read_cube(a.input)
        b = openmtf.Basins(cube, a.nthreads)
        b.regenerate()
        mol = D.Molecule.from_cube_dict(cube)
        inputs.append(D.file_source(a.input, "cube"))
    else:
        w = openmtf.load(a.input)
        mol = D.Molecule.from_wavefunction(w)
        b = openmtf.Basins(w, a.nthreads)
        g = openmtf.BasinGridSetup()
        g.mode = a.grid_mode
        b.generate(a.func, g, a.orbital or 0)
        inputs.append(D.file_source(a.input, "wavefunction"))
    bas = D.Basins.from_basins(b)
    s = _scene(a)
    if not a.no_molecule:
        s.add_molecule(mol)
    s.add_basins(bas, which=_ints(a.basins) if a.basins else None, opacity=a.opacity, min_value=a.min_value,
                 smooth=a.smooth)
    return s


VIEW_FUNCS = {"line": view_line, "plane": view_plane, "scatter": view_scatter, "matrix": view_matrix,
              "cube": view_cube, "mol": view_mol, "topo": view_topo, "surface": view_surface, "basin": view_basin}


# ---------------------------------------------------------------------------------------------------- parser


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="python3 -m openmtf.viz", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="view", required=True)

    def common(sp, three_d=False):
        sp.add_argument("-o", "--out", required=False, help="output file; the extension selects the format "
                        + ("(.png; .gltf/.glb/.obj/.vtm/.vtp geometry)" if three_d else "(.png, .svg, .pdf, ...)"))
        sp.add_argument("--no-scene", action="store_true", help="do not write <out>.scene.json")
        sp.add_argument("--nthreads", type=int, default=1, help="OpenMP threads of the core library (0 = all cores)")
        if three_d:
            sp.add_argument("--size", default="2000,2000", help="image size in pixels (default 2000,2000 as the original)")
            sp.add_argument("--angles", type=lambda t: _floats(t), default=None,
                            help="azimuth,elevation[,zoom]: view direction in degrees (default 150,30 as the original)")
            sp.add_argument("--parallel", action="store_true", help="orthographic projection")
            sp.add_argument("--show", action="store_true", help="open an interactive window (needs a display)")
            sp.add_argument("--labels", action="store_true", help="show labels")
            sp.add_argument("--opacity", type=float, default=1.0)

    s = sub.add_parser("line", help="curve map (main function 3): line.txt or a wavefunction")
    s.add_argument("input")
    s.add_argument("--func", type=int, default=1)
    s.add_argument("--atoms")
    s.add_argument("--points")
    s.add_argument("--npts", type=int, default=1000)
    s.add_argument("--orbital", type=int)
    s.add_argument("--unit", choices=("bohr", "angstrom"), default="bohr", help="X-axis unit")
    s.add_argument("--log-y", action="store_true")
    s.add_argument("--x-range", type=lambda t: _floats(t, 2))
    s.add_argument("--y-range", type=lambda t: _floats(t, 2))
    s.add_argument("--vline", type=float, help="vertical dashed line at this X (Bohr)")
    s.add_argument("--ylabel")
    common(s)

    s = sub.add_parser("plane", help="plane map (main function 4): plane.txt or a wavefunction")
    s.add_argument("input")
    s.add_argument("--func", type=int, default=1)
    s.add_argument("--atoms")
    s.add_argument("--axis", choices=("xy", "xz", "yz"))
    s.add_argument("--at", type=float, default=0.0)
    s.add_argument("--points")
    s.add_argument("--n", default="200,200", help="grid points (default 200,200 as the original)")
    s.add_argument("--orbital", type=int)
    s.add_argument("--kind", default="fill+contour", help="'+'-joined: fill, contour, gradient, vector")
    s.add_argument("--levels", help="contour values: 'general' (default), 'elf', or a comma list")
    s.add_argument("--vmin", type=float)
    s.add_argument("--vmax", type=float)
    s.add_argument("--cmap", default="dislin_rain", help="colour map (default: the original's DISLIN rainbow)")
    s.add_argument("--unit", choices=("bohr", "angstrom"), default="bohr")
    s.add_argument("--molecule", help="file with the atoms to mark (for plane.txt input)")
    s.add_argument("--cps", help="CPs.txt to overlay")
    s.add_argument("--paths", help="paths.txt to overlay")
    s.add_argument("--labels", action="store_true", help="label atoms also on a pure colour-filled map")
    s.add_argument("--no-labels", action="store_true", help="no atom labels")
    common(s)

    s = sub.add_parser("scatter", help="scatter map: two columns of a table (e.g. output.txt of weak --scatter)")
    s.add_argument("input")
    s.add_argument("--xcol", type=int, default=4)
    s.add_argument("--ycol", type=int, default=5)
    s.add_argument("--xlabel", default="Function 1 value")
    s.add_argument("--ylabel", default="Function 2 value")
    s.add_argument("--x-range", type=lambda t: _floats(t, 2))
    s.add_argument("--y-range", type=lambda t: _floats(t, 2))
    s.add_argument("--ratio", choices=("4:3", "1:1"), default="4:3")
    s.add_argument("--marker-size", type=float, default=1.0)
    common(s)

    s = sub.add_parser("matrix", help="colour map of a matrix in a whitespace table")
    s.add_argument("input")
    s.add_argument("--xlabel", default="")
    s.add_argument("--ylabel", default="")
    s.add_argument("--label", default="")
    s.add_argument("--cmap", default="dislin_rain", help="colour map (default: the original's DISLIN rainbow)")
    s.add_argument("--vmin", type=float)
    s.add_argument("--vmax", type=float)
    common(s)

    s = sub.add_parser("cube", help="isosurface of a cube file (orbital phases in green/blue)")
    s.add_argument("input")
    s.add_argument("--iso", type=float, default=0.05, help="isovalue (default 0.05)")
    s.add_argument("--one-sign", action="store_true", help="only the +iso surface")
    s.add_argument("--style", choices=("solid", "mesh", "points"), default="solid")
    s.add_argument("--mo", type=int, default=1, help="orbital of a multi-orbital cube (1-based)")
    s.add_argument("--color-by", help="second cube on the same grid to colour the isosurface (e.g. sign(l2)rho)")
    s.add_argument("--range", type=lambda t: _floats(t, 2), help="colour range of --color-by")
    s.add_argument("--cmap", default="bgr", help="colour map of --color-by (default bgr, as the original's NCI scripts)")
    s.add_argument("--colorbar")
    s.add_argument("--no-molecule", action="store_true")
    common(s, True)

    s = sub.add_parser("mol", help="ball-and-stick structure of any file the core reads")
    s.add_argument("input")
    common(s, True)

    s = sub.add_parser("topo", help="critical points and paths (main function 2)")
    s.add_argument("input")
    s.add_argument("--func", type=int, default=1)
    s.add_argument("--orbital", type=int)
    s.add_argument("--cps", help="CPs.txt instead of searching")
    s.add_argument("--paths", help="paths.txt instead of generating")
    s.add_argument("--ring-paths", action="store_true", help="also (3,+1)->(3,+3) paths")
    s.add_argument("--molecule-too", action="store_true", help="draw atoms and bonds even with paths")
    common(s, True)

    s = sub.add_parser("surface", help="molecular surface with mapped function (main function 12)")
    s.add_argument("input")
    s.add_argument("--surface", default="1:0.001", help="1:ISO, 2:FUNC:ISO, 5:LIST, 6:LIST, 10:CUBE:ISO")
    s.add_argument("--mapped", type=int, default=1, help="mapped function as in main function 12 (0 = none)")
    s.add_argument("--spacing", type=float)
    s.add_argument("--range", type=lambda t: _floats(t, 2), help="colour range (a.u.)")
    s.add_argument("--cmap", default="bwr")
    s.add_argument("--colorbar")
    s.add_argument("--no-molecule", action="store_true")
    s.add_argument("--no-extrema", action="store_true")
    common(s, True)

    s = sub.add_parser("basin", help="basins of a function (main function 17)")
    s.add_argument("input")
    s.add_argument("--func", type=int, default=1)
    s.add_argument("--orbital", type=int)
    s.add_argument("--grid-mode", type=int, default=1, help="1-4 quality as in main function 17")
    s.add_argument("--basins", help="basins to draw (default all)")
    s.add_argument("--min-value", type=float, help="only where the function >= this (0.001: as ishowbasinmethod=2)")
    s.add_argument("--smooth", type=int, default=15)
    s.add_argument("--no-molecule", action="store_true")
    common(s, True)
    sub.choices["basin"].set_defaults(opacity=0.6)

    s = sub.add_parser("scene", help="reproduce a picture from a scene file")
    s.add_argument("scene")
    s.add_argument("-o", "--out", help="output (default: the one recorded)")
    s.add_argument("--show", action="store_true")
    return p


# ---------------------------------------------------------------------------------------------------- run


def _output(view: str, obj, out: str | None, show: bool, camera: dict | None, cam_args: dict | None) -> tuple[dict, str | None]:
    if view in VIEWS_2D:
        fig, params = obj
        if out:
            from .plot2d import save

            save(fig, out)
        return params, out
    s = obj
    if camera:
        s.set_camera(camera)
        s.camera_state = cam_args or {"restored": True}
    elif cam_args is not None:
        s.set_view(**cam_args)
    if show:
        s.show()
    if out:
        ext = Path(out).suffix.lower()
        if ext == ".png":
            s.render_png(out)
        else:
            s.export(out)
    return s.params(), out


def _join_negative_values(argv: list[str]) -> list[str]:
    """`--x-range -0.05,0.02` -> `--x-range=-0.05,0.02`: argparse before Python 3.14 takes a value that starts
    with '-' for an option and stops."""
    out: list[str] = []
    i = 0
    while i < len(argv):
        tok = argv[i]
        nxt = argv[i + 1] if i + 1 < len(argv) else ""
        if tok.startswith("--") and "=" not in tok and len(nxt) > 1 and nxt[0] == "-" and (nxt[1].isdigit() or nxt[1] == "."):
            out.append(f"{tok}={nxt}")
            i += 2
            continue
        out.append(tok)
        i += 1
    return out


def run(argv=None) -> int:
    parser = build_parser()
    a = parser.parse_args(_join_negative_values(list(sys.argv[1:] if argv is None else argv)))
    if a.view == "scene":
        return replay(a)
    if not a.out and not getattr(a, "show", False):
        parser.error("give -o/--out (or --show for 3D views)")
    started = time.time()
    inputs: list[dict] = []
    obj = VIEW_FUNCS[a.view](a, inputs)
    cam_args = _camera_args(a) if a.view in VIEWS_3D else None
    params, out = _output(a.view, obj, a.out, getattr(a, "show", False), None, cam_args)
    if out and not a.no_scene:
        write_scene(out, a, inputs, params)
    print(f"{a.view}: wrote {out} ({time.time() - started:.2f} s)" if out else f"{a.view}: done")
    return 0


def _camera_args(a) -> dict:
    ang = a.angles or []
    cam = {"parallel": bool(a.parallel)}
    if len(ang) >= 1:
        cam["azimuth"] = ang[0]
    if len(ang) >= 2:
        cam["elevation"] = ang[1]
    if len(ang) >= 3:
        cam["zoom"] = ang[2]
    return cam


def write_scene(out: str, a, inputs: list[dict], params: dict) -> str:
    args = {k: v for k, v in vars(a).items() if k not in ("show",)}
    scene = {"schema_version": SCENE_SCHEMA, "generator": "openmtf.viz", "view": a.view, "output": str(Path(out).resolve()),
             "argv": args, "inputs": inputs, "params": params}
    path = str(out) + ".scene.json"
    Path(path).write_text(json.dumps(scene, indent=1, default=_json_default))
    return path


def _json_default(o):
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, (np.integer, np.floating, np.bool_)):
        return o.item()
    return str(o)


def replay(a) -> int:
    scene = json.loads(Path(a.scene).read_text())
    args = argparse.Namespace(**scene["argv"])
    args.show = a.show
    for src in scene.get("inputs", []):
        p = src.get("path")
        if p and src.get("sha256") and Path(p).is_file():
            now = D.file_source(p, src.get("kind", "")).get("sha256")
            if now != src["sha256"]:
                print(f"warning: {p} changed since the scene was written (SHA-256 differs); drawing the current file",
                      file=sys.stderr)
        elif p and not Path(p).is_file() and src.get("sha256"):
            print(f"warning: input {p} of the scene is missing", file=sys.stderr)
    out = a.out or scene["output"]
    inputs: list[dict] = []
    obj = VIEW_FUNCS[args.view](args, inputs)
    camera = None
    cam_args = None
    if args.view in VIEWS_3D:
        camera = scene["params"].get("camera_vtk")
        cam_args = scene["params"].get("camera")
    params, out = _output(args.view, obj, out, a.show, camera, cam_args)
    print(f"scene {a.scene}: wrote {out}")
    return 0

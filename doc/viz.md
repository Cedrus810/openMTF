# Plots and 3D views (`openmtf.viz`)

[中文](viz.zh-CN.md)

`openmtf.viz` draws the results of openMTF: curve and plane maps, scatter and matrix maps with Matplotlib, and
molecules, isosurfaces, critical points and paths, molecular surfaces and basins with VTK. It replaces the DISLIN
graphics of Multiwfn. It is pure Python next to the compiled module; Matplotlib (2D) and VTK (3D) are optional and
only needed for the views that use them.

```sh
pip install matplotlib vtk          # into the environment that runs openMTF's Python module
PYTHONPATH=build/python python3 -m openmtf.viz --help
```

Without a display, 3D pictures are rendered off screen (VTK picks EGL or OSMesa; no Xvfb needed with VTK ≥ 9.4
wheels). `--show` opens an interactive window and needs a display.

## Command line

```
python3 -m openmtf.viz line    line.txt | <wfn> --func N --atoms a,b   [--unit angstrom] [--log-y] [--y-range lo,hi] -o line.png
python3 -m openmtf.viz plane   plane.txt | <wfn> --func N (--atoms a,b,c | --axis xy --at V) [--n 200,200]
                               [--kind fill+contour] [--levels general|elf|v1,v2,...] [--vmin V --vmax V]
                               [--molecule <wfn>] [--cps CPs.txt --paths paths.txt] -o plane.png
python3 -m openmtf.viz scatter output.txt [--xcol 4 --ycol 5] [--x-range lo,hi --y-range lo,hi] -o scatter.png
python3 -m openmtf.viz matrix  table.txt [--cmap NAME --vmin V --vmax V] -o matrix.png
python3 -m openmtf.viz cube    a.cub [--iso 0.05] [--one-sign] [--style solid|mesh|points] [--mo k]
                               [--color-by b.cub --range lo,hi --cmap bgr --colorbar TITLE] -o iso.png
python3 -m openmtf.viz mol     <file> [--labels] -o mol.png
python3 -m openmtf.viz topo    <wfn> [--func N] [--ring-paths] [--cps CPs.txt --paths paths.txt] -o topo.png
python3 -m openmtf.viz surface <wfn> [--surface 1:0.001] [--mapped 1] [--range lo,hi] [--labels] -o esp.png
python3 -m openmtf.viz basin   <wfn | cube> [--func N] [--grid-mode 1-4] [--min-value 0.001] [--basins 1,2] -o basins.png
python3 -m openmtf.viz scene   <output>.scene.json [-o other.png] [--show]
```

- The extension of `-o` selects the format: 2D views write `.png`, `.svg`, `.pdf`, ...; 3D views write `.png`
  (picture) or `.gltf`, `.glb`, `.obj`, `.vtm`, `.vtp` (geometry for other viewers).
- 3D views take `--size W,H` (default 2000,2000 as the original), `--angles XVU,YVU[,zoom]` (default 150,30 as the
  original), `--parallel`, `--opacity`, `--labels`, `--show`.
- `--nthreads` is passed to the core library for the views that compute (line/plane from a wavefunction, topo,
  surface, basin).
- `plane --kind` joins `fill` (colour-filled map), `contour` (contour lines; positive solid, negative dashed),
  `gradient` (gradient lines) and `vector` (vector field) with `+`.
- `topo` without `--cps/--paths` searches nuclei, pairs, triangles and pyramids and generates the (3,−1)→(3,−3)
  paths; `--ring-paths` adds (3,+1)→(3,+3) paths.
- NCI picture as the original's `RDGfill.vmd`: `openmtf weak <wfn> --option 1 --cubes`, then
  `cube func2.cub --iso 0.5 --color-by func1.cub --range -0.035,0.02 --colorbar "sign(lambda2)rho (a.u.)"`.

### Scene files

Every run writes `<output>.scene.json` (`--no-scene` to skip): the view, all arguments, path and SHA-256 of every
input file, the display parameters actually used (ranges, contour values, colour maps, counts of drawn objects, the
CPs and atoms shown) and, for 3D, the camera. `scene <file>` draws the same picture again from it; if an input file
changed since, a warning names it and the current file is drawn.

## Python

```python
import openmtf
from openmtf import viz

w = openmtf.load("H2O.fch")
mol = viz.Molecule.from_wavefunction(w)

curve = viz.Curve.from_line_result(w.line(1, atoms=[1, 2], npts=300), mol, atoms=[1, 2])
fig, params = viz.plot_line(curve, unit="angstrom")
viz.save(fig, "line.png")

field = viz.PlaneField.from_plane_result(w.plane(9, atoms=[1, 2, 3], n=[200, 200]))
fig, params = viz.plot_plane(field, kind="fill+contour", levels="elf", molecule=mol)

vol = viz.Volume.from_grid_result(w.grid(4, {"quality": "medium"}, orbital=5), mol)
scene = viz.Scene(size_px=(1000, 1000)).add_molecule(mol, labels=True).add_isosurface(vol, 0.05)
scene.render_png("mo5.png")
scene.export("mo5.gltf")
scene.show()                                   # interactive, needs a display
```

Data objects (`openmtf.viz.data`): `Molecule`, `Curve`, `PlaneField`, `Scatter`, `Matrix`, `Volume`, `Mesh`,
`Topology`, `Basins`. Each has readers for the files openMTF writes (`read_line_txt`, `read_plane_txt`,
`Volume.read_cube`, `Topology.read_files`, ...) and constructors from the Python results (`from_line_result`,
`from_plane_result`, `from_grid_result`, `Mesh.from_surface`, `Topology.from_topology`, `Basins.from_basins`) and keep
a `source` record (file and SHA-256, or the producing call). Lengths are in Bohr, values in a.u.

`Scene` layers: `add_molecule`, `add_atom_labels`, `add_cell`, `add_isosurface`, `add_colored_isosurface`,
`add_plane`, `add_mesh`, `add_points`, `add_topology`, `add_basins`; camera `set_view(azimuth, elevation, zoom)`,
`camera()`/`set_camera()`; output `render_png`, `export`, `show`; `params()` lists everything drawn.

## Defaults taken from the original

| Item | Value | Source |
|---|---|---|
| Atom spheres | vdW radius / 4; colours of `loadsetting` (H white, C (0.85,0.85,0.55), N (0.5,0.5,1), O (1,0.2,0.2), ...) | `plot.f90:206`, `fileIO.f90:9725` |
| Bonds | distance < 1.15 × (sum of covalent radii); tube radius 0.2 Bohr, colour (0.1,1,0.1) | `plot.f90:240`, `define.f90:417,465` |
| Isosurface colours | same sign (0.3,0.75,0.3), opposite sign (0.3,0.45,0.9) | `define.f90:445` |
| CPs | (3,−3) purple r 0.15, (3,−1) orange, (3,+1) yellow, (3,+3) green r 0.1 Bohr; 2D: (3,−1) blue | `define.f90:419-420` |
| Paths | tubes r 0.03 Bohr, colour by type (bond paths (0.9,0.7,0)) | `plot.f90`, `topology.f90:2044` |
| After generating paths | atoms and bonds hidden, atom labels kept | `topology.f90:1570` |
| Surface extrema | minima blue, maxima red, r 0.15 Bohr | `plot.f90:466-485` |
| View | XVU = 150°, YVU = 30°: viewer along (sin XVU cos YVU, cos XVU cos YVU, sin YVU) | `define.f90:466` |
| Curve map | red, width 5, grey dashed Y = 0, red marks at the two atoms; 1600×1000 | `plot.f90:812` |
| Contour lines | ±1e-3, ±2/4/8×10^k×1e-3 (k = 0…9); ELF/LOL 0–1 step 0.05; positive solid, negative dashed, black | `0123dim.f90:3266`, `define.f90:432` |
| Colour-filled map | DISLIN `RAIN` table (`dislin_rain`, sampled from a map the original saved); no atom labels | `plot.f90:2064`, `0123dim.f90:625` |
| Atom/CP marks on planes | within 0.5 Bohr of the plane | `define.f90:416` |

Differences from the original, by design:

- Curve maps use the true distance (i−1)·step of each point. The original writes and draws i·step (1-based) but marks
  the atoms at their true distance, so its curve is one step to the right of its atom marks (`0123dim.f90:168,247`).
  `line.txt` from the original or `openmtf line` is read accordingly.
- `plane.txt` columns 4–5 are i·d (1-based) while the original's map is drawn at (i−1)·d (`0123dim.f90:1776`,
  `plot.f90:1198`); the reader uses the map coordinates, so pictures agree with the original's.
- Gradient lines and vector fields come from central differences of the sampled plane values (the original
  integrates the analytic gradient); near nuclei lines can differ. Display only.
- Additions without a counterpart in the original's GUI: molecular surfaces coloured by the mapped function
  (blue-white-red), isosurfaces coloured by a second grid (NCI, colours as the original's VMD scripts), basin
  surfaces (smoothed, display only), geometry export, scene files.
- Not drawn: the axis box and grid of the original's 3D pictures.

Not yet available: spectra, DOS, transition heat maps and response vectors (P5 is postponed), band structures, STM
maps and level diagrams.

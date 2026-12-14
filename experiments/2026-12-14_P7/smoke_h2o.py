#!/usr/bin/env python3
"""P7 smoke: every view once on H2O. Usage: smoke_h2o.py <examples dir> <out dir>"""
import json
import sys
import time
from pathlib import Path

import numpy as np
import openmtf
from openmtf import viz

ex, out = Path(sys.argv[1]), Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
w = openmtf.load(str(ex / "H2O.fch"))
mol = viz.Molecule.from_wavefunction(w)
mol.source = viz.file_source(ex / "H2O.fch", "wavefunction")
log = {}


def done(name, params, t):
    log[name] = params
    print(f"{name}: ok {time.time() - t:.2f} s", flush=True)


t = time.time()
c = viz.Curve.from_line_result(w.line(1, atoms=[1, 2], npts=200), mol, atoms=[1, 2])
fig, p = viz.plot_line(c, unit="angstrom", y_range=(0, 2))
viz.save(fig, out / "line.png"); viz.save(fig, out / "line.svg")
done("line", p, t)
t = time.time()
fig, p = viz.plot_line(c, log_y=True)
viz.save(fig, out / "line_log.pdf")
done("line_log", p, t)

f = viz.PlaneField.from_plane_result(w.plane(1, atoms=[1, 2, 3], n=[120, 120]))
for kind in ("fill", "contour", "fill+contour", "contour+gradient", "contour+vector"):
    t = time.time()
    fig, p = viz.plot_plane(f, kind=kind, molecule=mol, vmax=0.5 if "fill" in kind else None)
    viz.save(fig, out / f"plane_{kind.replace('+', '_')}.png")
    done(f"plane_{kind}", p, t)

t = time.time()
tp = openmtf.Topology(w)
tp.select_function(1, 0, 1)
tp.search_nuclei(); tp.search_pairs(); tp.generate_paths(1)
topo = viz.Topology.from_topology(tp)
fig, p = viz.plot_plane(f, kind="contour", molecule=mol, topology=topo)
viz.save(fig, out / "plane_topology.png")
done("plane_topology", p, t)

t = time.time()
r = w.weak(1)
f1, f2 = np.asarray(r["f1"]).ravel(), np.asarray(r["f2"]).ravel()
m = f2 < 2.0
sc = viz.Scatter(f1[m], f2[m], "sign(lambda2)rho (a.u.)", "Reduced density gradient")
fig, p = viz.plot_scatter(sc, x_range=(-0.05, 0.05), y_range=(0, 2))
viz.save(fig, out / "scatter.png")
done("scatter", p, t)

t = time.time()
bo = np.asarray(w.bond_order(1)["total"])
fig, p = viz.plot_matrix(viz.Matrix(bo, x_label="Atom", y_label="Atom", label="Mayer bond order"))
viz.save(fig, out / "matrix.png")
done("matrix", p, t)

# 3D
t = time.time()
spec = {"origin": [-6, -6, -6], "spacing": 0.2, "n": [61, 61, 61]}
vol = viz.Volume.from_grid_result(w.grid(4, spec, orbital=5), mol)
s = viz.Scene(size_px=(1000, 1000)).add_molecule(mol, labels=True).add_isosurface(vol, 0.05)
s.render_png(out / "iso_mo5.png"); s.export(out / "iso_mo5.gltf"); s.export(out / "iso_mo5.vtm")
done("iso_mo5", s.params(), t)

t = time.time()
s = viz.Scene(size_px=(1000, 1000)).add_atom_labels(mol).add_topology(topo, labels=True)
s.render_png(out / "topo3d.png")
done("topo3d", s.params(), t)

t = time.time()
su = openmtf.Surface(w)
su.set_surface(1, 0.001)
su.set_mapped(1)
su.analyze(True)
mesh = viz.Mesh.from_surface(su, "ESP")
s = viz.Scene(size_px=(1000, 1000)).add_molecule(mol).add_mesh(mesh, vmin=-0.06, vmax=0.06, colorbar="ESP (a.u.)")
s.render_png(out / "surface_esp.png")
done("surface_esp", s.params(), t)

t = time.time()
b = openmtf.Basins(w)
g = openmtf.BasinGridSetup()
g.mode = 1
b.generate(1, g, 0)
bas = viz.Basins.from_basins(b)
s = viz.Scene(size_px=(1000, 1000)).add_molecule(mol).add_basins(bas, opacity=0.5, min_value=0.001)
s.render_png(out / "basins.png")
done("basins", s.params(), t)

json.dump(log, open(out / "params.json", "w"), indent=1, default=str)

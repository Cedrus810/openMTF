"""Frozen high-precision grid field shared by both sides (P4 M5, B): openMTF computes function FUNC on the basin grid
of FILE (default low-quality grid, same as the menu-17 case) and writes a cube whose header and values carry 17
significant digits; Multiwfn's readcube reads cube data in free format, so both programs read identical bits.
usage: make_frozen_cube.py FILE FUNC OUT.cub"""
import sys
import openmtf

w = openmtf.load(sys.argv[1])
b = openmtf.Basins(w)
b.generate(int(sys.argv[2]))
v = b.grid_values
o = b.grid_origin
g = b.grid_vectors
nx, ny, nz = v.shape
with open(sys.argv[3], "w") as f:
    f.write(" Frozen field written by openMTF (17 significant digits)\n")
    f.write(f" function {sys.argv[2]} of {sys.argv[1]}\n")
    f.write(f"{w.natoms:5d} {o[0]:.17e} {o[1]:.17e} {o[2]:.17e}\n")
    for n, a in zip((nx, ny, nz), g):
        f.write(f"{n:5d} {a[0]:.17e} {a[1]:.17e} {a[2]:.17e}\n")
    for z, q, x in zip(w.Z, w.nuclear_charges, w.coords_bohr):
        f.write(f"{z:5d} {q:.17e} {x[0]:.17e} {x[1]:.17e} {x[2]:.17e}\n")
    for i in range(nx):
        for j in range(ny):
            row = v[i, j, :]
            for s in range(0, nz, 6):
                f.write(" ".join(f"{x:.17e}" for x in row[s:s + 6]) + "\n")

"""Grid files in formats openMTF reads in M6 (.dx, .grd), converted from a cube file the original wrote (step-1 case
x35_H2O_fch/new.cub), plus copies of the original's .vti and CHGCAR (x36/x37). usage: python3 make_grid_inputs.py OUT"""
import os
import shutil
import sys

OUT = os.path.abspath(sys.argv[1])
C = os.path.join(OUT, "cases")
D = os.path.join(OUT, "inputs")
os.makedirs(D, exist_ok=True)
B2A = 0.529177210903
lines = open(os.path.join(C, "x35_H2O_fch", "new.cub")).read().split("\n")
nat, ox, oy, oz = int(lines[2].split()[0]), *map(float, lines[2].split()[1:4])
ax = [lines[3 + r].split() for r in range(3)]
n = [int(a[0]) for a in ax]
vec = [[float(x) for x in a[1:4]] for a in ax]
vals = [float(x) for l in lines[6 + nat:] for x in l.split()]  # cube order: z fastest
assert len(vals) == n[0] * n[1] * n[2]
# OpenDX (z fastest, Angstrom)
with open(os.path.join(D, "H2O.dx"), "w") as f:
    f.write(f"object 1 class gridpositions counts {n[0]} {n[1]} {n[2]}\n")
    f.write(f"origin {ox * B2A:.10f} {oy * B2A:.10f} {oz * B2A:.10f}\n")
    for v in vec:
        f.write(f"delta {v[0] * B2A:.10f} {v[1] * B2A:.10f} {v[2] * B2A:.10f}\n")
    f.write(f"object 2 class gridconnections counts {n[0]} {n[1]} {n[2]}\n")
    f.write(f"object 3 class array type double rank 0 items {len(vals)} data follows\n")
    for i in range(0, len(vals), 3):
        f.write(" ".join(f"{x:.6e}" for x in vals[i:i + 3]) + "\n")
# Dmol3 .grd (x fastest, one value per line); counts are spacings; origin index ixback = round(ox/dx)
nx, ny, nz = n
idx = lambda i, j, k: (i * ny + j) * nz + k
with open(os.path.join(D, "H2O.grd"), "w") as f:
    f.write("H2O density converted from a cube file\n(1p,e12.5)\n")
    f.write(f"{(nx - 1) * vec[0][0] * B2A:.6f} {(ny - 1) * vec[1][1] * B2A:.6f} {(nz - 1) * vec[2][2] * B2A:.6f} 90.0 90.0 90.0\n")
    f.write(f"{nx - 1} {ny - 1} {nz - 1}\n")
    ib, jb, kb = round(ox / vec[0][0]), round(oy / vec[1][1]), round(oz / vec[2][2])
    f.write(f"1 {ib} {ib + nx - 1} {jb} {jb + ny - 1} {kb} {kb + nz - 1}\n")
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                f.write(f"{vals[idx(i, j, k)]:.5e}\n")
shutil.copy(os.path.join(C, "x36_H2O_fch", "new.vti"), os.path.join(D, "H2O.vti"))
for s in ("H2O_fch", "graphene_fch"):
    os.makedirs(os.path.join(D, s), exist_ok=True)
    shutil.copy(os.path.join(C, "x37_" + s, "CHGCAR"), os.path.join(D, s, "CHGCAR"))
print("written to", D)

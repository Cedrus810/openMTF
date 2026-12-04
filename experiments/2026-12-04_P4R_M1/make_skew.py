"""Small artificial cube files with skewed axes and signed values (P4 plan: "小型人工斜轴和带符号 cube").

skew.cub / skew2.cub: identical grid (nx,ny,nz = 9,8,7), gridv1 = (0.31,0,0), gridv2 = (0.12,0.33,0) (skewed in XY),
gridv3 = (0,0,0.37) (along Z, perpendicular to the other two, so menu 13 -> 18 along Z is allowed). Values are smooth
signed functions written in the cube format of Multiwfn outcube (6(1PE14.5E3) per record, z fastest).
"""
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
NX, NY, NZ = 9, 8, 7
ORG = (-1.3, -1.1, -1.2)
V = ((0.31, 0.0, 0.0), (0.12, 0.33, 0.0), (0.0, 0.0, 0.37))
ATOMS = [(8, 8.0, (0.0, 0.0, 0.1)), (1, 1.0, (1.43, 0.0, -0.9)), (1, 1.0, (-1.43, 0.2, -0.9))]


def e14(x):
    """Fortran 1PE14.5E3"""
    if x == 0:
        return "   0.00000E+000"
    s = f"{x:.5E}"
    mant, exp = s.split("E")
    return f"{mant}E{int(exp):+04d}".rjust(14)


def write(path, f):
    with open(path, "w") as out:
        out.write(" Artificial skewed cube for openMTF P4-R\n")
        out.write(f" Totally {NX * NY * NZ:12d} grid points\n")
        out.write(f"{len(ATOMS):5d}{ORG[0]:12.6f}{ORG[1]:12.6f}{ORG[2]:12.6f}\n")
        for n, v in zip((NX, NY, NZ), V):
            out.write(f"{n:5d}{v[0]:12.6f}{v[1]:12.6f}{v[2]:12.6f}\n")
        for z, q, (x, y, zz) in ATOMS:
            out.write(f"{z:5d}{q:12.6f}{x:12.6f}{y:12.6f}{zz:12.6f}\n")
        for i in range(NX):
            for j in range(NY):
                vals = []
                for k in range(NZ):
                    x = ORG[0] + V[0][0] * i + V[1][0] * j + V[2][0] * k
                    y = ORG[1] + V[0][1] * i + V[1][1] * j + V[2][1] * k
                    z = ORG[2] + V[0][2] * i + V[1][2] * j + V[2][2] * k
                    vals.append(f(x, y, z))
                for s in range(0, NZ, 6):
                    out.write("".join(e14(v) for v in vals[s:s + 6]) + "\n")


write(os.path.join(HERE, "gen", "skew.cub"), lambda x, y, z: math.exp(-(x * x + y * y + z * z)) - 0.35 * math.sin(1.7 * x + 0.4 * y) * z)
write(os.path.join(HERE, "gen", "skew2.cub"), lambda x, y, z: 0.6 * math.cos(x - 0.5 * z) + 0.2 * y - 0.1)

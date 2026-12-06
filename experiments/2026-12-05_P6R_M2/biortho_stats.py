"""biortho.fch: per orbital pair k, sign s_k = sign(<C_ref,a k | C_ours,a k>); report whether the beta sign agrees,
the residual max|s C_ours - C_ref| over alpha and beta, and the gap of the singular value (orbital energy field,
energies = 0 cases) to its nearest neighbour. usage: biortho_stats.py CASE_DIR"""
import re
import sys

import numpy as np


def read_fch(p):
    L = open(p).read().split("\n")
    d, i = {}, 0
    while i < len(L):
        m = re.match(r"(.{40})   ([IR])   N=\s*(\d+)", L[i])
        if m:
            n, vals = int(m.group(3)), []
            i += 1
            while len(vals) < n:
                vals += L[i].split()
                i += 1
            d[m.group(1).strip()] = np.array([float(x) for x in vals])
            continue
        m = re.match(r"(.{40})   I\s+(-?\d+)\s*$", L[i])
        if m:
            d[m.group(1).strip()] = int(m.group(2))
        i += 1
    return d


c = sys.argv[1]
r, g = read_fch(c + "/biortho.fch"), read_fch(c + "/cpp/biortho.fch")
nb = r["Number of basis functions"]
Ar, Ag = r["Alpha MO coefficients"].reshape(nb, nb), g["Alpha MO coefficients"].reshape(nb, nb)
Br, Bg = r["Beta MO coefficients"].reshape(nb, nb), g["Beta MO coefficients"].reshape(nb, nb)
er = r["Alpha Orbital Energies"]
worst = []
for k in range(nb):
    sa = np.sign(Ar[k] @ Ag[k]) or 1.0
    sb = np.sign(Br[k] @ Bg[k]) or 1.0
    res = max(np.abs(sa * Ag[k] - Ar[k]).max(), np.abs(sb * Bg[k] - Br[k]).max())
    gap = min([abs(er[k] - er[j]) for j in range(nb) if j != k] or [1])
    worst.append((res, k + 1, sa == sb, gap, er[k]))
worst.sort(reverse=True)
print(c.split("/")[-1], "sign pairs agree:", all(w[2] for w in worst), " max residual after sign:", f"{worst[0][0]:.2e}")
for w in worst[:6]:
    print(f"   orb {w[1]:4d} residual {w[0]:.2e}  same sign a/b {w[2]}  energy/singular {w[4]: .8f}  nearest gap {w[3]:.2e}")

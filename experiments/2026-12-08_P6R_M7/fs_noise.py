"""100 -> 4a: for each differing line of integrate.txt / neg_rhodiff.txt, |d(rhodiff)| relative to rho of the two
wavefunctions at that point. usage: fs_noise.py CASE_DIR WFN1 WFN2"""
import sys

import numpy as np

sys.path.insert(0, "/home/kasuga/scratch/openMTF_build/python")
import openmtf  # noqa: E402

d, f1, f2 = sys.argv[1:4]
w1, w2 = openmtf.load(f1), openmtf.load(f2)
worst = 0.0
for fn in ("integrate.txt", "neg_rhodiff.txt"):
    a = open(f"{d}/{fn}").read().split("\n")
    b = open(f"{d}/cpp/{fn}").read().split("\n")
    pts, dd = [], []
    for x, y in zip(a, b):
        if x != y:
            u, v = x.split(), y.split()
            pts.append([float(t) for t in u[1:4]])
            dd.append((float(u[5]), float(v[5]), float(u[4]), float(v[4])))
    if not pts:
        continue
    p = np.array(pts)
    r1, r2 = np.asarray(w1.func(1, p)), np.asarray(w2.func(1, p))
    rel = np.array([abs(x[0] - x[1]) for x in dd]) / np.maximum(r1, r2)
    worst = max(worst, rel.max())
    print(fn, len(pts), "lines; |d rhodiff| / max(rho1, rho2): max", f"{rel.max():.2e}", "median", f"{np.median(rel):.2e}",
          "; rho range", f"{np.maximum(r1, r2).min():.2e}..{np.maximum(r1, r2).max():.2e}")
print("worst", f"{worst:.2e}")

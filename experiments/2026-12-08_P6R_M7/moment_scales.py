"""Sum of absolute terms of the 200 -> 11 first/second moments: S1_k = sum |x_k t|, S2_kl = sum |x_k x_l t| with
t = f * w_grid * w_becke on the Becke grid (75/434/10), x relative to the centre (Bohr).
usage: moment_scales.py FILE FUNC [cx,cy,cz Angstrom] [abs]"""
import sys

import numpy as np

sys.path.insert(0, "/home/kasuga/scratch/openMTF_build/python")
import openmtf  # noqa: E402

f, func = sys.argv[1], int(sys.argv[2])
cen = np.array([float(x) for x in sys.argv[3].split(",")]) / 0.529177210903 if len(sys.argv) > 3 else np.zeros(3)
w = openmtf.load(f)
g = openmtf.becke_grid(w)
p = np.asarray(g["points"])
t = np.asarray(w.func(func, p, esp_code="old") if func == 12 else w.func(func, p)) * np.asarray(g["w_grid"]) * np.asarray(g["w_becke"])
x = p - cen
s1 = np.abs(x * t[:, None]).sum(0)
s2 = np.abs(x[:, :, None] * x[:, None, :] * t[:, None, None]).sum(0)
print("S1", " ".join(f"{v:.4e}" for v in s1))
print("S2", " ".join(f"{v:.4e}" for v in s2.ravel()))

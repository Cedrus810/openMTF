"""Dump openMTF real-space values (full precision) for the occupied-orbital-only change: density (deriv 2) and the
functions that go through the orbital kernel, on random points around each molecule.
usage: dump.py OUT.npz   (PYTHONPATH = build/python)"""
import sys
import time
import numpy as np
import openmtf

EX = "/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples/"
FILES = ["H2O.fch", "benzene.fch", "ethanol_triplet.fch", "C6H5Br.mwfn", "sulfur_cc-pVTZ.fch", "Au_def2TZVP.fch",
         "CH3Cl_631+Gxx.fch", "HNO2_FOD.molden.input", "O2.fch", "ferrocene.mwfn"]
FUNCS = [1, 2, 3, 6, 7, 8, 9, 10, 11, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25]
out, t = {}, {}
for f in FILES:
    w = openmtf.load(EX + f)
    xyz = np.asarray(w.coords_bohr)
    rng = np.random.RandomState(1)
    pts = xyz.min(0) - 2 + rng.rand(400, 3) * (xyz.max(0) - xyz.min(0) + 4)
    d = w.density(pts, deriv=2)
    for k in ("rho", "rho_alpha", "rho_beta", "grad", "hess"):
        out[f"{f}|dens|{k}"] = np.asarray(d[k])
    for fn in FUNCS:
        try:
            out[f"{f}|func|{fn}"] = np.asarray(w.func(fn, pts))
        except Exception as e:  # functions that need extra parameters or do not apply
            out[f"{f}|func|{fn}|err"] = np.array([str(e)])
    big = xyz.min(0) - 2 + rng.rand(20000, 3) * (xyz.max(0) - xyz.min(0) + 4)
    t0 = time.perf_counter()
    w.density(big, deriv=2)
    t[f] = time.perf_counter() - t0
    occ = np.asarray(w.occ)
    print(f"{f:24s} nmo {w.nmo:4d} occupied {int((occ != 0).sum()):4d}  density(20000 pts, deriv 2) {t[f]:.3f} s")
np.savez(sys.argv[1], **out)

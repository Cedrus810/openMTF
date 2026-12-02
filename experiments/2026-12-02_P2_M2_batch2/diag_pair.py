import sys, csv, tomllib, numpy as np
sys.path.insert(0, "/home/kasuga/scratch/openMTF_build/python")
import openmtf
R = "/home/kasuga/scratch/openMTF_p0/"
worst = 0
for r in csv.DictReader(open(sys.argv[1])):
    if r["func"] != "17": continue
    c = tomllib.load(open(R + "refdata/cases/p2r_pts/" + r["file"] + ".toml", "rb"))
    pts = [list(map(float, l.split())) for l in c["files"]["pts.txt"].split("\n")[1:] if l.strip()]
    w = openmtf.load(R + c["wavefunction"])
    idx = list(range(w.nmo)) if hasattr(w, "nmo") else None
    P = np.array([[0.0, 0.0, 0.0], pts[int(r["point"]) - 1]])
    O = np.array(w.orbitals(P, list(range(1, len(w.occ) + 1))))  # 1-based?
    occ = np.array(w.occ); spin = np.array(w.spin)
    o = np.where(spin == 0, occ / 2, occ)
    sel = (spin == 0) | (spin == 1)                                  # alpha orbitals (pairfunctype 1)
    a1 = np.sum(np.where(spin == 0, occ / 2, np.where(spin == 1, occ, 0)) * O[0] ** 2)
    scale = (np.sum(np.sqrt(o[sel]) * np.abs(O[0][sel] * O[1][sel]))) ** 2 / a1
    d = float(r["abs_diff"]); worst = max(worst, d / (1e-14 * scale))
    print(r["file"][:28].ljust(28), r["point"].rjust(3), "diff %.2e  scale %.2e  diff/scale %.1e" % (d, scale, d / scale))
print("max diff/(1e-14*scale) =", worst)

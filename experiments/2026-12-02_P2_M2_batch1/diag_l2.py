import sys, csv, tomllib, numpy as np
sys.path.insert(0, "/home/kasuga/scratch/openMTF_build/python")
import openmtf
R = "/home/kasuga/scratch/openMTF_p0/"
for r in csv.DictReader(open("p2_t1/failures.csv")):
    if r["func"] != "15": continue
    c = tomllib.load(open(R + "refdata/cases/p2r_pts/" + r["file"] + ".toml", "rb"))
    pts = [list(map(float, l.split())) for l in c["files"]["pts.txt"].split("\n")[1:] if l.strip()]
    w = openmtf.load(R + c["wavefunction"])
    p = np.array([pts[int(r["point"]) - 1]])
    d = w.density(p, deriv=2)
    H = np.array(d["hess"]).reshape(3, 3)
    ev = np.linalg.eigvalsh(H)
    print(r["file"][:30].ljust(30), "pt", r["point"], "rho %.3e" % d["rho"][0], "eig", " ".join("%.3e" % x for x in ev),
          "lam2/max %.1e" % (abs(ev[1]) / abs(ev).max()))

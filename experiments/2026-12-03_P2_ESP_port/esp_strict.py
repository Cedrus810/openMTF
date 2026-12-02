import json, re, subprocess, sys, tomllib, glob, os
from decimal import Decimal
from concurrent.futures import ThreadPoolExecutor
R = "/home/kasuga/scratch/openMTF_p0/"; CLI = "/home/kasuga/scratch/openMTF_build/apps/openmtf/openmtf"
def unit(t):
    m, e = t.upper().split("E"); return 10.0 ** (int(e) - len(m.split(".")[1]))
def one(path):
    c = tomllib.load(open(path, "rb")); f = c["name"].split("/", 1)[1]
    if json.load(open(R + f"refdata/runs/{c['name']}/nt1/meta.json"))["status"] != "ok": return []
    d = f"work_esp2/{f}"; os.makedirs(d, exist_ok=True)
    pts = [l for l in c["files"]["pts.txt"].split("\n")[1:] if l.strip()]
    open(f"{d}/p.txt", "w").write("\n".join(pts) + "\n")
    ours = json.loads(subprocess.run([CLI, "func", R + c["wavefunction"], "--func", "12", "--points-file", f"{d}/p.txt", "--json"], capture_output=True, text=True).stdout)["values"]
    nuc = json.loads(subprocess.run([CLI, "func", R + c["wavefunction"], "--func", "8", "--points-file", f"{d}/p.txt", "--json"], capture_output=True, text=True).stdout)["values"]
    ref = [l.split()[3] for l in open(R + f"refdata/runs/p2r_pts/{f}/nt1/pt_f12.txt").read().split("\n")[1:] if l.strip()]
    return [(f, k + 1, ref[k], ours[k], abs(ours[k] - float(ref[k])) / unit(ref[k]), abs(ours[k] - float(ref[k])) / abs(nuc[k])) for k in range(len(pts))]
rows = [r for rs in ThreadPoolExecutor(16).map(one, sorted(glob.glob(R + "refdata/cases/p2r_pts/*.toml"))) for r in rs]
bad = [r for r in rows if r[4] > 1]
print(f"values {len(rows)}; within 1 printed unit {len(rows)-len(bad)}; beyond {len(bad)}")
print("max |diff|/|nucESP| over all: %.2e" % max(r[5] for r in rows))
for r in sorted(bad, key=lambda r: -r[4])[:8]: print("  %-30s pt%-3d ref %s ours %.10e  %.1f units  |d|/|nuc| %.1e" % (r[0][:30], r[1], r[2], r[3], r[4], r[5]))

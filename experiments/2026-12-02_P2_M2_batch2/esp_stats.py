import json, collections, tomllib, subprocess, re, glob, os
from concurrent.futures import ThreadPoolExecutor
R = "/home/kasuga/scratch/openMTF_p0/"
CLI = "/home/kasuga/scratch/openMTF_build/apps/openmtf/openmtf"
FNUM = re.compile(r"^([-+]?(?:\d+\.\d*|\.\d+))(?:[EeDd]([-+]?\d+)|([-+]\d{3}))$")
def val(s):
    m = FNUM.match(s.strip()); return float(m.group(1)) * 10.0 ** int(m.group(2) or m.group(3))
def one(path):
    c = tomllib.load(open(path, "rb")); f = c["name"].split("/", 1)[1]
    if json.load(open(R + f"refdata/runs/{c['name']}/nt1/meta.json"))["status"] != "ok": return []
    d = f"work_esp/{f}"; os.makedirs(d, exist_ok=True)
    pts = [l for l in c["files"]["pts.txt"].split("\n")[1:] if l.strip()]
    open(f"{d}/p.txt", "w").write("\n".join(pts) + "\n")
    ours = json.loads(subprocess.run([CLI, "func", R + c["wavefunction"], "--func", "12", "--points-file", f"{d}/p.txt", "--json"], capture_output=True, text=True).stdout)["values"]
    nuc = json.loads(subprocess.run([CLI, "func", R + c["wavefunction"], "--func", "8", "--points-file", f"{d}/p.txt", "--json"], capture_output=True, text=True).stdout)["values"]
    lib = [l.split()[3] for l in open(R + f"refdata/runs/p2r_pts/{f}/nt1/pt_f12.txt").read().split("\n")[1:] if l.strip()]
    v = json.load(open(R + f"refdata/runs/points/{f}/nt1/values.json"))
    sc = collections.defaultdict(list)
    for lab, raw in v["scalar"]: sc[lab].append(raw)
    p0 = sc.get("Total ESP", [])
    out = []
    for k in range(len(pts)):
        if nuc[k] == 1000.0: continue  # point on a nucleus
        out.append((f, k + 1, abs(ours[k] - val(lib[k])) / abs(nuc[k]), abs(ours[k] - val(p0[k])) / abs(nuc[k]) if k < len(p0) else None))
    return out
rows = [r for rs in ThreadPoolExecutor(16).map(one, sorted(glob.glob(R + "refdata/cases/p2r_pts/*.toml"))) for r in rs]
lib = sorted(rows, key=lambda r: -r[2]); p0 = sorted([r for r in rows if r[3] is not None], key=lambda r: -r[3])
print("points:", len(rows))
print("max |openMTF - LIBRETA(menu5)| / |nucESP| = %.2e  at %s pt%d" % (lib[0][2], lib[0][0], lib[0][1]))
print("  quantiles: 50%% %.1e  99%% %.1e" % (lib[len(lib)//2][2], lib[len(lib)//100][2]))
print("max |openMTF - eleesp1(menu1, P0)| / |nucESP| = %.2e  at %s pt%d" % (p0[0][3], p0[0][0], p0[0][1]))
print("  quantiles: 50%% %.1e  99%% %.1e" % (p0[len(p0)//2][3], p0[len(p0)//100][3]))

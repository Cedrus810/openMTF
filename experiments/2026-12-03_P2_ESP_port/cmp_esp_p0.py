import json, math, subprocess, sys, tomllib, re, collections
R = "/home/kasuga/scratch/openMTF_p0/"
CLI = "/home/kasuga/scratch/openMTF_build/apps/openmtf/openmtf"
sys.path.insert(0, "/home/ruigengji/openMTF/tools/parity")
FNUM = re.compile(r"^([-+]?(?:\d+\.\d*|\.\d+))(?:[EeDd]([-+]?\d+)|([-+]\d{3}))$")
def pr(s):
    m = FNUM.match(s.strip()); mant, e = m.group(1), int(m.group(2) or m.group(3))
    return float(mant) * 10.0 ** e, 10.0 ** (e - len(mant.split(".")[1]))
files = sys.argv[1:]
tot = fail = 0; worst = 0
for f in files:
    c = tomllib.load(open(R + f"refdata/cases/p2r_pts/{f}.toml", "rb"))
    v = json.load(open(R + f"refdata/runs/points/{f}/nt1/values.json"))
    sc = collections.defaultdict(list)
    for lab, raw in v["scalar"]: sc[lab].append(raw)
    ref = sc["Total ESP"]
    pts = [l for l in c["files"]["pts.txt"].split("\n")[1:] if l.strip()]
    open("tmp_pts.txt", "w").write("\n".join(pts) + "\n")
    ours = json.loads(subprocess.run([CLI, "func", R + c["wavefunction"], "--func", "12", "--esp-code", "old", "--points-file", "tmp_pts.txt", "--json"], capture_output=True, text=True).stdout)["values"]
    # P0 points stdin repeats points per orbital; first npts entries correspond to the point list
    for k, o in enumerate(ours):
        rv, u = pr(ref[k]); d = abs(o - rv); tot += 1
        if d > u: fail += 1
        worst = max(worst, d / u)
print(f"P0 menu-1 Total ESP vs openMTF: {tot} values, {fail} beyond 1 printed unit, worst diff/unit {worst:.3f}")

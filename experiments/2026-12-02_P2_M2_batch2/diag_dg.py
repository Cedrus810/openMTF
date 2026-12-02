import csv, json, math, subprocess, tomllib, sys
R = "/home/kasuga/scratch/openMTF_p0/"
CLI = "/home/kasuga/scratch/openMTF_build/apps/openmtf/openmtf"
sto = {}
for l in open("/home/ruigengji/openMTF/data/atmrad_sto_fit.txt"):
    if l.startswith("#"): continue
    z, k, c, e = l.split(); sto.setdefault(int(z), []).append((float(c), float(e)))
cut = {int(l.split()[0]): float(l.split()[1]) for l in open("/home/ruigengji/openMTF/data/element_atmrhocut.txt") if not l.startswith("#")}
worst = 0
for r in csv.DictReader(open(sys.argv[1])):
    fn = int(r["func"]); c = tomllib.load(open(R + "refdata/cases/p2r_pts/" + r["file"] + ".toml", "rb"))
    p = [float(x) for x in c["files"]["pts.txt"].split("\n")[int(r["point"])].split()]
    wf = R + c["wavefunction"]
    if fn == 23:
        g = json.loads(subprocess.run([CLI, "func", wf, "--func", "2", "--xyz", *map(repr, p), "--json"], capture_output=True, text=True).stdout)["values"][0]
        scale = float(r["openmtf"]) + g
    else:
        info = json.loads(subprocess.run([CLI, "info", wf, "--json"], capture_output=True, text=True).stdout)
        scale = 0
        for a in info["atoms"]:
            d = [p[i] - a["xyz"][i] for i in range(3)]; rr = math.sqrt(sum(x * x for x in d))
            if rr * rr >= cut[a["Z"]] ** 2 or rr == 0: continue
            gr = sum(cc * ee * math.exp(-rr * ee) for cc, ee in sto[a["Z"]])
            scale += gr
    ratio = float(r["abs_diff"]) / (1e-14 * scale); worst = max(worst, ratio)
    print(r["file"][:30].ljust(30), fn, r["point"].rjust(3), "diff %.2e  sum|atomic grad| %.3e  diff/(1e-14*scale) %.4f" % (float(r["abs_diff"]), scale, ratio))
print("max ratio", worst)

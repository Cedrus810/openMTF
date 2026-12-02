import sys, csv, json, math, subprocess, tomllib
R = "/home/kasuga/scratch/openMTF_p0/"
CLI = "/home/kasuga/scratch/openMTF_build/apps/openmtf/openmtf"
worst = {}
for r in csv.DictReader(open("p2_t1/failures.csv")):
    c = tomllib.load(open(R + "refdata/cases/p2r_pts/" + r["file"] + ".toml", "rb"))
    k = int(r["point"]) - 1
    p = [float(x) for x in c["files"]["pts.txt"].split("\n")[1 + k].split()]
    fn = int(r["func"])
    orb = c["orbitals"][0] if fn == 4 else c["orbitals"][-1]
    out = json.loads(subprocess.run([CLI, "point", R + c["wavefunction"], "--xyz", *map(repr, p), "--deriv", "2",
                                     "--orbitals", str(orb), "--json"], capture_output=True, text=True).stdout)
    rho = out["rho"][0]; g = out["grad"][0]; gs = max(rho, max(abs(x) for x in g))
    gn = math.sqrt(sum(x * x for x in g))
    phi = out["orbitals"][str(orb)][0]; sc = out["orbital_abs_scale"][str(orb)][0]
    bound = {2: 1e-14 * gs, 13: 0.161620459673995 * 1e-14 * gs / rho ** (4 / 3), 24: 1e-14 * gs / rho ** 1.1,
             5: 1e-14 * rho, 4: 1e-14 * sc, 44: 2 * abs(phi) * 1e-14 * sc + (1e-14 * sc) ** 2}[fn]
    d = float(r["abs_diff"])
    worst[fn] = max(worst.get(fn, 0), d / bound)
    print(r["file"][:28].ljust(28), fn, k + 1, "diff %.2e bound %.2e ratio %.3f" % (d, bound, d / bound))
print("max ratio per func:", {k: round(v, 4) for k, v in sorted(worst.items())})

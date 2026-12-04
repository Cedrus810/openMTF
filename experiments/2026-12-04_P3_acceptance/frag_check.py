"""Grid-method fragment charge/population: CLI JSON, CLI screen report and Python vs the original's printed lines."""
import json, os, re, subprocess, sys
BUILD = "/home/kasuga/scratch/openMTF_build"
sys.path.insert(0, BUILD + "/python")
import openmtf
CLI = BUILD + "/apps/openmtf/openmtf"
EX = "/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples"
WFN = EX + "/acetic_acid.wfn"
w = openmtf.load(WFN)
env = dict(os.environ, OMP_NUM_THREADS="1")
cases = [(f"frag_m{m}", m, "3-5", [3, 4, 5]) for m in (1, 2, 10, 11, 15, 16, -16, 20)] + [("frag_vdd1", 2, "1", [1])]
nfail = 0
for d, m, fs, fl in cases:
    ref = open(f"{d}/ref.out").read()
    rq = float(re.search(r"Fragment charge:\s+(\S+)", ref).group(1))
    rp = float(re.search(r"Fragment population:\s+(\S+)", ref).group(1))
    extra = ["--atmrad", EX + "/atmrad"] if m == 15 else []
    js = json.loads(subprocess.run([CLI, "charge", WFN, "--method", str(m), "--frag1", fs, "--json"] + extra,
                                   check=True, capture_output=True, text=True, env=env).stdout)
    txt = subprocess.run([CLI, "charge", WFN, "--method", str(m), "--frag1", fs] + extra,
                         check=True, capture_output=True, text=True, env=env).stdout
    tq = float(re.search(r"Fragment charge:\s+(\S+)", txt).group(1))
    tp = float(re.search(r"Fragment population:\s+(\S+)", txt).group(1))
    kw = {"atmrad_dir": EX + "/atmrad"} if m == 15 else {}
    py = w.charges(m, fragment=fl, **kw)
    vals = {"cli_json": (js["fragment_charge"], js["fragment_population"]), "cli_text": (tq, tp),
            "python": (py["fragment_charge"], py["fragment_population"])}
    tol = 1e-8 * (1 + 1e-6)
    bad = [k for k, (q, p) in vals.items() if abs(q - rq) > tol or abs(p - rp) > tol]
    nfail += bool(bad)
    print(f"{'PASS' if not bad else 'FAIL'} method {m:3d} frag {fs:4s} ref {rq:.8f} {rp:.8f}  "
          f"python {py['fragment_charge']:.8f} {py['fragment_population']:.8f}" + (f"  bad={bad}" if bad else ""))
print(f"{len(cases)} cases, {nfail} failed")

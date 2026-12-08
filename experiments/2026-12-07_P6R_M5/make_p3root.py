"""P6-R M5: menu 7 (5-9), 8 (1-3 on the HOMO), 9 (1-6, 11) of periodic wavefunctions (overlap matrix summed over the
image cells), laid out as a mini refroot for tools/parity/p3_m1_parity.py (same stdin as tools/mwfn_ref/gen_p3r.py,
values extracted with the p3m1 rules of tools/mwfn_ref/rules.toml):
  python3 make_p3root.py OUT
  python3 -I tools/parity/p3_m1_parity.py --cli CLI --refroot OUT/p3root/refdata/runs/p3r_m1 --out OUT/p3root_cmp.csv
(examples/graphene.fch is in the P3-R set itself: refdata/runs/p3r_m1/graphene.fch.)"""
import json
import os
import subprocess
import sys
import tomllib

sys.path.insert(0, "/home/ruigengji/openMTF/tools/mwfn_ref")
import mwfnref  # noqa: E402

OUT = os.path.abspath(sys.argv[1])
EX = "/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux"
SET = "/home/ruigengji/openMTF/refdata/settings.ini"
ROOT = os.path.join(OUT, "p3root", "refdata")
rules = tomllib.load(open("/home/ruigengji/openMTF/tools/mwfn_ref/rules.toml", "rb"))["p3m1"]
CASES = {"H2O_1d.fch": (OUT + "/inputs/H2O_1d.fch", 3, 5), "graphene.mwfn": (OUT + "/inputs/graphene.mwfn", 2, 6)}
for stem, (wf, natoms, homo) in CASES.items():
    s = "7\n5\n1\nn\n0\n6\n\nn\n7\nn\n8\nn\n9\nn\n0\n8\n"
    for method in (1, 2, 3):
        s += f"{method}\n{homo}\n0\n"
    s += "-10\n9\n1\nn\n3\nn\n4\nn\n2\n1,2\n0\n5\n1,2\n0,0\n6\n1,2\n"
    if natoms >= 4:
        s += "11\n" + ",".join(str(i) for i in range(1, min(natoms, 6) + 1)) + "\nq\n"
    s += "0\nq\n"
    os.makedirs(os.path.join(ROOT, "cases", "p3r_m1"), exist_ok=True)
    open(os.path.join(ROOT, "cases", "p3r_m1", stem + ".toml"), "w").write(
        f'name = "p3r_m1/{stem}"\nwavefunction = "{wf}"\nstdin = {json.dumps(s)}\nnthreads = [1]\nrules = "p3m1"\n'
        f"nbasis = 0\nnatoms = {natoms}\nhomo = {homo}\n")
    run = os.path.join(ROOT, "runs", "p3r_m1", stem, "nt1")
    os.makedirs(run, exist_ok=True)
    p = subprocess.run(f"ulimit -s unlimited; ulimit -v 16000000; env -u DISPLAY OMP_NUM_THREADS=1 /lib64/ld-linux-x86-64.so.2 "
                       f"{EX}/Multiwfn {wf} -nt 1 -set {SET}", shell=True, cwd=run, input=s, capture_output=True, text=True,
                       executable="/bin/bash")
    text = p.stdout + p.stderr
    open(os.path.join(run, "stdout.txt"), "w").write(text)
    json.dump(mwfnref.extract(text, rules), open(os.path.join(run, "values.json"), "w"))
    json.dump({"case": f"p3r_m1/{stem}", "returncode": p.returncode, "status": "ok" if p.returncode == 0 else f"exit{p.returncode}"},
              open(os.path.join(run, "meta.json"), "w"))
    print(stem, "rc", p.returncode)

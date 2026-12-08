"""P6-R M5: real-space functions at points of periodic wavefunctions (main function 5 -> 100, all functions except
12 = ESP, which the original refuses for periodic systems), laid out as a mini refroot for tools/parity/p2_parity.py:
  python3 make_points_root.py OUT          # writes OUT/p2root/refdata/{cases,runs}/p2r_pts/... and runs the original
  python3 -I tools/parity/p2_parity.py --cli CLI --refroot OUT/p2root --out OUT/p2root_cmp --jobs 16"""
import json
import os
import subprocess
import sys

OUT = os.path.abspath(sys.argv[1])
EX = "/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux"
SET = "/home/ruigengji/openMTF/refdata/settings.ini"
ROOT = os.path.join(OUT, "p2root")
FUNCS = [1, 2, 3, 4, 44, 5, 6, 7, 8, 9, 10, 11, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25]
CASES = {
    "graphene.fch": (EX + "/examples/graphene.fch", [6, 7],
                     ["0.13 -1.5603208200 0.17", "0.13 1.1403208200 0.17", "0 0 0", "0 0 5.3503208200", "-7.3503208200 0 0",
                      "2.33883 0 0", "-0.300702 0.525864 -1.0"]),
    "benzene_box.wfn": (OUT + "/inputs/benzene_box.wfn", [20, 21],
                        ["0.5 0.4 0.3", "13.9 -0.5 1.0", "0 0 0", "7.1 7.6 6.1", "-3.0 2.0 -6.2"]),
    "H2O_1d.fch": (OUT + "/inputs/H2O_1d.fch", [5, 6], ["0.1 0.2 0.3", "5.8 1.4 -1.1", "-6.0 -1.0 -0.5", "3.0 0.5 0.25"]),
}
for name, (wf, orbs, pts) in CASES.items():
    stdin = ""
    for f in FUNCS:
        stdin += f"5\n{f}\n"
        if f == 4:
            stdin += f"{orbs[0]}\n"
        if f == 44:
            stdin += f"{orbs[1]}\n"
        if f == 20:
            stdin += "0.85\n"
        if f == 21:
            stdin += "2\n"
        stdin += f"100\npts.txt\npt_f{f}.txt\n"
    stdin += "q\nq\nq\n"
    ptxt = f"{len(pts)}\n" + "\n".join(pts) + "\n"
    toml = (f'name = "p2r_pts/{name}"\nwavefunction = "{wf}"\nstdin = {json.dumps(stdin)}\nnthreads = [1]\n'
            f"funcs = {FUNCS}\norbitals = {orbs}\nedr_d = 0.85\n[files]\n\"pts.txt\" = {json.dumps(ptxt)}\n")
    os.makedirs(os.path.join(ROOT, "refdata", "cases", "p2r_pts"), exist_ok=True)
    open(os.path.join(ROOT, "refdata", "cases", "p2r_pts", name + ".toml"), "w").write(toml)
    run = os.path.join(ROOT, "refdata", "runs", "p2r_pts", name, "nt1")
    os.makedirs(run, exist_ok=True)
    open(os.path.join(run, "pts.txt"), "w").write(ptxt)
    p = subprocess.run(f"ulimit -s unlimited; ulimit -v 16000000; env -u DISPLAY OMP_NUM_THREADS=1 /lib64/ld-linux-x86-64.so.2 "
                       f"{EX}/Multiwfn {wf} -nt 1 -set {SET}", shell=True, cwd=run, input=stdin, capture_output=True, text=True,
                       executable="/bin/bash")
    open(os.path.join(run, "stdout.txt"), "w").write(p.stdout + p.stderr)
    ok = p.returncode == 0 and all(os.path.exists(os.path.join(run, f"pt_f{f}.txt")) for f in FUNCS)
    json.dump({"case": f"p2r_pts/{name}", "returncode": p.returncode, "status": "ok" if ok else f"exit{p.returncode}"},
              open(os.path.join(run, "meta.json"), "w"))
    print(name, "rc", p.returncode, "ok" if ok else "MISSING OUTPUT")

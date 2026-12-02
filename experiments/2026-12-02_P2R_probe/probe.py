#!/usr/bin/env python3
"""P2-R probe: time 4 kinds of original-Multiwfn cases on 1-2 files (local disk). Smoke only."""
import datetime as dt, json, os, subprocess, sys, time, tomllib
from pathlib import Path

P0 = Path("/home/kasuga/scratch/openMTF_p0")
BIN = P0 / "Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux"
EX = BIN / "examples"
WORK = Path(sys.argv[1]); WORK.mkdir(parents=True, exist_ok=True)
NT = int(sys.argv[2]) if len(sys.argv) > 2 else 4
FUNCS = [1,2,3,4,44,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25]

def ts(): return dt.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
def log(m): print(f"[{ts()}] {m}", flush=True)

def run(tag, wfn, stdin, cwd):
    cwd.mkdir(parents=True, exist_ok=True)
    env = {k: v for k, v in os.environ.items() if k != "DISPLAY"}
    env.update(OMP_STACKSIZE="200M", OMP_NUM_THREADS=str(NT))
    cmd = ["/lib64/ld-linux-x86-64.so.2", str(BIN / "Multiwfn"), str(wfn), "-nt", str(NT), "-set", str(P0 / "refdata/settings.ini")]
    t0 = time.time()
    p = subprocess.run(cmd, input=stdin, text=True, capture_output=True, cwd=cwd, env=env, timeout=1800)
    dtm = time.time() - t0
    (cwd / "stdout.txt").write_text(p.stdout + "\n--- STDERR ---\n" + p.stderr)
    log(f"{tag}: rc={p.returncode} {dtm:.1f}s")
    return dtm

def main():
    T0 = time.time(); log(f"START nt={NT} work={WORK}")
    res = {}
    for f in ["acetic_acid.wfn", "benzene.fch"]:
        case = tomllib.load(open(P0 / f"refdata/cases/points/{f}.toml", "rb"))
        pts = case["points_bohr"]; homo = case["orbitals"][0]
        d = WORK / f
        d.mkdir(parents=True, exist_ok=True)
        (d / "pts.txt").write_text(f"{len(pts)}\n" + "".join(f"{x:.10f} {y:.10f} {z:.10f}\n" for x, y, z in pts))
        s = ""
        for fn in FUNCS:
            extra = {4: f"{homo}\n", 44: f"{homo}\n", 20: "0.85\n", 21: "2\n"}.get(fn, "")
            s += f"5\n{fn}\n{extra}100\n{d/'pts.txt'}\n{d/f'pt_f{fn}.txt'}\n"
        res[f] = {"points": run(f"{f} points x{len(FUNCS)} funcs", EX / f, s + "q\nq\nq\n", d / "points")}
        res[f]["integrate_rho"] = run(f"{f} integrate f1", EX / f, "100\n4\n1\n0\nq\nq\n", d / "integ")
        res[f]["intpt"] = run(f"{f} intpt", EX / f, "1000\n93\ny\n0\nq\nq\n", d / "intpt")
        res[f]["cube_low_rho"] = run(f"{f} cube low f1", EX / f, "5\n1\n1\n2\n0\nq\nq\n", d / "cube")
    json.dump(res, open(WORK / "timing.json", "w"), indent=1)
    log(f"END total {time.time()-T0:.1f}s")

main()

"""CLI --nthreads for P3 commands: default vs --nthreads 1 vs --nthreads 4.

For one representative case per code path with a parallel entry (becke_grid, evaluate, orbital_values), the screen
output and the written file must be byte-identical for all three runs; CPU/wall of the --nthreads 4 run shows that
the parallel regions are entered (single-threaded runs stay near 1.0).
"""
import filecmp
import os
import resource
import subprocess
import time

CLI = "/home/kasuga/scratch/openMTF_build/apps/openmtf/openmtf"
EX = "/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples"
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "threads_out")
os.makedirs(OUT, exist_ok=True)
B, H = EX + "/benzene.fch", EX + "/H2O.fch"
AR = ["--atmrad", EX + "/atmrad"]

# (label, args, output flag or None)
cases = [
    ("charge 1 Hirshfeld (grid_charges)", ["charge", B, "--method", "1"], "--chg"),
    ("charge 2 VDD", ["charge", B, "--method", "2"], "--chg"),
    ("charge 10 Becke+ADC", ["charge", B, "--method", "10"], "--chg"),
    ("charge 11 ADCH", ["charge", B, "--method", "11"], "--chg"),
    ("charge 15 Hirshfeld-I", ["charge", B, "--method", "15"] + AR, "--chg"),
    ("charge 20 MBIS", ["charge", B, "--method", "20"], "--chg"),
    ("charge 21 cMBIS", ["charge", B, "--method", "21"], "--chg"),
    ("charge 22 EMBIS", ["charge", H, "--method", "22"], "--chg"),
    ("charge 23 AEMBIS", ["charge", H, "--method", "23"], "--chg"),
    ("charge 13 MK", ["charge", B, "--method", "13"], "--chg"),
    ("charge 18 RESP", ["charge", B, "--method", "18"], "--chg"),
    ("orbcomp 8 Hirshfeld", ["orbcomp", B, "--method", "8", "--orbitals", "21"], None),
    ("orbcomp 10 Hirshfeld-I", ["orbcomp", B, "--method", "10", "--orbitals", "21"] + AR, None),
    ("orbcomp 100 LOBA", ["orbcomp", B, "--method", "100", "--loba-threshold", "50"], None),
    ("bondorder 7 FBO", ["bondorder", B, "--method", "7"], "--out"),
    ("bondorder 8 LBO", ["bondorder", B, "--method", "8"], "--out"),
    ("bondorder 10 IBSI", ["bondorder", B, "--method", "10"], None),
    ("aom", ["aom", B], "--out"),
]


def run(args, flag, tag, nthreads):
    out_file = os.path.join(OUT, f"{tag}.file") if flag else None
    cmd = [CLI] + args + ([flag, out_file] if flag else []) + (["--nthreads", str(nthreads)] if nthreads else [])
    r0 = resource.getrusage(resource.RUSAGE_CHILDREN)
    t0 = time.time()
    p = subprocess.run(cmd, check=True, capture_output=True, text=True, env=dict(os.environ, OMP_NUM_THREADS="1"))
    wall = time.time() - t0
    r1 = resource.getrusage(resource.RUSAGE_CHILDREN)
    cpu = (r1.ru_utime - r0.ru_utime) + (r1.ru_stime - r0.ru_stime)
    with open(os.path.join(OUT, f"{tag}.stdout"), "w") as f:
        f.write(p.stdout)
    return p.stdout, out_file, wall, cpu


nfail = 0
for i, (label, args, flag) in enumerate(cases):
    res = {}
    for nt in (None, 1, 4):
        res[nt] = run(args, flag, f"case{i:02d}_nt{nt or 'default'}", nt)
    same = all(res[nt][0] == res[None][0] for nt in (1, 4))
    if flag:
        same = same and all(filecmp.cmp(res[nt][1], res[None][1], shallow=False) for nt in (1, 4))
    nfail += not same
    w1, c1 = res[1][2], res[1][3]
    w4, c4 = res[4][2], res[4][3]
    print(f"{'PASS' if same else 'FAIL'}  {label:28s} identical={same}  nt1: {w1:6.1f}s cpu/wall {c1 / w1:4.2f}"
          f"   nt4: {w4:6.1f}s cpu/wall {c4 / w4:4.2f}")
print(f"{len(cases)} cases, {nfail} not identical")

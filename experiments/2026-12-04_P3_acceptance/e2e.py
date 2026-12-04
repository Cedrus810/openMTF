"""P3 acceptance item 3: CLI and Python end-to-end on one fch (benzene.fch) and one wfn (acetic_acid.wfn).

For each case: the CLI writes the .chg / bndmat.txt file, Python returns the same text; both must be identical, and
every number must agree with the file written by the original Multiwfn within 1 unit of its last printed digit.
Both the CLI and Python run with their default thread count (--nthreads / nthreads = 1), OMP_NUM_THREADS=1.
"""
import os
import re
import subprocess
import sys
import time

BUILD = "/home/kasuga/scratch/openMTF_build"
sys.path.insert(0, BUILD + "/python")
import openmtf  # noqa: E402

CLI = BUILD + "/apps/openmtf/openmtf"
EX = "/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples"
ATMRAD = EX + "/atmrad"
P = "/home/ruigengji/openMTF/experiments"
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "e2e_out")
os.makedirs(OUT, exist_ok=True)

NUM = re.compile(r"^[-+]?\d+\.\d+$")


def cmp_text(ref, got):
    """number of values compared, list of failures (1 unit of the last printed digit of the reference)"""
    rt, gt = ref.split(), got.split()
    if len(rt) != len(gt):
        return 0, [f"token count {len(rt)} vs {len(gt)}"]
    n, bad = 0, []
    for a, b in zip(rt, gt):
        if NUM.match(a) and NUM.match(b):
            n += 1
            tol = 10.0 ** -len(a.split(".")[1]) * (1 + 1e-6)
            if abs(float(a) - float(b)) > tol:
                bad.append(f"{a} vs {b}")
        elif a != b:
            bad.append(f"text {a!r} vs {b!r}")
    return n, bad


def cli(args, out_flag, out_path):
    t0 = time.time()
    subprocess.run([CLI] + args + [out_flag, out_path], check=True, capture_output=True, text=True,
                   env=dict(os.environ, OMP_NUM_THREADS="1"))
    with open(out_path) as f:
        return f.read(), time.time() - t0


fch = openmtf.load(EX + "/benzene.fch")
wfn = openmtf.load(EX + "/acetic_acid.wfn")
FCH, WFN = EX + "/benzene.fch", EX + "/acetic_acid.wfn"

# (label, file, cli args, python callable, reference file)
cases = []
for m in (5, 1, 10, 11, 15, 16, 20, 22):
    extra = ["--atmrad", ATMRAD] if m == 15 else []
    kw = {"atmrad_dir": ATMRAD} if m == 15 else {}
    cases.append((f"benzene.fch charge {m}", ["charge", FCH, "--method", str(m)] + extra, "--chg",
                  (lambda m=m, kw=kw: fch.charges(m, **kw)["chg_file"]), f"{P}/2026-12-04_P3_M2_chg/benzene_m{m}/benzene.chg"))
for m, d in ((13, "benzene_mk"), (12, "benzene_chelpg")):
    cases.append((f"benzene.fch charge {m}", ["charge", FCH, "--method", str(m)], "--chg",
                  (lambda m=m: fch.esp_fit(m)["chg_file"]), f"{P}/2026-12-04_P3_M3_espfit/{d}/benzene.chg"))
cases.append(("benzene.fch bondorder 7 (bndmat.txt)", ["bondorder", FCH, "--method", "7"], "--out",
              lambda: fch.bond_order(7)["matrix_file"], f"{P}/2026-12-04_P3_M2_bondorder/mat_benzene_7/bndmat.txt"))

for m in (1, 10, 11, 16):
    cases.append((f"acetic_acid.wfn charge {m}", ["charge", WFN, "--method", str(m)], "--chg",
                  (lambda m=m: wfn.charges(m)["chg_file"]), f"{HERE}/ref_acetic_m{m}/acetic_acid.chg"))
E = f"{P}/2026-12-04_P3_M4_empirical"
cases += [
    ("acetic_acid.wfn charge 17 (EEM set 2)", ["charge", WFN, "--method", "17"], "--chg",
     lambda: wfn.charges(17)["chg_file"], f"{E}/acetic_acid_eem2/acetic_acid.chg"),
    ("acetic_acid.wfn charge 24 (QEq)", ["charge", WFN, "--method", "24"], "--chg",
     lambda: wfn.charges(24)["chg_file"], f"{E}/acetic_acid_qeq1/acetic_acid.chg"),
    ("acetic_acid.wfn charge 24 (EQEq)", ["charge", WFN, "--method", "24", "--eqeq"], "--chg",
     lambda: wfn.charges(24, eqeq=True)["chg_file"], f"{E}/acetic_acid_eqeq/acetic_acid.chg"),
    ("acetic_acid.wfn charge 19 (Gasteiger)", ["charge", WFN, "--method", "19"], "--chg",
     lambda: wfn.charges(19)["chg_file"], f"{E}/acetic_acid_gas/acetic_acid.chg"),
    ("acetic_acid.wfn charge 18 (RESP)", ["charge", WFN, "--method", "18"], "--chg",
     lambda: wfn.resp()["chg_file"], f"{P}/2026-12-04_P3_M3_resp/acetic_acid_resp/acetic_acid.chg"),
    ("acetic_acid.wfn bondorder 7 (bndmat.txt)", ["bondorder", WFN, "--method", "7"], "--out",
     lambda: wfn.bond_order(7)["matrix_file"], f"{HERE}/ref_acetic_fbo/bndmat.txt"),
]

nfail = 0
for i, (label, args, flag, py, ref_path) in enumerate(cases):
    out_path = os.path.join(OUT, f"case{i:02d}.txt")
    cli_text, dt = cli(args, flag, out_path)
    py_text = py()
    with open(ref_path) as f:
        ref = f.read()
    same = cli_text == py_text
    n, bad = cmp_text(ref, cli_text)
    ok = same and not bad and n > 0
    nfail += not ok
    print(f"{'PASS' if ok else 'FAIL'}  {label:42s} values={n:4d} fail={len(bad)} cli==python={same} cli={dt:.1f}s"
          + (f"  {bad[:3]}" if bad else ""))
print(f"{len(cases)} cases, {nfail} failed")

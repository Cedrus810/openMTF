"""Run openMTF `gridproc` for every P4-R M1 case (cases/<name>/cpp/) and compare with the original's files and screen.

Files: same name in the case directory (output.txt, out.cub, grid.xyz, intcurve.txt, locintcurve.txt,
pleavgcurve.txt); tokens compared one by one, numbers within 1 unit of the last printed digit of the reference
(refdata/tolerances.toml rule), other tokens identical. Screen: every non-blank line of the openMTF report must have
a line in ref.out with the same text skeleton (numbers replaced) and numbers within 1 unit. Expected errors: the
openMTF run must fail and the original output must contain the error message.
"""
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CLI = "/home/kasuga/scratch/openMTF_build/apps/openmtf/openmtf"
G = os.path.join(HERE, "gen")
RHO, LAP, SK, SK2 = (os.path.join(G, f) for f in ("density.cub", "laplacian.cub", "skew.cub", "skew2.cub"))
E = ["--export", "out.cub"]

C = {
    "rho_00_export": (RHO, ["--option", "0"] + E),
    "rho_01_allpoints": (RHO, ["--option", "1"]),
    "rho_02_xy": (RHO, ["--option", "2", "--value", "0.52"]),
    "rho_03_yz": (RHO, ["--option", "3", "--value", "-1.2"]),
    "rho_04_xz": (RHO, ["--option", "4", "--value", "0.7"]),
    "rho_05_avgxy": (RHO, ["--option", "5", "--range", "-1.0,1.5"]),
    "rho_06_avgyz": (RHO, ["--option", "6", "--range", "-2,2"]),
    "rho_07_avgxz": (RHO, ["--option", "7", "--range", "-1.5,1.5"]),
    "rho_08_atomplane": (RHO, ["--option", "8", "--atoms", "1,2,7"]),
    "rho_09_proj_xy": (RHO, ["--option", "9", "--points", "0,0,0,1,0,0.5,0,1,0.3", "--tol", "0"]),
    "rho_09_noproj": (RHO, ["--option", "9", "--points", "0,0,0,1,0,0.5,0,1,0.3", "--tol", "0", "--no-project"]),
    "rho_09_steep": (RHO, ["--option", "9", "--points", "0,0,0,0,1,0,0.1,0,1", "--tol", "0.2"]),
    "rho_09_steep_ab_pos": (RHO, ["--option", "9", "--points", "0,0,0,0,1,0.2,0.1,0,1", "--tol", "0"]),
    "rho_09_steep_ab_neg": (RHO, ["--option", "9", "--points", "0,0,0,0,1,-0.2,0.1,0,1", "--tol", "0"]),
    "rho_10_range": (RHO, ["--option", "10", "--range", "0.5,0.9"]),
    "rho_10_same": (RHO, ["--option", "10", "--range", "0.1,0.1"]),
    "rho_12_map": (RHO, ["--option", "12", "--value", "0.05", "--value2", "4", "--file2", LAP]),
    "rho_13_outside": (RHO, ["--option", "13", "--value", "1.3", "--value2", "100", "--atoms", "1,3-5"] + E),
    "rho_13_inside": (RHO, ["--option", "13", "--value", "-1.0", "--value2", "-5", "--atoms", "1-12"] + E),
    "rho_14_overlap": (RHO, ["--option", "14", "--value", "1.5", "--value2", "0", "--frag1", "1,2", "--frag2", "3,7"] + E),
    "rho_15_setrange": (RHO, ["--option", "15", "--range", "0.1,0.3", "--value2", "9"] + E),
    "rho_16_scale_auto": (RHO, ["--option", "16", "--range", "0,0", "--range2", "0,255"] + E),
    "rho_16_scale": (RHO, ["--option", "16", "--range", "0.01,0.5", "--range2", "-1,1"] + E),
    "rho_17_all": (RHO, ["--option", "17", "--region", "0"]),
    "rho_17_rect": (RHO, ["--option", "17", "--region", "1", "--vrange", "0.01,10"]),
    "rho_17_cyl": (RHO, ["--option", "17", "--region", "2", "--cyl", "0,0,-1.5,0,0,1.5,2.1"]),
    "rho_17_sph": (RHO, ["--option", "17", "--region", "3", "--vrange", "-1,0.2", "--sphere", "1.0,0.5,-0.1,2.5"]),
    "rho_18_z": (RHO, ["--option", "18", "--dir", "Z", "--interp", "1,0.3", "--interp", "3,-1.0"]),
    "rho_18_x_sub": (RHO, ["--option", "18", "--dir", "X", "--range", "-2,2"]),
    "rho_18_y": (RHO, ["--option", "18", "--dir", "Y", "--interp", "2,2.2"]),
    "rho_19_nowrap": (RHO, ["--option", "19", "--fractions", "0.4,-0.3,0"] + E),
    "rho_19_wrap": (RHO, ["--option", "19", "--fractions", "0.4,-0.3,0", "--wrap"] + E),
    "rho_20_dup_grid": (RHO, ["--option", "20", "--dup", "2,1,3"] + E),
    "rho_20_dup_atoms": (RHO, ["--option", "20", "--dup", "2,2,1", "--dup-atoms"] + E),
    "sk_00_export": (SK, ["--option", "0"] + E),
    "sk_01_allpoints": (SK, ["--option", "1"]),
    "sk_02_nonortho": (SK, ["--option", "2", "--value", "0"]),
    "sk_09_proj": (SK, ["--option", "9", "--points", "0,0,0,1,0,0.5,0,1,0.3", "--tol", "0"]),
    "sk_10_range": (SK, ["--option", "10", "--range", "-0.2,0.3"]),
    "sk_11_20_Y": (SK, ["--option", "11", "--calc", "20", "--var", "Y"] + E),
    "sk_11_02_file": (SK, ["--option", "11", "--calc", "2", "--file2", SK2] + E),
    "sk_11_inconsistent": (SK, ["--option", "11", "--calc", "2", "--file2", RHO]),
    "sk_12_map": (SK, ["--option", "12", "--value", "0.2", "--value2", "30", "--file2", SK2]),
    "sk_13_outside": (SK, ["--option", "13", "--value", "1.2", "--value2", "7", "--atoms", "1"] + E),
    "sk_17_all": (SK, ["--option", "17", "--region", "0"]),
    "sk_17_sph": (SK, ["--option", "17", "--region", "3", "--sphere", "0,0,0,1.0"]),
    "sk_18_z": (SK, ["--option", "18", "--dir", "Z"]),
    "sk_18_x_err": (SK, ["--option", "18", "--dir", "X"]),
    "sk_20_dup": (SK, ["--option", "20", "--dup", "1,2,2"] + E),
}
for op, v in ((1, "0.1"), (3, "0.25"), (5, "2.5"), (7, "5.2"), (9, "1.3")):
    C[f"rho_11_{op:02d}_const"] = (RHO, ["--option", "11", "--calc", str(op), "--value", v] + E)
for op in (2, 4, 6, 10, 11, 12, 19, 21, 22):
    C[f"rho_11_{op:02d}_file"] = (RHO, ["--option", "11", "--calc", str(op), "--file2", LAP] + E)
C["rho_11_18_file"] = (RHO, ["--option", "11", "--calc", "18", "--file2", LAP, "--value", "0.4"] + E)
for op in (13, 14, 15, 16, 17):
    C[f"rho_11_{op:02d}_func"] = (RHO, ["--option", "11", "--calc", str(op)] + E)
for var in "XYZ":
    C[f"rho_11_20_{var}"] = (RHO, ["--option", "11", "--calc", "20", "--var", var] + E)
ERRORS = {"sk_02_nonortho": "only available for orthogonal grid", "sk_11_inconsistent": "inconsistent",
          "sk_18_x_err": "To integrate along X axis"}

NUM = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[EeDd][-+]?\d+)?|NaN|-?Infinity")


def unit(tok):
    m = re.match(r"[-+]?\d*\.(\d+)(?:[EeDd]([-+]?\d+))?$", tok)
    if not m:
        return 1.0 if re.match(r"[-+]?\d+$", tok) else None
    u = 10.0 ** -len(m.group(1))
    if m.group(2):
        u *= 10.0 ** int(m.group(2))
    return u


def tok_equal(a, b):
    if a == b:
        return True
    if a in ("NaN",) or b in ("NaN",):
        return False
    try:
        fa, fb = float(a.replace("D", "E")), float(b.replace("D", "E"))
    except ValueError:
        return False
    u = unit(a)
    if u is None:
        return False
    return abs(fa - fb) <= u * (1 + 1e-6)


def cmp_text(ref, got):
    r, g = ref.split(), got.split()
    if len(r) != len(g):
        return 0, [f"token count {len(r)} vs {len(g)}"]
    bad = [f"{a} vs {b}" for a, b in zip(r, g) if not tok_equal(a, b)]
    return len(r), bad


def skeleton(line):
    return NUM.sub("#", line).strip()


def cmp_report(ref_out, report):
    ref_lines = {}
    for l in ref_out.splitlines():
        ref_lines.setdefault(skeleton(l), []).append(l)
    n, bad = 0, []
    for l in report.splitlines():
        if not l.strip():
            continue
        cands = ref_lines.get(skeleton(l))
        if not cands:
            bad.append(f"no line like: {l.strip()}")
            continue
        best = None
        for cl in cands:
            k, b = cmp_text(cl, l)
            if not b:
                best = (k, [])
                break
            if best is None:
                best = (k, b)
        n += best[0]
        if best[1]:
            bad.append(f"{l.strip()} :: {best[1][:3]}")
    return n, bad


def main(only=None):
    tot_files = tot_vals = nfail = 0
    for name, (main_file, args) in sorted(C.items()):
        if only and name not in only:
            continue
        d = os.path.join(HERE, "cases", name)
        cd = os.path.join(d, "cpp")
        os.makedirs(cd, exist_ok=True)
        p = subprocess.run([CLI, "gridproc", main_file] + args, cwd=cd, capture_output=True, text=True,
                           env=dict(os.environ, OMP_NUM_THREADS="1"))
        ref_out = open(os.path.join(d, "ref.out"), errors="replace").read()
        msgs = []
        if name in ERRORS:
            ok = p.returncode != 0 and ERRORS[name] in p.stderr and ERRORS[name] in ref_out
            msgs.append(f"expected error: {'ok' if ok else 'MISMATCH rc=%d %s' % (p.returncode, p.stderr.strip())}")
            nfail += not ok
            print(f"{'PASS' if ok else 'FAIL'} {name}: {msgs[0]}")
            continue
        if p.returncode != 0:
            nfail += 1
            print(f"FAIL {name}: openMTF rc={p.returncode} {p.stderr.strip()}")
            continue
        nv, bad = 0, []
        for f in sorted(os.listdir(d)):
            if f in ("in.txt", "main.txt", "ref.out", "cpp"):
                continue
            got_path = os.path.join(cd, f)
            if not os.path.exists(got_path):
                bad.append(f"{f}: missing in openMTF output")
                continue
            k, b = cmp_text(open(os.path.join(d, f)).read(), open(got_path).read())
            nv += k
            tot_files += 1
            bad += [f"{f}: {x}" for x in b[:5]] + ([f"{f}: ... {len(b)} differences"] if len(b) > 5 else [])
        for f in os.listdir(cd):
            if f not in os.listdir(d):
                bad.append(f"{f}: written by openMTF only")
        k, b = cmp_report(ref_out, p.stdout)
        nv += k
        bad += [f"screen: {x}" for x in b]
        tot_vals += nv
        nfail += bool(bad)
        print(f"{'PASS' if not bad else 'FAIL'} {name}: {nv} values" + ("" if not bad else "\n    " + "\n    ".join(bad[:8])))
    print(f"{len(only) if only else len(C)} cases, {tot_files} files, {tot_vals} values, {nfail} failed")


if __name__ == "__main__":
    main(sys.argv[1:] or None)

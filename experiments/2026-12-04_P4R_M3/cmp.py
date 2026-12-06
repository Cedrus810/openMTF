"""Compare openMTF fuzzy outputs with the original (P4-R M3).

Screen: every openMTF report line that contains a number is matched, in order, to the next line of the original
stdout with the same skeleton (numbers replaced by #); unmatched lines are failures. Files written by both sides
(AOM.txt, LIDI.txt, ...) are compared line by line with the same skeleton rule. Criterion (refdata/tolerances.toml
[rule]): |openMTF - reference| <= 1 unit of the last printed digit of the reference; NaN must match NaN.
usage: cmp.py CASES_DIR [NAME ...]"""
import math
import os
import re
import sys
from decimal import Decimal

NUM = re.compile(r"(?<![A-Za-z_])[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[EeDd][-+]?\d+|[-+]\d{3})?|NaN|-?Infinity|\*{3,}")
REPORTED = {}
FILES = ("AOM.txt", "LIDI.txt", "FOM.txt", "intovlp.txt", "CLRK.txt", "multipole.txt", "atom_moment.txt")


def skel(line):
    return " ".join(NUM.sub("#", line).split())


def unit(tok):
    t = tok.replace("D", "E").replace("d", "E")
    m = re.match(r"[-+]?(\d*)(?:\.(\d*))?(?:E?([-+]?\d+))?$", t)
    if not m:
        return 0
    dec = len(m.group(2) or "")
    exp = int(m.group(3)) if m.group(3) else 0
    if m.group(3) and "E" not in t:  # Fortran 3-digit exponent without E
        pass
    return Decimal(1).scaleb(exp - dec)


def val(tok):
    t = tok.replace("D", "E").replace("d", "E")
    if re.search(r"\d[-+]\d{3}$", t) and "E" not in t:
        t = t[:-4] + "E" + t[-4:]
    return Decimal(t)


def cmp_tokens(a, b):
    """a: openMTF token, b: reference token; returns (ok, ndiff_in_units)"""
    if b.startswith("*") or a.startswith("*"):
        return a == b, 0
    if b in ("NaN",) or a in ("NaN",):
        return a == b, 0
    if "Infinity" in a or "Infinity" in b:
        return a == b, 0
    d = abs(val(a) - val(b))
    u = unit(b)
    return d <= u, (float(d / u) if u else (0 if d == 0 else math.inf))


def cmp_lines(ours, ref, strict_order_ref=False):
    """returns (nvalues, failures list)"""
    fails, nval, j = [], 0, 0
    for li, line in enumerate(ours):
        toks = NUM.findall(line)
        if not toks:
            continue
        sk = skel(line)
        k = j
        while k < len(ref) and skel(ref[k]) != sk:
            k += 1
        if k == len(ref):
            fails.append(f"unmatched line {li+1}: {line.rstrip()}")
            continue
        rtoks = NUM.findall(ref[k])
        for a, b in zip(toks, rtoks):
            nval += 1
            ok, du = cmp_tokens(a, b)
            if not ok:
                fails.append(f"line {li+1}: ours {a} ref {b} ({du:.2f} units) | {line.strip()[:90]}")
        j = k + 1
    return nval, fails


ROW = re.compile(r"^\s*\d+\(..\)\s+(\S+)\s+(\S+)\s+(\S+)\s*$")


def ratio(lines):
    """|sum I| / sum |I| from the printed task-1 summary lines (None if absent)."""
    s = sa = None
    for l in lines:
        if "Summing up above values:" in l:
            s = float(val(l.split()[-1]))
        elif "Summing up absolute value of above values:" in l:
            sa = float(val(l.split()[-1]))
    return None if s is None or not sa else abs(s) / sa


def intra_atom_cancelled(d, ours):
    """[report_only.p4_fuzzy_cancelled_percentage] extension (user 2026-12-09, "扩展判据只报告"): task 1 with the default
    Becke partition; atoms (1-based) whose integral is itself a cancellation of its grid terms,
    |I_A| / sum_p |w_p W_A(p) f(p)| <= 1e-3 (Becke grid of the printed size, openMTF Python API)."""
    keys = open(os.path.join(d, "in.txt")).read().split()
    if len(keys) < 3 or keys[:2] != ["15", "1"]:  # partition left at its default (Becke), task 1, function keys[2]
        return set()
    m = next((re.search(r"Radial points:\s*(\d+)\s+Angular points:\s*(\d+)", l) for l in ours if "Radial points:" in l), None)
    if not m:
        return set()
    sys.path.insert(0, "/home/kasuga/scratch/openMTF_build/python")
    import numpy as np
    import openmtf
    main = open(os.path.join(d, "main.txt")).read().strip()
    w = openmtf.load(main if main.startswith("/") else
                     "/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples/" + main)
    g = openmtf.becke_grid(w, int(m.group(1)), int(m.group(2)), 10.0, 8)
    at, t = np.asarray(g["atom"]), np.asarray(g["w_grid"]) * np.asarray(g["w_becke"])
    t = t * np.asarray(w.func(int(keys[2]), np.asarray(g["points"])))
    return {int(a) + 1 for a in np.unique(at) if abs(t[at == a].sum()) <= 1e-3 * np.abs(t[at == a]).sum()}


def special_rules(fails, ours, ref, d):
    """[report_only.p4_fuzzy_cancelled_percentage] and [report_only.p4_fuzzy_quadrupole_eigenvector_sign]:
    move qualifying failures to the report list."""
    keep, rep = [], []
    ro, rr = ratio(ours), ratio(ref)
    cancelled = ro is not None and rr is not None and ro <= 1e-3 and rr <= 1e-3
    orows = [ROW.match(l).groups() for l in ours if ROW.match(l)]
    rrows = [ROW.match(l).groups() for l in ref if ROW.match(l)]
    value_ok = all(cmp_tokens(a[0], b[0])[0] for a, b in zip(orows, rrows)) and len(orows) == len(rrows)
    pct = set()
    for a, b in zip(orows, rrows):
        pct.update({a[1], a[2]})
    intra = intra_atom_cancelled(d, ours) if value_ok and not cancelled and any(
        re.match(r"line \d+: ours (\S+) ref (\S+) .*\| +\d+\(", f) for f in fails) else set()
    for f in fails:
        m = re.match(r"line \d+: ours (\S+) ref (\S+) .*\| +(\d+)\(", f)
        if m and value_ok and cancelled and m.group(1) in pct:
            rep.append("percent (cancelled sum): " + f + ("  [reference overflow ****]" if m.group(2).startswith("*") else ""))
        elif m and value_ok and m.group(1) in pct and int(m.group(3)) in intra:
            rep.append("percent (intra-atom cancellation): " + f)
        else:
            keep.append(f)
    # quadrupole eigenvectors: eigenvalue passes and the whole vector passes after a sign flip
    op, rp = os.path.join(d, "cpp", "atom_moment.txt"), os.path.join(d, "atom_moment.txt")
    if os.path.exists(op) and os.path.exists(rp):
        flipped = set()
        for k, (a, b) in enumerate(zip(open(op).read().split("\n"), open(rp).read().split("\n")), 1):
            if "Eigenvector:" not in b:
                continue
            ta, tb = NUM.findall(a)[1:], NUM.findall(b)[1:]  # eigenvalue, 3 components
            if len(ta) != 4 or not cmp_tokens(ta[0], tb[0])[0]:
                continue
            direct = all(cmp_tokens(x, y)[0] for x, y in zip(ta[1:], tb[1:]))
            neg = all(cmp_tokens(x[1:] if x.startswith("-") else "-" + x, y)[0] for x, y in zip(ta[1:], tb[1:]))
            if not direct and neg:
                flipped.add(k)
        keep2 = []
        for f in keep:
            m = re.match(r"atom_moment.txt: line (\d+):", f)
            if m and int(m.group(1)) in flipped:
                rep.append("eigenvector sign: " + f)
            else:
                keep2.append(f)
        keep = keep2
    return keep, rep


def compare_case(d):
    ref_out = os.path.join(d, "ref.out")
    cpp = os.path.join(d, "cpp")
    if not os.path.exists(os.path.join(cpp, "out.txt")):
        return None
    rc = open(os.path.join(cpp, "rc")).read().split("\n")[0]
    if rc != "0":
        return 0, [f"openMTF rc={rc}: " + open(os.path.join(cpp, "err.txt")).read().strip()[:200]]
    ours = open(os.path.join(cpp, "out.txt")).read().split("\n")
    ref = open(ref_out, errors="replace").read().split("\n")
    if any("forrtl: severe" in l for l in ref):  # the original aborted: no reference for this case
        REPORTED[os.path.basename(d)] = ["no reference: the original aborted (" +
                                         next(l for l in ref if "forrtl: severe" in l).strip()[:60] + ")"]
        return 0, []
    nval, fails = cmp_lines(ours, ref)
    for f in FILES:
        rp, op = os.path.join(d, f), os.path.join(cpp, f)
        if not os.path.exists(rp):  # the original writes optional files only when answered y
            continue
        if not os.path.exists(op):
            fails.append(f"{f}: written by the original but not by openMTF")
            continue
        ol, rl = open(op).read().split("\n"), open(rp).read().split("\n")
        n2, f2 = cmp_lines(ol, rl)
        nval += n2
        nr = sum(1 for l in rl if NUM.search(l))
        no = sum(1 for l in ol if NUM.search(l))
        if nr != no:
            f2.append(f"{f}: {no} numeric lines vs {nr} in reference")
        fails += [f"{f}: {x}" for x in f2]
    fails, reported = special_rules(fails, ours, ref, d)
    REPORTED[os.path.basename(d)] = reported
    return nval, fails


def main():
    cases = sys.argv[1]
    names = sys.argv[2:] or sorted(os.listdir(cases))
    tot, totfail, nc, totrep = 0, 0, 0, 0
    for n in names:
        r = compare_case(os.path.join(cases, n))
        if r is None:
            continue
        nval, fails = r
        nc += 1
        tot += nval
        totfail += len(fails)
        rep = REPORTED.get(n, [])
        totrep += len(rep)
        print(f"{n:24s} values {nval:7d}  failures {len(fails)}" + (f"  reported {len(rep)}" if rep else ""))
        for f in fails[:8]:
            print("    " + f)
        for f in rep[:3]:
            print("    [reported] " + f)
    print(f"TOTAL cases {nc} values {tot} failures {totfail} reported {totrep}")


if __name__ == "__main__":
    main()

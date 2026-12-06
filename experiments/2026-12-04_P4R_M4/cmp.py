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
FILES = ("CPs.txt", "paths.txt", "CPprop.txt", "bpcp.txt", "surpath.txt")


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
    return nval, fails


def main():
    cases = sys.argv[1]
    names = sys.argv[2:] or sorted(os.listdir(cases))
    tot, totfail, nc = 0, 0, 0
    for n in names:
        r = compare_case(os.path.join(cases, n))
        if r is None:
            continue
        nval, fails = r
        nc += 1
        tot += nval
        totfail += len(fails)
        print(f"{n:24s} values {nval:7d}  failures {len(fails)}")
        for f in fails[:8]:
            print("    " + f)
    print(f"TOTAL cases {nc} values {tot} failures {totfail}")


if __name__ == "__main__":
    main()

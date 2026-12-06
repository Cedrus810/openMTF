"""Compare openMTF basin-analysis outputs with the original (P4-R M5).

Screen: every openMTF report line that contains a number is matched, in order, to the next line of the original
stdout with the same skeleton (numbers replaced by #); unmatched lines are failures. Files written by both sides
(AOM.txt, LIDI.txt, ...) are compared line by line with the same skeleton rule. Criterion (refdata/tolerances.toml
[rule]): |openMTF - reference| <= 1 unit of the last printed digit of the reference; NaN must match NaN.
usage: cmp.py CASES_DIR [--rules CLI] [NAME ...]
--rules applies the M5 rules confirmed 2026-12-05 (refdata/tolerances.toml [report_only.p4_basin_symmetry_representative],
[invalid_reference.p4_aim_unmapped_atom]); CLI is used to re-integrate option-3 multipoles at the reference centers."""
import math
import os
import re
import sys
from decimal import Decimal

NUM = re.compile(r"(?<![A-Za-z_])[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[EeDd][-+]?\d+|[-+]\d{3})?|NaN|-?Infinity|\*{3,}")
REPORTED = {}
FILES = ("basinana.txt", "basinana.cub", "LIDI.txt", "BOM.txt", "AOM.txt", "multipole.txt", "atom_moment.txt",
         "attractors.pdb", "attractors.pqr", "attractors.txt", "attractors.gjf", "basin.cub", "basinsyn.cub",
         "basinfunc.cub", "basinsel.cub", "orbcomp.txt", "H2O.chg", "acetic_acid.chg", "O2.chg")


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
    for f in fails:
        m = re.match(r"line \d+: ours (\S+) ref (\S+) .*\| +\d+\(", f)
        if m and value_ok and cancelled and m.group(1) in pct:
            rep.append("percent (cancelled sum): " + f + ("  [reference overflow ****]" if m.group(2).startswith("*") else ""))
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


# ------------------------------------------------------------------------------------------- M5 rules (2026-12-05)
import subprocess
import shlex

KB2A = 0.529177210903


def basinana(p):
    L = open(p).read().split("\n")
    na, nr = int(L[1].split()[1]), int(L[2].split()[1])
    prist = [L[4 + k] for k in range(na)]
    real = [L[5 + na + k] for k in range(nr)]
    j = L.index(" #Conversion table from pristine attractors to real attractors") + 1
    conv = [int(x) for x in L[j:j + na]]
    j = L.index(" #Correspondence between every grid and basin index (gridbas)") + 1
    k = L.index(" #If grid is interbasin (interbasgrid)")
    lab = [int(x) for l in L[j:k] for x in l.split()]
    flags = "".join(l for l in L[k + 1:]).split()
    return na, nr, prist, real, conv, lab, flags


def symmetry_rule(d):
    """[report_only.p4_basin_symmetry_representative]: returns None if not applicable, else the real-attractor map."""
    po, pr = os.path.join(d, "cpp", "basinana.txt"), os.path.join(d, "basinana.txt")
    if not (os.path.exists(po) and os.path.exists(pr)):
        # no basinana.txt: basin.cub (labels of all interior grids) byte-identical on both sides; the final boundary
        # flags are a function of the labels (detectinterbasgrd); attractor identity is then checked by the listings
        bo, br = os.path.join(d, "cpp", "basin.cub"), os.path.join(d, "basin.cub")
        if os.path.exists(bo) and os.path.exists(br) and open(bo).read() == open(br).read():
            return {}
        return None
    co, cr = os.path.join(d, "cpp", "basinana.cub"), os.path.join(d, "basinana.cub")
    if open(co).read().split("\n")[2:6] != open(cr).read().split("\n")[2:6]:
        return None  # grid geometry
    no, ro, ao, rro, cvo, lo, fo = basinana(po)
    nr_, rr, ar, rrr, cvr, lr, fr = basinana(pr)
    if no != nr_ or ro != rr:
        return None
    pmap, used = {}, set()
    for i, lo_ in enumerate(ao):
        to = lo_.split()
        for j, lr_ in enumerate(ar):
            if j in used:
                continue
            tr = lr_.split()
            near = all(abs(int(a) - int(b)) <= 1 for a, b in zip(to[:3], tr[:3]))
            same_abs = all(cmp_tokens(a.lstrip("-"), b.lstrip("-"))[0] for a, b in zip(to[3:6], tr[3:6]))
            if near and same_abs and cmp_tokens(to[6], tr[6])[0]:
                pmap[i + 1] = j + 1
                used.add(j)
                break
        else:
            return None
    rmap = {}
    for a, b in pmap.items():
        x, y = cvo[a - 1], cvr[b - 1]
        if rmap.setdefault(x, y) != y:
            return None
    if len(set(rmap.values())) != len(rmap):
        return None
    if any((rmap.get(a, a) if a > 0 else a) != b for a, b in zip(lo, lr)) or fo != fr:
        return None
    return rmap


ATT = re.compile(r"^\s*(\d+)((?:\s+-?\d+\.\d+){3})\s+(\S+)\s*$")
MULTI = (" Note: All data", " *****", " Basin", " X=", " XX=", " YX=", " ZX=", " Magnitude", " Q_2", " Components",
         " Molecular", " Nuclear", " Electron", " Outputting")


def multipole_regions(lines):
    regs, i = [], 0
    while i < len(lines):
        if lines[i].startswith(" Calculating, please wait..."):
            j = i + 1
            while j < len(lines) and (lines[j].strip() == "" or lines[j].startswith(MULTI)):
                j += 1
            regs.append((i, j))
            i = j
        else:
            i += 1
    return regs


def apply_symmetry(d, fails, ours, ref, cli):
    rmap = symmetry_rule(d)
    if rmap is None:
        return fails, []
    keep, rep = [], []
    # attractor listings: same |coordinates| and value; index changes only inside equal-value groups
    def tuples(lines):
        out = {}
        for l in lines:
            m = ATT.match(l)
            if m:
                xyz = tuple(t.lstrip("-") for t in m.group(2).split())
                out.setdefault(m.group(3), set()).add((int(m.group(1)), xyz))
        return out
    to, tr = tuples(ours), tuples(ref)
    groups_ok = all({i for i, _ in to.get(v, ())} == {rmap.get(i, i) for i, _ in tr.get(v, ())} or
                    {rmap.get(i, i) for i, _ in to.get(v, ())} == {i for i, _ in tr.get(v, ())} for v in set(to) | set(tr))
    regs = multipole_regions(ours)
    mp_fail_lines = set()
    for f in fails:
        m = re.match(r"line (\d+): ", f)
        if m and any(a <= int(m.group(1)) - 1 < b for a, b in regs):
            mp_fail_lines.add(int(m.group(1)))
    reint = None
    if mp_fail_lines and cli:
        args = shlex.split(open(os.path.join(d, "cpp", "rc")).read().split("\n")[1])
        k = args.index("--multipoles")
        args = args[:k] + ["--centers-from", os.path.abspath(os.path.join(d, "basinana.txt"))] + args[k:]
        args[0] = cli
        wd = os.path.join(d, "cpp_center")
        os.makedirs(wd, exist_ok=True)
        out = subprocess.run(args, cwd=wd, capture_output=True, text=True).stdout.split("\n")
        rf = []
        for a, b in multipole_regions(out):
            n2, f2 = cmp_lines(out[a:b], ref)
            rf += f2
        reint = rf
    for f in fails:
        m = re.match(r"line (\d+): ours (\S+) ref (\S+) .*\| (.*)$", f)
        if m and int(m.group(1)) in mp_fail_lines and reint == []:
            rep.append("multipole at the reference center re-integrated and passing: " + f)
            continue
        if m and ATT.match(m.group(4)) and groups_ok:
            rep.append("symmetric representative / equal-value order: " + f)
            continue
        if m and "grids at basin boundary" in m.group(4):
            rep.append("boundary candidates before refinement (final boundary flags identical): " + f)
            continue
        if f.startswith("basinana.txt: "):
            rep.append("symmetric representative (basinana.txt attractor rows): " + f)
            continue
        keep.append(f)
    if reint:
        keep += ["multipoles re-integrated at the reference centers: " + x for x in reint]
    return keep, rep


def unmapped_atoms(d, lines):
    """atoms reported without basin (atmidx2attidx), or, for 9 -> 12, without a real attractor within 0.3 Bohr."""
    u = {int(l.split()[-1]) for l in lines if "Unable to find basin index that corresponds to atom" in l}
    if u or not any("DI with absolute value" in l for l in lines):
        return u
    import openmtf
    w = openmtf.load(os.path.join(EXDIR, open(os.path.join(d, "main.txt")).read().strip()))
    att, mode = [], None
    for l in lines:
        if "X,Y,Z coordinate (Angstrom)" in l or "Average X,Y,Z coordinate (Angstrom)" in l:
            att, mode = [], 1
            continue
        if mode == 1:
            t = l.split()
            if len(t) == 5 and t[0].isdigit():
                att.append([float(x) / KB2A for x in t[1:4]])
            elif t:
                mode = None
    return {i + 1 for i, x in enumerate(w.coords_bohr)
            if not any(sum((a[c] - x[c]) ** 2 for c in range(3)) ** 0.5 < 0.3 for a in att)}


EXDIR = "/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples"
DI = re.compile(r"^ #\s*\d+:\s*(\d+)\((..)\)\s*(\d+)\((..)\)(.*)$")


def apply_unmapped(d, fails, ours, ref):
    """[invalid_reference.p4_aim_unmapped_atom]"""
    uo, ur = unmapped_atoms(d, ours), unmapped_atoms(d, ref)
    u = uo & ur
    if not u:
        return fails, [], 0
    keep, rep, extra = [], [], 0
    # AIM DI (9 -> 12): pair the lines by atoms
    po = {(int(m.group(1)), int(m.group(3))): m.group(5) for m in map(DI.match, ours) if m}
    pr = {(int(m.group(1)), int(m.group(3))): m.group(5) for m in map(DI.match, ref) if m}
    if po or pr:
        fails = [f for f in fails if not DI.match(" " + f.split("| ", 1)[-1])]
        for k in sorted(set(po) | set(pr)):
            if set(k) & u:
                if k in pr:
                    rep.append(f"no valid reference (unmapped atom): DI pair {k} original {pr[k].strip()}")
                if k in po:
                    keep.append(f"openMTF prints DI pair {k} with an unmapped atom: {po[k].strip()}")
                continue
            if k not in po or k not in pr:
                keep.append(f"DI pair {k} printed by one side only")
                continue
            for a, b in zip(NUM.findall(po[k]), NUM.findall(pr[k])):
                extra += 1
                if not cmp_tokens(a, b)[0]:
                    keep.append(f"DI pair {k}: ours {a} ref {b}")
    for f in fails:
        m = re.match(r"(AOM\.txt|orbcomp\.txt): line (\d+): ", f)
        if m:
            lines = open(os.path.join(d, "cpp", m.group(1))).read().split("\n")
            li = int(m.group(2)) - 1
            if m.group(1) == "orbcomp.txt":
                atom = int(lines[li].split()[0])
            else:
                hdr = next(lines[k] for k in range(li, -1, -1) if "atomic overlap matrix of" in lines[k] or "Atomic overlap matrix of" in lines[k])
                atom = int(re.search(r"matrix of\s*(\d+)\(", hdr).group(1))
            if atom in u:
                rep.append("no valid reference (unmapped atom): " + f)
                continue
        keep.append(f)
    # openMTF placeholders of the unmapped atoms must be zeros
    for fn in ("AOM.txt", "orbcomp.txt"):
        p = os.path.join(d, "cpp", fn)
        if not os.path.exists(p) or not os.path.exists(os.path.join(d, fn)):
            continue
        lines = open(p).read().split("\n")
        cur = None
        for l in lines:
            mh = re.search(r"overlap matrix of\s*(\d+)\(", l)
            if mh:
                cur = int(mh.group(1))
                continue
            if fn == "orbcomp.txt":
                t = l.split()
                if len(t) == 3 and t[0].isdigit() and int(t[0]) in u and float(t[1]) != 0:
                    keep.append(f"{fn}: openMTF placeholder not zero: {l.strip()}")
            elif cur in u and l.strip() and not l.lstrip()[0].isalpha():
                vals = NUM.findall(l)[1:]
                if any(float(v) != 0 for v in vals if not v.startswith("*")) and not l.startswith("      "):
                    keep.append(f"{fn}: openMTF placeholder not zero: {l.strip()}")
    return keep, rep, extra


def compare_case(d, cli=None, rules_on=False):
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
    for f in FILES + tuple(sorted(x for x in os.listdir(d) if x.startswith("basin0") and x.endswith(".cub"))):
        rp, op = os.path.join(d, f), os.path.join(cpp, f)
        if not os.path.exists(rp):  # the original writes optional files only when answered y
            continue
        if not os.path.exists(op):
            fails.append(f"{f}: written by the original but not by openMTF")
            continue
        otext, rtext = open(op).read(), open(rp).read()
        if otext == rtext:  # identical text: every value passes
            nval += len(NUM.findall(rtext))
            continue
        ol, rl = otext.split("\n"), rtext.split("\n")
        n2, f2 = cmp_lines(ol, rl)
        nval += n2
        nr = sum(1 for l in rl if NUM.search(l))
        no = sum(1 for l in ol if NUM.search(l))
        if nr != no:
            f2.append(f"{f}: {no} numeric lines vs {nr} in reference")
        fails += [f"{f}: {x}" for x in f2]
    fails, reported = special_rules(fails, ours, ref, d)
    if rules_on:
        fails, r1 = apply_symmetry(d, fails, ours, ref, cli)
        fails, r2, extra = apply_unmapped(d, fails, ours, ref)
        reported += r1 + r2
        nval += extra
    REPORTED[os.path.basename(d)] = reported
    return nval, fails


def main():
    cases = sys.argv[1]
    rest = sys.argv[2:]
    cli = None
    if "--rules" in rest:
        k = rest.index("--rules")
        cli = rest[k + 1]
        rest = rest[:k] + rest[k + 2:]
    names = rest or sorted(os.listdir(cases))
    tot, totfail, nc, totrep = 0, 0, 0, 0
    for n in names:
        r = compare_case(os.path.join(cases, n), cli, cli is not None)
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

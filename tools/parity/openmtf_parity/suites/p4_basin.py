"""P4-M5 basin analysis, including symmetry representatives and invalid AIM references."""
from __future__ import annotations

import json
import math
import os
import re
import shlex
import subprocess
from decimal import Decimal
from pathlib import Path

from .. import numbers
from ..rules.text import NUM, compare_lines, compare_tokens, skeleton
from . import Case, ConfigError, Suite, register

REPORTED = {}
FILES = ("basinana.txt", "basinana.cub", "LIDI.txt", "BOM.txt", "AOM.txt", "multipole.txt", "atom_moment.txt",
         "attractors.pdb", "attractors.pqr", "attractors.txt", "attractors.gjf", "basin.cub", "basinsyn.cub",
         "basinfunc.cub", "basinsel.cub", "orbcomp.txt", "H2O.chg", "acetic_acid.chg", "O2.chg")
skel = skeleton
unit = numbers.unit_decimal
val = numbers.to_decimal
cmp_tokens = compare_tokens


def cmp_lines(ours, ref, strict_order_ref=False):
    diffs, failures = compare_lines(ours, ref)
    strings = [f"line {d.ours_line}: ours {d.ours} ref {d.ref} ({d.units:.2f} units) | {d.ours_text.strip()[:90]}"
               for d in diffs if not d.ok]
    return len(diffs), strings + failures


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


def unmapped_atoms(d, lines, cli, wf):
    """atoms reported without basin (atmidx2attidx), or, for 9 -> 12, without a real attractor within 0.3 Bohr."""
    u = {int(l.split()[-1]) for l in lines if "Unable to find basin index that corresponds to atom" in l}
    if u or not any("DI with absolute value" in l for l in lines):
        return u
    geom = json.loads(subprocess.run([cli, "geom", wf, "--json"], check=True, capture_output=True, text=True).stdout)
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
    return {i + 1 for i, atom in enumerate(geom["atoms"])
            if not any(sum((a[c] - atom["xyz_bohr"][c]) ** 2 for c in range(3)) ** 0.5 < 0.3 for a in att)}


EXDIR = "/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples"
DI = re.compile(r"^ #\s*\d+:\s*(\d+)\((..)\)\s*(\d+)\((..)\)(.*)$")


def apply_unmapped(d, fails, ours, ref, cli, wf):
    """[invalid_reference.p4_aim_unmapped_atom]"""
    uo, ur = unmapped_atoms(d, ours, cli, wf), unmapped_atoms(d, ref, cli, wf)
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


def compare_case(d, cli=None, rules_on=False, wf=None):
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
        fails, r2, extra = apply_unmapped(d, fails, ours, ref, cli, wf)
        reported += r1 + r2
        nval += extra
    REPORTED[os.path.basename(d)] = reported
    return nval, fails





def args_from_stdin(steps, cube_input=False, pbc=False, lowval=False):
    """pbc: periodic system (P6-R M5): the IMPORTANT NOTE + ENTER of integration / multipoles is not printed.
    lowval: the original asks how to treat low-value attractors after each generation (answer read from stdin)"""
    it = iter(steps)
    first = next(it)
    if first == "7":  # population -> 14 (AIM charges)
        assert next(it) == "14"
        a = ["--aim-charges", next(it)]
        if next(it) == "y":
            a.append("--chg")
        return a
    if first == "9":  # bond order -> 12 (AIM DI)
        assert next(it) == "12"
        return ["--aim-di", next(it)]
    assert first == "17"
    a = []
    func, has_grid, exported = 0, cube_input, False
    pending = None

    def nxt():
        nonlocal pending
        if pending is not None:
            t, pending = pending, None
            return t
        return next(it)

    while True:
        t = nxt()
        if t == "-10":
            break
        if t == "-1":
            while (s := nxt()) != "0":
                if s == "1":
                    a += ["--method", nxt()]
                elif s == "2":
                    a += ["--minima"]
        elif t == "-6":
            while (s := nxt()) != "0":
                if s == "1":
                    a += ["--clus-value", nxt()]
                elif s == "2":
                    a += ["--clus-dist", nxt()]
                elif s == "3":
                    a += ["--cluster", nxt()]
        elif t == "1":
            if exported and nxt() == "y":
                a += ["--load"]
                func, has_grid = 1, True
                continue
            src = nxt() if has_grid else "1"
            if src == "2":
                a += ["--regen"]
                continue
            f = nxt()
            if f in ("4", "44"):
                a += ["--orbital", nxt()]
            while True:
                s = nxt()
                if s == "-10":
                    e = nxt()
                    a += ["--grid-ext", f"{e}:{nxt()}"]
                    continue
                a += ["--grid-mode", s]
                if s == "5":
                    a += ["--spacing", nxt()]
                elif s == "6":
                    a += ["--counts", nxt()]
                elif s == "7":
                    a += ["--origin", nxt(), "--step", nxt(), "--counts", nxt()]
                elif s == "8":
                    a += ["--center", nxt(), "--spacing", nxt(), "--lengths", nxt()]
                elif s == "11":  # setgrid_for_PBC: origin, lengths, spacing (ENTER = defaults)
                    o_, l_, sp_ = nxt(), nxt(), nxt()
                    a += (["--origin", o_] if o_ else []) + (["--lengths", l_] if l_ else []) + (["--spacing", sp_] if sp_ else [])
                break
            a += ["--gen", f]
            if lowval:
                a += ["--lowval", nxt()]
            func, has_grid = int(f), True
        elif t == "2":
            if func == 1 and not pbc:
                nxt()  # ENTER
            f = nxt()
            if f == "-1":
                a += ["--integrate", "-1:" + nxt()]
            elif f != "-2":
                if f in ("4", "44"):
                    a += ["--orbital", nxt()]
                a += ["--integrate", f]
        elif t == "3":
            if func == 1 and not pbc:
                nxt()
            ks = []
            while (k := nxt()) != "0":
                ks.append(k)
            if ks:
                a += ["--multipoles", ",".join(ks)]
        elif t == "4":
            kind = nxt() if func == 1 else "1"
            a += ["--lidi", kind + (":y" if nxt() == "y" else "")]
        elif t in ("5", "6"):
            kind = nxt() if func == 1 else "1"
            a += ["--bom" if t == "5" else "--aom", kind]
        elif t == "7":
            ty = nxt()
            if ty != "0":
                f = nxt()
                if f in ("4", "44"):
                    a += ["--orbital", nxt()]
                a += ["--mixed", f"{ty}:{f}"]
        elif t == "8":
            a += ["--mixed-multipoles"] + (["y"] if nxt() == "y" else [])
        elif t == "9":
            q = []
            s = nxt()
            if s == "":
                a += ["--extbasin", "none"]
                continue
            while s != "0":
                q.append(f"{s}:{nxt()}")
                s = nxt()
            a += ["--extbasin", ",".join(q)]
        elif t == "10":
            elf, rho = "0.5", "0.001"
            while (s := nxt()) != "-1":
                if s == "1":
                    elf = nxt()
                elif s == "2":
                    rho = nxt()
                elif s == "0":
                    a += ["--help-helv", f"{nxt()}:{elf}:{rho}"]
        elif t == "11":
            q = []
            while (s := nxt()) != "0":
                q.append("-9:" + nxt() if s == "-9" else s)
            a += ["--orbcomp", ";".join(q)]
        elif t == "12":
            a += ["--elf-labels"]
        elif t == "-3":
            s = nxt()
            if s in ("y", "n"):
                a += ["--info" if s == "y" else "--info-nosort"]
            else:
                a += ["--info-nosort"]
                pending = s
        elif t == "-2":
            while (s := nxt()) != "q":
                a += ["--measure", s]
        elif t == "-4":
            k = nxt()
            if k != "0":
                a += ["--attfile", k]
        elif t == "-5":
            s = nxt()
            if s == "a":
                a += ["--cubes", "a"]
            elif s == "b":
                mono = nxt()
                a += ["--cubes", f"b:{mono}:{nxt()}"]
            elif s == "c":
                lst = nxt()
                a += ["--cubes", f"c:{lst}:{nxt()}"]
            else:
                a += ["--cubes", f"{s}:{nxt()}"]
        elif t == "-45":
            a += ["--export"]
            exported = True
        elif t == "":
            continue
        else:
            raise ValueError(f"unhandled menu item {t!r}")
    return a




@register
class P4M5(Suite):
    name = "p4.m5"
    phase, milestone = "P4", "M5"
    description = "basin analysis with symmetry representatives, reference-center reintegration and invalid AIM references"
    expected_coverage = {"format": ["wfn", "wfx", "fch", "fchk", "molden", "mwfn"], "periodic": [False]}

    def cases(self, ctx):
        root = ctx.refroot / "experiments" / "2026-12-05_P4R_M5" / "cases"
        if not root.is_dir():
            raise ConfigError(f"{root} not found")
        out = []
        for path in sorted(root.iterdir()):
            if not path.is_dir() or not (path / "in.txt").exists():
                continue
            if ctx.files and path.name not in ctx.files:
                continue
            main = (path / "main.txt").read_text().strip()
            out.append(Case(path.name, {"format": Path(main).suffix.lstrip("."), "command": "basin"}, {"dir": path}))
        return out

    def run(self, ctx, case):
        rec = self.record(ctx, case)
        source = case.data["dir"]
        work = ctx.out / case.id
        cpp = work / "cpp"
        cpp.mkdir(parents=True, exist_ok=True)
        for item in source.iterdir():
            if item.name == "cpp":
                continue
            target = work / item.name
            if not target.exists():
                target.symlink_to(item)
        main = (source / "main.txt").read_text().strip()
        wf = main if os.path.isabs(main) else str(ctx.refroot / "Multiwfn_2026.11.29_src_Linux" /
                                                   "Multiwfn_2026.11.29_bin_Linux" / "examples" / main)
        steps = (source / "in.txt").read_text().splitlines()
        args = ["basin", wf] + args_from_stdin(steps, wf.endswith(".cub"), (source / "pbc.txt").exists(),
                                               (source / "lowval.txt").exists())
        proc = ctx.runner.run(args, case.id, cwd=cpp)
        (cpp / "out.txt").write_text(proc.stdout)
        (cpp / "err.txt").write_text(proc.stderr)
        (cpp / "rc").write_text(f"{proc.returncode}\n{' '.join(args)}\n")
        nval, failures = compare_case(str(work), ctx.cli, True, wf)
        reported = REPORTED.get(case.id, [])
        rec.values_compared = nval
        rec.values_failed = len(failures)
        rec.values_reported = len(reported)
        rec.failures = [{"case": case.id, "quantity": "legacy", "where": "", "reference": "",
                         "openmtf": message, "diff": None, "unit": None} for message in failures]
        rec.reports = [{"case": case.id, "quantity": "legacy", "where": "", "rule": message} for message in reported]
        if failures:
            rec.outcome = "failed"
        return rec

"""P2 suites (ported from tools/parity/p2_*.py; reference layout refdata/cases/p2r_*, refdata/runs/p2r_*/<f>/nt1).

p2.points        T1/T2: real-space functions at the P2-R point sets (pt_f<N>.txt)
p2.grids         T3: line.txt, plane.txt, density.cub and the printed statistics of main functions 3/4/5
p2.intgrid       T5: Becke integration points (intpt.txt)
p2.integrals     T4: whole-space integrals (main function 100 -> 4), groups int (funcs 1, 3) and esp (8, 12)
p2.plane_extra   plane type 8 and ESP planes (old code / LIBRETA)
p2.point_report  main function 1 screen output at nuclei and points
"""
from __future__ import annotations

import json
import math
import re
from decimal import Decimal

import tomllib

from .. import numbers
from ..compare.text import column_lines, compare_columns, compare_stat
from ..rules.basic import one_printed_unit, strict_one_unit, within_units
from . import Case, ConfigError, Suite, fmt_of, register

PLANE_GUARD = 1e-6         # float guards of the original scripts (rules/basic.py)
POINT_REPORT_GUARD = 1e-6


def short(case_name: str) -> str:
    return case_name.split("/", 1)[1]


def case_files(ctx, group: str, skip=()) -> list[dict]:
    d = ctx.refroot / "refdata" / "cases" / group
    if not d.is_dir():
        raise ConfigError(f"{d} not found (--refroot must hold refdata/cases)")
    out = []
    for f in sorted(d.glob("*.toml")):
        c = tomllib.loads(f.read_text())
        n = short(c["name"])
        if n in skip or (ctx.files and n not in ctx.files):
            continue
        out.append(c)
    return out


def ref_status_ok(ctx, c) -> bool:
    meta = ctx.refroot / "refdata" / "runs" / c["name"] / "nt1" / "meta.json"
    return meta.exists() and json.loads(meta.read_text())["status"] == "ok"


def tags_for(c, command) -> dict:
    return {"format": fmt_of(short(c["name"])), "command": command, "periodic": "nonperiodic"}


def record_cli_failure(rec, quantity: str, proc) -> None:
    """A failed CLI call (including "not implemented") is one failed value: absence of data never passes."""
    msg = proc.stderr.strip()[-300:]
    rec.value(quantity, "status", "ok", "not_implemented" if "not implemented" in msg else "error: " + msg, False)


@register
class Points(Suite):
    name = "p2.points"
    phase, milestone = "P2", "M2"
    description = "T1/T2 real-space functions 1-25, 44 at the P2-R point sets"

    def add_arguments(self, parser):
        parser.add_argument("--funcs", nargs="*", type=int, help="p2.points: functions (default: all of the case)")

    def cases(self, ctx):
        out = []
        for c in case_files(ctx, "p2r_pts"):
            case = Case(short(c["name"]), tags_for(c, "func"), {"case": c})
            if not ref_status_ok(ctx, c):  # e.g. graphene (PBC): no reference
                case.tags["status"] = "no_reference"
            out.append(case)
        return out

    def run(self, ctx, case):
        rec = self.record(ctx, case)
        c = case.data["case"]
        if case.tags.get("status") == "no_reference":
            rec.missing_reference += 1
            rec.skip("no reference (meta status not ok)")
            return rec
        rdir = ctx.refroot / "refdata" / "runs" / c["name"] / "nt1"
        wf = str(ctx.refroot / c["wavefunction"])
        work = ctx.out / "work" / case.id
        work.mkdir(parents=True, exist_ok=True)
        pf = work / "pts.txt"
        lines = c["files"]["pts.txt"].split("\n")
        pf.write_text("".join(l + "\n" for l in lines[1:] if l.strip()))
        pts = [[float(x) for x in l.split()] for l in lines[1:] if l.strip()]
        funcs = ctx.options.funcs or c["funcs"]
        for fn in funcs:
            if fn not in c["funcs"]:
                continue
            ref = [l.split() for l in (rdir / f"pt_f{fn}.txt").read_text().split("\n")[1:] if l.strip()]
            args = ["func", wf, "--func", str(fn), "--points-file", str(pf), "--json-legacy"]
            if fn == 4:
                args += ["--orbital", str(c["orbitals"][0])]
            if fn == 44:
                args += ["--orbital", str(c["orbitals"][-1])]
            if fn == 20:
                args += ["--edr-d", repr(c["edr_d"])]
            p = ctx.runner.run(args, case.id)
            q = f"f{fn}"
            if p.returncode != 0:
                record_cli_failure(rec, q, p)
                continue
            ours = json.loads(p.stdout)["values"]
            if len(ours) != len(ref):
                rec.value(q, "status", f"{len(ref)} values", f"{len(ours)} values", False)
                continue
            orb = c["orbitals"][0] if fn == 4 else c["orbitals"][-1]
            for k, (r, o) in enumerate(zip(ref, ours)):
                ok, diff, u = one_printed_unit(r[3], o)
                if ok:
                    rec.value(q, f"pt{k + 1}", r[3], o, True)
                    continue
                if fn in ctx.scale.scale_funcs and math.isfinite(diff):
                    bound = ctx.scale.p2_function_bound(ctx.runner, wf, pts[k], fn, orb)
                    # an infinite/NaN bound (rho <= 0 makes 13/24/17 undefined) is not a criterion
                    if math.isfinite(bound) and diff <= bound:
                        rec.value(q, f"pt{k + 1}", r[3], o, True, rule="p2_functions")
                        continue
                rec.value(q, f"pt{k + 1}", r[3], o, False, diff=diff, unit=u)
        return rec


@register
class Grids(Suite):
    name = "p2.grids"
    phase, milestone = "P2", "M3"
    description = "T3 line/plane/cube data and statistics (function 1) vs the P2-R subset"

    def cases(self, ctx):
        return [Case(short(c["name"]), tags_for(c, "line,plane,grid"), {"case": c}) for c in case_files(ctx, "p2r_sub")]

    def run(self, ctx, case):
        rec = self.record(ctx, case)
        c = case.data["case"]
        rel = Decimal(str(ctx.tol.get("list_directed", "rel")))
        rdir = ctx.refroot / "refdata" / "runs" / c["name"] / "nt1"
        wf = str(ctx.refroot / c["wavefunction"])
        w = ctx.out / "work" / case.id
        w.mkdir(parents=True, exist_ok=True)
        vals = json.loads((rdir / "values.json").read_text())
        ref_stdout = (rdir / "stdout.txt").read_text()
        # ---- line
        if c["line_mode"] == "atoms":
            args = ["--atoms", ",".join(map(str, c["line_atoms"]))]
        else:
            p1, p2 = c["line_points"]
            args = ["--points", ",".join(f"{x:.10f}" for x in p1 + p2)]
        out = ctx.runner.run(["line", wf, "--func", "1", *args, "--out", str(w / "line.txt")], case.id)
        if out.returncode:
            rec.value("line", "error", "", out.stderr[-200:], False)
        else:
            rec.artifacts_compared += 1
            compare_columns(rec, "line.txt", column_lines((rdir / "line.txt").read_text()),
                            column_lines((w / "line.txt").read_text()), expected_cols=5)
            m1 = re.search(r"Minimal/Maximum value:\s*(\S+)\s+(\S+)", out.stdout)
            m2 = re.search(r"Summing up all values:\s*(\S+)\s+Integration value:\s*(\S+)", out.stdout)
            ref_mm = re.search(r"Minimal/Maximum value:\s*(\S+)\s+(\S+)", ref_stdout)
            ref_s = vals["line_summary"][0]["raw"]
            if not all((m1, m2, ref_mm)):
                rec.value("line stats", "missing min/max/sum output", "", "", False)
            else:
                for lab, r, o in (("line min", ref_mm.group(1), m1.group(1)), ("line max", ref_mm.group(2), m1.group(2)),
                                  ("line sum", ref_s[0], m2.group(1)), ("line integral", ref_s[1], m2.group(2))):
                    compare_stat(rec, "line stats", lab, r, o)
        # ---- plane (type 5, three given points)
        P = c["plane_points"]
        pts = ";".join(",".join(f"{x:.10f}" for x in p) for p in P)
        n = ",".join(map(str, c["plane_n"]))
        out = ctx.runner.run(["plane", wf, "--func", "1", "--points", pts, "--n", n, "--out", str(w / "plane.txt")],
                             case.id)
        if out.returncode:
            rec.value("plane", "error", "", out.stderr[-200:], False)
        else:
            rec.artifacts_compared += 1
            compare_columns(rec, "plane.txt", column_lines((rdir / "plane.txt").read_text()),
                            column_lines((w / "plane.txt").read_text()), expected_cols=6)
            ours = re.findall(r"The m(?:in|ax)imum of data:\s*(\S+)", out.stdout)
            refs = [x["raw"][0] for x in vals["plane_minmax"]]
            if len(ours) != 2 or len(refs) != 2:
                rec.value("plane stats", "min/max count", len(refs), len(ours), False)
            for lab, r, o in zip(("plane min", "plane max"), refs, ours):
                compare_stat(rec, "plane stats", lab, r, o, list_directed_rel=rel)
        # ---- cube (low quality)
        out = ctx.runner.run(["grid", wf, "--func", "1", "--quality", "low", "--cube", str(w / "density.cub")], case.id)
        if out.returncode:
            rec.value("cube", "error", "", out.stderr[-200:], False)
            return rec
        ra = (rdir / "density.cub").read_text().split("\n")
        oa = (w / "density.cub").read_text().split("\n")
        nat = abs(int(ra[2].split()[0]))
        rec.artifacts_compared += 1
        hdr_ok = ra[:6 + nat] == oa[:6 + nat]
        rec.value("cube", "header text", "" if hdr_ok else ra[2], "" if hdr_ok else oa[2], hdr_ok)
        compare_columns(rec, "cube data", [l for l in ra[6 + nat:] if l.strip()], [l for l in oa[6 + nat:] if l.strip()],
                        expected_cols=6)
        for lab, rx in (("cube min", r"The minimum is\s*(\S+) at\s*(\S+)\s+(\S+)\s+(\S+)"),
                        ("cube max", r"The maximum is\s*(\S+) at\s*(\S+)\s+(\S+)\s+(\S+)")):
            rm, om = re.search(rx, ref_stdout), re.search(rx, out.stdout)
            if not (rm and om):
                rec.value("cube stats", f"missing {lab} output", "", "", False)
                continue
            for k, sub in enumerate(("value", "x", "y", "z")):
                compare_stat(rec, "cube stats", f"{lab} {sub}", rm.groups()[k], om.groups()[k])
        rx = r"Summing up (all|positive|negative) value and multiply differential element:\s*\n\s*(\S+)"
        rsum, osum = re.findall(rx, ref_stdout), re.findall(rx, out.stdout)
        expected = ["all", "positive", "negative"]
        if len(rsum) != 3 or len(osum) != 3 or [x[0] for x in rsum] != expected or [x[0] for x in osum] != expected:
            rec.value("cube stats", "sums count/order", str(rsum), str(osum), False)
        for (lab, r), (_, o) in zip(rsum, osum):
            compare_stat(rec, "cube stats", f"sum {lab}", r, o, list_directed_rel=rel)
        return rec


@register
class IntGrid(Suite):
    name = "p2.intgrid"
    phase, milestone = "P2", "M4"
    description = "T5 Becke integration points (intpt.txt) vs the P2-R subset"

    def cases(self, ctx):
        out = []
        for c in case_files(ctx, "p2r_sub"):
            case = Case(short(c["name"]), tags_for(c, "intgrid"), {"case": c})
            if not (ctx.refroot / "refdata" / "runs" / c["name"] / "nt1" / "intpt.txt").exists():
                case.tags["status"] = "no_reference"
            out.append(case)
        return out

    def run(self, ctx, case):
        rec = self.record(ctx, case)
        c = case.data["case"]
        ref = ctx.refroot / "refdata" / "runs" / c["name"] / "nt1" / "intpt.txt"
        if case.tags.get("status") == "no_reference":
            rec.missing_reference += 1
            rec.skip("intpt.txt not in the reference tree (kept only on the local disk)")
            return rec
        out = ctx.out / "work" / f"{case.id}.intpt.txt"
        out.parent.mkdir(parents=True, exist_ok=True)
        p = ctx.runner.run(["intgrid", str(ctx.refroot / c["wavefunction"]), "--out", str(out)], case.id)
        if p.returncode:
            rec.error(p.stderr.strip()[-300:])
            return rec
        rec.artifacts_compared += 1
        a, b = column_lines(ref.read_text()), column_lines(out.read_text())
        # column 1 (atom index) must be identical; Becke weight (column 6) has [becke_weight] abs_tol
        compare_columns(rec, "intpt.txt", a, b, expected_cols=6, exact_cols=frozenset({0}),
                        abs_tol_by_col={5: Decimal(str(ctx.tol.get("becke_weight", "abs_tol")))},
                        abs_tol_rule="becke_weight")
        out.unlink()
        return rec


@register
class Integrals(Suite):
    name = "p2.integrals"
    phase, milestone = "P2", "M4"
    description = "T4 whole-space integrals: total and per-centre values (groups int: funcs 1/3, esp: 8/12)"

    def add_arguments(self, parser):
        parser.add_argument("--groups", nargs="*", default=["int", "esp"], help="p2.integrals: reference groups")

    def cases(self, ctx):
        out = []
        for grp in ctx.options.groups:
            for c in case_files(ctx, f"p2r_{grp}"):
                case = Case(f"{grp}/{short(c['name'])}", tags_for(c, "integrate"), {"case": c})
                if not ref_status_ok(ctx, c):
                    case.tags["status"] = "no_reference"
                out.append(case)
        return out

    def run(self, ctx, case):
        rec = self.record(ctx, case)
        c = case.data["case"]
        if case.tags.get("status") == "no_reference":
            rec.missing_reference += 1
            rec.skip("no reference (meta status not ok)")
            return rec
        v = json.loads((ctx.refroot / "refdata" / "runs" / c["name"] / "nt1" / "values.json").read_text())
        funcs, acc = c["funcs"], v["accumulated"]
        if not funcs or len(acc) % len(funcs):
            rec.error(f"accumulated has {len(acc)} entries for {len(funcs)} functions")
            return rec
        nat = len(acc) // len(funcs)
        for k, fn in enumerate(funcs):
            p = ctx.runner.run(["integrate", str(ctx.refroot / c["wavefunction"]), "--func", str(fn), "--json-legacy"], case.id)
            q = f"f{fn}"
            if p.returncode != 0:
                rec.value(q, "error", "", p.stderr.strip()[-200:], False)
                continue
            o = json.loads(p.stdout)
            if len(o["per_atom"]) != nat or len(o["accumulated"]) != nat:
                rec.value(q, "error", f"{nat} per-atom values", f"{len(o['per_atom'])}/{len(o['accumulated'])}", False)
                continue
            raw = v["integral"][k]["raw"][0]
            ok, d, u = strict_one_unit(raw, o["total"])
            rec.value(q + " total", "total", raw, o["total"], ok, diff=d, unit=u)
            for i in range(nat):
                ra, rc = acc[k * nat + i]["raw"]
                for lab, r, ours in (("accumulated", ra, o["accumulated"][i]), ("current", rc, o["per_atom"][i])):
                    ok, d, u = strict_one_unit(r, ours)
                    rec.value(f"{q} per-atom", f"atom{i + 1} {lab}", r, ours, ok, diff=d, unit=u)
        return rec


@register
class PlaneExtra(Suite):
    name = "p2.plane_extra"
    phase, milestone = "P2", "M3"
    description = "plane type 8 and ESP planes (old code / LIBRETA)"

    def cases(self, ctx):
        return [Case(c["name"], tags_for(c, "plane"), {"case": c})
                for grp in ("p2r_plane8", "p2r_planeesp") for c in case_files(ctx, grp)]

    def run(self, ctx, case):
        rec = self.record(ctx, case)
        c = case.data["case"]
        rel = ctx.tol.get("list_directed", "rel")
        rdir = ctx.refroot / "refdata" / "runs" / c["name"] / "nt1"
        wf = str(ctx.refroot / c["wavefunction"])
        work = ctx.out / "work" / c["name"].replace("/", "_")
        work.mkdir(parents=True, exist_ok=True)
        out = work / "plane.txt"
        n = c["plane_n"]
        cmd = ["plane", wf, "--func", str(c.get("func", 1)), "--n", f"{n[0]},{n[1]}", "--out", str(out)]
        if c["plane_type"] == 8:
            cmd += ["--parallel-atoms", ",".join(map(str, c["plane_atoms"])),
                    "--distance", str(c["plane_distance_angstrom"]), "--length", str(c["plane_length_angstrom"])]
        else:
            cmd += ["--points", ";".join(",".join(map(repr, p)) for p in c["plane_points"])]
        if c.get("esp_code") == 1:
            cmd += ["--esp-code", "old"]
        proc = ctx.runner.run(cmd, case.id)
        if proc.returncode:
            rec.error(proc.stderr[-300:])
            return rec
        rec.artifacts_compared += 1
        ref_lines, our_lines = (rdir / "plane.txt").read_text().splitlines(), out.read_text().splitlines()
        if len(ref_lines) != len(our_lines):
            rec.value("plane.txt", "line_count", len(ref_lines), len(our_lines), False)
            return rec
        for i, (a, b) in enumerate(zip(ref_lines, our_lines), 1):
            aa, bb = a.split(), b.split()
            if len(aa) != 6 or len(bb) != 6:
                rec.value("plane.txt", f"line {i} columns", len(aa), len(bb), False)
                continue
            for j, (x, y) in enumerate(zip(aa, bb), 1):
                rv, u = numbers.parse(x)
                ov = numbers.value(y)
                diff = abs(ov - rv)
                rec.value("plane.txt", f"line {i} col {j}", x, y, within_units(diff, u, guard=PLANE_GUARD),
                          diff=diff, unit=u)
        ref_text = (rdir / "stdout.txt").read_text()
        for label in ("minimum", "maximum"):
            rr = re.search(rf"The {label} of data:\s+(\S+)", ref_text)
            oo = re.search(rf"The {label} of data:\s+(\S+)", proc.stdout)
            if rr and oo:
                rv, ov = float(rr.group(1)), float(oo.group(1))
                diff = abs(ov - rv)
                rec.value("plane stats", label, rr.group(1), oo.group(1), diff <= rel * max(abs(rv), 1e-300),
                          rule=None, diff=diff)
        return rec


NUM_PR = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+)(?:[EeDd][-+]?\d+|[-+]\d{3})?|NaN", re.IGNORECASE)
POINT_REPORT_LABEL_FUNC = {"Interaction region indicator (IRI)": 24, "Reduced density gradient (RDG)": 13,
                           "Delta-g (under promolecular approximation)": 22, "Delta-g (under Hirshfeld partition)": 23,
                           "Spin density of electrons": 5, "Norm of gradient is": 2, "Corr. hole for alpha, ref.": 17}


def pr_ref_blocks(text):
    parts = text.split("Note: Unless otherwise specified, all units are in a.u.")[1:]
    out = []
    for part in parts:
        part = re.split(r"-{5,} Calculate properties at a point|You inputted coordinate", part)[0]
        part = re.sub(r"^ Atom\s+\d+[^\n]*\n", "", part, flags=re.M)
        out.append(part)
    return out


def pr_tokens(text):
    """(printed token, category, line label), preserving Multiwfn's section meanings."""
    out = []
    pending = None
    for line in text.splitlines():
        found = [m.group(0) for m in NUM_PR.finditer(line)]
        if "Components of gradient" in line:
            pending = ("grad", 1)
            continue
        if "Components of Laplacian" in line:
            pending = ("lap_xyz", 1)
            continue
        if line.strip() == "Hessian matrix:":
            pending = ("hessian", 3)
            continue
        if line.strip() == "Stress tensor:":
            pending = ("stress", 3)
            continue
        if "Eigenvectors (columns) of Hessian" in line or "Eigenvectors (columns) of stress tensor" in line:
            pending = ("eigenvector", 3)
            continue
        if not found:
            continue
        label = line.split(":")[0].strip() if ":" in line else line.strip()
        if pending:
            cat, left = pending
            out += [(t, cat, label) for t in found]
            pending = (cat, left - 1) if left > 1 else None
            continue
        if "G(r) in X,Y,Z" in line:
            cat = "g_xyz"
        elif "Eigenvalues" in line:
            cat = "eigenvalue"
        elif label == "Density of all electrons":
            cat = "rho"
        else:
            cat = "scalar"
        out += [(t, cat, label) for t in found]
    return out


@register
class PointReport(Suite):
    name = "p2.point_report"
    phase, milestone = "P2", "M2b"
    description = "main function 1 (point-report) screen output vs P0 atoms/points runs"

    def cases(self, ctx):
        out = []
        for grp in ("atoms", "points"):
            for c in case_files(ctx, grp, skip=("graphene.fch",)):  # PBC is outside P2
                out.append(Case(c["name"], tags_for(c, "point-report"), {"case": c}))
        return out

    def run(self, ctx, case):
        rec = self.record(ctx, case)
        c = case.data["case"]
        tol = ctx.tol.section("point_report")
        scalar_units = tol["scalar_printed_units"]
        stress_abs = tol["stress_abs_tol"]
        recon_rel = tol["eigenvector_reconstruction_rel"]
        orth_max = tol["eigenvector_orthogonality_abs"]
        recon_floor = tol["eigenvector_reconstruction_floor"]
        deriv_rel = ctx.scale.deriv_rel
        rdir = ctx.refroot / "refdata" / "runs" / c["name"] / "nt1"
        wf = str(ctx.refroot / c["wavefunction"])
        values = json.loads((rdir / "values.json").read_text())
        blocks = pr_ref_blocks((rdir / "stdout.txt").read_text())
        if c["name"].startswith("atoms/"):
            requests = [("--atom", str(int(v["val"][0])), v["val"][1:4], None) for v in values["atom_xyz"]]
        else:
            stdin_points = []
            for line in c["stdin"].splitlines():
                if "," in line:
                    try:
                        stdin_points.append([float(x) for x in line.split(",")])
                    except ValueError:
                        pass
            if len(stdin_points) != len(c["orbitals"]) * len(c["points_bohr"]):
                rec.error("cannot recover exact stdin points")
                return rec
            npt = len(c["points_bohr"])
            requests = [("--xyz", p, p, orb) for oi, orb in enumerate(c["orbitals"])
                        for p in stdin_points[oi * npt:(oi + 1) * npt]]
        if len(requests) != len(blocks):
            rec.error(f"{len(blocks)} reference blocks, {len(requests)} requests")
            return rec
        for k, ((kind, arg, p, orb), ref) in enumerate(zip(requests, blocks), 1):
            cmd = ["point-report", wf, kind]
            cmd += [arg, "--orbital", str(c["orbitals"][0])] if kind == "--atom" else [*map(repr, p), "--orbital", str(orb)]
            proc = ctx.runner.run(cmd, case.id)
            if proc.returncode:
                rec.value("block", f"block {k}", "reference block", proc.stderr[-300:], False)
                continue
            rt, ot = pr_tokens(ref), pr_tokens(proc.stdout)
            if len(rt) != len(ot):
                rec.value("block", f"block {k}", f"{len(rt)} numbers", f"{len(ot)} numbers", False)
                continue
            rho_ours = next((abs(numbers.value(t)) for t, cat, _ in ot if cat == "rho"), 0.0)
            scales = {cat: max([rho_ours] + [abs(numbers.value(t)) for t, cc, _ in ot if cc == cat and t.upper() != "NAN"])
                      for cat in ("grad", "hessian")}
            eigen_ok = set()
            for start in range(0, len(rt) - 8):
                if rt[start][1] != "eigenvector" or (start > 0 and rt[start - 1][1] == "eigenvector"):
                    continue
                if any(rt[start + q][1] != "eigenvector" for q in range(9)):
                    continue
                ls = start - 3
                if ls < 0 or any(rt[ls + q][1] != "eigenvalue" for q in range(3)):
                    continue
                rlam = [numbers.value(rt[ls + q][0]) for q in range(3)]
                olam = [numbers.value(ot[ls + q][0]) for q in range(3)]
                if any(abs(olam[q] - rlam[q]) > numbers.unit(rt[ls + q][0]) for q in range(3)):
                    continue
                rv = [numbers.value(rt[start + q][0]) for q in range(9)]
                ov = [numbers.value(ot[start + q][0]) for q in range(9)]
                orth = max(abs(sum(ov[3 * i + a] * ov[3 * i + b] for i in range(3)) - (a == b))
                           for a in range(3) for b in range(3))
                if orth > orth_max:
                    continue

                def reconstruct(v, lam):
                    return [[sum(v[3 * i + m] * lam[m] * v[3 * j + m] for m in range(3)) for j in range(3)]
                            for i in range(3)]
                rr, oo = reconstruct(rv, rlam), reconstruct(ov, olam)
                scale = max(abs(x) for row in rr for x in row)
                err = max(abs(oo[i][j] - rr[i][j]) for i in range(3) for j in range(3))
                if err <= max(recon_floor, recon_rel * scale):
                    eigen_ok.update(range(start, start + 9))
            for j, ((a, cat, label), (b, _, _)) in enumerate(zip(rt, ot), 1):
                where = f"block {k} number {j}"
                if j - 1 in eigen_ok:
                    rec.value(cat, where, a, b, True, rule="point_report.eigenvector")
                    continue
                if a.upper() == "NAN" or b.upper() == "NAN":
                    rec.value(cat, where, a, b, a.upper() == b.upper() == "NAN")
                    continue
                rv, u = numbers.parse(a)
                ov = numbers.value(b)
                diff = abs(ov - rv)
                if within_units(diff, u, scalar_units if cat == "scalar" else 1, POINT_REPORT_GUARD):
                    rec.value(cat, where, a, b, True, rule="point_report.scalar_2_units"
                              if cat == "scalar" and not within_units(diff, u, 1, POINT_REPORT_GUARD) else None)
                    continue
                if cat == "stress" and diff <= stress_abs:
                    rec.value(cat, where, a, b, True, rule="point_report.stress_abs_tol")
                    continue
                if cat in scales and diff <= deriv_rel * scales[cat]:
                    rec.value(cat, where, a, b, True, rule="derivative_components")
                    continue
                if cat == "scalar" and math.isfinite(diff):
                    fn = POINT_REPORT_LABEL_FUNC.get(label)
                    if label.startswith("Wavefunction value for orbital"):
                        fn = 4
                    if fn is not None:
                        o = orb if orb is not None else c["orbitals"][0]
                        if diff <= ctx.scale.p2_function_bound(ctx.runner, wf, list(p), fn, o):
                            rec.value(cat, where, a, b, True, rule="p2_functions")
                            continue
                rec.value(cat, where, a, b, False, diff=diff, unit=u)
        return rec

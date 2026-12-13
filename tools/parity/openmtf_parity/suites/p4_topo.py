"""P4-M4 topology: legacy text comparison plus scoped point-report/path rules."""
from __future__ import annotations

import math
import re
from decimal import Decimal
from pathlib import Path

from .. import numbers
from ..rules.basic import within_units
from ..rules.text import NUM, compare_lines, compare_tokens
from . import Case, ConfigError, Suite, register
from .p2 import pr_tokens
from .p4 import structural_failure

CP_ID = re.compile(r"^\s*-+\s+CP\s+(\d+),\s+Type\s+(\([^)]+\))", re.M)
SCALAR_FN = {"Interaction region indicator (IRI)": 24, "Reduced density gradient (RDG)": 13,
             "Delta-g (under promolecular approximation)": 22, "Delta-g (under Hirshfeld partition)": 23,
             "Spin density of electrons": 5, "Norm of gradient is": 2, "Corr. hole for alpha, ref.": 17}
FILES = ("CPs.txt", "bpcp.txt", "surpath.txt")


def args_from_stdin(steps):
    it = iter(steps)
    if next(it) != "2":
        raise ValueError("not a topology case")
    args = []
    for token in it:
        if token == "-10":
            break
        if not token or token == "q":
            continue
        if token == "-11":
            func = next(it)
            if func == "4":
                args += ["--orbital", next(it)]
            if func == "24":
                args += ["--iri-type", next(it)]
            args += ["--func", func]
        elif token == "-1":
            keys = {"1": "maxcyc", "2": "stepscale", "3": "gradconv", "4": "dispconv", "5": "minicpdis",
                    "6": "vdwsumcrit", "8": "singularcrit", "11": "trustrad", "12": "method"}
            while (value := next(it)) != "0":
                if value == "-1":
                    args.append("--restore-defaults")
                elif value == "9":
                    args += ["--set", "range=" + next(it)]
                elif value == "10":
                    mode = next(it)
                    if mode == "1":
                        args += ["--search-atoms", next(it)]
                    elif mode == "2":
                        args += ["--search-frags", next(it), next(it)]
                else:
                    args += ["--set", f"{keys[value]}={next(it)}"]
        elif token in ("2", "3", "4", "5"):
            args += ["--search", token]
        elif token == "1":
            while (value := next(it)) != "0":
                if value == "1":
                    args += ["--start", next(it).replace(" ", ",")]
                elif value == "2":
                    args += ["--start-atoms", next(it)]
                elif value == "4":
                    args += ["--start-file", next(it)]
        elif token in ("8", "9"):
            args += ["--paths", token]
        elif token == "0":
            args.append("--summary")
        elif token == "-4":
            while (value := next(it)) != "0":
                if value in ("1", "-1"):
                    args += ["--cp-summary", "b" if value == "1" else "a"]
                elif value == "4":
                    args.append("--cps-txt")
                elif value == "5":
                    args += ["--load-cps", next(it)]
                elif value == "3":
                    args += ["--add-cp", next(it) + "," + next(it)]
                elif value == "2":
                    while (mode := next(it)) != "0":
                        if mode == "1":
                            args += ["--delete-cps", "1:" + next(it)]
                        elif mode == "2":
                            args += ["--delete-cps", "2:" + next(it)]
                        elif mode == "7":
                            args += ["--delete-cps", f"7:{next(it)}:{next(it)}"]
                        else:
                            args += ["--delete-cps", mode]
        elif token == "7":
            args += ["--cpprop", next(it)]
        elif token == "-5":
            while (value := next(it)) != "0":
                if value == "1":
                    args.append("--paths-summary")
                elif value == "2":
                    args += ["--path-detail", next(it)]
                elif value == "3":
                    args += ["--delete-paths", next(it)]
                elif value == "4":
                    args.append("--paths-txt")
                elif value == "5":
                    args += ["--load-paths", next(it)]
                elif value == "8":
                    args += ["--retain", next(it), next(it), next(it)]
                elif value == "9":
                    args.append("--bpcp")
        elif token == "10":
            while (value := next(it)) != "q":
                args += ["--surpath", value[1:].strip()] if value.startswith("o") else ["--surfaces", value]
        elif token == "20":
            while (value := next(it)) != "q":
                args += ["--shannon", value]
        elif token == "21":
            point = next(it)
            if "," in point or " " in point.strip():
                if next(it) == "2":
                    point += ",A"
            direction = next(it)
            value = next(it)
            args += ["--curvature", point, ("dir:" if direction == "1" else "plane:") + value]
        elif token == "-9":
            while (value := next(it)) != "q":
                args += ["--measure", value]
        else:
            raise ValueError(f"unhandled topology menu item {token!r}")
    return args


def screen_blocks(text):
    out = []
    for match in re.finditer(r"Position \(Bohr\):\s+(\S+)\s+(\S+)\s+(\S+)\n.*\n CP type:[^\n]*\n", text):
        rest = re.split(r"================ Topology analysis| Note: Unless otherwise specified", text[match.end():])[0]
        out.append(([float(match.group(i)) for i in (1, 2, 3)], rest))
    return out


def cpprop_blocks(text):
    out = []
    for block in re.split(r"^ -+   CP\s+\d+,", text, flags=re.M)[1:]:
        match = re.search(r"Position \(Bohr\):\s+(\S+)\s+(\S+)\s+(\S+)", block)
        rest = block.split("Position (Angstrom):", 1)[1].split("\n", 1)[1]
        out.append(([float(match.group(i)) for i in (1, 2, 3)], rest))
    return out


def compare_paths(our_path, ref_path, rel_tol):
    our_lines = [line.split() for line in our_path.read_text().splitlines() if line.strip()]
    ref_lines = [line.split() for line in ref_path.read_text().splitlines() if line.strip()]
    if len(our_lines) != len(ref_lines):
        return 0, 0, ["paths.txt: nonempty line counts differ"]
    strict = failures = 0
    for line_no, (ours, ref) in enumerate(zip(our_lines, ref_lines), 1):
        if len(ref) != 3 or ref[:2] == ["Path", "index:"]:
            if ours != ref:
                failures += 1
            continue
        if len(ours) != 3 or any(x.startswith("*") or not NUM.fullmatch(x) for x in ours + ref):
            failures += 1
            continue
        coords = [numbers.to_decimal(x) for x in ours + ref]
        if not all(x.is_finite() for x in coords):
            failures += 1
            continue
        scale = max(abs(x) for x in coords[3:])
        for ours_value, ref_value, token in zip(coords[:3], coords[3:], ref):
            diff = abs(ours_value - ref_value)
            unit = numbers.unit_decimal(token)
            if diff > unit:
                strict += 1
                if diff > max(unit, rel_tol * scale):
                    failures += 1
    return strict, failures, []


def plane_sign_flips(ours, ref):
    flipped = set()
    oi = [i for i, line in enumerate(ours) if "X,Y,Z of unit direction vector is" in line]
    ri = [i for i, line in enumerate(ref) if "X,Y,Z of unit direction vector is" in line]
    neg = lambda token: token[1:] if token.startswith("-") else "-" + token
    for i, j in zip(oi, ri):
        if not all(compare_tokens(neg(a), b)[0] for a, b in zip(NUM.findall(ours[i]), NUM.findall(ref[j]))):
            continue
        ok = compare_tokens(neg(NUM.findall(ours[i + 2])[0]), NUM.findall(ref[j + 2])[0])[0]
        for q in (1, 3):
            ok = ok and compare_tokens(NUM.findall(ours[i + q])[0], NUM.findall(ref[j + q])[0])[0]
        for oq, rq in ((6, 6), (7, 8), (8, 7)):
            oo, rr = NUM.findall(ours[i + oq]), NUM.findall(ref[j + rq])
            ok = ok and len(oo) == 3 and all(compare_tokens(a, b)[0] for a, b in zip(oo, rr))
        if ok:
            flipped.update(i + q + 1 for q in (0, 2, 7, 8))
    return flipped


def compare_point_block(ctx, rec, ref_text, our_text, wf, point, prefix, near_nucleus, hessian_rule, source_rule):
    rt, ot = pr_tokens(ref_text), pr_tokens(our_text)
    if len(rt) != len(ot):
        rec.value(prefix, "token count", len(rt), len(ot), False)
        return
    tol = ctx.tol.section("point_report")
    rho = next((abs(numbers.value(token)) for token, cat, _ in ot if cat == "rho"), 0.0)
    scales = {cat: max([rho] + [abs(numbers.value(token)) for token, cc, _ in ot
                                if cc == cat and token.upper() != "NAN"]) for cat in ("grad", "hessian")}
    hessian_tokens = [j for j, (_, cat, _) in enumerate(rt) if cat == "hessian"]
    off_diagonal = {j for i, j in enumerate(hessian_tokens) if i // 3 != i % 3}
    hessian_scale = 0.0
    if hessian_rule and len(hessian_tokens) == 9:
        vals = [abs(numbers.value(tokens[j][0])) for tokens in (rt, ot) for j in hessian_tokens]
        if all(math.isfinite(x) for x in vals):
            hessian_scale = max(vals)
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
        if orth > tol["eigenvector_orthogonality_abs"]:
            continue

        def reconstruct(v, lam):
            return [[sum(v[3 * i + k] * lam[k] * v[3 * j + k] for k in range(3)) for j in range(3)] for i in range(3)]
        rr, oo = reconstruct(rv, rlam), reconstruct(ov, olam)
        scale = max(abs(x) for row in rr for x in row)
        err = max(abs(oo[i][j] - rr[i][j]) for i in range(3) for j in range(3))
        if err <= max(tol["eigenvector_reconstruction_floor"], tol["eigenvector_reconstruction_rel"] * scale):
            eigen_ok.update(range(start, start + 9))
    cp_hess = ctx.tol.section("p4_cp_hessian")
    source_tol = ctx.tol.get("report_only.p4_cp_source_coincidence", "position_tol_bohr")
    near_tol = ctx.tol.get("report_only.p4_cp_near_nucleus", "distance_bohr")
    for j, ((a, cat, label), (b, _, _)) in enumerate(zip(rt, ot)):
        where = f"{prefix} number {j + 1}"
        if j in eigen_ok:
            rec.value(cat, where, a, b, True, rule="point_report.eigenvector")
            continue
        if a.upper() == "NAN" or b.upper() == "NAN":
            rec.value(cat, where, a, b, a.upper() == b.upper() == "NAN")
            continue
        rv, unit = numbers.parse(a)
        ov = numbers.value(b)
        diff = abs(ov - rv)
        if within_units(diff, unit, tol["scalar_printed_units"] if cat == "scalar" else 1, 1e-6):
            rec.value(cat, where, a, b, True)
            continue
        if cat == "stress" and diff <= tol["stress_abs_tol"]:
            rec.value(cat, where, a, b, True, rule="point_report.stress_abs_tol")
            continue
        if cat in scales and diff <= ctx.scale.deriv_rel * scales[cat]:
            rec.value(cat, where, a, b, True, rule="derivative_components")
            continue
        if hessian_scale and j in off_diagonal and max(abs(rv), abs(ov)) <= cp_hess["near_zero_rel"] * hessian_scale \
                and diff <= cp_hess["error_rel"] * hessian_scale:
            rec.value(cat, where, a, b, False, report_only="p4_cp_hessian", diff=diff, unit=unit)
            continue
        if source_rule and label == "Source function, ref." and max(abs(x) for x in point) <= source_tol:
            rec.value(cat, where, a, b, False, report_only="p4_cp_source_coincidence", diff=diff, unit=unit)
            continue
        if cat == "scalar":
            fn = SCALAR_FN.get(label)
            if label.startswith("Wavefunction value for orbital"):
                fn = 4
            if fn is not None and diff <= ctx.scale.p2_function_bound(ctx.runner, wf, list(point), fn, 1):
                rec.value(cat, where, a, b, True, rule="p2_functions")
                continue
        rec.value(cat, where, a, b, False, report_only="p4_cp_near_nucleus" if near_nucleus else None,
                  diff=diff, unit=unit)


@register
class P4M4(Suite):
    name = "p4.m4"
    phase, milestone = "P4", "M4"
    description = "topology text, CP point-report criteria, near-nucleus/Hessian/source and path rules"
    expected_coverage = {"format": ["wfn", "wfx", "fch", "fchk", "molden", "mwfn"], "periodic": [False]}

    def cases(self, ctx):
        root = ctx.refroot / "experiments" / "2026-12-04_P4R_M4" / "cases"
        if not root.is_dir():
            raise ConfigError(f"{root} not found")
        out = []
        for path in sorted(root.iterdir()):
            if not path.is_dir() or not (path / "in.txt").exists():
                continue
            if ctx.files and path.name not in ctx.files:
                continue
            main = (path / "main.txt").read_text().strip()
            out.append(Case(path.name, {"format": Path(main).suffix.lstrip("."), "command": "topo"}, {"dir": path}))
        return out

    def run(self, ctx, case):
        rec = self.record(ctx, case)
        source = case.data["dir"]
        work = ctx.out / case.id / "cpp"
        work.mkdir(parents=True, exist_ok=True)
        wf = str(ctx.refroot / "Multiwfn_2026.11.29_src_Linux" / "Multiwfn_2026.11.29_bin_Linux" / "examples" /
                 (source / "main.txt").read_text().strip())
        proc = ctx.runner.run(["topo", wf] + args_from_stdin((source / "in.txt").read_text().splitlines()),
                              case.id, cwd=work)
        if proc.returncode:
            rec.error(proc.stderr.strip()[-500:] or f"exit {proc.returncode}")
            return rec
        our_text = proc.stdout
        ref_text = (source / "ref.out").read_text(errors="replace")
        if "forrtl: severe" in ref_text:
            rec.values_reported += 1
            rec.reports.append({"case": case.id, "quantity": "reference", "where": "",
                                "rule": "no_reference_original_aborted"})
            return rec
        geom = ctx.runner.json(["geom", wf, "--json-legacy"], case.id + "_geom")
        nuclei = [atom["xyz_bohr"] for atom in geom["atoms"]]
        near_tol = ctx.tol.get("report_only.p4_cp_near_nucleus", "distance_bohr")

        def near_nucleus(point):
            return min(math.dist(point, atom) for atom in nuclei) <= near_tol

        our_blocks, ref_blocks = screen_blocks(our_text), screen_blocks(ref_text)
        block_lines = {line.strip() for _, text in our_blocks for line in text.splitlines() if line.strip()}
        plane_flips = plane_sign_flips(our_text.splitlines(), ref_text.splitlines())

        def compare(our_lines, ref_lines, quantity, skip_lines=frozenset(), report_lines=frozenset()):
            diffs, failures = compare_lines(our_lines, ref_lines)
            for diff in diffs:
                if diff.ours_text.strip() in skip_lines:
                    continue
                finite = numbers.is_number(diff.ref) and not numbers.is_nonfinite(diff.ref) and not diff.ref.startswith("*")
                delta = abs(numbers.value(diff.ours) - numbers.value(diff.ref)) if finite else None
                rec.value(quantity, f"line {diff.ours_line} token {diff.index}", diff.ref, diff.ours, diff.ok,
                          report_only="p4_fitted_plane_normal_sign" if not diff.ok and diff.ours_line in report_lines else None,
                          diff=delta, unit=numbers.unit(diff.ref) if finite else None)
            for failure in failures:
                if any(line in failure for line in skip_lines):
                    continue
                structural_failure(rec, quantity, failure)
            return diffs

        compare(our_text.splitlines(), ref_text.splitlines(), "screen", block_lines, plane_flips)
        for name in FILES:
            ref_path, our_path = source / name, work / name
            if not ref_path.exists():
                continue
            if not our_path.exists():
                structural_failure(rec, name, "written by the original but not by openMTF")
                continue
            compare(our_path.read_text().splitlines(), ref_path.read_text().splitlines(), name)

        for index, ((point, our_block), (_, ref_block)) in enumerate(zip(our_blocks, ref_blocks), 1):
            compare_point_block(ctx, rec, ref_block, our_block, wf, point, f"screen CP {index}",
                                near_nucleus(point), False, True)
        if len(our_blocks) != len(ref_blocks):
            structural_failure(rec, "screen CP blocks", f"{len(our_blocks)} vs {len(ref_blocks)}")

        ref_cp_path, our_cp_path = source / "CPprop.txt", work / "CPprop.txt"
        if ref_cp_path.exists():
            if not our_cp_path.exists():
                structural_failure(rec, "CPprop.txt", "written by the original but not by openMTF")
            else:
                our_cp, ref_cp = our_cp_path.read_text(), ref_cp_path.read_text()
                bo, br = cpprop_blocks(our_cp), cpprop_blocks(ref_cp)
                ids_match = CP_ID.findall(our_cp) == CP_ID.findall(ref_cp)
                rec.value("CPprop.identifiers", "all", CP_ID.findall(ref_cp), CP_ID.findall(our_cp), ids_match)
                if len(bo) != len(br):
                    structural_failure(rec, "CPprop.txt", f"{len(bo)} CP blocks vs {len(br)}")
                for index, ((point, our_block), (ref_point, ref_block)) in enumerate(zip(bo, br), 1):
                    matched = all(abs(x - y) <= 1e-12 for x, y in zip(point, ref_point))
                    rec.value("CPprop.position", str(index), ref_point, point, matched)
                    compare_point_block(ctx, rec, ref_block, our_block, wf, point, f"CPprop CP {index}",
                                        near_nucleus(point), ids_match and matched and case.id.endswith(("_elf", "_lol", "_lapl")),
                                        matched)

        ref_paths, our_paths = source / "paths.txt", work / "paths.txt"
        if ref_paths.exists() and our_paths.exists():
            rel_tol = numbers.to_decimal(str(ctx.tol.get("p4_paths", "point_rel_tol")))
            diffs, failures = compare_lines(our_paths.read_text().splitlines(), ref_paths.read_text().splitlines())
            for diff in diffs:
                if diff.ref.startswith("*") or numbers.is_nonfinite(diff.ref):
                    rec.value("paths.coordinate", f"line {diff.ours_line} token {diff.index}", diff.ref, diff.ours, diff.ok)
                    continue
                ref_value = numbers.to_decimal(diff.ref)
                our_value = numbers.to_decimal(diff.ours)
                unit = numbers.unit_decimal(diff.ref)
                ref_tokens = NUM.findall(diff.ref_text)
                scale = max((abs(numbers.to_decimal(token)) for token in ref_tokens), default=Decimal(0))
                delta = abs(our_value - ref_value)
                ok = delta <= unit
                relaxed = not ok and delta <= max(unit, rel_tol * scale)
                rec.value("paths.coordinate", f"line {diff.ours_line} token {diff.index}", diff.ref, diff.ours, ok or relaxed,
                          rule="p4_paths.point_rel_tol" if relaxed else None,
                          diff=float(delta), unit=float(unit))
            for failure in failures:
                structural_failure(rec, "paths.txt", failure)
        return rec

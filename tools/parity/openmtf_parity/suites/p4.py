"""P4 suites. p4.m3 ports the archived fuzzy-space comparator and its report-only rules."""
from __future__ import annotations

import re
from pathlib import Path

from .. import numbers
from ..rules.text import NUM, compare_lines, compare_tokens
from . import Case, ConfigError, Suite, register

FILES = ("AOM.txt", "LIDI.txt", "FOM.txt", "intovlp.txt", "CLRK.txt", "multipole.txt", "atom_moment.txt")
ROW = re.compile(r"^\s*\d+\(..\)\s+(\S+)\s+(\S+)\s+(\S+)\s*$")


def args_from_stdin(steps):
    it = iter(steps)
    if next(it) != "15":
        raise ValueError("not a fuzzy-space case")
    args = []
    for token in it:
        if token == "-1":
            part = next(it)
            args += ["--partition", part]
            if part in ("4", "5"):
                next(it)
        elif token == "-2":
            while True:
                value = next(it)
                if value == "0":
                    break
                if value == "11":
                    args += ["--radius-set", next(it)]
                else:
                    args += ["--radius", value]
        elif token == "-3":
            args += ["--becke-iter", next(it)]
        elif token == "-6":
            args += ["--aom-grid", next(it)]
        elif token == "-5":
            args += ["--atoms", next(it)]
        elif token == "-4":
            while (value := next(it)) != "q":
                args += ["--flu-ref", value]
        else:
            task = token
            args += ["--task", task]
            if task in ("1", "8"):
                func = next(it)
                args += ["--func", func]
                if func == "4":
                    args += ["--orbital", next(it)]
                if task == "8":
                    next(it)
            elif task == "2":
                if next(it) == "2":
                    args.append("--to-file")
            elif task == "33":
                mode = next(it)
                args += ["--frag1", next(it)]
                if mode == "2":
                    args += ["--frag2", next(it)]
            elif task == "101":
                args += ["--func", next(it)]
            elif task in ("4", "9"):
                next(it)
            elif task == "44":
                args += ["--frag1", next(it), "--frag2", next(it)]
            elif task in ("5", "6", "10", "11"):
                while (value := next(it)) != "q":
                    args += ["--ring", value]
            elif task == "7":
                args += ["--orbitals", next(it)]
                while (value := next(it)) != "q":
                    args += ["--ring", value]
            elif task == "12":
                args += ["--info", next(it), "--ring", next(it)]
            elif task == "13":
                for value in it:
                    if value == "0":
                        break
                    args += ["--free", Path(value).stem + "=" + value]
                return args
            return args
    raise ValueError("fuzzy-space case has no task")


def cancellation_ratio(lines):
    total = absolute = None
    for line in lines:
        if "Summing up above values:" in line:
            total = numbers.value(line.split()[-1])
        elif "Summing up absolute value of above values:" in line:
            absolute = numbers.value(line.split()[-1])
    return None if total is None or not absolute else abs(total) / absolute


def structural_failure(rec, quantity, message):
    rec.values_failed += 1
    rec.failures.append({"case": rec.case_id, "quantity": quantity, "where": "", "reference": "",
                         "openmtf": message, "diff": None, "unit": None})


@register
class P4M3(Suite):
    name = "p4.m3"
    phase, milestone = "P4", "M3"
    description = "fuzzy atomic space: ordered skeleton comparison with cancellation and eigenvector-sign reports"
    expected_coverage = {"format": ["wfn", "wfx", "fch", "fchk", "molden", "mwfn"], "periodic": [False]}

    def cases(self, ctx):
        root = ctx.refroot / "experiments" / "2026-12-04_P4R_M3" / "cases"
        if not root.is_dir():
            raise ConfigError(f"{root} not found")
        out = []
        for path in sorted(root.iterdir()):
            if not path.is_dir() or not (path / "in.txt").exists():
                continue
            if ctx.files and path.name not in ctx.files:
                continue
            main = (path / "main.txt").read_text().strip()
            out.append(Case(path.name, {"format": Path(main).suffix.lstrip("."), "command": "fuzzy"}, {"dir": path}))
        return out

    def run(self, ctx, case):
        rec = self.record(ctx, case)
        source = case.data["dir"]
        work = ctx.out / case.id / "cpp"
        work.mkdir(parents=True, exist_ok=True)
        steps = (source / "in.txt").read_text().splitlines()
        wf = str(ctx.refroot / "Multiwfn_2026.11.29_src_Linux" / "Multiwfn_2026.11.29_bin_Linux" / "examples" /
                 (source / "main.txt").read_text().strip())
        args = ["fuzzy", wf] + args_from_stdin(steps)
        if (source / "settings.txt").exists():
            args.append("--ispecial2")
        for flag, name in (("--atomwfn", "atomwfn"), ("--atmrad", "atmrad")):
            if (source / name).exists():
                args += [flag, str(source / name)]
        proc = ctx.runner.run(args, case.id, cwd=work)
        if proc.returncode:
            rec.error(proc.stderr.strip()[-500:] or f"exit {proc.returncode}")
            return rec
        ours = proc.stdout.splitlines()
        ref = (source / "ref.out").read_text(errors="replace").splitlines()
        if any("forrtl: severe" in line for line in ref):
            rec.values_reported += 1
            rec.reports.append({"case": case.id, "quantity": "reference", "where": "",
                                "rule": "no_reference_original_aborted"})
            return rec

        tol = ctx.tol.section("report_only.p4_fuzzy_cancelled_percentage")
        cancelled = cancellation_ratio(ours)
        ref_cancelled = cancellation_ratio(ref)
        cancelled = cancelled is not None and ref_cancelled is not None and max(cancelled, ref_cancelled) <= tol["cancellation_ratio_max"]
        orows = [ROW.match(line).groups() for line in ours if ROW.match(line)]
        rrows = [ROW.match(line).groups() for line in ref if ROW.match(line)]
        value_ok = len(orows) == len(rrows) and all(compare_tokens(a[0], b[0])[0] for a, b in zip(orows, rrows))

        def compare(ours_lines, ref_lines, quantity, source_name=""):
            diffs, failures = compare_lines(ours_lines, ref_lines)
            for diff in diffs:
                report = None
                row = ROW.match(diff.ours_text)
                if (not source_name and cancelled and value_ok and row and diff.index in (1, 2)
                        and diff.ours in row.groups()[1:3]):
                    report = "p4_fuzzy_cancelled_percentage"
                finite = numbers.is_number(diff.ref) and not numbers.is_nonfinite(diff.ref) and not diff.ref.startswith("*")
                delta = abs(numbers.value(diff.ours) - numbers.value(diff.ref)) if finite else None
                rec.value(quantity, f"line {diff.ours_line} token {diff.index}", diff.ref, diff.ours,
                          diff.ok, report_only=report, diff=delta,
                          unit=numbers.unit(diff.ref) if finite else None)
            for failure in failures:
                structural_failure(rec, quantity, failure)
            return diffs

        compare(ours, ref, "screen")
        for name in FILES:
            ref_path, our_path = source / name, work / name
            if not ref_path.exists():
                continue
            if not our_path.exists():
                structural_failure(rec, name, "written by the original but not by openMTF")
                continue
            our_lines, ref_lines = our_path.read_text().splitlines(), ref_path.read_text().splitlines()
            diffs = compare(our_lines, ref_lines, name, name)
            if name == "atom_moment.txt":
                flipped = set()
                for line_no, (a, b) in enumerate(zip(our_lines, ref_lines), 1):
                    if "Eigenvector:" not in b:
                        continue
                    ta, tb = NUM.findall(a)[1:], NUM.findall(b)[1:]
                    if len(ta) != 4 or not compare_tokens(ta[0], tb[0])[0]:
                        continue
                    direct = all(compare_tokens(x, y)[0] for x, y in zip(ta[1:], tb[1:]))
                    neg = all(compare_tokens(x[1:] if x.startswith("-") else "-" + x, y)[0]
                              for x, y in zip(ta[1:], tb[1:]))
                    if not direct and neg:
                        flipped.add(line_no)
                for diff in diffs:
                    if not diff.ok and diff.ours_line in flipped:
                        # convert the already-counted failure into a report
                        rec.values_failed -= 1
                        rec.values_reported += 1
                        rec.failures = [row for row in rec.failures
                                        if not (row["quantity"] == name and row["where"] == f"line {diff.ours_line} token {diff.index}")]
                        rec.reports.append({"case": case.id, "quantity": name, "where": f"line {diff.ours_line} token {diff.index}",
                                            "rule": "p4_fuzzy_quadrupole_eigenvector_sign"})
            nr = sum(bool(NUM.search(line)) for line in ref_lines)
            no = sum(bool(NUM.search(line)) for line in our_lines)
            if nr != no:
                structural_failure(rec, name, f"{no} numeric lines vs {nr} in reference")
        return rec

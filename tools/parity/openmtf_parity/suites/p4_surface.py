"""P4-M6 surface analysis, ported from the archived run_cpp.py/cmp.py pair."""
from __future__ import annotations

from pathlib import Path

from .. import numbers
from ..rules.text import NUM, compare_lines
from . import Case, ConfigError, Suite, register
from .p4 import structural_failure

FILES = ("surfanalysis.txt", "surfanalysis.pdb", "vtx.pdb", "vtx.txt", "vtx.pqr", "extrema.pqr",
         "locsurf.pqr", "selsurf.pqr", "surfbasin.pdb", "tri.pdb", "surf.cub", "mapfunc.cub",
         "finger.pqr", "finger_all.pqr", "di_de.txt", "di_de_all.txt")
EUNIT = {1, 2, 3, 4, -4}


def args_from_stdin(steps):
    it = iter(steps)
    if next(it) != "12":
        raise ValueError("not a surface case")
    args = []
    ifelim, mapped = 1, 1
    while True:
        token = next(it)
        if token == "-1":
            break
        if token == "1":
            kind = next(it)
            if kind == "1":
                args += ["--surface", "1:" + next(it)]
                ifelim = 1
            elif kind == "2":
                func = next(it)
                if func in ("4", "44"):
                    args += ["--orbital", next(it)]
                args += ["--surface", f"2:{func}:{next(it)}"]
                ifelim = 0
            elif kind in ("5", "6"):
                args += ["--surface", f"{kind}:{next(it)}"]
                ifelim, mapped = 1, 11
            elif kind == "10":
                args += ["--surface", f"10:{next(it)}:{next(it)}"]
                ifelim = 1
        elif token == "2":
            mapped = int(next(it))
            if mapped == 3:
                args += ["--mapped", "3:" + next(it)]
            elif mapped == 5:
                args += ["--mapped", "5:" + next(it)]
            elif mapped == 6:
                args += ["--mapped", "6:" + (next(it) if next(it) == "1" else "")]
            else:
                args += ["--mapped", str(mapped)]
        elif token == "3":
            args += ["--spacing", next(it)]
        elif token == "4":
            while (value := next(it)) != "0":
                if value == "1":
                    args += ["--vdw-scale", next(it)]
                elif value == "2":
                    if ifelim == 1:
                        args += ["--toggle-elim"]
                        ifelim = 0
                    else:
                        args += ["--toggle-elim", next(it)]
                        ifelim = 1
                elif value == "3":
                    args += ["--nbisec", next(it)]
        elif token in ("0", "6"):
            args += ["--analyze" if token == "0" else "--analyze-nomap"]
            while (value := next(it)) != "-1":
                if value == "1":
                    args.append("--extrema-txt")
                elif value == "2":
                    args.append("--extrema-pdb")
                elif value == "3":
                    args += ["--discard-min", next(it)]
                elif value == "4":
                    args += ["--discard-max", next(it)]
                elif value in ("6", "66"):
                    args += ["--vtx-pdb" if value == "6" else "--vtx-pdb-conect"]
                    if mapped in (11, 12):
                        args.append(next(it))
                elif value == "7":
                    args.append("--vtx-txt")
                elif value == "8":
                    args.append("--vtx-pqr")
                elif value == "9":
                    args += ["--area-range", f"{next(it)};{next(it)};{next(it)}" +
                             (f";{next(it)}" if mapped in EUNIT else "")]
                elif value == "10":
                    args += ["--dist", next(it)]
                elif value == "11":
                    args += ["--atom-props"] + (["y"] if next(it) == "y" else [])
                elif value == "12":
                    args += ["--frag-props", next(it) + (":y" if next(it) == "y" else "")]
                elif value == "13":
                    args.append("--mapfunc-cube")
                elif value == "14":
                    args += ["--extreme-area", f"{next(it)},{next(it)},{next(it)}"]
                elif value == "15":
                    args.append("--surf-basins")
                elif value == "16":
                    args.append("--tri-pdb")
                elif value in ("18", "19"):
                    args += ["--discard-ext" if value == "18" else "--merge-ext", f"{next(it)}:{next(it)}"]
                elif value == "-2":
                    args.append("--surf-cube")
                elif value == "20":
                    while (field := next(it)) != "-1":
                        if field == "0":
                            files = False
                            while (sub := next(it)) != "-1":
                                if sub in ("4", "5"):
                                    files = True
                                elif sub in ("2", "3"):
                                    next(it)
                            args += ["--contacts"] + (["files"] if files else [])
                        elif field in ("1", "2"):
                            lst, element = next(it), next(it)
                            args += ["--contact-in" if field == "1" else "--contact-out",
                                     f"{lst}:{element}" if element else lst + ":"]
                        elif field == "3":
                            args.append("--element-contacts")
                else:
                    raise ValueError(f"unhandled surface post-processing item {value!r}")
        else:
            raise ValueError(f"unhandled surface menu item {token!r}")
    return args


@register
class P4M6(Suite):
    name = "p4.m6"
    phase, milestone = "P4", "M6"
    description = "surface analysis screen and artifact comparison"
    expected_coverage = {"format": ["wfn", "wfx", "fch", "fchk", "molden", "mwfn"], "periodic": [False]}

    def cases(self, ctx):
        root = ctx.refroot / "experiments" / "2026-12-05_P4R_M6" / "cases"
        if not root.is_dir():
            raise ConfigError(f"{root} not found")
        out = []
        for path in sorted(root.iterdir()):
            if not path.is_dir() or not (path / "in.txt").exists():
                continue
            if ctx.files and path.name not in ctx.files:
                continue
            main = (path / "main.txt").read_text().strip()
            out.append(Case(path.name, {"format": Path(main).suffix.lstrip("."), "command": "surface"}, {"dir": path}))
        return out

    def run(self, ctx, case):
        rec = self.record(ctx, case)
        source = case.data["dir"]
        work = ctx.out / case.id / "cpp"
        work.mkdir(parents=True, exist_ok=True)
        wf = str(ctx.refroot / "Multiwfn_2026.11.29_src_Linux" / "Multiwfn_2026.11.29_bin_Linux" / "examples" /
                 (source / "main.txt").read_text().strip())
        args = ["surface", wf] + args_from_stdin((source / "in.txt").read_text().splitlines())
        proc = ctx.runner.run(args, case.id, cwd=work)
        if proc.returncode:
            rec.error(proc.stderr.strip()[-500:] or f"exit {proc.returncode}")
            return rec
        ref = (source / "ref.out").read_text(errors="replace").splitlines()
        if any("forrtl: severe" in line for line in ref):
            rec.values_reported += 1
            rec.reports.append({"case": case.id, "quantity": "reference", "where": "",
                                "rule": "no_reference_original_aborted"})
            return rec

        def compare(our_lines, ref_lines, quantity):
            diffs, failures = compare_lines(our_lines, ref_lines)
            for diff in diffs:
                finite = numbers.is_number(diff.ref) and not numbers.is_nonfinite(diff.ref) and not diff.ref.startswith("*")
                delta = abs(numbers.value(diff.ours) - numbers.value(diff.ref)) if finite else None
                rec.value(quantity, f"line {diff.ours_line} token {diff.index}", diff.ref, diff.ours,
                          diff.ok, diff=delta, unit=numbers.unit(diff.ref) if finite else None)
            for failure in failures:
                structural_failure(rec, quantity, failure)

        compare(proc.stdout.splitlines(), ref, "screen")
        for name in FILES:
            ref_path, our_path = source / name, work / name
            if not ref_path.exists():
                continue
            if not our_path.exists():
                structural_failure(rec, name, "written by the original but not by openMTF")
                continue
            our_text, ref_text = our_path.read_text(), ref_path.read_text()
            if our_text == ref_text:
                rec.passes(name, len(NUM.findall(ref_text)))
                continue
            our_lines, ref_lines = our_text.splitlines(), ref_text.splitlines()
            compare(our_lines, ref_lines, name)
            nr = sum(bool(NUM.search(line)) for line in ref_lines)
            no = sum(bool(NUM.search(line)) for line in our_lines)
            if nr != no:
                structural_failure(rec, name, f"{no} numeric lines vs {nr} in reference")
        return rec

"""P6-R M1 geometry and structure-tool parity."""
from __future__ import annotations

import json
import os
import re
import subprocess
from pathlib import Path

from ..rules import p6_files, p6_special
from . import Case, ConfigError, Suite, register
from .p4 import structural_failure

EXAMPLES = "Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples"


def fixed_lines(source):
    fixed = {}
    for name in ("bugfix.txt", "illcond.txt"):
        path = source / name
        if not path.exists():
            continue
        for line in path.read_text().splitlines():
            if not line.strip():
                continue
            filename, spec = line.split(":", 1)
            if spec == "*":
                fixed[filename] = "ALL"
            elif spec.startswith("@"):
                section = p6_files.fch_sections((source / filename).read_text())[spec[1:]]
                fixed.setdefault(filename, set()).update(range(section[0], section[1] + 1))
            elif spec.startswith("~"):
                fixed.setdefault(filename, set()).update(
                    i + 1 for i, text in enumerate((source / filename).read_text().splitlines())
                    if text.startswith(spec[1:]))
            else:
                fixed.setdefault(filename, set()).update(int(x) for x in spec.split(","))
    return fixed


def drop_fixed(filename, diffs, fixed):
    if filename not in fixed:
        return diffs, []
    if fixed[filename] == "ALL":
        return [], diffs
    dropped = [x for x in diffs if (m := re.match(r"line (\d+):", x)) and int(m.group(1)) in fixed[filename]]
    return [x for x in diffs if x not in dropped], dropped


def igm_difference_filter(diffs, ref, got, filename, rule):
    ref_lines, got_lines = ref.splitlines(), got.splitlines()
    nat = abs(int(ref_lines[2].split()[0])) if filename.endswith(".cub") else 0
    keep, reported = [], 0
    for diff in diffs:
        match = re.match(r"line (\d+): (\S+) vs (\S+)$", diff)
        if not match:
            keep.append(diff)
            continue
        line_no = int(match.group(1))
        eligible = line_no > 6 + nat if filename.endswith(".cub") else (
            line_no <= len(got_lines) and got_lines[line_no - 1].split()[:1] == [match.group(2)])
        if eligible:
            ours, ref_value = float(p6_files.fnum(match.group(2))), float(p6_files.fnum(match.group(3)))
            if abs(ours) <= rule["near_zero_max"] and abs(ref_value) <= rule["near_zero_max"] \
                    and abs(ours - ref_value) <= rule["abs_tol"]:
                reported += 1
                continue
        keep.append(diff)
    return keep, reported


def zero_sum_screen(ctx, args, inp, mine, diffs):
    if "Dipole" not in "\n".join(mine):
        return diffs, 0
    geom = ctx.runner.json(["geom", inp, "--json-legacy"], "zero_sum_geom")
    atoms = geom["atoms"]
    selection = args[args.index("--props") + 1] if "--props" in args else "all"
    if selection != "all":
        indices = []
        for part in selection.split(","):
            first, _, last = part.partition("-")
            indices += list(range(int(first), int(last or first) + 1))
        atoms = [atoms[i - 1] for i in indices]
    scale = [sum(abs(atom["xyz_bohr"][k] * atom["charge"]) for atom in atoms) for k in range(3)]
    limit = 1e-12 * max(scale)
    keep, reported = [], 0
    for diff in diffs:
        match = re.match(r"line \d+: (\S+) vs (\S+)$", diff)
        if match:
            ours, ref = float(match.group(1)), float(match.group(2))
            if abs(ours) <= limit and abs(ref) <= limit:
                reported += 1
                continue
        keep.append(diff)
    return keep, reported


def compare_screen_block(ctx, source, proc, args, inp, fixed):
    block = (source / "block.txt").read_text().splitlines()
    start, end = block[:2]
    skip = [x for x in (block[2].split("|") if len(block) > 2 else []) if x]
    ref_lines = (source / "ref.out").read_text(errors="replace").splitlines()
    after = start.startswith("AFTER:")
    if after:
        marker = start[len("AFTER:"):]
        i0 = next((i + 1 for i, line in enumerate(ref_lines) if marker in line), None)
    else:
        i0 = next((i for i, line in enumerate(ref_lines) if line.startswith(start)), None)
    if i0 is None:
        return 0, ["screen: block start not found in ref.out"], 0, [], 0
    i1 = next(i for i in range(i0 + 1, len(ref_lines)) if end in ref_lines[i])
    drop_blank = "<blank>" in skip
    segment = ref_lines[i0:i1]
    for item in [x for x in skip if x.startswith("<dropmid:")]:
        marker = item[len("<dropmid:"):-1]
        hits = [i for i, line in enumerate(segment) if marker in line]
        if len(hits) > 1:
            segment = segment[:hits[0]] + segment[hits[-1]:]
    skip = [x for x in skip if x != "<blank>" and not x.startswith("<dropmid:")]
    ref_block = [line for line in segment if not any(x in line for x in skip) and not (drop_blank and not line.strip())]
    ours = proc.stdout.splitlines()
    our_start = block[3] if len(block) > 3 and block[3] else None
    if our_start:
        j0 = next((i for i, line in enumerate(ours) if line.startswith(our_start)), None)
    else:
        j0 = 0 if after else next((i for i, line in enumerate(ours) if line.startswith(start)), None)
    if j0 is None:
        return 0, ["screen: block start not found in our output"], 0, [], 0
    if drop_blank:
        ours = ours[:j0] + [line for line in ours[j0:] if line.strip()]
    if len(block) > 4 and block[4] == "skip_ours":
        ours = ours[:j0] + [line for line in ours[j0:] if not any(x in line for x in skip)]
    mine = ours[j0:j0 + len(ref_block)]
    mine += [""] * (len(ref_block) - len(mine))
    reports = []
    extra_reports = 0
    if "--gtf-eri" in args or "--orb-eri" in args:
        mine, count = p6_special.naive_eri_pi(mine)
        if count:
            reports.append(f"bugfix: {count} ERI values rescaled")
            extra_reports += count - 1
    if "--orb-corres" in " ".join(args):
        mine, count = p6_special.orbcorres_ties(ref_block, mine, str(ctx.out / source.name / "cpp"))
        if count:
            reports.append(f"p6_orbcorres_ties: {count} indices")
            extra_reports += count - 1
    if args[0] == "adndp":
        mine, count = p6_special.adndp_ties(ref_block, mine)
        if count:
            reports.append(f"p6_adndp_ties: {count} rows")
            extra_reports += count - 1
    if our_start and our_start.startswith(" Density of all electrons"):
        count, bad = p6_special.point_report_compare("\n".join(ref_block), "\n".join(mine),
                                                     ctx.tol.section("point_report"))
    else:
        count, bad = p6_files.cmp_text("\n".join(ref_block), "\n".join(mine))
    if bad and args[0] == "grid" and start.startswith(" Coordinate of origin"):
        keep = []
        tie_reported = False
        for diff in bad:
            match = re.match(r"line (\d+): (\S+) vs (\S+)$", diff)
            if match and int(match.group(1)) >= 2 and "Summing up" in ref_block[int(match.group(1)) - 2]:
                ref_value = p6_files.Decimal(p6_files.fnum(match.group(3)))
                our_value = p6_files.Decimal(p6_files.fnum(match.group(2)))
                if abs(our_value - ref_value) <= max(p6_files.unit(match.group(3)), p6_files.Decimal("1e-10") * abs(ref_value)):
                    continue
            ext_line = ref_block[int(match.group(1)) - 1] if match else ""
            if match and ("The minimum is" in ext_line or "The maximum is" in ext_line):
                ref_tokens = [token for token in p6_files.TOK.findall(ext_line) if p6_files.NUM.match(token)]
                our_tokens = [token for token in p6_files.TOK.findall(mine[int(match.group(1)) - 1]) if p6_files.NUM.match(token)]
                if len(ref_tokens) == len(our_tokens) == 4 and ref_tokens[0] == our_tokens[0] and ref_tokens[1:] != our_tokens[1:]:
                    ok, why = p6_special.grid_extreme_tie(inp, args, [float(x) for x in ref_tokens[1:]],
                                                          [float(x) for x in our_tokens[1:]])
                    if ok:
                        if not tie_reported:
                            reports.append(f"p6_grid_extreme_ties: {why}")
                            tie_reported = True
                        continue
                if "The minimum is" in ext_line and "--func" in args and args[args.index("--func") + 1] == "13" \
                        and ref_tokens[1:] == our_tokens[1:]:
                    if p6_special.grid_bound_ok(inp, args, [float(x) for x in ref_tokens[1:]],
                                                float(p6_files.fnum(match.group(2))), float(p6_files.fnum(match.group(3)))):
                        continue
            keep.append(diff)
        bad = keep
    if bad and start.startswith(" Plane equation:"):
        flip = p6_special.plane_flip(ref_block, mine)
        if flip:
            reports.append(f"p6_mpp_plane_normal_sign: {flip}")
            bad = []
    if bad and any("Molecular volume:" in line for line in ref_block):
        bad = p6_special.mc_volume_check(bad, ref_block, mine, source.name)
    if bad and "--hf-energy" in args:
        energy_scale = max([abs(float(p6_files.fnum(token))) for line in ref_block
                            if "(E_" in line and "Hartree" in line
                            for token in p6_files.TOK.findall(line) if p6_files.NUM.match(token)] or [0.0])
        keep, reported = [], 0
        for diff in bad:
            match = re.match(r"line (\d+): (\S+) vs (\S+)$", diff)
            if match and "(E_" in ref_block[int(match.group(1)) - 1] and \
                    abs(float(p6_files.fnum(match.group(2))) - float(p6_files.fnum(match.group(3)))) <= 1e-13 * energy_scale:
                reported += 1
            else:
                keep.append(diff)
        if reported:
            reports.append(f"p6_hf_energy_noise: {reported}")
            extra_reports += reported - 1
        bad = keep
    if bad and ("--gtf-eri" in args or "--orb-eri" in args):
        keep, reported = [], 0
        for diff in bad:
            match = re.match(r"line (\d+):", diff)
            if match and "Two-electron integral is" in ref_block[int(match.group(1)) - 1]:
                reported += 1
            else:
                keep.append(diff)
        if reported:
            reports.append(f"bugfix: {reported} ERI differences")
            extra_reports += reported - 1
        bad = keep
    if bad:
        bad, reported = zero_sum_screen(ctx, args, inp, mine, bad)
        if reported:
            reports.append(f"p6_zero_sum_noise: {reported}")
            extra_reports += reported - 1
    if bad and "--orbloc" in args:
        reports.append(f"p6_lmo_nonunique: screen: {len(bad)} differences")
        extra_reports += max(0, len(bad) - 1)
        bad = []
    if bad and args[0] == "other" and "moment=" in p6_special._actions(args):
        bad, reported = p6_special.moment_noise(bad, mine, inp, args)
        if reported:
            reports.append(f"p6_zero_sum_noise: {reported} moment components")
            extra_reports += reported - 1
    if bad and args[0] == "other" and "fitatm=" in p6_special._actions(args):
        if p6_special.lm_fit_quality((source / "ref.out").read_text(errors="replace"), proc.stdout):
            reports.append(f"p6_lm_fit_quality: {len(bad)} screen values")
            extra_reports += max(0, len(bad) - 1)
            bad = []
    if bad:
        bad, fixed_reports = drop_fixed("screen", bad, fixed)
        reports += [f"screen: bugfix/illcond: {x}" for x in fixed_reports]
    return count, bad, len(ref_block), reports, extra_reports


@register
class P6M1(Suite):
    name = "p6.m1"
    phase, milestone = "P6", "M1"
    run_dir = "2026-12-05_P6R_M1"
    description = "geometry, periodic operations, distance maps, Monte Carlo volume and structure tools"
    expected_coverage = {"format": ["xyz", "cif", "pdb", "mol", "gjf", "wfn", "fch", "mwfn"], "periodic": [True, False]}
    include_prefixes = None
    exclude_prefixes = ()

    def cases(self, ctx):
        root = ctx.refroot / "experiments" / self.run_dir / "cases"
        if not root.is_dir():
            raise ConfigError(f"{root} not found")
        out = []
        for path in sorted(root.iterdir()):
            if not path.is_dir() or not (path / "main.txt").exists():
                continue
            if ctx.files and path.name not in ctx.files:
                continue
            if self.include_prefixes and not path.name.startswith(self.include_prefixes):
                continue
            if path.name.startswith(self.exclude_prefixes):
                continue
            out.append(Case(path.name, {"command": "geom", "status": "reference"}, {"dir": path}))
        return out

    def run(self, ctx, case):
        rec = self.record(ctx, case)
        source = case.data["dir"]
        work = ctx.out / case.id / "cpp"
        work.mkdir(parents=True, exist_ok=True)
        main = (source / "main.txt").read_text().strip()
        inp = main if main.startswith("/") else str(ctx.refroot / EXAMPLES / main)
        if (source / "cpp_main.txt").exists():
            main = (source / "cpp_main.txt").read_text().strip()
            inp = main if main.startswith("/") else str(ctx.refroot / EXAMPLES / main)
        command = (source / "cmd.txt").read_text().strip() if (source / "cmd.txt").exists() else "geom"
        args = [command, inp]
        if (source / "cpp_args.txt").exists():
            args += (source / "cpp_args.txt").read_text().splitlines()
        refs = sorted(path.name for path in source.iterdir() if path.name.startswith("out."))
        for name in refs:
            args += ["--export-" + name.split(".")[1], name]
        output_names = set(refs)
        if (source / "files.txt").exists():
            output_names.update((source / "files.txt").read_text().split())
        for item in source.iterdir():
            if item.name in output_names or item.name in ("cpp", "in.txt", "main.txt", "ref.out", "block.txt",
                                                           "cmd.txt", "cpp_args.txt", "files.txt"):
                continue
            target = work / item.name
            if not target.exists():
                target.symlink_to(item)
            parent_target = work.parent / item.name
            if not parent_target.exists():
                parent_target.symlink_to(item)
        proc = ctx.runner.run(args, case.id, cwd=work)
        (work / "out.txt").write_text(proc.stdout + proc.stderr)
        ref_out = (source / "ref.out").read_text(errors="replace")
        if (source / "expect_error.txt").exists():
            message = (source / "expect_error.txt").read_text().strip()
            ok = proc.returncode != 0 and message in proc.stderr and message in ref_out
            if not ok:
                structural_failure(rec, "expected_error", f"rc={proc.returncode} {proc.stderr.strip()}")
            return rec
        if proc.returncode:
            rec.error(proc.stderr.strip()[-500:] or f"exit {proc.returncode}")
            return rec
        if (source / "files.txt").exists():
            refs += (source / "files.txt").read_text().split()
        fixed = fixed_lines(source)
        p6_special.CLI_PATH[0] = ctx.cli
        failures, reports = [], []
        values = 0
        extra_reports = 0
        lmo_ok = None
        lmo_differs = False
        for item in refs:
            ours_name, ref_name = item.split("=") if "=" in item else (item, item)
            ref = (source / ref_name).read_text(errors="replace")
            got_path = work / ours_name
            if not got_path.exists() and (Path(inp).parent / ours_name).exists():
                got_path = Path(inp).parent / ours_name
            got = got_path.read_text(errors="replace")
            ref, got = [re.sub(r"(?m)^Generated by Multiwfn  Date: .*$", "Generated by Multiwfn  Date: (time)", text)
                        for text in (ref, got)]
            count, diffs = p6_files.cmp_text(ref, got)
            values += count
            diffs, fixed_reports = drop_fixed(ours_name, diffs, fixed)
            reports += [f"{ours_name}: bugfix/illcond: {x}" for x in fixed_reports]
            if ours_name == "new.xyz" and (source / "displace.txt").exists():
                spec = (source / "displace.txt").read_text().split(";")
                spec = (p6_special.str2list(spec[0]), int(spec[1]), float(spec[2]), int(spec[3]))
                geom = ctx.runner.json(["geom", inp, "--json-legacy"], case.id + "_displace_geom")
                names = [line.split()[0] for line in ref.splitlines()[2:2 + len(geom["atoms"])]]
                base = [(names[i], *(x * 0.529177210903 for x in atom["xyz_bohr"])) for i, atom in enumerate(geom["atoms"])]
                problems = p6_special.displacement_check(got, base, spec)
                values += len(base) * 3 * spec[3] - count
                failures += [f"{ours_name}: {x}" for x in problems]
                reports.append("p6_random_displacement")
                continue
            if (ours_name in ("fitdens.txt", "fitparm.txt") or re.match(r"\d{3}_\w+\.txt$", ours_name)) \
                    and args[0] == "other" and "fitatm=" in p6_special._actions(args):
                if p6_special.lm_fit_quality(ref_out, proc.stdout):
                    if diffs:
                        reports.append(f"p6_lm_fit_quality: {ours_name}: {len(diffs)}")
                        extra_reports += len(diffs) - 1
                    continue
            if ours_name in ("integrate.txt", "neg_rhodiff.txt", "zero_rhodiff.txt") and diffs:
                _, diffs, reported = p6_special.fukui_points_rule(ref, got, inp, args)
                if reported:
                    reports.append(f"p6_fukui_shannon_points: {ours_name}: {reported} lines")
                    extra_reports += reported - 1
                failures += [f"{ours_name}: {x}" for x in diffs]
                continue
            if ours_name == "rotate.txt" and diffs:
                _, diffs, reported = p6_special.rotate_normal_flip(ref, got)
                if reported:
                    reports.append(f"p6_mpp_plane_normal_sign: {ours_name}: {reported} frames")
                    extra_reports += reported - 1
                failures += [f"{ours_name}: {x}" for x in diffs]
                continue
            if ours_name == "intpt.txt" and diffs:
                ref_lines, got_lines = ref.splitlines(), got.splitlines()
                keep = []
                for diff in diffs:
                    match = re.match(r"line (\d+): (\S+) vs (\S+)$", diff)
                    if match:
                        line_no = int(match.group(1)) - 1
                        rt, gt = ref_lines[line_no].split(), got_lines[line_no].split()
                        if len(rt) == 6 and gt[5] == match.group(2) and rt[5] == match.group(3) \
                                and abs(float(match.group(2)) - float(match.group(3))) <= 1e-15:
                            continue
                    keep.append(diff)
                diffs = keep
            if args[0] == "igm" and ours_name in ("output.txt", "dg_inter.cub") and diffs:
                rule = ctx.tol.section("report_only.igm_dg_inter")
                if case.id in rule["cases"]:
                    diffs, reported = igm_difference_filter(diffs, ref, got, ours_name, rule)
                    if reported:
                        reports.append(f"{ours_name}: igm_dg_inter: {reported}")
                        extra_reports += reported - 1
                    failures += [f"{ours_name}: {x}" for x in diffs]
                    continue
            if args[0] == "weak" and ours_name in ("output.txt", "func2.cub") and diffs:
                diffs = p6_special.weak_rdg_rule(diffs, ours_name, ref, got, inp, args)
                failures += [f"{ours_name}: {x}" for x in diffs]
                continue
            if args[0] == "grid" and ours_name.endswith(".cub") and diffs:
                diffs, _ = p6_special.grid_cube_rule(diffs, ref, got, inp, args)
                failures += [f"{ours_name}: {x}" for x in diffs]
                continue
            if ours_name == "new.fch" and "--orbloc" in args and ref != got:
                if lmo_ok is None:
                    lmo_ok = p6_special.orbloc_check(str(source), str(work), inp, ctx.cli)
                    rec.extra["lmo_self_check"] = lmo_ok[1]
                failures += [f"lmo: {x}" for x in lmo_ok[2]]
                sections = p6_files.fch_sections(ref)
                lines = set()
                for name in ("Alpha MO coefficients", "Beta MO coefficients", "Alpha Orbital Energies", "Beta Orbital Energies"):
                    if name in sections:
                        lines.update(range(sections[name][0], sections[name][1] + 1))
                rest, reported = [], 0
                for diff in diffs:
                    match = re.match(r"line (\d+):", diff)
                    if match and int(match.group(1)) in lines:
                        reported += 1
                        lmo_differs = True
                    else:
                        rest.append(diff)
                if reported:
                    reports.append(f"p6_lmo_nonunique: {ours_name}: {reported} coefficient/energy values")
                    extra_reports += reported - 1
                rest, rounded = p6_files.matrix_rounding(rest, ref)
                if rounded:
                    reports.append(f"{ours_name}: p6_matrix_rounding: {rounded}")
                    extra_reports += rounded - 1
                failures += [f"{ours_name}: {x}" for x in rest]
                continue
            if ours_name in ("LMOcen.txt", "LMOdip.txt") and lmo_differs and lmo_ok and lmo_ok[0]:
                if diffs:
                    reports.append(f"p6_lmo_nonunique: {ours_name}: {len(diffs)} differences")
                    extra_reports += len(diffs) - 1
                continue
            if ours_name == "biortho.fch":
                rest, reported, check_failures, summary = p6_special.biortho_rule(diffs, ref, got, str(source), str(work))
                if reported:
                    reports.append(f"p6_biortho_orbitals: {summary}")
                    extra_reports += reported - 1
                failures += [f"{ours_name}: {x}" for x in check_failures]
                rest, rounded = p6_files.matrix_rounding(rest, ref)
                if rounded:
                    reports.append(f"{ours_name}: p6_matrix_rounding: {rounded}")
                    extra_reports += rounded - 1
                failures += [f"{ours_name}: {x}" for x in rest]
                continue
            if ours_name == "new.mwfn" and "--fch-no" in args:
                rest, reported, check_failures, summary = p6_special.nos_rule(diffs, ref, got, str(source), str(work), inp)
                if reported:
                    reports.append(f"p6_no_orbitals: {summary}")
                    extra_reports += reported - 1
                failures += [f"{ours_name}: {x}" for x in check_failures + rest]
                continue
            if ours_name.startswith("NOCV_") and ours_name.endswith(".cub") and diffs:
                ref_lines, got_lines = ref.splitlines(), got.splitlines()
                nat = abs(int(ref_lines[2].split()[0]))
                header_ok = len(ref_lines) == len(got_lines) and not p6_files.cmp_text(
                    "\n".join(ref_lines[:6 + nat]), "\n".join(got_lines[:6 + nat]))[1]
                rt = [token for line in ref_lines[6 + nat:] for token in line.split()]
                gt = [token for line in got_lines[6 + nat:] for token in line.split()]
                same = flip = len(rt) == len(gt)
                for a, b in zip(rt, gt):
                    unit = p6_files.unit(a) * p6_files.Decimal("1.0000001")
                    da, db = p6_files.Decimal(p6_files.fnum(a)), p6_files.Decimal(p6_files.fnum(b))
                    same = same and abs(da - db) <= unit
                    flip = flip and abs(da + db) <= unit
                values += len(rt) - count
                if header_ok and (same or flip):
                    reports.append(f"p6_nocv_orbital_sign: {ours_name}: {len(rt)} values")
                    continue
                failures.append(f"{ours_name}: neither equal nor opposite overall sign")
                continue
            if ours_name.endswith(".wfn"):
                diffs, count = p6_files.wfn_coef_rounding(diffs, ref)
                if count:
                    reports.append(f"{ours_name}: p6_matrix_rounding: {count}")
                    extra_reports += count - 1
            elif ours_name.endswith(".47"):
                diffs, count = p6_files.nbo47_rounding(diffs, ref)
                if count:
                    reports.append(f"{ours_name}: p6_matrix_rounding: {count}")
                    extra_reports += count - 1
            elif ours_name.endswith((".fch", ".mwfn")):
                diffs, count = p6_files.matrix_rounding(diffs, ref)
                if ours_name == "AdNDP.mwfn":
                    diffs, extra = p6_files.coeff_rounding(diffs, ref)
                    count += extra
                if count:
                    reports.append(f"{ours_name}: p6_matrix_rounding: {count}")
                    extra_reports += count - 1
            elif ours_name in p6_files.MATPRINT_FILES:
                diffs, count = (p6_files.tri_rounding(diffs, ref) if ours_name == "Fock.txt"
                                else p6_files.matprint_rounding(diffs, ref))
                if count:
                    reports.append(f"{ours_name}: p6_matrix_rounding: {count}")
                    extra_reports += count - 1
            if ours_name == "distmap.txt" and diffs:
                rr = [line.split() for line in ref.splitlines() if line.strip()]
                gg = [line.split() for line in got.splitlines() if line.strip()]
                offsets = {(round(float(g[0]) - float(r[0]), 5), round(float(g[1]) - float(r[1]), 5))
                           for r, g in zip(rr, gg)}
                if len(rr) == len(gg) and len(offsets) == 1:
                    reports.append(f"{ours_name}: p6_distmap_origin_fix: {offsets.pop()}")
                    values -= count
                    count, diffs = p6_files.cmp_text("\n".join(r[2] for r in rr), "\n".join(g[2] for g in gg))
                    values += count
                    diffs, _ = drop_fixed(ours_name, diffs, fixed)
            if ours_name == "out.xyz" and "--plane" in args and diffs:
                flip = p6_special.plane_parallel_flip(str(source), inp, ctx.cli, str(work))
                if flip:
                    reports.append(f"p6_plane_parallel_normal_sign: {flip}")
                    diffs = []
            failures += [f"{ours_name}: {x}" for x in diffs]
        if (source / "block.txt").exists():
            count, diffs, _, screen_reports, screen_extra = compare_screen_block(ctx, source, proc, args, inp, fixed)
            values += count
            failures += [f"screen: {x}" for x in diffs]
            reports += screen_reports
            extra_reports += screen_extra
        rec.values_compared = values
        rec.values_failed = len(failures)
        rec.values_reported = len(reports) + extra_reports
        rec.failures = [{"case": case.id, "quantity": "legacy", "where": "", "reference": "",
                         "openmtf": message, "diff": None, "unit": None} for message in failures]
        rec.reports = [{"case": case.id, "quantity": "legacy", "where": "", "rule": message} for message in reports]
        if failures:
            rec.outcome = "failed"
        return rec

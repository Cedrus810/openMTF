"""P4-M1 grid processing and P4-M2 weak interactions."""
from __future__ import annotations

import math
from pathlib import Path

from .. import numbers
from ..rules.text import NUM, skeleton
from . import Case, ConfigError, Suite, register
from .p4 import structural_failure


def tok_equal(ours, ref):
    if ours == ref:
        return True
    if numbers.is_nonfinite(ours) or numbers.is_nonfinite(ref):
        return False
    try:
        a, b = numbers.value(ours), numbers.value(ref)
    except ValueError:
        return False
    unit = numbers.unit(ref)
    return abs(a - b) <= unit * (1 + 1e-6)


def compare_text(ctx, rec, ref, got, quantity, report_rule=None):
    r, g = ref.split(), got.split()
    if len(r) != len(g):
        structural_failure(rec, quantity, f"token count {len(r)} vs {len(g)}")
        return
    for index, (a, b) in enumerate(zip(g, r)):
        ok = tok_equal(a, b)
        report = None
        if not ok and report_rule:
            try:
                x, y = numbers.value(a), numbers.value(b)
            except ValueError:
                pass
            else:
                rule = ctx.tol.section("report_only.igm_dg_inter")
                if abs(x) <= rule["near_zero_max"] and abs(y) <= rule["near_zero_max"] \
                        and abs(x - y) <= rule["abs_tol"]:
                    report = "igm_dg_inter"
        rec.value(quantity, str(index), b, a, ok, report_only=report)


def compare_report(ctx, rec, ref_text, our_text):
    candidates = {}
    for line in ref_text.splitlines():
        candidates.setdefault(skeleton(line), []).append(line)
    for line in our_text.splitlines():
        if not line.strip():
            continue
        options = candidates.get(skeleton(line))
        if not options:
            structural_failure(rec, "screen", f"no line like: {line.strip()}")
            continue
        best = None
        for candidate in options:
            r, g = candidate.split(), line.split()
            if len(r) != len(g):
                continue
            bad = sum(not tok_equal(a, b) for a, b in zip(g, r))
            if best is None or bad < best[0]:
                best = (bad, r, g)
            if bad == 0:
                break
        if best is None:
            structural_failure(rec, "screen", f"token count differs: {line.strip()}")
            continue
        for index, (a, b) in enumerate(zip(best[2], best[1])):
            rec.value("screen", f"{line.strip()[:40]} [{index}]", b, a, tok_equal(a, b))


def cube_data_start(text):
    lines = text.splitlines()
    natoms = int(lines[2].split()[0])
    if natoms <= 0 or len(lines) <= 6 + natoms:
        raise ValueError("expected a single-field cube with atom records")
    return sum(len(line.split()) for line in lines[:6 + natoms])


def compare_igm_output(ctx, rec, name, filename, ref, got):
    rule = ctx.tol.section("report_only.igm_dg_inter")
    if name not in rule["cases"] or filename not in ("output.txt", "dg_inter.cub"):
        compare_text(ctx, rec, ref, got, filename)
        return
    r, g = ref.split(), got.split()
    if len(r) != len(g):
        structural_failure(rec, filename, f"token count {len(r)} vs {len(g)}")
        return
    scatter = filename == "output.txt"
    start = 0
    if not scatter:
        try:
            start = cube_data_start(ref)
            if cube_data_start(got) != start:
                structural_failure(rec, filename, "cube header length differs")
                return
        except (IndexError, ValueError):
            structural_failure(rec, filename, "invalid cube header")
            return
    for index, (a, b) in enumerate(zip(g, r)):
        ok = tok_equal(a, b)
        report = False
        if not ok and ((scatter and index % 4 == 0) or (not scatter and index >= start)):
            try:
                x, y = numbers.value(a), numbers.value(b)
            except ValueError:
                pass
            else:
                report = (abs(x) <= rule["near_zero_max"] and abs(y) <= rule["near_zero_max"]
                          and abs(x - y) <= rule["abs_tol"])
        rec.value(filename, str(index), b, a, ok, report_only="igm_dg_inter" if report else None)

C = {'rho_00_export': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '0', '--export', 'out.cub']), 'rho_01_allpoints': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '1']), 'rho_02_xy': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '2', '--value', '0.52']), 'rho_03_yz': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '3', '--value', '-1.2']), 'rho_04_xz': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '4', '--value', '0.7']), 'rho_05_avgxy': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '5', '--range', '-1.0,1.5']), 'rho_06_avgyz': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '6', '--range', '-2,2']), 'rho_07_avgxz': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '7', '--range', '-1.5,1.5']), 'rho_08_atomplane': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '8', '--atoms', '1,2,7']), 'rho_09_proj_xy': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '9', '--points', '0,0,0,1,0,0.5,0,1,0.3', '--tol', '0']), 'rho_09_noproj': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '9', '--points', '0,0,0,1,0,0.5,0,1,0.3', '--tol', '0', '--no-project']), 'rho_09_steep': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '9', '--points', '0,0,0,0,1,0,0.1,0,1', '--tol', '0.2']), 'rho_09_steep_ab_pos': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '9', '--points', '0,0,0,0,1,0.2,0.1,0,1', '--tol', '0']), 'rho_09_steep_ab_neg': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '9', '--points', '0,0,0,0,1,-0.2,0.1,0,1', '--tol', '0']), 'rho_10_range': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '10', '--range', '0.5,0.9']), 'rho_10_same': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '10', '--range', '0.1,0.1']), 'rho_12_map': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '12', '--value', '0.05', '--value2', '4', '--file2', '/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/laplacian.cub']), 'rho_13_outside': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '13', '--value', '1.3', '--value2', '100', '--atoms', '1,3-5', '--export', 'out.cub']), 'rho_13_inside': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '13', '--value', '-1.0', '--value2', '-5', '--atoms', '1-12', '--export', 'out.cub']), 'rho_14_overlap': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '14', '--value', '1.5', '--value2', '0', '--frag1', '1,2', '--frag2', '3,7', '--export', 'out.cub']), 'rho_15_setrange': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '15', '--range', '0.1,0.3', '--value2', '9', '--export', 'out.cub']), 'rho_16_scale_auto': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '16', '--range', '0,0', '--range2', '0,255', '--export', 'out.cub']), 'rho_16_scale': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '16', '--range', '0.01,0.5', '--range2', '-1,1', '--export', 'out.cub']), 'rho_17_all': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '17', '--region', '0']), 'rho_17_rect': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '17', '--region', '1', '--vrange', '0.01,10']), 'rho_17_cyl': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '17', '--region', '2', '--cyl', '0,0,-1.5,0,0,1.5,2.1']), 'rho_17_sph': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '17', '--region', '3', '--vrange', '-1,0.2', '--sphere', '1.0,0.5,-0.1,2.5']), 'rho_18_z': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '18', '--dir', 'Z', '--interp', '1,0.3', '--interp', '3,-1.0']), 'rho_18_x_sub': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '18', '--dir', 'X', '--range', '-2,2']), 'rho_18_y': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '18', '--dir', 'Y', '--interp', '2,2.2']), 'rho_19_nowrap': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '19', '--fractions', '0.4,-0.3,0', '--export', 'out.cub']), 'rho_19_wrap': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '19', '--fractions', '0.4,-0.3,0', '--wrap', '--export', 'out.cub']), 'rho_20_dup_grid': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '20', '--dup', '2,1,3', '--export', 'out.cub']), 'rho_20_dup_atoms': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '20', '--dup', '2,2,1', '--dup-atoms', '--export', 'out.cub']), 'sk_00_export': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/skew.cub', ['--option', '0', '--export', 'out.cub']), 'sk_01_allpoints': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/skew.cub', ['--option', '1']), 'sk_02_nonortho': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/skew.cub', ['--option', '2', '--value', '0']), 'sk_09_proj': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/skew.cub', ['--option', '9', '--points', '0,0,0,1,0,0.5,0,1,0.3', '--tol', '0']), 'sk_10_range': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/skew.cub', ['--option', '10', '--range', '-0.2,0.3']), 'sk_11_20_Y': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/skew.cub', ['--option', '11', '--calc', '20', '--var', 'Y', '--export', 'out.cub']), 'sk_11_02_file': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/skew.cub', ['--option', '11', '--calc', '2', '--file2', '/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/skew2.cub', '--export', 'out.cub']), 'sk_11_inconsistent': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/skew.cub', ['--option', '11', '--calc', '2', '--file2', '/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub']), 'sk_12_map': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/skew.cub', ['--option', '12', '--value', '0.2', '--value2', '30', '--file2', '/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/skew2.cub']), 'sk_13_outside': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/skew.cub', ['--option', '13', '--value', '1.2', '--value2', '7', '--atoms', '1', '--export', 'out.cub']), 'sk_17_all': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/skew.cub', ['--option', '17', '--region', '0']), 'sk_17_sph': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/skew.cub', ['--option', '17', '--region', '3', '--sphere', '0,0,0,1.0']), 'sk_18_z': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/skew.cub', ['--option', '18', '--dir', 'Z']), 'sk_18_x_err': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/skew.cub', ['--option', '18', '--dir', 'X']), 'sk_20_dup': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/skew.cub', ['--option', '20', '--dup', '1,2,2', '--export', 'out.cub']), 'rho_11_01_const': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '11', '--calc', '1', '--value', '0.1', '--export', 'out.cub']), 'rho_11_03_const': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '11', '--calc', '3', '--value', '0.25', '--export', 'out.cub']), 'rho_11_05_const': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '11', '--calc', '5', '--value', '2.5', '--export', 'out.cub']), 'rho_11_07_const': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '11', '--calc', '7', '--value', '5.2', '--export', 'out.cub']), 'rho_11_09_const': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '11', '--calc', '9', '--value', '1.3', '--export', 'out.cub']), 'rho_11_02_file': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '11', '--calc', '2', '--file2', '/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/laplacian.cub', '--export', 'out.cub']), 'rho_11_04_file': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '11', '--calc', '4', '--file2', '/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/laplacian.cub', '--export', 'out.cub']), 'rho_11_06_file': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '11', '--calc', '6', '--file2', '/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/laplacian.cub', '--export', 'out.cub']), 'rho_11_10_file': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '11', '--calc', '10', '--file2', '/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/laplacian.cub', '--export', 'out.cub']), 'rho_11_11_file': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '11', '--calc', '11', '--file2', '/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/laplacian.cub', '--export', 'out.cub']), 'rho_11_12_file': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '11', '--calc', '12', '--file2', '/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/laplacian.cub', '--export', 'out.cub']), 'rho_11_19_file': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '11', '--calc', '19', '--file2', '/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/laplacian.cub', '--export', 'out.cub']), 'rho_11_21_file': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '11', '--calc', '21', '--file2', '/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/laplacian.cub', '--export', 'out.cub']), 'rho_11_22_file': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '11', '--calc', '22', '--file2', '/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/laplacian.cub', '--export', 'out.cub']), 'rho_11_18_file': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '11', '--calc', '18', '--file2', '/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/laplacian.cub', '--value', '0.4', '--export', 'out.cub']), 'rho_11_13_func': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '11', '--calc', '13', '--export', 'out.cub']), 'rho_11_14_func': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '11', '--calc', '14', '--export', 'out.cub']), 'rho_11_15_func': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '11', '--calc', '15', '--export', 'out.cub']), 'rho_11_16_func': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '11', '--calc', '16', '--export', 'out.cub']), 'rho_11_17_func': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '11', '--calc', '17', '--export', 'out.cub']), 'rho_11_20_X': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '11', '--calc', '20', '--var', 'X', '--export', 'out.cub']), 'rho_11_20_Y': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '11', '--calc', '20', '--var', 'Y', '--export', 'out.cub']), 'rho_11_20_Z': ('/home/kasuga/scratch/openMTF_p0/experiments/2026-12-04_P4R_M1/gen/density.cub', ['--option', '11', '--calc', '20', '--var', 'Z', '--export', 'out.cub'])}

ERRORS = {'sk_02_nonortho': 'only available for orthogonal grid', 'sk_11_inconsistent': 'inconsistent', 'sk_18_x_err': 'To integrate along X axis'}

OPT = {'nci': '1', 'ncipro': '2', 'iri': '4', 'dori': '5'}

POST = {'A': ['--scatter', '--cubes'], 'B': ['--set-within', '-0.02,0.02,50', '--cubes'], 'C': ['--set-outside', '-0.01,0.01,7', '--f2-range', '0.3,0.5'], 'R': ['--set-within', '-0.02,0.02,50', '--restore', '--cubes'], 'D': ['--screen-covalent', '--cubes']}

IGM = {'igmPD_igm_A': ['--type', '1', '--frag', '1-13', '--frag', 'c', '--sl2r', '1', '--scatter', '--cubes', '--pairs', '1,2', '--pair-grid', '1', '--pdb'], 'igmPD_igmpro_A': ['--type', '1', '--frag', '1-13', '--frag', 'c', '--sl2r', '2', '--scatter', '--cubes'], 'igmPD_migm_A': ['--type', '-1', '--frag', '1-13', '--frag', 'c', '--sl2r', '1', '--scatter', '--cubes', '--pairs', '1,2', '--pair-grid', '2', '--pdb'], 'igmPD_igmh_A': ['--type', '2', '--frag', '1-13', '--frag', 'c', '--scatter', '--cubes', '--pairs', '1,2', '--pair-grid', '2', '--pdb'], 'igmPD_igmh_B': ['--type', '2', '--frag', '1-13', '--frag', 'c', '--screen-intra', '-0.12,0.08', '--set-dg', '-0.04,-0.025,0', '--set-dginter', '-0.05,0.01,0.5', '--cubes', '--scatter'], 'igmPD_igm_3frag': ['--type', '1', '--frag', '1-6', '--frag', '7-13', '--frag', 'c', '--sl2r', '1', '--pairs', '2,3', '--pair-grid', '1', '--scatter'], 'igmH2O_igmh_A': ['--type', '2', '--frag', '1', '--frag', '2', '--frag', '3', '--scatter', '--cubes', '--pairs', '1,3', '--pair-grid', '2', '--pdb'], 'igmH2O_igm_a': ['--type', '1', '--frag', 'a', '--sl2r', '2', '--scatter', '--cubes'], 'igmO2_igmh_A': ['--type', '2', '--frag', '1', '--frag', '2', '--scatter', '--cubes', '--pairs', '1,2', '--pair-grid', '2', '--pdb'], 'igmO2_migm_A': ['--type', '-1', '--frag', '1', '--frag', '2', '--sl2r', '2', '--scatter', '--cubes']}

VDW = {'vdwPhenolDimer_C': ['--probe', '6', '--cubes'], 'vdwH2O_C': ['--probe', '6', '--cubes'], 'vdwH2O_Ar': ['--probe', '18', '--cubes']}

TRAJ = {'anci_all': ['--frames', '1,4', '--scatter', '--cubes', '--tfi', '--avgdens']}

AIGM = {'aigm_all': ['--type', '1'], 'amigm_all': ['--type', '-1']}

AIGM_POST = ['--frag', '1-3', '--frag', 'c', '--scatter', '--cubes', '--avgrdg', '--tfi', '--std']


@register
class P4M1(Suite):
    name = "p4.m1"
    phase, milestone = "P4", "M1"
    description = "grid processing options 0-20 against archived files and screen output"
    expected_coverage = {"format": ["cub"], "periodic": [False]}

    def cases(self, ctx):
        root = ctx.refroot / "experiments" / "2026-12-04_P4R_M1" / "cases"
        if not root.is_dir():
            raise ConfigError(f"{root} not found")
        return [Case(name, {"format": "cub", "command": "gridproc"}, {"name": name})
                for name in sorted(C) if not ctx.files or name in ctx.files]

    def run(self, ctx, case):
        rec = self.record(ctx, case)
        name = case.id
        source = ctx.refroot / "experiments" / "2026-12-04_P4R_M1" / "cases" / name
        work = ctx.out / case.id / "cpp"
        work.mkdir(parents=True, exist_ok=True)
        main_file, args = C[name]
        if not Path(main_file).exists():
            main_file = str(ctx.refroot / "experiments" / "2026-12-04_P4R_M1" / "gen" / Path(main_file).name)
        proc = ctx.runner.run(["gridproc", main_file] + args, case.id, cwd=work)
        ref_out = (source / "ref.out").read_text(errors="replace")
        if name in ERRORS:
            message = ERRORS[name]
            ok = proc.returncode != 0 and message in proc.stderr and message in ref_out
            if not ok:
                structural_failure(rec, "expected_error", f"rc={proc.returncode} {proc.stderr.strip()}")
            return rec
        if proc.returncode:
            rec.error(proc.stderr.strip()[-500:] or f"exit {proc.returncode}")
            return rec
        for path in sorted(source.iterdir()):
            if path.name in ("in.txt", "main.txt", "ref.out", "cpp") or not path.is_file():
                continue
            our_path = work / path.name
            if not our_path.exists():
                structural_failure(rec, path.name, "missing in openMTF output")
                continue
            compare_text(ctx, rec, path.read_text(), our_path.read_text(), path.name)
        for path in work.iterdir():
            if path.name not in {item.name for item in source.iterdir()}:
                structural_failure(rec, path.name, "written by openMTF only")
        compare_report(ctx, rec, ref_out, proc.stdout)
        return rec


@register
class P4M2(Suite):
    name = "p4.m2"
    phase, milestone = "P4", "M2"
    description = "weak interactions, IGM/aIGM/ANI and vdW potentials with scoped dg_inter roundoff reports"
    expected_coverage = {"format": ["wfn", "wfx", "fch", "fchk", "molden", "mwfn"], "periodic": [False]}

    def cases(self, ctx):
        root = ctx.refroot / "experiments" / "2026-12-04_P4R_M2" / "cases"
        if not root.is_dir():
            raise ConfigError(f"{root} not found")
        out = []
        for path in sorted(root.iterdir()):
            if not path.is_dir() or not (path / "main.txt").exists():
                continue
            if ctx.files and path.name not in ctx.files:
                continue
            out.append(Case(path.name, {"format": Path((path / "main.txt").read_text().strip()).suffix.lstrip("."),
                                        "command": "weak"}, {"dir": path}))
        return out

    def run(self, ctx, case):
        rec = self.record(ctx, case)
        name, source = case.id, case.data["dir"]
        work = ctx.out / case.id / "cpp"
        work.mkdir(parents=True, exist_ok=True)
        main_file = (source / "main.txt").read_text().strip()
        gen = ctx.refroot / "experiments" / "2026-12-04_P4R_M2" / "gen" / main_file
        examples = ctx.refroot / "Multiwfn_2026.11.29_src_Linux" / "Multiwfn_2026.11.29_bin_Linux" / "examples" / main_file
        if name in AIGM:
            args = ["aigm", str(gen), "--grid-quality", "1", "--nthreads", "8"] + AIGM[name] + AIGM_POST
        elif name in TRAJ:
            args = ["anci", str(gen), "--grid-quality", "1", "--nthreads", "8"] + TRAJ[name]
        elif name in VDW:
            args = ["vdwpot", str(examples), "--grid-quality", "1", "--nthreads", "8"] + VDW[name]
        elif name in IGM:
            args = ["igm", str(examples), "--grid-quality", "1", "--nthreads", "8"] + IGM[name]
        else:
            mol, kind, post = name.split("_")
            args = ["weak", str(examples), "--option", OPT[kind], "--grid-quality", "1", "--nthreads", "8"] + POST[post]
        proc = ctx.runner.run(args, case.id, cwd=work)
        if proc.returncode:
            rec.error(proc.stderr.strip()[-500:] or f"exit {proc.returncode}")
            return rec
        for path in sorted(source.iterdir()):
            if path.name in ("in.txt", "main.txt", "ref.out", "cpp") or path.suffix == ".ini" or not path.is_file():
                continue
            our_path = work / path.name
            if not our_path.exists():
                structural_failure(rec, path.name, "missing")
                continue
            if name in IGM or path.name in ("output.txt", "dg_inter.cub"):
                compare_igm_output(ctx, rec, name, path.name, path.read_text(), our_path.read_text())
            else:
                compare_text(ctx, rec, path.read_text(), our_path.read_text(), path.name)
        compare_report(ctx, rec, (source / "ref.out").read_text(errors="replace"), proc.stdout)
        return rec

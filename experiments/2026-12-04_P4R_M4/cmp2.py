"""P4-R M4 comparison with the confirmed point-report criterion for CP properties.

- Screen text and CPs.txt / bpcp.txt / surpath.txt / paths.txt: cmp.py rule (skeleton matching, one printed unit).
- CPprop.txt and the screen block of 7 -> N: each CP block is a menu-1 point report, compared with the confirmed
  [point_report] criterion of refdata/tolerances.toml (same code path as tools/parity/p2_point_report_parity.py:
  eigenvectors by reconstruction, gradient/Hessian scale bound 1e-14 x max(rho, |component|), scalars 2 units, IRI/RDG/
  orbital values etc. by the [p2_functions] scale bounds).
- paths.txt coordinates and CPprop.txt semianalytical Hessians use the scoped P4 rules in tolerances.toml.
usage: cmp2.py CASES_DIR CLI [NAME ...]"""
import math
import os
import re
import sys
import tomllib
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, "/home/ruigengji/openMTF/tools/parity")
import cmp as C  # noqa: E402
import p2_parity  # noqa: E402
from p2_point_report_parity import parse_num, tokens  # noqa: E402

EX = "/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples"
with (HERE.parents[1] / "refdata" / "tolerances.toml").open("rb") as f:
    RULES = tomllib.load(f)
REL_PATH = Decimal(str(RULES["p4_paths"]["point_rel_tol"]))
REL_PATH_PBC = Decimal(str(RULES["p4_paths"]["periodic_point_rel_tol"]))  # P6-R M5 periodic cases (pbc.txt)
FLOOR_PBC = Decimal(str(RULES["p4_paths"]["periodic_scale_floor_bohr"]))
CP_HESSIAN = RULES["p4_cp_hessian"]
SOURCE_TOL = RULES["report_only"]["p4_cp_source_coincidence"]["position_tol_bohr"]
CP_ID = re.compile(r"^\s*-+\s+CP\s+(\d+),\s+Type\s+(\([^)]+\))", re.M)
SCALAR_FN = {"Interaction region indicator (IRI)": 24, "Reduced density gradient (RDG)": 13,
             "Delta-g (under promolecular approximation)": 22, "Delta-g (under Hirshfeld partition)": 23,
             "Spin density of electrons": 5, "Norm of gradient is": 2, "Corr. hole for alpha, ref.": 17}


def compare_block(rtext, otext, cli, wf, p, hessian_reports=None, source_reports=None, ref_p=None):
    """Return list of failure strings for one point-report block (P2 [point_report] criterion)."""
    rt, ot = tokens(rtext), tokens(otext)
    if len(rt) != len(ot):
        return [f"{len(ot)} numbers vs {len(rt)} in reference"]
    rho_ours = next((abs(parse_num(t)[0]) for t, cat, _ in ot if cat == "rho"), 0.0)
    scales = {}
    for cat in ("grad", "hessian"):
        vals = [abs(parse_num(t)[0]) for t, c, _ in ot if c == cat and t.upper() != "NAN"]
        scales[cat] = max([rho_ours] + vals)
    hessian_tokens = [j for j, (_, cat, _) in enumerate(rt) if cat == "hessian"]
    off_diagonal = {j for i, j in enumerate(hessian_tokens) if i // 3 != i % 3}
    hessian_scale = 0.0
    if hessian_reports is not None and len(hessian_tokens) == 9:
        values = [abs(parse_num(t[j][0])[0]) for t in (rt, ot) for j in hessian_tokens]
        if all(math.isfinite(x) for x in values):
            hessian_scale = max(values)
    eigen_ok = set()
    for start in range(0, len(rt) - 8):
        if rt[start][1] != "eigenvector" or (start > 0 and rt[start - 1][1] == "eigenvector"):
            continue
        if any(rt[start + q][1] != "eigenvector" for q in range(9)):
            continue
        ls = start - 3
        if ls < 0 or any(rt[ls + q][1] != "eigenvalue" for q in range(3)):
            continue
        rlam = [parse_num(rt[ls + q][0])[0] for q in range(3)]
        olam = [parse_num(ot[ls + q][0])[0] for q in range(3)]
        if any(abs(olam[q] - rlam[q]) > parse_num(rt[ls + q][0])[1] for q in range(3)):
            continue
        rv = [parse_num(rt[start + q][0])[0] for q in range(9)]
        ov = [parse_num(ot[start + q][0])[0] for q in range(9)]
        orth = max(abs(sum(ov[3 * i + a] * ov[3 * i + b] for i in range(3)) - (a == b)) for a in range(3) for b in range(3))
        if orth > 1e-8:
            continue

        def rec(v, lam):
            return [[sum(v[3 * i + k] * lam[k] * v[3 * j + k] for k in range(3)) for j in range(3)] for i in range(3)]
        rr, oo = rec(rv, rlam), rec(ov, olam)
        scale = max(abs(x) for row in rr for x in row)
        if max(abs(oo[i][j] - rr[i][j]) for i in range(3) for j in range(3)) <= max(1e-12, 3e-10 * scale):
            eigen_ok.update(range(start, start + 9))
    fails = []
    for j, ((a, cat, label), (b, _, _)) in enumerate(zip(rt, ot)):
        if j in eigen_ok:
            continue
        if a.upper() == "NAN" or b.upper() == "NAN":
            if a.upper() != b.upper():
                fails.append(f"{label}: ours {b} ref {a}")
            continue
        rv, unit = parse_num(a)
        ov, _ = parse_num(b)
        diff = abs(ov - rv)
        ok = diff <= unit * (2 if cat == "scalar" else 1) * (1 + 1e-6)
        if not ok and cat == "stress":
            ok = diff <= 2e-17
        if not ok and cat in scales:
            ok = diff <= 1e-14 * scales[cat]
        if not ok and hessian_scale and j in off_diagonal:
            if (max(abs(rv), abs(ov)) <= CP_HESSIAN["near_zero_rel"] * hessian_scale
                    and diff <= CP_HESSIAN["error_rel"] * hessian_scale):
                hessian_reports.append(diff / hessian_scale)
                ok = True
        if (not ok and label == "Source function, ref." and source_reports is not None and ref_p is not None
                and max(abs(x) for x in ref_p) <= SOURCE_TOL):  # CP coincides with the reference point (0,0,0)
            source_reports.append(f"ours {b} ref {a}")
            ok = True
        if not ok and cat == "scalar":
            fn = SCALAR_FN.get(label)
            orb = 1
            m = re.match(r"Wavefunction value for orbital\s+(\d+)", label or "")
            if m:
                fn, orb = 4, int(m.group(1))
            if fn is not None:
                ok = diff <= p2_parity.scale_bound(cli, wf, list(p), fn, orb)
        if not ok:
            fails.append(f"{cat} {label}: ours {b} ref {a} ({diff / unit if unit else math.inf:.1f} units)")
    return fails


def cpprop_blocks(text):
    """CP blocks of CPprop.txt -> list of (position, report text after the two Position lines)."""
    out = []
    for blk in re.split(r"^ -+   CP\s+\d+,", text, flags=re.M)[1:]:
        m = re.search(r"Position \(Bohr\):\s+(\S+)\s+(\S+)\s+(\S+)", blk)
        rest = blk.split("Position (Angstrom):", 1)[1].split("\n", 1)[1]
        out.append(([float(m.group(k)) for k in (1, 2, 3)], rest))
    return out


def screen_blocks(text):
    """7 -> N screen blocks: text after ' CP type:' line up to the next menu title."""
    out = []
    for m in re.finditer(r"Position \(Bohr\):\s+(\S+)\s+(\S+)\s+(\S+)\n.*\n CP type:[^\n]*\n", text):
        rest = text[m.end():]
        rest = re.split(r"================ Topology analysis| Note: Unless otherwise specified", rest)[0]
        out.append(([float(m.group(k)) for k in (1, 2, 3)], rest))
    return out


def path_blocks(p):
    """paths.txt -> {path index: [coordinate token triples]}"""
    out, cur = {}, None
    for l in Path(p).read_text().splitlines():
        t = l.split()
        if not t:
            continue
        if t[:2] == ["Path", "index:"]:
            cur = int(t[2])
            out[cur] = []
        elif cur is not None and len(t) == 3:
            out[cur].append(t)
    return out


def path_ends(text):
    """screen path summary: {path index: (cp1, type1, cp2, type2)}"""
    return {int(m.group(1)): m.group(2, 3, 4, 5) for m in
            re.finditer(r"^\s*#\s*(\d+)\s+CP:\s*(\d+)\s*(\(\S+\))\s*--->\s*CP:\s*(\d+)\s*(\(\S+\))", text, re.M)}


def compare_paths_periodic(op, rp, ours_t, ref_t):
    """[p4_paths] with periodic_point_rel_tol and the scale floor; a path whose point count differs, or with points beyond
    the tolerance, is only reported when its start/end CPs and their types are the same on both sides (tolerances.toml,
    user 2026-12-07)."""
    bo, br = path_blocks(op), path_blocks(rp)
    eo, er = path_ends(ours_t), path_ends(ref_t)
    worst, strict, failures, reported = Decimal(0), 0, [], []
    if sorted(bo) != sorted(br):
        return 0, worst, ["paths.txt: path indices differ"], []
    for k in sorted(br):
        a, b = bo[k], br[k]
        if len(a) != len(b):
            if k in eo and eo.get(k) == er.get(k):
                reported.append(k)
            else:
                failures.append(f"paths.txt path {k}: {len(a)} points vs {len(b)}, ends {eo.get(k)} vs {er.get(k)}")
            continue
        pf = []
        for ta, tb in zip(a, b):
            coords = [C.val(t) for t in ta + tb]
            sc = max([abs(x) for x in coords[3:]] + [FLOOR_PBC])
            for x, y, token in zip(coords[:3], coords[3:], tb):
                d = abs(x - y)
                u = C.unit(token)
                if d > u:
                    strict += 1
                    worst = max(worst, d / sc)
                    if d > max(u, REL_PATH_PBC * sc):
                        pf.append(f"paths.txt path {k}: ours {x} ref {y}")
        if pf and k in eo and eo.get(k) == er.get(k):
            reported.append(k)
        else:
            failures += pf
    return strict, worst, failures, reported


NEAR_NUCLEUS_BOHR = 1e-5
_NUCLEI = {}


def near_nucleus(wf, p):
    """[report_only.p4_cp_near_nucleus] (user 2026-12-09, "核附近 CP 只报告"): distance (Bohr) from the CP to the nearest
    nucleus, nearest periodic image included. Quantities of CPprop.txt at such CPs depend on the last bits of the CP
    position (Delta-g, gradients of steep functions) and are reported only."""
    import itertools
    if wf not in _NUCLEI:
        sys.path.insert(0, "/home/kasuga/scratch/openMTF_build/python")
        import openmtf
        w = openmtf.load(wf)
        cell = getattr(w, "cell", None)
        V = [list(map(float, v)) for v in cell["vectors_bohr"]] if cell else None
        _NUCLEI[wf] = ([list(map(float, c)) for c in w.coords_bohr], V)
    nuc, V = _NUCLEI[wf]
    shifts = [[0.0, 0.0, 0.0]] if not V else [[i * V[0][c] + j * V[1][c] + l * V[2][c] for c in range(3)]
                                               for i, j, l in itertools.product((-1, 0, 1), repeat=3)]
    return min(math.dist(p, [a[c] + t[c] for c in range(3)]) for a in nuc for t in shifts)


def wall_cps(d, wf):
    """[report_only.p6_topo_wall_cp]: CPs whose coordinates (CPs.txt, Bohr) differ by one lattice vector, same type"""
    import itertools
    sys.path.insert(0, "/home/kasuga/scratch/openMTF_build/python")
    import openmtf
    V = openmtf.load(wf).cell["vectors_bohr"]
    def cps(p):
        out = {}
        if not os.path.exists(p):
            return out
        for l in open(p).read().splitlines():
            t = l.split()
            if len(t) == 5 and t[0].isdigit():
                out[int(t[0])] = ([float(x) for x in t[1:4]], t[4])
        return out
    co, cr = cps(os.path.join(d, "cpp", "CPs.txt")), cps(os.path.join(d, "CPs.txt"))
    wall = {}
    for k in set(co) & set(cr):
        (o, to), (r, tr) = co[k], cr[k]
        if to != tr or max(abs(x - y) for x, y in zip(o, r)) <= 2e-6:
            continue
        for i, j, l in itertools.product((-1, 0, 1), repeat=3):
            t = [i * V[0][c] + j * V[1][c] + l * V[2][c] for c in range(3)]
            if max(abs(o[c] - r[c] - t[c]) for c in range(3)) <= 2e-6:
                wall[k] = (o, r)
                break
    return wall


def compare_paths(op, rp):
    ol, rl = ([l.split() for l in Path(p).read_text().splitlines() if l.strip()] for p in (op, rp))
    if len(ol) != len(rl):
        return 0, Decimal(0), ["paths.txt: nonempty line counts differ"]
    worst, strict, failures = Decimal(0), 0, []
    for line, (a, b) in enumerate(zip(ol, rl), 1):
        if len(b) != 3 or b[:2] == ["Path", "index:"]:
            if a != b:
                failures.append(f"paths.txt line {line}: path metadata differs")
            continue
        if len(a) != 3 or any(x.startswith("*") or not C.NUM.fullmatch(x) for x in a + b):
            failures.append(f"paths.txt line {line}: expected three coordinates")
            continue
        coords = [C.val(t) for t in a + b]
        if not all(x.is_finite() for x in coords):
            failures.append(f"paths.txt line {line}: nonfinite coordinate")
            continue
        sc = max(abs(x) for x in coords[3:])
        for x, y, token in zip(coords[:3], coords[3:], b):
            d = abs(x - y)
            u = C.unit(token)
            if d > u:
                strict += 1
                worst = max(worst, d / sc if sc else Decimal("Infinity"))
                if d > max(u, REL_PATH * sc):
                    failures.append(f"paths.txt line {line}: ours {x} ref {y}")
    return strict, worst, failures


def plane_sign_rule(fails, ours, ref):
    """[report_only.p4_fitted_plane_normal_sign] (21 with a fitted plane): the normal and the directional gradient flip
    sign, the probes below/above swap, centre point, density and curvature agree; failures of these lines are moved
    to the report list. Explicitly given directions are not touched (the normal must be exactly reversed)."""
    rep, keep = [], list(fails)
    oi = [i for i, l in enumerate(ours) if "X,Y,Z of unit direction vector is" in l]
    ri = [i for i, l in enumerate(ref) if "X,Y,Z of unit direction vector is" in l]
    for i, j in zip(oi, ri):
        tn, rn = C.NUM.findall(ours[i]), C.NUM.findall(ref[j])
        neg = lambda t: t[1:] if t.startswith("-") else "-" + t
        if not all(C.cmp_tokens(neg(a), b)[0] for a, b in zip(tn, rn)):
            continue
        ok = C.cmp_tokens(neg(C.NUM.findall(ours[i + 2])[0]), C.NUM.findall(ref[j + 2])[0])[0]
        for q in (1, 3):  # density, curvature
            ok = ok and C.cmp_tokens(C.NUM.findall(ours[i + q])[0], C.NUM.findall(ref[j + q])[0])[0]
        oc = [C.NUM.findall(ours[i + q]) for q in (6, 7, 8)]  # centre, below, above (after the BTW line)
        rc = [C.NUM.findall(ref[j + q]) for q in (6, 7, 8)]
        for oo, rr in ((oc[0], rc[0]), (oc[1], rc[2]), (oc[2], rc[1])):  # centre; below <-> above
            ok = ok and len(oo) == 3 and all(C.cmp_tokens(a, b)[0] for a, b in zip(oo, rr))
        if ok:
            lines = [ours[i + q].strip() for q in (0, 2, 7, 8)]
            moved = [f for f in keep if any(f.endswith(l) for l in lines)]
            keep = [f for f in keep if f not in moved]
            rep += moved
    return keep, rep


def main():
    cases, cli = sys.argv[1], sys.argv[2]
    names = sys.argv[3:] or sorted(os.listdir(cases))
    C.FILES = ("CPs.txt", "paths.txt", "bpcp.txt", "surpath.txt")
    tot_v = tot_f = tot_cp = tot_cpf = 0
    path_worst = Decimal(0)
    total_path_strict = total_path_fail = total_hessian_reports = total_source = total_plane = total_nucleus = 0
    for n in names:
        d = os.path.join(cases, n)
        r = C.compare_case(d)
        if r is None:
            continue
        nval, fails = r
        wf = os.path.join(EX, open(os.path.join(d, "main.txt")).read().strip())
        # screen lines inside 7 -> N blocks are judged by the point-report criterion instead
        ours_t = open(os.path.join(d, "cpp", "out.txt")).read()
        ref_t = open(os.path.join(d, "ref.out"), errors="replace").read()
        sb_o, sb_r = screen_blocks(ours_t), screen_blocks(ref_t)
        if sb_o:
            block_lines = set()
            for _, t in sb_o:
                block_lines.update(l.strip() for l in t.split("\n") if l.strip())
            fails = [f for f in fails if not any(f.endswith(l) or l in f for l in block_lines)]
        cpf = []
        hessian_reports, source_reports, nucleus_reports = [], [], []
        for (p, ot), (_, rt) in zip(sb_o, sb_r):
            cpf += [f"screen CP block: {x}" for x in compare_block(rt, ot, cli, wf, p)]
        rp, op = os.path.join(d, "CPprop.txt"), os.path.join(d, "cpp", "CPprop.txt")
        if os.path.exists(rp):
            ours_cp, ref_cp = Path(op).read_text(), Path(rp).read_text()
            bo, br = cpprop_blocks(ours_cp), cpprop_blocks(ref_cp)
            ours_ids, ref_ids = CP_ID.findall(ours_cp), CP_ID.findall(ref_cp)
            ids_match = len(ours_ids) == len(bo) and len(ref_ids) == len(br) and ours_ids == ref_ids
            if not ids_match:
                cpf.append("CPprop.txt: CP identifiers or types differ")
            if len(bo) != len(br):
                cpf.append(f"CPprop.txt: {len(bo)} CP blocks vs {len(br)}")
            for k, ((p, ot), (ref_p, rt)) in enumerate(zip(bo, br), 1):
                matched = all(abs(x - y) <= 1e-12 for x, y in zip(p, ref_p))
                if not matched:
                    cpf.append(f"CPprop.txt CP {k}: positions differ")
                semi = ids_match and matched and n.endswith(("_elf", "_lol", "_lapl"))
                reports = hessian_reports if semi else None
                bf = [f"CPprop.txt CP {k}: {x}" for x in compare_block(rt, ot, cli, wf, p, reports,
                                                                      source_reports if matched else None, ref_p)]
                if bf and matched and near_nucleus(wf, p) <= NEAR_NUCLEUS_BOHR:  # [report_only.p4_cp_near_nucleus]
                    nucleus_reports += bf
                else:
                    cpf += bf
                tot_cp += len(tokens(rt))
        other = [f for f in fails if not f.startswith("paths.txt")]
        other, plane_reports = plane_sign_rule(other, ours_t.split("\n"), ref_t.split("\n"))
        cand = ""
        pbc = os.path.exists(os.path.join(d, "pbc.txt"))
        pr, po = Path(d, "paths.txt"), Path(d, "cpp", "paths.txt")
        if pbc:
            wall = wall_cps(d, wf)
            keep, nwall = [], 0
            for f in other:
                m = re.search(r"ours (\S+) ref (\S+)", f)
                if m and any(any(abs(float(m.group(1)) - o[c]) <= 1e-5 and abs(float(m.group(2)) - r[c]) <= 1e-5 for c in range(3))
                             for o, r in wall.values()):
                    nwall += 1
                    continue
                keep.append(f)
            other = keep
            if nwall:
                cand += f"  wall-CP reported {nwall} (CP {sorted(wall)})"
        if pbc and pr.is_file() and po.is_file():
            strict, worst, path_fail, divp = compare_paths_periodic(po, pr, ours_t, ref_t)
            path_worst = max(path_worst, worst)
            if divp:
                keep = [f for f in other if not (" Length:" in f and any(re.search(rf"(Path\s+{k},|#\s+{k}\s)", f) for k in divp))]
                cand += f"  diverging paths reported {divp} ({len(other) - len(keep)} length values)"
                other = keep
        elif pr.is_file() and po.is_file():
            strict, worst, path_fail = compare_paths(po, pr)
            path_worst = max(path_worst, worst)
        else:
            strict, path_fail = 0, [f for f in fails if f.startswith("paths.txt")]
        if strict or path_fail:
            cand += f"  paths.txt strict {strict}, failures {len(path_fail)}"
        total_path_strict += strict
        total_path_fail += len(path_fail)
        total_hessian_reports += len(hessian_reports)
        if hessian_reports:
            cand += f"  CP Hessian reported {len(hessian_reports)}"
        if source_reports:
            cand += f"  source-coincidence reported {len(source_reports)}"
        if nucleus_reports:
            cand += f"  near-nucleus CP reported {len(nucleus_reports)}"
            for x in nucleus_reports[:3]:
                cand += "\n    [near-nucleus] " + x
        total_nucleus += len(nucleus_reports)
        if plane_reports:
            cand += f"  plane-normal sign reported {len(plane_reports)}"
        total_source += len(source_reports)
        total_plane += len(plane_reports)
        tot_v += nval
        tot_f += len(other)
        tot_cpf += len(cpf)
        print(f"{n:16s} values {nval:7d}  failures {len(other)}  CP-report failures {len(cpf)}{cand}")
        for f in (other + path_fail + cpf)[:6]:
            print("    " + f)
    print(f"TOTAL values {tot_v} (+ CPprop.txt numbers {tot_cp}) failures {tot_f}, CP-report failures {tot_cpf}, "
          f"CP Hessian reported {total_hessian_reports}, source coincidence {total_source}, plane-normal sign {total_plane}, "
          f"near-nucleus CP reported {total_nucleus}, "
          f"paths.txt strict {total_path_strict}, "
          f"paths.txt failures {total_path_fail}, max |diff|/scale {path_worst:.2e}")


if __name__ == "__main__":
    main()

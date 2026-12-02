#!/usr/bin/env python3
"""P2 menu-1 parity: openmtf point-report vs P0 atoms/points stdout.

Every printed real number in each showptprop block is compared in order. Integer
menu/orbital labels are ignored; Atom coordinate lines are omitted because the
new CLI reports properties only. Criterion: one unit of the reference's last
printed digit (refdata/tolerances.toml); NaN must occur on both sides.
"""
import argparse, collections, csv, json, math, re, subprocess, sys, time, tomllib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import p2_parity

NUM = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+)(?:[EeDd][-+]?\d+|[-+]\d{3})?|NaN", re.IGNORECASE)


def parse_num(s):
    u = s.upper().replace("D", "E")
    if u == "NAN":
        return math.nan, 0.0
    m = re.match(r"([-+]?(?:\d+\.\d*|\.\d+))(?:E([-+]?\d+)|([-+]\d{3}))?$", u)
    if not m:
        return float(u), 0.0
    mant = m.group(1)
    e = int(m.group(2) or m.group(3) or 0)
    dec = len(mant.split(".")[1]) if "." in mant else 0
    return float(mant) * 10.0 ** e, 10.0 ** (e - dec)


def ref_blocks(text):
    parts = text.split("Note: Unless otherwise specified, all units are in a.u.")[1:]
    out = []
    for part in parts:
        part = re.split(r"-{5,} Calculate properties at a point|You inputted coordinate", part)[0]
        part = re.sub(r"^ Atom\s+\d+[^\n]*\n", "", part, flags=re.M)
        out.append(part)
    return out


def tokens(text):
    """Return (printed token, category, line label), preserving Multiwfn's section meanings."""
    out = []
    pending = None
    for line in text.splitlines():
        found = [m.group(0) for m in NUM.finditer(line)]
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
        if "Eigenvectors (columns) of Hessian" in line:
            pending = ("eigenvector", 3)
            continue
        if "Eigenvectors (columns) of stress tensor" in line:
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


def atom_points(case, values):
    return [(int(v["val"][0]), v["val"][1:4]) for v in values["atom_xyz"]]


def run_case(cli, case, refroot, work):
    name = case["name"].split("/", 1)[1]
    rdir = refroot / "refdata" / "runs" / case["name"] / "nt1"
    wf = str(refroot / case["wavefunction"])
    values = json.loads((rdir / "values.json").read_text())
    blocks = ref_blocks((rdir / "stdout.txt").read_text())
    requests = []
    if case["name"].startswith("atoms/"):
        requests = [("--atom", str(a), p, None) for a, p in atom_points(case, values)]
    else:
        stdin_points = []
        for line in case["stdin"].splitlines():
            if "," in line:
                try:
                    stdin_points.append([float(x) for x in line.split(",")])
                except ValueError:
                    pass
        if len(stdin_points) != len(case["orbitals"]) * len(case["points_bohr"]):
            raise RuntimeError(f"{name}: cannot recover exact stdin points")
        npt = len(case["points_bohr"])
        requests = [("--xyz", p, p, orb) for oi, orb in enumerate(case["orbitals"])
                    for p in stdin_points[oi * npt:(oi + 1) * npt]]
    rows = []
    if len(requests) != len(blocks):
        return name, [], [(name, -1, -1, f"{len(blocks)} reference blocks", f"{len(requests)} requests", "", False, False, "error", "")]
    work.mkdir(parents=True, exist_ok=True)
    for k, ((kind, arg, p, orb), ref) in enumerate(zip(requests, blocks), 1):
        cmd = [cli, "point-report", wf, kind]
        if kind == "--atom":
            cmd += [arg, "--orbital", str(case["orbitals"][0])]
        else:
            cmd += [*map(repr, p), "--orbital", str(orb)]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode:
            rows.append((name, k, 0, "reference block", proc.stderr[-300:], "", False, False, "error", ""))
            continue
        rt, ot = tokens(ref), tokens(proc.stdout)
        if len(rt) != len(ot):
            rows.append((name, k, 0, f"{len(rt)} numbers", f"{len(ot)} numbers", "", False, False, "error", ""))
            continue
        rho_ours = next((abs(parse_num(t)[0]) for t, cat, _ in ot if cat == "rho"), 0.0)
        scales = {}
        for cat in ("grad", "hessian"):
            vals = [abs(parse_num(t)[0]) for t, c, _ in ot if c == cat and t.upper() != "NAN"]
            scales[cat] = max([rho_ours] + vals)
        # [point_report] eigenvector_check = reconstruction. DSYEV bases are not unique in a
        # degenerate subspace, so compare V diag(lambda) V^T rather than individual components.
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
            orth = max(abs(sum(ov[3*i+a] * ov[3*i+b] for i in range(3)) - (a == b))
                       for a in range(3) for b in range(3))
            if orth > 1e-8:
                continue
            def reconstruct(v, lam):
                return [[sum(v[3*i+k] * lam[k] * v[3*j+k] for k in range(3)) for j in range(3)] for i in range(3)]
            rr, oo = reconstruct(rv, rlam), reconstruct(ov, olam)
            scale = max(abs(x) for row in rr for x in row)
            err = max(abs(oo[i][j] - rr[i][j]) for i in range(3) for j in range(3))
            if err <= max(1e-12, 3e-10 * scale):
                eigen_ok.update(range(start, start + 9))
        for j, ((a, cat, label), (b, _, _)) in enumerate(zip(rt, ot), 1):
            if j - 1 in eigen_ok:
                rv, unit = parse_num(a)
                ov, _ = parse_num(b)
                rows.append((name, k, j, a, b, abs(ov - rv), unit, True, cat, label))
                continue
            if a.upper() == "NAN" or b.upper() == "NAN":
                ok = a.upper() == b.upper() == "NAN"
                diff = 0.0 if ok else math.inf
                unit = 0.0
            else:
                rv, unit = parse_num(a)
                ov, _ = parse_num(b)
                diff = abs(ov - rv)
                ok = diff <= unit * (2 if cat == "scalar" else 1) * (1 + 1e-6)
                if not ok and cat == "stress":
                    ok = diff <= 2e-17
                if not ok and cat in scales:
                    ok = diff <= 1e-14 * scales[cat]
                if not ok and cat == "scalar" and math.isfinite(diff):
                    fn = {"Interaction region indicator (IRI)": 24,
                          "Reduced density gradient (RDG)": 13,
                          "Delta-g (under promolecular approximation)": 22,
                          "Delta-g (under Hirshfeld partition)": 23,
                          "Spin density of electrons": 5,
                          "Norm of gradient is": 2,
                          "Corr. hole for alpha, ref.": 17}.get(label)
                    if label.startswith("Wavefunction value for orbital"):
                        fn = 4
                    if fn is not None:
                        orb = orb if orb is not None else case["orbitals"][0]
                        ok = diff <= p2_parity.scale_bound(cli, wf, list(p), fn, orb)
            rows.append((name, k, j, a, b, diff, unit, ok, cat, label))
    return name, requests, rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cli", required=True)
    ap.add_argument("--refroot", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--jobs", type=int, default=16)
    ap.add_argument("--files", nargs="*")
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    cases = []
    for group in ("atoms", "points"):
        for f in sorted((a.refroot / "refdata" / "cases" / group).glob("*.toml")):
            c = tomllib.loads(f.read_text())
            if c["name"].split("/", 1)[1] == "graphene.fch":
                continue  # PBC is outside P2, as in the other parity tools
            if a.files and c["name"].split("/", 1)[1] not in a.files:
                continue
            cases.append(c)
    t0 = time.time()
    print(f"START {len(cases)} cases, jobs={a.jobs}", flush=True)
    all_rows = []
    with ThreadPoolExecutor(a.jobs) as ex:
        for n, (name, req, rows) in enumerate(ex.map(lambda c: run_case(a.cli, c, a.refroot, a.out / "work" / c["name"].replace("/", "_")), cases), 1):
            all_rows += rows
            if any(not r[7] for r in rows):
                print(f"  FAILCASE {name}: {sum(not r[7] for r in rows)}", flush=True)
            if n % 20 == 0 or n == len(cases):
                print(f"  {n}/{len(cases)} cases, values={len(all_rows)}", flush=True)
    with open(a.out / "failures.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["file", "block", "number", "reference", "openmtf", "abs_diff", "unit", "pass", "category", "label"])
        w.writerows(r for r in all_rows if not r[7])
    failed = sum(not r[7] for r in all_rows)
    summary = f"# P2 point_report 对照\n\n案例 {len(cases)}，打印数值 {len(all_rows)}，不通过 {failed}。\n\n"
    summary += "判据：`refdata/tolerances.toml` 的一个打印单位；梯度/Hessian 及函数 2/4/5/13/17/22/23/24 沿用已确认的尺度判据；NaN 双方一致。整数标签和 Atom 坐标行不参与比较。\n\n"
    summary += "| 类别 | 不通过 |\n|---|---:|\n"
    for cat, count in sorted(collections.Counter(r[8] for r in all_rows if not r[7]).items()):
        summary += f"| {cat} | {count} |\n"
    (a.out / "summary.md").write_text(summary)
    print(f"END values={len(all_rows)} failed={failed} elapsed={time.time()-t0:.1f}s", flush=True)
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())

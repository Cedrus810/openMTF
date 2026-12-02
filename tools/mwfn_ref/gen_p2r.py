#!/usr/bin/env python3
"""P2-R: generate reference cases for docs/plans/P2_realspace.md (P2-D2 = "分档跑", user 2026-12-02).

Reads the P0 points cases (refdata/cases/points/*.toml: point set, HOMO/LUMO, atom positions) and the
P0 inventory runs (refdata/runs/inv/<f>/nt1/values.json: GTF count). Writes:

  refdata/cases/p2r_pts/<f>.toml  all files   menu 5 -> func -> 100 (point list) for 26 functions -> pt_f<N>.txt
  refdata/cases/p2r_int/<f>.toml  all files   menu 100 -> 4: integrate rho (1) and Laplacian (3)
  refdata/cases/p2r_esp/<f>.toml  GTF <= 80   menu 100 -> 4: integrate ESP from nuclei (8) and total ESP (12)
  refdata/cases/p2r_sub/<f>.toml  T0.4 subset (refdata/cases/points_nt32/, 30 files):
                                  1000 -> 93 (intpt.txt with Becke weights), low-quality rho cube (density.cub),
                                  rho on a line (line.txt), rho on a plane (plane.txt)

Usage: python3 -I tools/mwfn_ref/gen_p2r.py [--only NAME ...] [--nthreads 1]
"""
import argparse, json, tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CASES = ROOT / "refdata" / "cases"
RUNS = ROOT / "refdata" / "runs"
FUNCS = [1, 2, 3, 4, 44, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25]
ESP_MAX_GTF = 80    # P2-D2 + run plan 2026-12-02 ("pao"): ESP integrals only for files with <= 80 GTFs (cost)
EDR_D = 0.85        # EDR(r;d) length scale, the example value printed by the original prompt


def q(s):
    return json.dumps(s, ensure_ascii=False)   # JSON string escapes are valid TOML basic strings


def write_case(group, stem, wfn, stdin, nt, rules=None, files=None, extra=None):
    d = CASES / group
    d.mkdir(parents=True, exist_ok=True)
    lines = [f"name = {q(group + '/' + stem)}", f"wavefunction = {q(wfn)}", f"stdin = {q(stdin)}",
             f"nthreads = [{nt}]"]
    if rules:
        lines.append(f"rules = {q(rules)}")
    for k, v in (extra or {}).items():
        lines.append(f"{k} = {json.dumps(v)}")
    if files:
        lines.append("[files]")
        lines += [f"{q(k)} = {q(v)}" for k, v in files.items()]
    (d / f"{stem}.toml").write_text("\n".join(lines) + "\n")


def fmt3(v):
    return ",".join(f"{x:.10f}" for x in v)


def plane_points(atoms):
    """Three non-collinear points (Bohr) for plane type 5; derived from atom positions only."""
    p1 = atoms[0]
    p2 = atoms[1] if len(atoms) > 1 else [p1[0] + 1.5, p1[1], p1[2]]
    for off in ([0.3, 1.7, 0.9], [0.9, -0.4, 1.6]):
        p3 = [p1[i] + off[i] for i in range(3)]
        u = [p2[i] - p1[i] for i in range(3)]; w = [p3[i] - p1[i] for i in range(3)]
        c = [u[1]*w[2]-u[2]*w[1], u[2]*w[0]-u[0]*w[2], u[0]*w[1]-u[1]*w[0]]
        if sum(x*x for x in c) ** 0.5 > 0.1 * (sum(x*x for x in u) ** 0.5) * (sum(x*x for x in w) ** 0.5):
            return p1, p2, p3
    raise RuntimeError("could not build a non-collinear plane")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*", help="case stems (file names) to generate; default all")
    ap.add_argument("--nthreads", type=int, default=1)
    a = ap.parse_args()
    subset = {f.name[:-5] for f in set((CASES / "points_nt32").glob("*.toml"))}
    n = dict(pts=0, int=0, esp=0, sub=0)
    for f in sorted(set((CASES / "points").glob("*.toml"))):
        stem = f.name[:-5]
        if a.only and stem not in a.only:
            continue
        c = tomllib.load(open(f, "rb"))
        wfn, pts, orbs = c["wavefunction"], c["points_bohr"], c["orbitals"]
        off = c["offset_bohr"]
        atoms = [[p[i] - off[i] for i in range(3)] for p, k in zip(pts, c["point_kinds"]) if k.startswith("offset:")]
        ngtf = int(json.loads((RUNS / "inv" / stem / "nt1" / "values.json").read_text())["ngtf"][0]["val"][0])

        # T1: 26 functions on the P0 point set; 4 = HOMO, 44 = LUMO (P0 orbitals = [HOMO, LUMO] or [HOMO])
        s = ""
        for fn in FUNCS:
            extra = {4: f"{orbs[0]}\n", 44: f"{orbs[-1]}\n", 20: f"{EDR_D}\n", 21: "2\n"}.get(fn, "")
            s += f"5\n{fn}\n{extra}100\npts.txt\npt_f{fn}.txt\n"
        ptxt = f"{len(pts)}\n" + "".join(f"{x:.10f} {y:.10f} {z:.10f}\n" for x, y, z in pts)
        write_case("p2r_pts", stem, wfn, s + "q\nq\nq\n", a.nthreads, files={"pts.txt": ptxt},
                   extra={"funcs": FUNCS, "orbitals": orbs, "edr_d": EDR_D})
        n["pts"] += 1

        # T4: rho and Laplacian integrals (default radpot=75, sphpot=434)
        write_case("p2r_int", stem, wfn, "100\n4\n1\n4\n3\n0\nq\nq\n", a.nthreads, rules="integ",
                   extra={"funcs": [1, 3], "ngtf": ngtf})
        n["int"] += 1
        if ngtf <= ESP_MAX_GTF:
            write_case("p2r_esp", stem, wfn, "100\n4\n8\n4\n12\n0\nq\nq\n", a.nthreads, rules="integ",
                       extra={"funcs": [8, 12], "ngtf": ngtf})
            n["esp"] += 1

        # T3/T5: subset only
        if stem in subset:
            s = "1000\n93\ny\n0\n"                       # intpt.txt (coords, Lebedev*radial weight, Becke weight)
            s += "5\n1\n1\n2\n0\n"                       # low-quality grid, rho, export density.cub
            if len(atoms) >= 2:                          # line through atoms 1,2 (extension aug1D) -> line.txt
                s += "3\n1\n1\n1,2\n2\n0\n"; line = {"line_mode": "atoms", "line_atoms": [1, 2]}
            else:
                p2 = [atoms[0][0] + 1.5, atoms[0][1], atoms[0][2]]
                s += f"3\n1\n2\n{fmt3(atoms[0])},{fmt3(p2)}\n2\n0\n"; line = {"line_mode": "points", "line_points": [atoms[0], p2]}
            p1, p2, p3 = plane_points(atoms)              # plane type 5, 100x100 -> plane.txt
            s += f"4\n1\n1\n100,100\n5\n{fmt3(p1)}\n{fmt3(p2)}\n{fmt3(p3)}\n-6\n-5\n"
            write_case("p2r_sub", stem, wfn, s + "q\nq\nq\n", a.nthreads, rules="sub",
                       extra={**line, "plane_points": [p1, p2, p3], "plane_n": [100, 100]})
            n["sub"] += 1
    print(json.dumps(n))


main()

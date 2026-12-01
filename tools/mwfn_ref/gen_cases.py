#!/usr/bin/env python3
"""Generate P0 case TOMLs for the reference runner (mwfnref.py).

Stages (each later stage reads the values.json of the earlier one):
  inv     load summary + GTF list (menu 6-1) + orbital list (menu 6-3)       -> refdata/cases/inv/
  atoms   menu 1 at every nucleus ("aN"): coordinates + properties           -> refdata/cases/atoms/
  points  menu 1 at offset / bond-midpoint / far points, orbitals HOMO+LUMO  -> refdata/cases/points/

Usage: python3 -I tools/mwfn_ref/gen_cases.py inv|atoms|points [--nthreads 1 32] [--only SUBSTR]
"""
import argparse, json, math
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
EXAMPLES = ROOT / "Multiwfn_2026.11.29_src_Linux" / "Multiwfn_2026.11.29_bin_Linux" / "examples"
CASES = ROOT / "refdata" / "cases"
RUNS = ROOT / "refdata" / "runs"
EXTS = (".wfn", ".wfx", ".fch", ".fchk", ".mwfn", ".molden")
OFFSET = (0.13, -0.21, 0.17)   # Bohr, arbitrary non-symmetric offset from each nucleus
MAX_OFFSET_PTS = 40            # cap per molecule for offset and midpoint sets

def slug(p):
    return str(p.relative_to(EXAMPLES)).replace("/", "__").replace(" ", "_")


def wavefunctions():
    out = []
    for p in sorted(set(EXAMPLES.glob("*")) | set(EXAMPLES.glob("*/*")) | set(EXAMPLES.glob("*/*/*"))):  # NFS readdir may repeat entries
        n = p.name.lower()
        if p.is_file() and (n.endswith(EXTS) or n.endswith(".molden.input")):
            out.append(p)
    return out


PENDING = []  # (path, text); written in parallel at the end (NFS small-file latency ~3 s each)


def write_case(stage, name, wf, stdin, rules, nthreads, extra=None):
    d = CASES / stage
    lines = [f"name = {json.dumps(stage + '/' + name)}",
             f"wavefunction = {json.dumps(str(wf.relative_to(ROOT)))}",
             f"stdin = {json.dumps(stdin)}",
             f"nthreads = {json.dumps(nthreads)}",
             f"rules = {json.dumps(rules)}"]
    for k, v in (extra or {}).items():
        lines.append(f"{k} = {json.dumps(v)}")
    PENDING.append((d / f"{name}.toml", "\n".join(lines) + "\n"))


def inv_values(name):
    f = RUNS / "inv" / name / "nt1" / "values.json"
    return json.loads(f.read_text()) if f.exists() else None


def homo_lumo(orbs):
    """orbs: [[idx, sym, ene_au, ene_eV, occ, type], ...] -> (homo, lumo or None) in the alpha/closed manifold."""
    sel = [(int(o[0]), float(o[4])) for o in orbs if o[5] in ("A+B", "Alpha", "A")]
    if not sel:
        sel = [(int(o[0]), float(o[4])) for o in orbs]
    occ = [i for i, oc in sel if oc > 0]
    if not occ:
        return None, None
    h = max(occ)
    nxt = [i for i, _ in sel if i > h]
    return h, (min(nxt) if nxt else None)


def fmt(p):
    return ",".join(f"{x:.10f}" for x in p)


def gen_points(xyz):
    n = len(xyz)
    pts, kinds = [], []
    for i in range(min(n, MAX_OFFSET_PTS)):
        pts.append(tuple(xyz[i][k] + OFFSET[k] for k in range(3))); kinds.append(f"offset:a{i + 1}")
    seen = set()
    for i in range(n):
        if len(seen) >= MAX_OFFSET_PTS or n < 2:
            break
        j = min((j for j in range(n) if j != i), key=lambda j: math.dist(xyz[i], xyz[j]))
        key = (min(i, j), max(i, j))
        if key in seen:
            continue
        seen.add(key)
        pts.append(tuple((xyz[i][k] + xyz[j][k]) / 2 for k in range(3))); kinds.append(f"mid:a{key[0] + 1}-a{key[1] + 1}")
    c = tuple(sum(a[k] for a in xyz) / n for k in range(3))
    rmax = max(math.dist(c, a) for a in xyz)
    pts.append(c); kinds.append("centroid")
    pts.append((c[0], c[1], c[2] + rmax + 4.0)); kinds.append("far:+z")
    pts.append((c[0] - rmax - 6.0, c[1], c[2])); kinds.append("far:-x")
    return pts, kinds


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["inv", "atoms", "points"])
    ap.add_argument("--nthreads", type=int, nargs="+", default=[1])
    ap.add_argument("--only", default=None, help="only files whose slug contains this substring")
    a = ap.parse_args()
    n_written, skipped = 0, []
    for wf in wavefunctions():
        name = slug(wf)
        if a.only and a.only not in name:
            continue
        if a.stage == "inv":
            write_case("inv", name, wf, "6\n1\n3\n-1\nq\n", "inv", a.nthreads)
            n_written += 1
            continue
        iv = inv_values(name)
        if not iv or not iv["natoms"]:
            skipped.append(f"{name}: no inv result"); continue
        natoms = int(iv["natoms"][0]["val"][0])
        h, l = homo_lumo(iv["orb"])
        if a.stage == "atoms":
            stdin = "1\n" + (f"o{h}\n" if h else "") + "".join(f"a{i}\n" for i in range(1, natoms + 1)) + "q\nq\n"
            write_case("atoms", name, wf, stdin, "pt", a.nthreads, {"orbitals": [h]})
            n_written += 1
        else:
            av = RUNS / "atoms" / name / "nt1" / "values.json"
            if not av.exists():
                skipped.append(f"{name}: no atoms result"); continue
            xyz = [m["val"][1:4] for m in json.loads(av.read_text())["atom_xyz"]]
            if len(xyz) != natoms:
                skipped.append(f"{name}: atom_xyz {len(xyz)} != natoms {natoms}"); continue
            pts, kinds = gen_points(xyz)
            block = "".join(f"{fmt(p)}\n1\n" for p in pts)
            orbs = [o for o in (h, l) if o]
            stdin = "1\n" + "".join(f"o{o}\n" + block for o in orbs) + "q\nq\n"
            write_case("points", name, wf, stdin, "pt", a.nthreads,
                       {"orbitals": orbs, "points_bohr": [list(p) for p in pts], "point_kinds": kinds,
                        "offset_bohr": list(OFFSET)})
            n_written += 1
    for d in {p.parent for p, _ in PENDING}:
        d.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(32) as ex:
        list(ex.map(lambda pt: pt[0].write_text(pt[1]), PENDING))
    print(f"{a.stage}: wrote {n_written} cases to {CASES / a.stage}")
    for s in skipped:
        print("  skipped", s)


if __name__ == "__main__":
    main()

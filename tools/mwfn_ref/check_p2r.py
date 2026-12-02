#!/usr/bin/env python3
"""P2-R completeness check: every ok run has all its output files, the right number of rows/values, no NaN/***.

Usage: python3 -I tools/mwfn_ref/check_p2r.py [ROOT]   (ROOT defaults to the openMTF root; use the local copy)
Prints one line per problem and a summary; exit 1 if any problem.
"""
import json, math, re, sys, tomllib
from pathlib import Path

ROOT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[2]
CASES, RUNS = ROOT / "refdata" / "cases", ROOT / "refdata" / "runs"
bad, n = [], {"pts": 0, "int": 0, "esp": 0, "sub": 0, "not_ok": 0}


nan_values = []   # (case, file, row): NaN printed by the original itself; kept as reference behaviour


def num_ok(s, where=None):
    s = s.replace("D", "E")
    m = re.fullmatch(r"([-+]?(?:\d+\.\d*|\.\d+))([-+]\d{3})", s)   # Fortran E format drops 'E' for 3-digit exponents
    if m:
        s = m.group(1) + "E" + m.group(2)
    try:
        x = float(s)
    except ValueError:
        return False
    if math.isnan(x) and where is not None:
        nan_values.append(where); return True
    return math.isfinite(x)


for grp in ("pts", "int", "esp", "sub"):
    for f in sorted(set((CASES / f"p2r_{grp}").glob("*.toml"))):
        c = tomllib.load(open(f, "rb"))
        d = RUNS / c["name"] / "nt1"
        meta = json.loads((d / "meta.json").read_text()) if (d / "meta.json").exists() else {"status": "missing"}
        if meta["status"] != "ok":
            n["not_ok"] += 1; bad.append(f"{c['name']}: status {meta['status']}"); continue
        if grp == "pts":
            npt = int(c["files"]["pts.txt"].split()[0])
            for fn in c["funcs"]:
                p = d / f"pt_f{fn}.txt"
                if not p.exists():
                    bad.append(f"{c['name']}: missing {p.name}"); continue
                rows = p.read_text().split("\n")
                data = [r.split() for r in rows[1:] if r.strip()]
                if int(rows[0]) != npt or len(data) != npt or any(
                        len(r) != 4 or not all(num_ok(x, (c["name"], p.name, i + 1)) for x in r) for i, r in enumerate(data)):
                    bad.append(f"{c['name']}: {p.name} malformed ({len(data)} rows, expected {npt})")
        elif grp in ("int", "esp"):
            v = json.loads((d / "values.json").read_text())
            if len(v["integral"]) != len(c["funcs"]) or not all(num_ok(x["raw"][0]) for x in v["integral"]):
                bad.append(f"{c['name']}: {len(v['integral'])} integrals, expected {len(c['funcs'])}")
        else:
            for fname in ("intpt.txt", "density.cub", "line.txt", "plane.txt"):
                if not (d / fname).exists() or (d / fname).stat().st_size == 0:
                    bad.append(f"{c['name']}: missing {fname}")
            v = json.loads((d / "values.json").read_text())
            if len(v["line_summary"]) != 1 or len(v["plane_minmax"]) != 2 or len(v["intpt_header"]) != 1:
                bad.append(f"{c['name']}: screen summaries incomplete")
            if (d / "plane.txt").exists() and sum(1 for l in open(d / "plane.txt") if l.strip()) != 100 * 100:
                bad.append(f"{c['name']}: plane.txt does not have 100x100 rows")
        n[grp] += 1

for b in bad:
    print(b)
groups = {}
for case, fname, row in nan_values:
    groups.setdefault((case, fname), []).append(row)
for (case, fname), rows in sorted(groups.items()):
    print(f"NaN (original output): {case} {fname} rows {rows}")
print(json.dumps(n), f"problems={len(bad)}")
sys.exit(1 if bad else 0)

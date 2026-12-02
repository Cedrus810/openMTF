#!/usr/bin/env python3
"""P2-M3 parity (T3): line.txt, plane.txt, density.cub and the printed statistics of main functions 3/4/5 vs the
P2-R subset (refdata/runs/p2r_sub, function 1). Criterion: 1 unit of the last printed digit of the reference
(refdata/tolerances.toml [rule]); text columns that are coordinates are compared the same way. Cube headers must be
identical text. Differences of both sides are computed exactly in decimal (both are printed text, except stdout
statistics where openMTF prints more digits).

Usage: OMP_NUM_THREADS=1 python3 -I tools/parity/p2_grids_parity.py --cli CLI --refroot ROOT --out DIR [--jobs 16]
"""
import argparse, collections, csv, datetime as dt, json, re, subprocess, sys, time, tomllib
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal
from pathlib import Path


LIST_DIRECTED_REL = Decimal("1e-10")  # refdata/tolerances.toml [list_directed], confirmed 2026-12-03


def ts():
    return dt.datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def dec(t):
    t = t.strip()
    if "E" not in t.upper() and len(t) > 4 and t[-4] in "+-" and t[-3:].isdigit():
        t = t[:-4] + "E" + t[-4:]
    return Decimal(t)


def unit(t):
    t = t.strip().upper()
    if "E" in t:
        m, e = t.split("E")
        return Decimal(10) ** (int(e) - (len(m.split(".")[1]) if "." in m else 0))
    if len(t) > 4 and t[-4] in "+-" and t[-3:].isdigit():
        m, e = t[:-4], t[-4:]
        return Decimal(10) ** (int(e) - len(m.split(".")[1]))
    return Decimal(10) ** (-(len(t.split(".")[1]) if "." in t else 0))


def cmp_stat(name, item, label, ref, ours, rows, list_directed=False):
    r, o = dec(ref), dec(ours)
    if not (r.is_finite() and o.is_finite()):
        rows.append((name, item, label, ref, ours, "non-finite", "", False))
        return
    d = abs(r - o)
    tol = max(unit(ref), LIST_DIRECTED_REL * abs(r)) if list_directed else unit(ref)
    rows.append((name, item, label, ref, ours, str(d), str(tol), d <= tol))


def cmp_columns(name, what, ref_lines, our_lines, rows, expected_cols=None):
    if len(ref_lines) != len(our_lines):
        rows.append((name, what, "line count", len(ref_lines), len(our_lines), "", "", False)); return
    worst = collections.defaultdict(lambda: (Decimal(0), None))
    nbad = 0
    for ln, (a, b) in enumerate(zip(ref_lines, our_lines), 1):
        if a == b and not re.search(r"(?i)(?:nan|inf(?:inity)?)", a):
            continue
        xa, xb = a.split(), b.split()
        if len(xa) != len(xb) or (expected_cols is not None and (len(xa) != expected_cols or len(xb) != expected_cols)):
            nbad += 1
            rows.append((name, what, f"line {ln} columns", str(len(xa)), str(len(xb)), "", "", False))
            continue
        if any(not dec(t).is_finite() for t in xa + xb):
            nbad += 1
            rows.append((name, what, f"line {ln} non-finite", a, b, "", "", False))
            continue
        for c, (p, q) in enumerate(zip(xa, xb)):
            d = abs(dec(p) - dec(q))
            u = unit(p)
            r = d / u
            if r > worst[c][0]:
                worst[c] = (r, (ln, p, q))
            if r > 1:
                nbad += 1
                rows.append((name, what, f"line {ln} col {c + 1}", p, q, str(d), str(u), False))
    for c, (r, info) in sorted(worst.items()):
        rows.append((name, what, f"max col {c + 1}", info[1] if info else "", info[2] if info else "", f"{float(r):.3g} units", "", r <= 1))


def one(cli, refroot, case, work):
    name = case["name"].split("/", 1)[1]
    rdir = refroot / "refdata" / "runs" / case["name"] / "nt1"
    wf = str(refroot / case["wavefunction"])
    w = work / name
    w.mkdir(parents=True, exist_ok=True)
    rows = []
    vals = json.loads((rdir / "values.json").read_text())
    # ---- line
    if case["line_mode"] == "atoms":
        args = ["--atoms", ",".join(map(str, case["line_atoms"]))]
    else:
        p1, p2 = case["line_points"]
        args = ["--points", ",".join(f"{x:.10f}" for x in p1 + p2)]
    out = subprocess.run([cli, "line", wf, "--func", "1", *args, "--out", str(w / "line.txt")], capture_output=True,
                         text=True)
    if out.returncode:
        rows.append((name, "line", "error", out.stderr[-200:], "", "", "", False))
    else:
        cmp_columns(name, "line.txt", [l for l in (rdir / "line.txt").read_text().split("\n") if l.strip()],
                    [l for l in (w / "line.txt").read_text().split("\n") if l.strip()], rows, expected_cols=5)
        m1 = re.search(r"Minimal/Maximum value:\s*(\S+)\s+(\S+)", out.stdout)
        m2 = re.search(r"Summing up all values:\s*(\S+)\s+Integration value:\s*(\S+)", out.stdout)
        ref_mm = re.search(r"Minimal/Maximum value:\s*(\S+)\s+(\S+)", (rdir / "stdout.txt").read_text())
        ref_s = vals["line_summary"][0]["raw"]
        if not all((m1, m2, ref_mm)):
            rows.append((name, "line stats", "missing min/max/sum output", "", "", "", "", False))
        else:
            for lab, r, o in (("line min", ref_mm.group(1), m1.group(1)), ("line max", ref_mm.group(2), m1.group(2)),
                              ("line sum", ref_s[0], m2.group(1)), ("line integral", ref_s[1], m2.group(2))):
                cmp_stat(name, "line stats", lab, r, o, rows)
    # ---- plane (type 5, three given points)
    P = case["plane_points"]
    pts = ";".join(",".join(f"{x:.10f}" for x in p) for p in P)
    n = ",".join(map(str, case["plane_n"]))
    out = subprocess.run([cli, "plane", wf, "--func", "1", "--points", pts, "--n", n, "--out", str(w / "plane.txt")],
                         capture_output=True, text=True)
    if out.returncode:
        rows.append((name, "plane", "error", out.stderr[-200:], "", "", "", False))
    else:
        cmp_columns(name, "plane.txt", [l for l in (rdir / "plane.txt").read_text().split("\n") if l.strip()],
                    [l for l in (w / "plane.txt").read_text().split("\n") if l.strip()], rows, expected_cols=6)
        ours = re.findall(r"The m(?:in|ax)imum of data:\s*(\S+)", out.stdout)
        refs = [x["raw"][0] for x in vals["plane_minmax"]]
        if len(ours) != 2 or len(refs) != 2:
            rows.append((name, "plane stats", "min/max count", str(len(refs)), str(len(ours)), "", "", False))
        for lab, r, o in zip(("plane min", "plane max"), refs, ours):
            cmp_stat(name, "plane stats", lab, r, o, rows, list_directed=True)
    # ---- cube (low quality)
    out = subprocess.run([cli, "grid", wf, "--func", "1", "--quality", "low", "--cube", str(w / "density.cub")],
                         capture_output=True, text=True)
    if out.returncode:
        rows.append((name, "cube", "error", out.stderr[-200:], "", "", "", False))
    else:
        ra = (rdir / "density.cub").read_text().split("\n")
        oa = (w / "density.cub").read_text().split("\n")
        nat = abs(int(ra[2].split()[0]))
        hdr_ok = ra[:6 + nat] == oa[:6 + nat]
        rows.append((name, "cube", "header text", "" if hdr_ok else ra[2], "" if hdr_ok else oa[2], "", "", hdr_ok))
        cmp_columns(name, "cube data", [l for l in ra[6 + nat:] if l.strip()], [l for l in oa[6 + nat:] if l.strip()], rows,
                    expected_cols=6)
        rs = (rdir / "stdout.txt").read_text()
        for lab, rx in (("cube min", r"The minimum is\s*(\S+) at\s*(\S+)\s+(\S+)\s+(\S+)"),
                        ("cube max", r"The maximum is\s*(\S+) at\s*(\S+)\s+(\S+)\s+(\S+)")):
            rm, om = re.search(rx, rs), re.search(rx, out.stdout)
            if not (rm and om):
                rows.append((name, "cube stats", f"missing {lab} output", "", "", "", "", False))
                continue
            r, o = rm.groups(), om.groups()
            for k, sub in enumerate(("value", "x", "y", "z")):
                cmp_stat(name, "cube stats", f"{lab} {sub}", r[k], o[k], rows)
        # the three sums (list-directed prints): [list_directed]
        rx = r"Summing up (all|positive|negative) value and multiply differential element:\s*\n\s*(\S+)"
        rsum, osum = re.findall(rx, rs), re.findall(rx, out.stdout)
        expected_sums = ["all", "positive", "negative"]
        if len(rsum) != 3 or len(osum) != 3 or [x[0] for x in rsum] != expected_sums or [x[0] for x in osum] != expected_sums:
            rows.append((name, "cube stats", "sums count/order", str(rsum), str(osum), "", "", False))
        for (lab, r), (_, o) in zip(rsum, osum):
            cmp_stat(name, "cube stats", f"sum {lab}", r, o, rows, list_directed=True)
    return rows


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
    for f in sorted(set((a.refroot / "refdata" / "cases" / "p2r_sub").glob("*.toml"))):
        c = tomllib.load(open(f, "rb"))
        if a.files and c["name"].split("/", 1)[1] not in a.files:
            continue
        cases.append(c)
    T0 = time.time()
    print(f"[{ts()}] START {len(cases)} files", flush=True)
    with ThreadPoolExecutor(a.jobs) as ex:
        rows = [r for rs in ex.map(lambda c: one(a.cli, a.refroot, c, a.out / "work"), cases) for r in rs]
    with open(a.out / "t3.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["file", "item", "where", "reference", "openmtf", "abs_diff", "unit", "pass"])
        w.writerows(rows)
    by = collections.Counter((r[1], r[7]) for r in rows)
    for item in sorted({r[1] for r in rows}):
        print(f"   {item:12s} pass {by[(item, True)]:6d}  fail {by[(item, False)]:6d}", flush=True)
    nfail = sum(1 for r in rows if not r[7])
    print(f"[{ts()}] END failed={nfail} total {time.time() - T0:.1f}s", flush=True)
    return 1 if nfail else 0


if __name__ == "__main__":
    sys.exit(main())

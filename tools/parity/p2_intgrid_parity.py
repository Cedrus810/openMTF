#!/usr/bin/env python3
"""P2-M4 parity: T5 Becke integration points (intpt.txt) and T4 whole-space integrals (main function 100 -> 4).

T5: openmtf intgrid vs refdata/runs/p2r_sub/<f>/nt1/intpt.txt (local only), column by column, in units of the
    last printed digit (E16.8); also the absolute difference of the Becke-weight column.
T4: openmtf integrate --json vs values.json of p2r_int (funcs 1, 3) and p2r_esp (8, 12):
    "Final result" (f20.10) and per-centre "Current center" (f20.10).
Criterion: 1 printed unit (refdata/tolerances.toml [rule]); nothing else is applied here, values beyond it are
listed with their size so that a criterion can be discussed with the user.

Usage: OMP_NUM_THREADS=1 python3 -I tools/parity/p2_intgrid_parity.py --cli CLI --refroot ROOT --out DIR
           [--t5] [--t4 int esp] [--jobs 16]
"""
import argparse, csv, datetime as dt, json, math, subprocess, sys, time, tomllib
from decimal import Decimal
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


BECKE_ABS = 1e-15


def ts():
    return dt.datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def unit_of(tok):
    """Fortran E or F token -> unit of its last printed digit."""
    t = tok.strip()
    if "E" in t.upper():
        mant, e = t.upper().split("E")
        dec = len(mant.split(".")[1])
        return 10.0 ** (int(e) - dec)
    if t[-4] in "+-" and "." in t and t[-4:].lstrip("+-").isdigit() and "E" not in t:  # 3-digit exponent w/o E
        mant, e = t[:-4], t[-4:]
        return 10.0 ** (int(e) - len(mant.split(".")[1]))
    return 10.0 ** (-len(t.split(".")[1]))


def dec(tok):
    t = tok.strip()
    if "E" not in t.upper() and len(t) > 4 and t[-4] in "+-" and t[-3:].isdigit():
        t = t[:-4] + "E" + t[-4:]
    return Decimal(t)


def fval(tok):
    t = tok.strip()
    if "E" not in t.upper() and len(t) > 4 and t[-4] in "+-" and t[-3:].isdigit():
        return float(t[:-4] + "E" + t[-4:])
    return float(t)


def compare_printed(raw, ours):
    """Strict comparison for integral outputs: non-finite values never pass."""
    ref = fval(raw)
    if not (math.isfinite(ref) and math.isfinite(ours)):
        return math.inf, 0.0, False
    d = abs(ours - ref)
    u = unit_of(raw)
    return d, u, d <= u


def t5_one(cli, refroot, case, work):
    name = case["name"].split("/", 1)[1]
    ref = refroot / "refdata" / "runs" / case["name"] / "nt1" / "intpt.txt"
    out = work / f"{name}.intpt.txt"
    subprocess.run([cli, "intgrid", str(refroot / case["wavefunction"]), "--out", str(out)], check=True)
    a = ref.read_text().split("\n")
    b = out.read_text().split("\n")
    a = [l for l in a if l.strip()]
    b = [l for l in b if l.strip()]
    res = {"file": name, "lines_ref": len(a), "lines_ours": len(b), "identical_lines": 0,
           "max_units": [0.0] * 5, "n_beyond_unit": [0] * 5, "max_abs_becke": 0.0}
    for x, y in zip(a, b):
        if x == y:
            res["identical_lines"] += 1
            continue
        xs, ys = x.split(), y.split()
        if len(xs) != len(ys):
            res.setdefault("column_mismatch", 0)
            res["column_mismatch"] += 1
            continue
        if xs[0] != ys[0]:
            res.setdefault("atom_mismatch", 0)
            res["atom_mismatch"] += 1
        for k in range(1, 6):
            if not (dec(ys[k]).is_finite() and dec(xs[k]).is_finite()):  # NaN/Inf never passes
                res["n_beyond_unit"][k - 1] += 1
                res["max_units"][k - 1] = math.inf
                continue
            d = float(abs(dec(xs[k]) - dec(ys[k])))  # both sides are E16.8 text: exact decimal difference
            u = unit_of(xs[k])
            r = d / u if u > 0 else (0 if d == 0 else math.inf)
            res["max_units"][k - 1] = max(res["max_units"][k - 1], r)
            if k == 5 and d <= BECKE_ABS:  # refdata/tolerances.toml [becke_weight], confirmed 2026-12-03
                r = min(r, 1.0)
                res["by_abs_tol"] = res.get("by_abs_tol", 0) + (d > u)
            if r > 1:
                res["n_beyond_unit"][k - 1] += 1
        if dec(xs[5]).is_finite() and dec(ys[5]).is_finite():
            res["max_abs_becke"] = max(res["max_abs_becke"], float(abs(dec(xs[5]) - dec(ys[5]))))
    out.unlink()
    return res


def t4_one(cli, refroot, case):
    name = case["name"].split("/", 1)[1]
    rdir = refroot / "refdata" / "runs" / case["name"] / "nt1"
    if json.loads((rdir / "meta.json").read_text())["status"] != "ok":
        print(f"   skipped (no reference): {name}", flush=True)
        return []
    v = json.loads((rdir / "values.json").read_text())
    funcs = case["funcs"]
    rows = []
    acc = v["accumulated"]
    if not funcs or len(acc) % len(funcs):
        return [(name, 0, "error", f"accumulated has {len(acc)} entries for {len(funcs)} functions", "", "", "", False)]
    nat = len(acc) // len(funcs)
    for k, fn in enumerate(funcs):
        p = subprocess.run([cli, "integrate", str(refroot / case["wavefunction"]), "--func", str(fn), "--json"],
                           capture_output=True, text=True)
        if p.returncode != 0:
            rows.append((name, fn, "error", p.stderr.strip()[-200:], "", "", "", False))
            continue
        o = json.loads(p.stdout)
        if len(o["per_atom"]) != nat:
            rows.append((name, fn, "error", f"{len(o['per_atom'])} per-atom values, reference {nat}", "", "", "", False))
            continue
        raw = v["integral"][k]["raw"][0]
        d, u, ok = compare_printed(raw, o["total"])
        rows.append((name, fn, "total", raw, o["total"], d, u, ok))
        if len(o["accumulated"]) != nat:
            rows.append((name, fn, "error", f"{len(o['accumulated'])} accumulated values, reference {nat}", "", "", "", False))
            continue
        for i in range(nat):
            ra, rc = acc[k * nat + i]["raw"]
            d, u, ok = compare_printed(ra, o["accumulated"][i])
            rows.append((name, fn, f"atom{i + 1}_accumulated", ra, o["accumulated"][i], d, u, ok))
            d, u, ok = compare_printed(rc, o["per_atom"][i])
            rows.append((name, fn, f"atom{i + 1}", rc, o["per_atom"][i], d, u, ok))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cli", required=True)
    ap.add_argument("--refroot", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--t5", action="store_true")
    ap.add_argument("--t4", nargs="*", default=[])
    ap.add_argument("--files", nargs="*")
    ap.add_argument("--jobs", type=int, default=16)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    T0 = time.time()
    print(f"[{ts()}] START t5={a.t5} t4={a.t4}", flush=True)
    C = a.refroot / "refdata" / "cases"

    def cases(group):
        out = []
        for f in sorted(set((C / group).glob("*.toml"))):
            c = tomllib.load(open(f, "rb"))
            if a.files and c["name"].split("/", 1)[1] not in a.files:
                continue
            out.append(c)
        return out

    rc = 0
    if a.t5:
        work = a.out / "work"
        work.mkdir(exist_ok=True)
        with ThreadPoolExecutor(a.jobs) as ex:
            res = list(ex.map(lambda c: t5_one(a.cli, a.refroot, c, work), cases("p2r_sub")))
        (a.out / "t5.json").write_text(json.dumps(res, indent=1))
        cols = ["x", "y", "z", "w_grid", "w_becke"]
        bad_geom = [r for r in res if r["lines_ref"] != r["lines_ours"] or r.get("atom_mismatch") or r.get("column_mismatch")
                    or any(r["n_beyond_unit"][k] for k in range(5))]
        nb = sum(r["n_beyond_unit"][4] for r in res)
        print(f"[{ts()}] T5 {len(res)} files; files with line/atom/x/y/z/w_grid beyond 1 unit: {len(bad_geom)}; "
              f"Becke weights failing [becke_weight]: {nb}; passed by abs_tol 1e-15: {sum(r.get('by_abs_tol', 0) for r in res)}; "
              f"max |dBecke| {max(r['max_abs_becke'] for r in res):.3e}", flush=True)
        for k, c in enumerate(cols):
            print(f"   {c}: max diff {max(r['max_units'][k] for r in res):.3g} units", flush=True)
        rc |= bool(bad_geom)
    for grp in a.t4:
        if not cases(f"p2r_{grp}"):
            print(f"[{ts()}] T4 group {grp}: no cases found", flush=True)
            rc = 1
            continue
        with ThreadPoolExecutor(a.jobs) as ex:
            res = [r for rs in ex.map(lambda c: t4_one(a.cli, a.refroot, c), cases(f"p2r_{grp}")) for r in rs]
        with open(a.out / f"t4_{grp}.csv", "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["file", "func", "what", "reference", "openmtf", "abs_diff", "unit", "pass"])
            w.writerows(res)
        for fn in sorted({r[1] for r in res}):
            rr = [r for r in res if r[1] == fn]
            tot = [r for r in rr if r[2] == "total"]
            err = [r for r in rr if r[2] == "error"]
            print(f"[{ts()}] T4 {grp} func {fn}: totals {len(tot)}, failed {sum(not r[7] for r in tot)}; "
                  f"per-atom {len(rr) - len(tot) - len(err)}, failed {sum(not r[7] for r in rr if r[2].startswith('atom'))}; "
                  f"errors {len(err)}", flush=True)
        rc |= any(not r[7] for r in res)
    print(f"[{ts()}] END total {time.time() - T0:.1f}s", flush=True)
    return int(rc)


if __name__ == "__main__":
    sys.exit(main())

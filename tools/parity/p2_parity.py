#!/usr/bin/env python3
"""P2 T1/T2 parity: real-space functions at the P2-R point sets vs the original Multiwfn (pt_f<N>.txt, E20.10).

Criterion (refdata/tolerances.toml, confirmed 2026-12-02): |openMTF - ref| <= 1 unit of the last printed digit.
NaN printed by the original passes only if openMTF also gives NaN. Functions the CLI reports as "not implemented"
are recorded as failures, not silently omitted.

Usage: OMP_NUM_THREADS=1 python3 -I tools/parity/p2_parity.py --cli BUILD/apps/openmtf/openmtf \
           --refroot /home/kasuga/scratch/openMTF_p0 --out OUTDIR [--funcs 1 2 ...] [--files NAME ...] [--jobs 16]
"""
import argparse, collections, csv, datetime as dt, json, math, re, subprocess, sys, time, tomllib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

FNUM = re.compile(r"^([-+]?(?:\d+\.\d*|\.\d+))(?:[EeDd]([-+]?\d+)|([-+]\d{3}))$")


def ts():
    return dt.datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def parse_ref(s):
    """Fortran E-format value -> (float, unit of last digit). Non-finite -> unit 0."""
    t = s.strip().upper()
    if t in {"NAN", "+NAN", "-NAN"}:
        return math.nan, 0.0
    if t in {"INF", "INFINITY", "+INF", "+INFINITY"}:
        return math.inf, 0.0
    if t in {"-INF", "-INFINITY"}:
        return -math.inf, 0.0
    m = FNUM.match(s.strip())
    if not m:
        raise ValueError(f"cannot parse {s!r}")
    mant, e = m.group(1), int(m.group(2) or m.group(3))
    dec = len(mant.split(".")[1]) if "." in mant else 0
    return float(mant) * 10.0 ** e, 10.0 ** (e - dec)


SCALE_FUNCS = {2, 4, 5, 13, 17, 22, 23, 24, 44}  # refdata/tolerances.toml [p2_functions] ([esp] removed 2026-12-03)
REL = 1e-14
_info_cache = {}


def wfn_info(cli, wf):
    if wf not in _info_cache:
        _info_cache[wf] = json.loads(subprocess.run([cli, "info", wf, "--json"], capture_output=True, text=True,
                                                    check=True).stdout)
    return _info_cache[wf]


def cli_func(cli, wf, fn, p):
    out = subprocess.run([cli, "func", wf, "--func", str(fn), "--xyz", *map(repr, p), "--json"], capture_output=True,
                         text=True, check=True).stdout
    return json.loads(out)["values"][0]


_sto = {}


def sto_gradsum(cli, wf, p):
    data = Path(__file__).resolve().parents[2] / "data"
    if not _sto:
        for l in open(data / "atmrad_sto_fit.txt"):
            if not l.startswith("#"):
                z, _, c, e = l.split()
                _sto.setdefault(int(z), []).append((float(c), float(e)))
        _sto["cut"] = {int(l.split()[0]): float(l.split()[1]) for l in open(data / "element_atmrhocut.txt")
                       if not l.startswith("#")}
    total = 0.0
    for a in wfn_info(cli, wf)["atoms"]:
        r = math.sqrt(sum((p[i] - a["xyz"][i]) ** 2 for i in range(3)))
        if a["Z"] == 0 or r * r >= _sto["cut"][a["Z"]] ** 2 or r == 0:
            continue
        total += sum(c * e * math.exp(-r * e) for c, e in _sto[a["Z"]])
    return total


def pair_scale(cli, wf, r1, r2):
    """(sum_i sqrt(o_i) |phi_i(r1) phi_i(r2)|)^2 / rho_alpha(r1) over alpha spin orbitals (pairfunctype 1)."""
    info = wfn_info(cli, wf)
    orbs = info["orbitals"]  # [energy, occ, spin]
    idx = ",".join(str(i + 1) for i in range(len(orbs)))
    vals = []
    for p in (r1, r2):
        out = json.loads(subprocess.run([cli, "point", wf, "--xyz", *map(repr, p), "--deriv", "0", "--orbitals", idx,
                                         "--json"], capture_output=True, text=True, check=True).stdout)
        vals.append([out["orbitals"][str(i + 1)][0] for i in range(len(orbs))])
    s = ra1 = 0.0
    for i, (_, occ, spin) in enumerate(orbs):
        if spin == 2:
            continue
        o = occ / 2 if spin == 0 else occ
        s += math.sqrt(max(o, 0.0)) * abs(vals[0][i] * vals[1][i])
        ra1 += o * vals[0][i] ** 2
    return s * s / ra1 if ra1 > 0 else math.inf


def scale_bound(cli, wf, p, fn, orb):
    """Bound (2) of [p2_functions] from openMTF's own rho, gradient and sum_j |c_ij g_j| at point p."""
    if fn == 23:  # sum_i |IGM atomic gradient| = delta_g + |grad rho|
        return REL * (cli_func(cli, wf, 23, p) + cli_func(cli, wf, 2, p))
    if fn == 22:  # sum_i |grad of STO-fitted free-atom density| (proatmgrad itype 2)
        return REL * sto_gradsum(cli, wf, p)
    if fn == 17:  # reference point = refxyz default (0,0,0)
        return REL * pair_scale(cli, wf, [0.0, 0.0, 0.0], p)
    args = [cli, "point", wf, "--xyz", *map(repr, p), "--deriv", "1", "--json"]
    if fn in (4, 44):
        args += ["--orbitals", str(orb)]
    out = json.loads(subprocess.run(args, capture_output=True, text=True, check=True).stdout)
    rho = out["rho"][0]
    s = max([rho] + [abs(x) for x in out["grad"][0]])
    if fn == 2:
        return REL * s
    if fn == 13:
        return 0.161620459673995 * REL * s / rho ** (4 / 3) if rho > 0 else math.inf
    if fn == 24:
        return REL * s / rho ** 1.1 if rho > 0 else math.inf
    if fn == 5:
        return REL * rho
    S = out["orbital_abs_scale"][str(orb)][0]
    if fn == 4:
        return REL * S
    return 2 * abs(out["orbitals"][str(orb)][0]) * REL * S + (REL * S) ** 2


def status_failure(name, fn, status):
    return None if status == "ok" else (name, fn, 0, status, "", "", "", False, False)


def run_case(cli, case, refroot, funcs, work):
    name = case["name"].split("/", 1)[1]
    rdir = refroot / "refdata" / "runs" / case["name"] / "nt1"
    wf = str(refroot / case["wavefunction"])
    work.mkdir(parents=True, exist_ok=True)
    pf = work / "pts.txt"
    lines = case["files"]["pts.txt"].split("\n")
    pf.write_text("".join(l + "\n" for l in lines[1:] if l.strip()))
    pts = [[float(x) for x in l.split()] for l in lines[1:] if l.strip()]
    rows, status = [], {}
    for fn in funcs:
        if fn not in case["funcs"]:
            continue
        ref = [l.split() for l in (rdir / f"pt_f{fn}.txt").read_text().split("\n")[1:] if l.strip()]
        args = [cli, "func", wf, "--func", str(fn), "--points-file", str(pf), "--json"]
        if fn == 4:
            args += ["--orbital", str(case["orbitals"][0])]
        if fn == 44:
            args += ["--orbital", str(case["orbitals"][-1])]
        if fn == 20:
            args += ["--edr-d", repr(case["edr_d"])]
        p = subprocess.run(args, capture_output=True, text=True)
        if p.returncode != 0:
            msg = p.stderr.strip()[-300:]
            status[fn] = "not_implemented" if "not implemented" in msg else "error: " + msg
            continue
        ours = json.loads(p.stdout)["values"]
        if len(ours) != len(ref):
            status[fn] = f"error: {len(ours)} values for {len(ref)} points"
            continue
        status[fn] = "ok"
        for k, (r, o) in enumerate(zip(ref, ours)):
            rv, unit = parse_ref(r[3])
            if not math.isfinite(rv) or not math.isfinite(o):
                ok = math.isnan(rv) and math.isnan(o)
                diff = 0.0 if ok else math.inf
            else:
                diff = abs(o - rv)
                ok = diff <= unit
            by_scale = False
            if not ok and fn in SCALE_FUNCS and math.isfinite(diff):
                orb = case["orbitals"][0] if fn == 4 else case["orbitals"][-1]
                bound = scale_bound(cli, wf, pts[k], fn, orb)
                # an infinite/NaN bound (rho <= 0 makes 13/24/17 undefined) is not a criterion: unit rule only
                ok = by_scale = math.isfinite(bound) and diff <= bound
            rows.append((name, fn, k + 1, r[3], o, diff, unit, ok, by_scale))
    return name, status, rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cli", required=True)
    ap.add_argument("--refroot", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--funcs", nargs="*", type=int)
    ap.add_argument("--files", nargs="*")
    ap.add_argument("--jobs", type=int, default=16)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    cases, skipped = [], []
    for f in sorted(set((a.refroot / "refdata" / "cases" / "p2r_pts").glob("*.toml"))):
        c = tomllib.load(open(f, "rb"))
        meta = a.refroot / "refdata" / "runs" / c["name"] / "nt1" / "meta.json"
        if not meta.exists() or json.loads(meta.read_text())["status"] != "ok":
            skipped.append(c["name"].split("/", 1)[1])  # e.g. graphene (PBC): no reference; listed in END line
            continue
        if a.files and c["name"].split("/", 1)[1] not in a.files:
            continue
        cases.append(c)
    funcs = a.funcs or cases[0]["funcs"]
    T0 = time.time()
    print(f"[{ts()}] START {len(cases)} files, funcs={funcs}, cli={a.cli}", flush=True)
    with ThreadPoolExecutor(a.jobs) as ex:
        res = list(ex.map(lambda c: run_case(a.cli, c, a.refroot, funcs, a.out / "work" / c["name"].split("/", 1)[1]),
                          cases))
    per_func = collections.defaultdict(lambda: collections.Counter())
    fails = []
    for name, status, rows in res:
        for fn, st in status.items():
            per_func[fn]["files_" + ("ok" if st == "ok" else st.split(":")[0])] += 1
            failure = status_failure(name, fn, st)
            if failure is not None:  # includes CLI "not implemented": absence of data is never a pass
                fails.append(failure)
        for row in rows:
            per_func[row[1]]["values"] += 1
            if row[8]:
                per_func[row[1]]["by_scale"] += 1
            if math.isnan(row[4]) and isinstance(row[3], str) and row[3].upper() == "NAN":
                per_func[row[1]]["nan_both"] += 1
            if not row[7]:
                per_func[row[1]]["failed"] += 1
                fails.append(row)
    with open(a.out / "failures.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["file", "func", "point", "reference", "openmtf", "abs_diff", "unit_last_digit", "pass", "by_scale"])
        w.writerows(fails)
    nfail = len(fails)
    nnotimpl = sum(c["files_not_implemented"] for c in per_func.values())
    with open(a.out / "summary.md", "w") as f:
        f.write(f"# P2 T1 对照（{ts()}，tools/parity/p2_parity.py）\n\n判据：|openMTF − 原版| ≤ 原版打印值最后一位的 1 个单位"
                "（refdata/tolerances.toml）；函数 2/4/5/13/17/22/23/24/44 另有尺度判据 [p2_functions]（用户 2026-12-02 确认）；"
                "原版 NaN 时要求 openMTF 也是 NaN。\n\n"
                "| 函数 | 文件 ok | 未实现 | 出错 | 比较值 | 双方 NaN | 靠尺度判据通过 | 不通过 |\n|---|---|---|---|---|---|---|---|\n")
        for fn in sorted(per_func):
            c = per_func[fn]
            f.write(f"| {fn} | {c['files_ok']} | {c['files_not_implemented']} | {c['files_error']} | {c['values']} | "
                    f"{c['nan_both']} | {c['by_scale']} | {c['failed']} |\n")
    print(f"[{ts()}] END   values={sum(c['values'] for c in per_func.values())} failed={nfail} "
          f"not_implemented={nnotimpl} skipped_cases={skipped}  total {time.time() - T0:.1f}s", flush=True)
    return 1 if nfail or nnotimpl or any(c["files_error"] for c in per_func.values()) else 0


if __name__ == "__main__":
    sys.exit(main())

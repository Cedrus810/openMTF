#!/usr/bin/env python3
"""Parity for P2-M3 extras: plane type 8 and planeesp (old/LIBRETA).

Usage: python3 -I tools/parity/p2_plane_extra_parity.py --cli BUILD/apps/openmtf/openmtf \
       --refroot /home/kasuga/scratch/openMTF_p0 --out OUTDIR
"""
import argparse, csv, math, re, subprocess, time, tomllib
from pathlib import Path

NUM = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+)(?:[EeDd][-+]?\d+|[-+]\d{3})?")


def parse(s):
    m = NUM.fullmatch(s.strip())
    if not m:
        raise ValueError(s)
    u = s.upper().replace("D", "E")
    mm = re.match(r"([-+]?(?:\d+\.\d*|\.\d+))(?:E([-+]?\d+)|([-+]\d{3}))?$", u)
    mant = mm.group(1)
    e = int(mm.group(2) or mm.group(3) or 0)
    dec = len(mant.split(".")[1]) if "." in mant else 0
    return float(mant) * 10.0**e, 10.0 ** (e-dec)


def run_case(cli, case, refroot, work):
    name = case["name"].split("/", 1)[1]
    rdir = refroot / "refdata" / "runs" / case["name"] / "nt1"
    wf = str(refroot / case["wavefunction"])
    work.mkdir(parents=True, exist_ok=True)
    out = work / "plane.txt"
    n = case["plane_n"]
    cmd = [cli, "plane", wf, "--func", str(case.get("func", 1)), "--n", f"{n[0]},{n[1]}", "--out", str(out)]
    if case["plane_type"] == 8:
        cmd += ["--parallel-atoms", ",".join(map(str, case["plane_atoms"])),
                "--distance", str(case["plane_distance_angstrom"]), "--length", str(case["plane_length_angstrom"])]
    else:
        cmd += ["--points", ";".join(",".join(map(repr, p)) for p in case["plane_points"])]
    if case.get("esp_code") == 1:
        cmd += ["--esp-code", "old"]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode:
        return [(name, 0, "error", "", proc.stderr[-300:], math.inf, 0, False)]
    ref_lines = (rdir / "plane.txt").read_text().splitlines()
    our_lines = out.read_text().splitlines()
    rows = []
    if len(ref_lines) != len(our_lines):
        rows.append((name, 0, "line_count", str(len(ref_lines)), str(len(our_lines)), math.inf, 0, False))
        return rows
    for i, (a, b) in enumerate(zip(ref_lines, our_lines), 1):
        aa, bb = a.split(), b.split()
        if len(aa) != 6 or len(bb) != 6:
            rows.append((name, i, "columns", str(len(aa)), str(len(bb)), math.inf, 0, False))
            continue
        for j, (x, y) in enumerate(zip(aa, bb), 1):
            rv, unit = parse(x)
            ov, _ = parse(y)
            diff = abs(ov-rv)
            ok = diff <= unit * (1+1e-6)
            rows.append((name, i*10+j, j, x, y, diff, unit, ok))
    ref_text = (rdir / "stdout.txt").read_text()
    for label in ("minimum", "maximum"):
        rr = re.search(rf"The {label} of data:\s+(\S+)", ref_text)
        oo = re.search(rf"The {label} of data:\s+(\S+)", proc.stdout)
        if rr and oo:
            rv = float(rr.group(1)); ov = float(oo.group(1)); diff = abs(ov-rv)
            ok = diff <= 1e-10 * max(abs(rv), 1e-300)
            rows.append((name, 0, label, rr.group(1), oo.group(1), diff, 1e-10*abs(rv), ok))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cli", required=True)
    ap.add_argument("--refroot", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    cases = []
    for group in ("p2r_plane8", "p2r_planeesp"):
        for f in sorted((a.refroot / "refdata" / "cases" / group).glob("*.toml")):
            cases.append(tomllib.loads(f.read_text()))
    t0 = time.time(); rows = []
    for c in cases:
        rows += run_case(a.cli, c, a.refroot, a.out / "work" / c["name"].replace("/", "_"))
    with open(a.out / "failures.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["file", "row", "field", "reference", "openmtf", "abs_diff", "unit", "pass"])
        w.writerows(r for r in rows if not r[-1])
    failed = sum(not r[-1] for r in rows)
    (a.out / "summary.md").write_text(
        f"# P2 平面类型 8 / planeesp 对照\n\n案例 {len(cases)}，数值 {len(rows)}，不通过 {failed}。\n\n"
        "坐标按 f10.5 的一个打印单位，函数值按 E20.10 的一个打印单位；min/max 按 list_directed 相对 1e-10。\n")
    print(f"END cases={len(cases)} values={len(rows)} failed={failed} elapsed={time.time()-t0:.1f}s")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())

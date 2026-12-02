#!/usr/bin/env python3
"""P1 parity: openMTF CLI vs P0 reference data of the original Multiwfn (T1 load info, T2 point values).

Criterion (refdata/tolerances.toml, confirmed 2026-12-02): per value |ours - ref| <= 1 unit of the last printed
digit of the reference string.

Usage (run on LOCAL disk; refroot = tree holding refdata/ and the examples, e.g. /home/kasuga/scratch/openMTF_p0):
  python3 -I tools/parity/p1_parity.py --cli BUILD/apps/openmtf/openmtf --refroot R --out OUTDIR [--formats wfn]
Writes OUTDIR/summary.md, OUTDIR/failures.csv, OUTDIR/per_file.csv, OUTDIR/work/<case>/ (CLI outputs).
"""
import argparse, collections, csv, datetime as dt, json, re, subprocess, sys, time, tomllib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

EF = re.compile(r"^([-+]?)(\d*)\.(\d+)(?:[EeDd]([-+]?\d+)|([-+]\d{3}))$")  # incl. "0.1231098109-103"
FF = re.compile(r"^([-+]?)(\d*)\.(\d+)$")
SPIN_NAMES = {0: {"A+B"}, 1: {"A", "Alpha"}, 2: {"B", "Beta"}}
DERIV_REL_TO_SCALE = 1e-14  # refdata/tolerances.toml [derivative_components] and [orbital_values] (same value)


def ts():
    return dt.datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def log(msg):
    print(f"[{ts()}] {msg}", flush=True)


def ffloat(raw):
    m = EF.match(raw)
    if m and m.group(5):
        return float(raw[: -4] + "E" + m.group(5))
    return float(raw.replace("D", "E"))


# Multiwfn prints wfntype 0 as "restricted closed-shell single-determinant" (.wfn/.wfx) or "restricted
# single-determinant" (.fch/.molden/.mwfn); compare the type, not the wording
KIND_OF = {"restricted closed-shell single-determinant wavefunction": 0,
           "restricted single-determinant wavefunction": 0,
           "unrestricted single-determinant wavefunction": 1, "restricted open-shell wavefunction": 2,
           "restricted multiconfiguration wavefunction": 3, "unrestricted multiconfiguration wavefunction": 4}


def unit(raw):
    """one unit of the last printed digit"""
    m = EF.match(raw)
    if m:
        return 10.0 ** (int(m.group(4) or m.group(5)) - len(m.group(3)))
    m = FF.match(raw)
    if m:
        return 10.0 ** (-len(m.group(3)))
    return 1.0


def fmt_of(name):
    n = name.lower()
    for e in ("molden.input", "molden", "fchk", "fch", "wfn", "wfx", "mwfn"):
        if n.endswith("." + e):
            return "molden" if e.startswith("molden") else e
    return "?"


class Cmp:
    def __init__(self, case):
        self.case = case
        self.n = collections.Counter()
        self.fail = collections.Counter()
        self.n_scale = collections.Counter()  # passed only through the derivative scale criterion
        self.rows = []  # failures

    def num(self, qty, ref_raw, ours, where="", scale=None):
        """scale: for derivative components, s = max(rho, max |component| of the same tensor) -> also pass if
        |diff| <= DERIV_REL_TO_SCALE * s (refdata/tolerances.toml [derivative_components], confirmed 2026-12-02)"""
        self.n[qty] += 1
        ref = ffloat(ref_raw)
        u = unit(ref_raw)
        d = abs(ours - ref)
        if d <= u * (1 + 1e-9):
            return
        if scale is not None and d <= DERIV_REL_TO_SCALE * scale:
            self.n_scale[qty] += 1
            return
        self.fail[qty] += 1
        self.rows.append([self.case, qty, where, ref_raw, repr(ours), f"{d:.3e}", f"{d / u:.2f}"])

    def eq(self, qty, ref, ours, where=""):
        self.n[qty] += 1
        if ref != ours:
            self.fail[qty] += 1
            self.rows.append([self.case, qty, where, str(ref), str(ours), "", ""])


def run_cli(cli, args, cwd):
    p = subprocess.run([cli] + args, capture_output=True, text=True, cwd=cwd)
    if p.returncode != 0:
        raise RuntimeError(p.stderr.strip()[-500:])
    return json.loads(p.stdout)


def stdin_points(stdin):
    """points fed to menu 1 as 'x,y,z' followed by unit line '1' (Bohr)"""
    pts = []
    for line in stdin.splitlines():
        parts = line.split(",")
        if len(parts) == 3:
            try:
                pts.append([float(x) for x in parts])
            except ValueError:
                pass
    return pts


def compare_point_stage(C, stage_vals, info, D, orbitals, npts, label):
    """stage_vals: values.json of an atoms/points run; D: CLI point JSON (npts points); evaluations = len(orbitals)*npts"""
    sc = collections.defaultdict(list)
    for lab, raw in stage_vals["scalar"]:
        sc[lab].append(raw)
    keymap = {"Density of all electrons": "rho", "Density of Alpha electrons": "rho_alpha",
              "Density of Beta electrons": "rho_beta"}
    nev = max(1, len(orbitals)) * npts
    for lab, key in keymap.items():
        refs = sc.get(lab, [])
        if len(refs) != nev:
            C.eq(f"{label}:{key}:count", nev, len(refs)); continue
        for k, raw in enumerate(refs):
            p = k % npts
            if key == "rho":
                ours = D["rho"][p]
            else:  # menu 1 (sub.f90 showptprop): (rho +- spin)/2, rho includes EDF, spin (fspindens) does not
                spin = D["rho_alpha"][p] - D["rho_beta"][p]
                ours = (D["rho"][p] + spin) / 2 if key == "rho_alpha" else (D["rho"][p] - spin) / 2
            C.num(f"{label}:{key}", raw, ours, f"pt{p + 1}")
    refs = sc.get("Spin density of electrons", [])
    for k, raw in enumerate(refs[:nev]):
        p = k % npts
        C.num(f"{label}:spin", raw, D["rho_alpha"][p] - D["rho_beta"][p], f"pt{p + 1}")
    refs = sc.get("Laplacian of electron density", [])
    for k, raw in enumerate(refs[:nev]):
        p = k % npts
        h = D["hess"][p]
        C.num(f"{label}:laplacian", raw, h[0] + h[4] + h[8], f"pt{p + 1}")
    rho_ref = sc.get("Density of all electrons", [])
    for key, out, n in (("grad", "grad", 3), ("hessian", "hess", 9)):
        for k, m in enumerate(stage_vals[key][:nev]):
            p = k % npts
            s = max([abs(ffloat(x)) for x in m["raw"]] + ([abs(ffloat(rho_ref[k]))] if k < len(rho_ref) else []))
            for c in range(n):
                where = f"pt{p + 1}." + ("xyz"[c] if n == 3 else str(c))
                C.num(f"{label}:{key}", m["raw"][c], D[out][p][c], where, scale=s)
    for k, m in enumerate(stage_vals["orbval"]):
        orb = int(m["raw"][0])
        p = k % npts
        S = D["orbital_abs_scale"][str(orb)][p]  # refdata/tolerances.toml [orbital_values]
        C.num(f"{label}:orbital", m["raw"][1], D["orbitals"][str(orb)][p], f"orb{orb}.pt{p + 1}", scale=S)


def do_case(name, a):
    R = Path(a.refroot) / "refdata"
    C = Cmp(name)
    work = Path(a.out) / "work" / name
    work.mkdir(parents=True, exist_ok=True)
    inv_case = tomllib.loads((R / "cases" / "inv" / f"{name}.toml").read_text())
    wf = str(Path(a.refroot) / inv_case["wavefunction"])
    status = "ok"
    try:
        info = run_cli(a.cli, ["info", wf, "--json"], work)
    except Exception as e:
        return name, "load_error: " + str(e), C, False
    (work / "info.json").write_text(json.dumps(info))
    inv = json.loads((R / "runs" / "inv" / name / "nt1" / "values.json").read_text())

    # ---- T1: load information ----
    C.eq("T1:natoms", int(inv["natoms"][0]["raw"][0]), info["natoms"])
    C.eq("T1:ngtf", int(inv["ngtf"][0]["raw"][0]), info["nprims"])
    if inv["nbasis"]:
        C.eq("T1:nbasis", int(inv["nbasis"][0]["raw"][0]), info["nbasis"])
    C.eq("T1:norb", len(inv["orb"]), info["nmo"])
    C.eq("T1:wfntype", KIND_OF.get(inv["wfntype"][0][0], inv["wfntype"][0][0]), info["kind"])
    for raw, ours in zip(inv["electrons"][0]["raw"], (info["nelec"], info["nalpha"], info["nbeta"])):
        C.num("T1:electrons", raw, ours)
    if inv["energy"]:
        C.num("T1:energy", inv["energy"][0]["raw"][0], info["total_energy"])
    for j, (g, o) in enumerate(zip(inv["gtf"], info["gtf"])):
        C.eq("T1:gtf_center", int(g[1]), o[0], f"gtf{j + 1}")
        C.eq("T1:gtf_type", g[3], o[1], f"gtf{j + 1}")
        C.num("T1:gtf_exp", g[4], o[2], f"gtf{j + 1}")
    for i, (r, o) in enumerate(zip(inv["orb"], info["orbitals"])):
        C.num("T1:orb_energy", r[2], o[0], f"orb{i + 1}")
        C.num("T1:orb_occ", r[4], o[1], f"orb{i + 1}")
        C.eq("T1:orb_spin", r[5] in SPIN_NAMES[o[2]], True, f"orb{i + 1}:{r[5]}")

    atoms_v = json.loads((R / "runs" / "atoms" / name / "nt1" / "values.json").read_text())
    for m in atoms_v["atom_xyz"]:
        i = int(m["raw"][0]) - 1
        for c in range(3):
            C.num("T1:atom_xyz", m["raw"][1 + c], info["atoms"][i]["xyz"][c], f"atom{i + 1}.{'xyz'[c]}")

    # ---- T2: point values (ECP files need EDF, supplied since P2-M1; skip only if none could be attached) ----
    if info["needs_edf"] and not info.get("edf_prims"):
        status = "T2 skipped (ECP without EDF)"
    else:
        atoms_case = tomllib.loads((R / "cases" / "atoms" / f"{name}.toml").read_text())
        nuc = [atom["xyz"] for atom in info["atoms"]]
        pf = work / "atoms_points.txt"
        pf.write_text("".join(f"{x!r} {y!r} {z!r}\n" for x, y, z in nuc))
        orbs = [o for o in atoms_case.get("orbitals", []) if o]
        args = ["point", wf, "--points-file", str(pf), "--deriv", "2", "--json"]
        if orbs:
            args += ["--orbitals", ",".join(map(str, orbs))]
        D = run_cli(a.cli, args, work)
        (work / "atoms_points.json").write_text(json.dumps(D))
        compare_point_stage(C, atoms_v, info, D, [1], len(nuc), "T2nuc")

        pts_case = tomllib.loads((R / "cases" / "points" / f"{name}.toml").read_text())
        pts = stdin_points(pts_case["stdin"])
        orbs = [o for o in pts_case["orbitals"] if o]
        npts = len(pts) // max(1, len(orbs))
        pts = pts[:npts]
        pf = work / "points.txt"
        pf.write_text("".join(f"{x!r} {y!r} {z!r}\n" for x, y, z in pts))
        args = ["point", wf, "--points-file", str(pf), "--deriv", "2", "--json"]
        if orbs:
            args += ["--orbitals", ",".join(map(str, orbs))]
        D = run_cli(a.cli, args, work)
        (work / "points.json").write_text(json.dumps(D))
        pv = json.loads((R / "runs" / "points" / name / "nt1" / "values.json").read_text())
        compare_point_stage(C, pv, info, D, orbs, npts, "T2pts")
    return name, status, C, True


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cli", required=True)
    ap.add_argument("--refroot", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--formats", nargs="+", default=["wfn"])
    ap.add_argument("--jobs", type=int, default=32)
    a = ap.parse_args()
    R = Path(a.refroot) / "refdata"
    names = sorted({p.stem for p in (R / "cases" / "inv").glob("*.toml")})
    names = [n for n in names if fmt_of(n) in a.formats]
    Path(a.out).mkdir(parents=True, exist_ok=True)
    T0 = time.time()
    log(f"START {len(names)} files, formats={a.formats}, cli={a.cli}")
    with ThreadPoolExecutor(a.jobs) as ex:
        res = list(ex.map(lambda n: do_case(n, a), names))

    tot_n, tot_f, tot_s = collections.Counter(), collections.Counter(), collections.Counter()
    fails = []
    per_file = []
    for name, status, C, loaded in res:
        tot_n.update(C.n)
        tot_f.update(C.fail)
        tot_s.update(C.n_scale)
        fails += C.rows
        per_file.append([name, status, sum(C.n.values()), sum(C.fail.values())])
    with open(Path(a.out) / "failures.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["file", "quantity", "where", "reference", "openmtf", "abs_diff", "diff_in_units"])
        w.writerows(fails)
    with open(Path(a.out) / "per_file.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["file", "status", "values_compared", "values_failed"])
        w.writerows(per_file)
    L = [f"# P1 对照结果（{ts()}，由 tools/parity/p1_parity.py 生成）", "",
         f"判据：逐值 |openMTF − 原版| ≤ 原版打印值最后一位的 1 个单位（refdata/tolerances.toml，用户 2026-12-02 确认）。",
         f"格式：{a.formats}；文件 {len(names)} 个；CLI：`{a.cli}`。", "",
         "导数分量（grad/hessian）另有尺度判据：|差| ≤ 1e-14 × max(ρ, 同一张量最大分量)（用户 2026-12-02 确认）。",
         "轨道值另有尺度判据：|差| ≤ 1e-14 × Σ_j|c_ij·g_j(r)|（用户 2026-12-02 确认）。", "",
         "| 量 | 比较个数 | 其中靠尺度判据通过 | 不通过 |", "|---|---|---|---|"]
    for q in sorted(tot_n):
        L.append(f"| {q} | {tot_n[q]} | {tot_s[q]} | {tot_f[q]} |")
    L += ["", "## 每个文件", "", "| 文件 | 状态 | 比较个数 | 不通过 |", "|---|---|---|---|"]
    L += [f"| {r[0]} | {r[1]} | {r[2]} | {r[3]} |" for r in per_file]
    if fails:
        L += ["", f"## 不通过（前 30 条，全部见 failures.csv，共 {len(fails)} 条）", "",
              "| 文件 | 量 | 位置 | 原版 | openMTF | 差（单位数） |", "|---|---|---|---|---|---|"]
        L += [f"| {r[0]} | {r[1]} | {r[2]} | {r[3]} | {r[4]} | {r[6]} |" for r in fails[:30]]
    (Path(a.out) / "summary.md").write_text("\n".join(L) + "\n")
    nload = sum(1 for r in res if not r[3])
    log(f"END   values={sum(tot_n.values())} failed={sum(tot_f.values())} load_errors={nload}  total {time.time() - T0:.1f}s")
    return 0 if not fails and not nload else 1


if __name__ == "__main__":
    sys.exit(main())

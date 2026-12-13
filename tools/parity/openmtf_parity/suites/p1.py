"""P1 suites (ported from tools/parity/p1_parity.py and p1_t4.py).

p1.load_points: T1 load information and T2 point values of the P0 reference runs (refdata/cases/inv|atoms|points).
p1.t4: orbital orthonormality, report only (user 2026-12-02: "T4 改为只报告，积分另设硬检查").
"""
from __future__ import annotations

import json

import tomllib

from .. import numbers
from ..rules.basic import within_units
from . import FORMATS, Case, ConfigError, Suite, fmt_of, register

P1_GUARD = 1e-9  # float guard of p1_parity.py (see rules/basic.py)
SPIN_NAMES = {0: {"A+B"}, 1: {"A", "Alpha"}, 2: {"B", "Beta"}}
# Multiwfn prints wfntype 0 as "restricted closed-shell single-determinant" (.wfn/.wfx) or "restricted
# single-determinant" (.fch/.molden/.mwfn); compare the type, not the wording
KIND_OF = {"restricted closed-shell single-determinant wavefunction": 0,
           "restricted single-determinant wavefunction": 0,
           "unrestricted single-determinant wavefunction": 1, "restricted open-shell wavefunction": 2,
           "restricted multiconfiguration wavefunction": 3, "unrestricted multiconfiguration wavefunction": 4}


def spin_tag(info: dict) -> str:
    return "closed_shell" if info.get("kind") in (0, 3) else "open_shell"


def stdin_points(stdin: str) -> list[list[float]]:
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


def inv_cases(ctx, formats) -> list[Case]:
    R = ctx.refroot / "refdata" / "cases" / "inv"
    if not R.is_dir():
        raise ConfigError(f"{R} not found (--refroot must hold refdata/cases)")
    out = []
    for p in sorted(R.glob("*.toml")):
        name = p.stem
        if fmt_of(name) not in formats or (ctx.files and name not in ctx.files):
            continue
        wf = tomllib.loads(p.read_text())["wavefunction"]
        out.append(Case(name, {"format": fmt_of(name), "command": "info,point"}, {"wavefunction": wf}))
    return out


@register
class LoadPoints(Suite):
    name = "p1.load_points"
    phase, milestone = "P1", "M1-M5"
    description = "T1 load information and T2 density/derivative/orbital values vs P0 reference runs"
    expected_coverage = {"format": list(FORMATS)}

    def add_arguments(self, parser):
        parser.add_argument("--formats", nargs="+", default=list(FORMATS), help="p1.*: wavefunction formats")

    def cases(self, ctx):
        return inv_cases(ctx, ctx.options.formats)

    def num(self, rec, quantity, ref_raw, ours, where="", scale=None, rule=""):
        ref, u = numbers.parse(ref_raw)
        d = abs(ours - ref)
        if within_units(d, u, guard=P1_GUARD):
            return rec.value(quantity, where, ref_raw, ours, True)
        if scale is not None and d <= scale[0] * scale[1]:
            return rec.value(quantity, where, ref_raw, ours, True, rule=rule)
        return rec.value(quantity, where, ref_raw, ours, False, diff=d, unit=u)

    def point_stage(self, ctx, rec, stage, D, orbitals, npts, label):
        rel_d = ctx.scale.deriv_rel
        rel_o = ctx.scale.orbital_rel
        sc: dict = {}
        for lab, raw in stage["scalar"]:
            sc.setdefault(lab, []).append(raw)
        keymap = {"Density of all electrons": "rho", "Density of Alpha electrons": "rho_alpha",
                  "Density of Beta electrons": "rho_beta"}
        nev = max(1, len(orbitals)) * npts
        for lab, key in keymap.items():
            refs = sc.get(lab, [])
            if len(refs) != nev:
                rec.equal(f"{label}:{key}:count", "", nev, len(refs))
                continue
            for k, raw in enumerate(refs):
                p = k % npts
                if key == "rho":
                    ours = D["rho"][p]
                else:  # menu 1 (sub.f90 showptprop): (rho +- spin)/2, rho includes EDF, spin (fspindens) does not
                    spin = D["rho_alpha"][p] - D["rho_beta"][p]
                    ours = (D["rho"][p] + spin) / 2 if key == "rho_alpha" else (D["rho"][p] - spin) / 2
                self.num(rec, f"{label}:{key}", raw, ours, f"pt{p + 1}")
        for k, raw in enumerate(sc.get("Spin density of electrons", [])[:nev]):
            p = k % npts
            self.num(rec, f"{label}:spin", raw, D["rho_alpha"][p] - D["rho_beta"][p], f"pt{p + 1}")
        for k, raw in enumerate(sc.get("Laplacian of electron density", [])[:nev]):
            p = k % npts
            h = D["hess"][p]
            self.num(rec, f"{label}:laplacian", raw, h[0] + h[4] + h[8], f"pt{p + 1}")
        rho_ref = sc.get("Density of all electrons", [])
        for key, out, n in (("grad", "grad", 3), ("hessian", "hess", 9)):
            for k, m in enumerate(stage[key][:nev]):
                p = k % npts
                s = max([abs(numbers.value(x)) for x in m["raw"]] +
                        ([abs(numbers.value(rho_ref[k]))] if k < len(rho_ref) else []))
                for c in range(n):
                    where = f"pt{p + 1}." + ("xyz"[c] if n == 3 else str(c))
                    self.num(rec, f"{label}:{key}", m["raw"][c], D[out][p][c], where, scale=(rel_d, s),
                             rule="derivative_components")
        for k, m in enumerate(stage["orbval"]):
            orb = int(m["raw"][0])
            p = k % npts
            S = D["orbital_abs_scale"][str(orb)][p]
            self.num(rec, f"{label}:orbital", m["raw"][1], D["orbitals"][str(orb)][p], f"orb{orb}.pt{p + 1}",
                     scale=(rel_o, S), rule="orbital_values")

    def run(self, ctx, case):
        rec = self.record(ctx, case)
        R = ctx.refroot / "refdata"
        name = case.id
        work = ctx.out / "work" / name
        work.mkdir(parents=True, exist_ok=True)
        wf = str(ctx.refroot / case.data["wavefunction"])
        try:
            info = ctx.runner.json(["info", wf, "--json-legacy"], name)
        except Exception as e:  # noqa: BLE001
            rec.error("load_error: " + str(e))
            return rec
        rec.tags["spin"] = spin_tag(info)
        (work / "info.json").write_text(json.dumps(info))
        inv = json.loads((R / "runs" / "inv" / name / "nt1" / "values.json").read_text())
        # ---- T1: load information
        rec.equal("T1:natoms", "", int(inv["natoms"][0]["raw"][0]), info["natoms"])
        rec.equal("T1:ngtf", "", int(inv["ngtf"][0]["raw"][0]), info["nprims"])
        if inv["nbasis"]:
            rec.equal("T1:nbasis", "", int(inv["nbasis"][0]["raw"][0]), info["nbasis"])
        rec.equal("T1:norb", "", len(inv["orb"]), info["nmo"])
        rec.equal("T1:wfntype", "", KIND_OF.get(inv["wfntype"][0][0], inv["wfntype"][0][0]), info["kind"])
        for raw, ours in zip(inv["electrons"][0]["raw"], (info["nelec"], info["nalpha"], info["nbeta"])):
            self.num(rec, "T1:electrons", raw, ours)
        if inv["energy"]:
            self.num(rec, "T1:energy", inv["energy"][0]["raw"][0], info["total_energy"])
        for j, (g, o) in enumerate(zip(inv["gtf"], info["gtf"])):
            rec.equal("T1:gtf_center", f"gtf{j + 1}", int(g[1]), o[0])
            rec.equal("T1:gtf_type", f"gtf{j + 1}", g[3], o[1])
            self.num(rec, "T1:gtf_exp", g[4], o[2], f"gtf{j + 1}")
        for i, (r, o) in enumerate(zip(inv["orb"], info["orbitals"])):
            self.num(rec, "T1:orb_energy", r[2], o[0], f"orb{i + 1}")
            self.num(rec, "T1:orb_occ", r[4], o[1], f"orb{i + 1}")
            rec.equal("T1:orb_spin", f"orb{i + 1}:{r[5]}", True, r[5] in SPIN_NAMES[o[2]])
        atoms_v = json.loads((R / "runs" / "atoms" / name / "nt1" / "values.json").read_text())
        for m in atoms_v["atom_xyz"]:
            i = int(m["raw"][0]) - 1
            for c in range(3):
                self.num(rec, "T1:atom_xyz", m["raw"][1 + c], info["atoms"][i]["xyz"][c], f"atom{i + 1}.{'xyz'[c]}")
        # ---- T2: point values (ECP files need EDF, supplied since P2-M1; skip only if none could be attached)
        if info["needs_edf"] and not info.get("edf_prims"):
            rec.message = "T2 skipped (ECP without EDF)"
            return rec
        atoms_case = tomllib.loads((R / "cases" / "atoms" / f"{name}.toml").read_text())
        nuc = [atom["xyz"] for atom in info["atoms"]]
        pf = work / "atoms_points.txt"
        pf.write_text("".join(f"{x!r} {y!r} {z!r}\n" for x, y, z in nuc))
        orbs = [o for o in atoms_case.get("orbitals", []) if o]
        args = ["point", wf, "--points-file", str(pf), "--deriv", "2", "--json-legacy"]
        if orbs:
            args += ["--orbitals", ",".join(map(str, orbs))]
        D = ctx.runner.json(args, name)
        self.point_stage(ctx, rec, atoms_v, D, [1], len(nuc), "T2nuc")
        pts_case = tomllib.loads((R / "cases" / "points" / f"{name}.toml").read_text())
        pts = stdin_points(pts_case["stdin"])
        orbs = [o for o in pts_case["orbitals"] if o]
        npts = len(pts) // max(1, len(orbs))
        pts = pts[:npts]
        pf = work / "points.txt"
        pf.write_text("".join(f"{x!r} {y!r} {z!r}\n" for x, y, z in pts))
        args = ["point", wf, "--points-file", str(pf), "--deriv", "2", "--json-legacy"]
        if orbs:
            args += ["--orbitals", ",".join(map(str, orbs))]
        D = ctx.runner.json(args, name)
        pv = json.loads((R / "runs" / "points" / name / "nt1" / "values.json").read_text())
        self.point_stage(ctx, rec, pv, D, orbs, npts, "T2pts")
        return rec


@register
class T4(Suite):
    name = "p1.t4"
    phase, milestone = "P1", "T4"
    description = "orbital orthonormality C S C^T = I, report only (P1 acceptance 2026-12-02)"
    REPORT_ONLY = "p1_t4_report_only"  # user decision recorded in docs/acceptance/P1_acceptance_2026-12-02.md

    def cases(self, ctx):
        return [c for c in inv_cases(ctx, ("fch", "fchk", "molden", "mwfn"))
                if c.data["wavefunction"].lower().endswith((".fch", ".fchk", ".molden", ".molden.input", ".mwfn"))]

    def run(self, ctx, case):
        rec = self.record(ctx, case)
        rec.tags["command"] = "orthonorm"
        proc = ctx.runner.run(["orthonorm", str(ctx.refroot / case.data["wavefunction"]), "--json-legacy"], case.id)
        if proc.returncode != 0:
            rec.error(proc.stderr.strip()[-300:])
            return rec
        r = json.loads(proc.stdout)
        rec.extra = {k: r[k] for k in ("nbasis", "n_present", "max_dev_present", "max_ratio_present",
                                       "max_ratio_occupied", "diagS_min", "diagS_max", "pass")}
        rec.value("orthonormality ratio", "max over orbitals present", 1.0, r["max_ratio_present"], r["pass"],
                  report_only=self.REPORT_ONLY)
        return rec

"""P3 suites. p3.m1 ports tools/parity/p3_m1_parity.py with the confirmed scope fixes."""
from __future__ import annotations

import json
import math
import re

import tomllib

from .. import numbers
from . import Case, ConfigError, Suite, fmt_of, register

NUM = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[EeDd][-+]?\d+|[-+]\d{3})?")
HEADING = re.compile(r"^\s*Bond (?:orders with absolute value|order from mixed alpha&beta density matrix).*$", re.M)
ATOM_ID = re.compile(r"(\d+)\([A-Za-z]{1,2}\s*\)")


def close(a, b, tol):
    return math.isfinite(a) and math.isfinite(b) and abs(a - b) <= tol


def bond_blocks(text):
    headings = list(HEADING.finditer(text))
    blocks = []
    for i, match in enumerate(headings):
        end = headings[i + 1].start() if i + 1 < len(headings) else len(text)
        rows = []
        for line in text[match.end():end].splitlines():
            if not re.match(r"^\s*#\s*\d+:", line):
                continue
            ids = ATOM_ID.findall(line)
            values = [float(x) for x in NUM.findall(line)][3:]
            rows.append((int(ids[0]) - 1, int(ids[1]) - 1, values))
        blocks.append(rows)
    return blocks


@register
class P3M1(Suite):
    name = "p3.m1"
    phase, milestone = "P3", "M1"
    description = "charges, populations, orbital composition and bond orders vs P3-R M1"
    expected_coverage = {"format": ["wfn", "wfx", "fch", "fchk", "molden", "mwfn"]}

    def cases(self, ctx):
        root = ctx.refroot / "refdata" / "cases" / "p3r_m1"
        if not root.is_dir():
            raise ConfigError(f"{root} not found")
        out = []
        for path in sorted(root.glob("*.toml")):
            case = tomllib.loads(path.read_text())
            if "graphene" in case["wavefunction"].lower():  # PBC excluded by the P3-M1 acceptance scope
                continue
            if ctx.files and path.stem not in ctx.files:
                continue
            out.append(Case(path.stem, {"format": fmt_of(path.stem), "command": "charge,orbcomp,bondorder"},
                            {"case": case}))
        return out

    def check(self, rec, tol, group, index, got, ref):
        return rec.value(group, str(index), ref, got, close(got, ref, tol), diff=abs(got - ref))

    def run(self, ctx, case):
        rec = self.record(ctx, case)
        c = case.data["case"]
        stem = case.id
        vals = json.loads((ctx.refroot / "refdata" / "runs" / "p3r_m1" / stem / "nt1" / "values.json").read_text())
        wf = str(ctx.refroot / c["wavefunction"])
        nat, homo = int(c["natoms"]), int(c["homo"]) - 1
        tol = ctx.tol.section("p3_m1")
        rec.tags["spin"] = "open_shell" if vals["charge_open"] else "closed_shell"

        def charge(method):
            return ctx.runner.json(["charge", wf, "--method", str(method), "--json-legacy"], stem)

        for mi, method in enumerate((5, 6, 7, 8, 9)):
            r = charge(method)
            for item in vals["charge_atom"][mi * nat:(mi + 1) * nat]:
                v, i = item["val"], int(item["val"][0]) - 1
                self.check(rec, tol["charge_closed_abs"], f"charge{method}.population", i, float(r["population"][i]), v[1])
                self.check(rec, tol["charge_closed_abs"], f"charge{method}.charge", i, float(r["charge"][i]), v[2])
        for mi, method in enumerate((5, 6, 7, 8, 9)):
            r = charge(method)
            for item in vals["charge_open"][mi * nat:(mi + 1) * nat]:
                v, i = item["val"], int(item["val"][0]) - 1
                self.check(rec, tol["charge_open_abs"], f"charge{method}.alpha", i, float(r["alpha_population"][i]), v[1])
                self.check(rec, tol["charge_open_abs"], f"charge{method}.beta", i, float(r["beta_population"][i]), v[2])
                self.check(rec, tol["charge_open_abs"], f"charge{method}.spin", i, float(r["spin_population"][i]), v[3])
                self.check(rec, tol["charge_open_abs"], f"charge{method}.charge", i, float(r["charge"][i]), v[4])

        basis = vals["basis_population"]
        split = next((i for i in range(1, len(basis)) if int(basis[i]["val"][0]) == 1), len(basis) // 2)
        for mi, method in enumerate((5, 6)):
            r = charge(method)
            for item in basis[mi * split:(mi + 1) * split]:
                v, i = item["val"], int(item["val"][0]) - 1
                if len(v) == 4:
                    self.check(rec, tol["basis_abs"], f"charge{method}.basis", i, float(r["basis_population"][i]), v[-1])
                else:
                    self.check(rec, tol["basis_abs"], f"charge{method}.basis_alpha", i, float(r["basis_alpha_population"][i]), v[-4])
                    self.check(rec, tol["basis_abs"], f"charge{method}.basis_beta", i, float(r["basis_beta_population"][i]), v[-3])
                    self.check(rec, tol["basis_abs"], f"charge{method}.basis_total", i, float(r["basis_population"][i]), v[-2])
                    self.check(rec, tol["basis_abs"], f"charge{method}.basis_spin", i, float(r["basis_spin_population"][i]), v[-1])

        for mi, method in enumerate((1, 2, 3)):
            r = ctx.runner.json(["orbcomp", wf, "--method", str(method), "--orbitals", str(homo + 1), "--json-legacy"], stem)
            for i, item in enumerate(vals["orb_atom"][mi * nat:(mi + 1) * nat]):
                self.check(rec, tol["orb_atom_abs"], f"orb{method}.atom", i,
                           float(r["orbitals"][0]["atom_total"][i]), item["val"][1])

        text = (ctx.refroot / "refdata" / "runs" / "p3r_m1" / stem / "nt1" / "stdout.txt").read_text()
        blocks = bond_blocks(text)
        nonempty = [b for b in blocks if b]
        if not nonempty:
            method_blocks, open_shell = {1: [], 3: [], 4: []}, False
        else:
            open_shell = len(nonempty[0][0][2]) == 3
            expected = 5 if open_shell else 3
            if len(blocks) == expected:
                nonempty = blocks
            if len(nonempty) != expected:
                rec.error(f"{stem}: expected {expected} nonempty bond-order blocks, got {len(nonempty)}")
                return rec
            method_blocks = {1: nonempty[0:2] if open_shell else nonempty[0:1],
                             3: nonempty[2:4] if open_shell else nonempty[1:2],
                             4: nonempty[4:5] if open_shell else nonempty[2:3]}
        for method in (1, 3, 4):
            if not method_blocks[method]:
                continue
            r = ctx.runner.json(["bondorder", wf, "--method", str(method), "--json-legacy"], stem)
            for i, j, values in method_blocks[method][0]:
                if open_shell:
                    self.check(rec, tol["bo_open_abs"], f"bo{method}.alpha", f"{i},{j}", float(r["alpha"][i][j]), values[0])
                    self.check(rec, tol["bo_open_abs"], f"bo{method}.beta", f"{i},{j}", float(r["beta"][i][j]), values[1])
                    self.check(rec, tol["bo_open_abs"], f"bo{method}.total", f"{i},{j}",
                               float(r["alpha"][i][j] + r["beta"][i][j]), values[2])
                else:
                    self.check(rec, tol["bo_closed_abs"], f"bo{method}.total", f"{i},{j}", float(r["total"][i][j]), values[-1])
            if open_shell and method in (1, 3):
                for i, j, values in method_blocks[method][1]:
                    self.check(rec, tol["bo_mixed_abs"], f"bo{method}.mixed", f"{i},{j}", float(r["total"][i][j]), values[-1])

        if vals["mcbo"]:
            r = ctx.runner.json(["bondorder", wf, "--method", "2", "--atoms", "1,2", "--json-legacy"], stem)
            self.check(rec, tol["mcbo_abs"], "mcbo", 0, float(r["mixed"]), vals["mcbo"][0]["val"][0])
        if vals["av1245"]:
            ring = ",".join(str(i) for i in range(1, min(nat, 6) + 1))
            r = ctx.runner.json(["bondorder", wf, "--method", "11", "--atoms", ring, "--json-legacy"], stem)
            self.check(rec, tol["av1245_abs"], "av1245", 0, float(r["av1245"]) * 1000.0, vals["av1245"][0]["val"][0])
            self.check(rec, tol["avmin_abs"], "avmin", 0, float(r["avmin"]) * 1000.0, vals["av1245"][1]["val"][0])
        if vals["decomposition"]:
            r = ctx.runner.json(["bondorder", wf, "--method", "5", "--atoms", "1,2", "--json-legacy"], stem)
            for i, item in enumerate(vals["decomposition"][:len(r["contributions"])]):
                self.check(rec, tol["decomp_abs"], "decomp", i, float(r["contributions"][i]["value"]), item["val"][-1])
        if vals["perturbation"]:
            r = ctx.runner.json(["bondorder", wf, "--method", "6", "--atoms", "1,2", "--json-legacy"], stem)
            for i, item in enumerate(vals["perturbation"][:len(r["perturbations"])]):
                self.check(rec, tol["perturb_abs"], "perturb", i, float(r["perturbations"][i]["total"]), item["val"][-2])
                self.check(rec, tol["perturb_abs"], "perturb_var", i, float(r["perturbations"][i]["variance"]), item["val"][-1])
        return rec


LOBA_SECTIONS = [("loba50", 50.0, False, False), ("loba30", 30.0, False, False),
                 ("mloba", 50.0, True, False), ("loba50_frag", 50.0, False, True),
                 ("mloba_frag", 50.0, True, True)]


def loba_reference(path):
    chunks = path.read_text().split("Input 0 can exit")[1:]
    result = []
    for chunk in chunks:
        if "Oxidation state" not in chunk:
            continue
        chunk = chunk.split("Input percentage threshold")[0]
        atoms = {(int(m.group(1)), int(m.group(2)))
                 for m in re.finditer(r"electrons in LMO\s+(\d+) are attributed to atom\s+(\d+)", chunk)}
        frag = {int(m.group(1)) for m in re.finditer(
            r"electrons in LMO\s+(\d+) are attributed to the defined fragment", chunk)}
        result.append((atoms, frag))
    return result


def loba_occupied(path):
    return {i for begin, end in re.findall(r"from\s+(\d+)\s+to\s+(\d+)\s+are occupied", path.read_text())
            for i in range(int(begin), int(end) + 1)}


def loba_attribution(comp, occupied, threshold, mloba, fragment):
    atoms, frag = set(), set()
    for imo in sorted(occupied):
        col = [row[imo - 1] for row in comp]
        if mloba:
            atoms.add((imo, max(range(len(col)), key=col.__getitem__) + 1))
        else:
            atoms.update((imo, i + 1) for i, value in enumerate(col) if value > threshold / 100.0)
            if fragment and sum(col[i - 1] for i in fragment) > threshold / 100.0:
                frag.add(imo)
    return atoms, frag


def loba_critical(comp, occupied, key, threshold, mloba, fragment, tol):
    if key[0] == "frag":
        imo = key[1]
        if imo not in occupied:
            return False
        value = sum(comp[i - 1][imo - 1] for i in fragment)
        return abs(value - threshold / 100.0) < tol["threshold_abs"]
    imo, iatm = key
    if imo not in occupied:
        return False
    col = [row[imo - 1] for row in comp]
    if mloba:
        return max(col) - col[iatm - 1] < tol["tie_abs"]
    return abs(col[iatm - 1] - threshold / 100.0) < tol["threshold_abs"]


@register
class P3Loba(Suite):
    name = "p3.loba"
    phase, milestone = "P3", "M4"
    description = "LOBA/mLOBA critical attribution differences are reported, never silently failed"
    expected_coverage = {"format": ["wfn", "wfx", "fch", "fchk", "molden", "mwfn"], "spin": ["closed_shell", "open_shell"]}

    def cases(self, ctx):
        root = ctx.refroot / "experiments" / "2026-12-04_P3_acceptance" / "loba_med"
        if not root.is_dir():
            raise ConfigError(f"{root} not found")
        out = []
        for stem, fmt in (("O2.fch", "fch"), ("benzene.fch", "fch")):
            if ctx.files and stem not in ctx.files:
                continue
            case = tomllib.loads((ctx.refroot / "refdata" / "cases" / "p3r_m1" / f"{stem}.toml").read_text())
            out.append(Case(stem, {"format": fmt, "command": "orbcomp"}, {"case": case, "root": root}))
        return out

    def run(self, ctx, case):
        rec = self.record(ctx, case)
        c, root = case.data["case"], case.data["root"]
        wf = str(ctx.refroot / c["wavefunction"])
        mol = case.id.split(".")[0]
        ref_paths = {nt: root / (f"O2_nt{nt}_med1_rep1.out" if mol == "O2" and nt == 1 else f"{mol}_nt{nt}.out")
                     for nt in (1, 2, 4, 8)}
        runs = {nt: loba_reference(path) for nt, path in ref_paths.items()}
        occupied = loba_occupied(ref_paths[1])
        tol = ctx.tol.section("report_only.loba_critical")
        if any(len(refs) != len(LOBA_SECTIONS) for refs in runs.values()):
            rec.error("expected 5 LOBA sections in every thread reference")
            return rec
        for index, (label, threshold, mloba, fragment) in enumerate(LOBA_SECTIONS):
            refs = [(atoms, {imo for imo in frag if imo in occupied}) for atoms, frag in
                    ((runs[nt][index][0], runs[nt][index][1]) for nt in (1, 2, 4, 8))]
            refs = [({key for key in atoms if key[0] in occupied}, frag) for atoms, frag in refs]
            args = ["orbcomp", wf, "--method", "100", "--loba-threshold", str(threshold)]
            if mloba:
                args.append("--mloba")
            frag = [1, 2] if fragment else []
            if fragment:
                args += ["--frag1", "1,2"]
            got = ctx.runner.json(args + ["--json-legacy"], f"{case.id}_{label}")
            comp = got["atom_composition"]
            atoms, fr = loba_attribution(comp, occupied, threshold, mloba, frag)
            for key in sorted(set().union(*(ref[0] for ref in refs), atoms)):
                values = [key in ref[0] for ref in refs] + [key in atoms]
                ok = all(value == values[0] for value in values)
                critical = loba_critical(comp, occupied, key, threshold, mloba, frag, tol)
                rec.value(f"{label}.attribution", str(key), values[0], values[-1], ok,
                          report_only="loba_critical" if not ok and critical else None)
            if fragment:
                for imo in sorted(set().union(*(ref[1] for ref in refs), fr)):
                    values = [imo in ref[1] for ref in refs] + [imo in fr]
                    ok = all(value == values[0] for value in values)
                    key = ("frag", imo)
                    critical = loba_critical(comp, occupied, key, threshold, mloba, frag, tol)
                    rec.value(f"{label}.fragment_attribution", str(imo), values[0], values[-1], ok,
                              report_only="loba_critical" if not ok and critical else None)
        return rec


def beta_vectors(text):
    result = []
    inside = False
    for line in text.splitlines():
        if "Beta vector of each shell" in line:
            inside = True
            continue
        if inside and not line.strip():
            break
        if inside and "Shell" in line:
            label, payload = line.split(":", 1)
            tokens = numbers.TOKEN.findall(payload)
            result.append((label.strip(), [numbers.value(token) for token in tokens],
                           [numbers.unit(token) for token in tokens]))
    return result


@register
class P3Aembis(Suite):
    name = "p3.aembis"
    phase, milestone = "P3", "M2"
    description = "AEMBIS screen values; overall Beta-vector sign flips are report-only"
    expected_coverage = {"format": ["fch"], "spin": ["closed_shell", "open_shell"]}

    def cases(self, ctx):
        root = ctx.refroot / "experiments"
        specs = [("H2O.fch", "2026-12-04_P3_M2_chg/H2O_m23/ref.out", "closed_shell"),
                 ("O2.fch", "2026-12-04_P3_M2_chg/O2_m23/ref.out", "open_shell"),
                 ("benzene.fch", "2026-12-03_P3_M2_cmbis/a_benzene.out", "closed_shell")]
        out = []
        for stem, ref, spin in specs:
            if ctx.files and stem not in ctx.files:
                continue
            if not (root / ref).exists():
                continue
            case = tomllib.loads((ctx.refroot / "refdata" / "cases" / "p3r_m1" / f"{stem}.toml").read_text())
            out.append(Case(stem, {"format": "fch", "command": "charge", "spin": spin},
                            {"case": case, "reference": root / ref}))
        return out

    def run(self, ctx, case):
        rec = self.record(ctx, case)
        wf = str(ctx.refroot / case.data["case"]["wavefunction"])
        proc = ctx.runner.run(["charge", wf, "--method", "23"], case.id)
        if proc.returncode:
            rec.error(proc.stderr.strip()[-500:])
            return rec
        refs = beta_vectors(case.data["reference"].read_text(errors="replace"))
        got = beta_vectors(proc.stdout)
        if [x[0] for x in refs] != [x[0] for x in got]:
            rec.error("AEMBIS Beta-vector shell labels differ")
            return rec
        for (label, rv, units), (_, gv, _) in zip(refs, got):
            if len(rv) != len(gv):
                rec.error(f"{label}: Beta-vector component count differs")
                continue
            flipped = all(abs(a + b) <= u for a, b, u in zip(rv, gv, units))
            for i, (a, b, u) in enumerate(zip(rv, gv, units)):
                ok = abs(a - b) <= u
                rec.value("aembis.beta_vector", f"{label}[{i}]", a, b, ok,
                          report_only="aembis_beta_sign" if not ok and flipped else None,
                          diff=abs(a - b), unit=u)
        return rec

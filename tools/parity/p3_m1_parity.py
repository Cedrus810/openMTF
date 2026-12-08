#!/usr/bin/env python3
"""Compare openMTF P3-M1 CLI JSON with original Multiwfn stdout extracted by P3-R."""
import argparse
import json
import math
import re
import csv
import subprocess
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
NUM = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[EeDd][-+]?\d+|[-+]\d{3})?")


def run(cli, *args):
    p = subprocess.run([cli, *args], text=True, capture_output=True)
    if p.returncode:
        raise RuntimeError(p.stderr.strip())
    return json.loads(p.stdout)


def close(a, b, tol):
    return math.isfinite(a) and math.isfinite(b) and abs(a - b) <= tol


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cli", required=True)
    ap.add_argument("--refroot", default=str(ROOT / "refdata" / "runs" / "p3r_m1"))
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    refroot = Path(a.refroot)
    rows = []
    failures = []

    def check(case, group, index, got, ref, tol):
        ok = close(got, ref, tol)
        rows.append(dict(case=case, group=group, index=index, got=got, ref=ref, tol=tol, ok=ok))
        if not ok:
            failures.append(rows[-1])

    case_root = Path(a.refroot).parent.parent / "cases" / "p3r_m1"
    for casefile in sorted(case_root.glob("*.toml")):
        c = tomllib.load(open(casefile, "rb"))
        stem = casefile.stem
        vals = json.load(open(refroot / stem / "nt1" / "values.json"))
        wfn = c["wavefunction"]
        nat = int(c["natoms"])
        homo = int(c["homo"]) - 1

        # Charge methods 5,6,7,8,9. Closed-shell rows carry population and charge;
        # open-shell rows carry alpha, beta, spin and charge. Reference values are
        # flattened in method order.
        charge_rows = vals["charge_atom"]
        for mi, method in enumerate((5, 6, 7, 8, 9)):
            r = run(a.cli, "charge", wfn, "--method", str(method), "--json")
            block = charge_rows[mi * nat:(mi + 1) * nat]
            for item in block:
                v = item["val"]
                i = int(v[0]) - 1
                check(stem, f"charge{method}.population", i, float(r["population"][i]), v[1], 1e-8)
                check(stem, f"charge{method}.charge", i, float(r["charge"][i]), v[2], 1e-8)
        open_rows = vals["charge_open"]
        for mi, method in enumerate((5, 6, 7, 8, 9)):
            r = run(a.cli, "charge", wfn, "--method", str(method), "--json")
            block = open_rows[mi * nat:(mi + 1) * nat]
            for item in block:
                v = item["val"]
                i = int(v[0]) - 1
                check(stem, f"charge{method}.alpha", i, float(r["alpha_population"][i]), v[1], 1e-5)
                check(stem, f"charge{method}.beta", i, float(r["beta_population"][i]), v[2], 1e-5)
                check(stem, f"charge{method}.spin", i, float(r["spin_population"][i]), v[3], 1e-5)
                check(stem, f"charge{method}.charge", i, float(r["charge"][i]), v[4], 1e-5)

        # Basis populations: methods 5 and 6. The reference stream contains
        # nbasis rows per method; use the printed basis index to align orders.
        # Split at the second occurrence of printed basis index 1; this also
        # handles files whose basis listing omits zero-contraction shells.
        basis_rows = vals["basis_population"]
        # Split on the second occurrence of printed basis index 1. Some
        # single-atom outputs omit zero-contraction shells, so nbasis is not
        # necessarily the number of printed rows.
        split = next((i for i in range(1, len(basis_rows)) if int(basis_rows[i]["val"][0]) == 1),
                     len(basis_rows) // 2)
        for mi, method in enumerate((5, 6)):
            r = run(a.cli, "charge", wfn, "--method", str(method), "--json")
            block = basis_rows[mi * split:(mi + 1) * split]
            for item in block:
                v = item["val"]
                i = int(v[0]) - 1
                if len(v) == 4:
                    check(stem, f"charge{method}.basis", i, float(r["basis_population"][i]), v[-1], 1e-5)
                else:
                    check(stem, f"charge{method}.basis_alpha", i, float(r["basis_alpha_population"][i]), v[-4], 1e-5)
                    check(stem, f"charge{method}.basis_beta", i, float(r["basis_beta_population"][i]), v[-3], 1e-5)
                    check(stem, f"charge{method}.basis_total", i, float(r["basis_population"][i]), v[-2], 1e-5)
                    check(stem, f"charge{method}.basis_spin", i, float(r["basis_spin_population"][i]), v[-1], 1e-5)

        # Orbital composition methods 1,2,3 on HOMO.
        for mi, method in enumerate((1, 2, 3)):
            r = run(a.cli, "orbcomp", wfn, "--method", str(method), "--orbitals", str(homo + 1), "--json")
            block = vals["orb_atom"][mi * nat:(mi + 1) * nat]
            for i, item in enumerate(block):
                check(stem, f"orb{method}.atom", i, float(r["orbitals"][0]["atom_total"][i]), item["val"][1], 1e-5)

        # Two-center bond orders. Multiwfn prints one heading per pass:
        # closed shell: Mayer, Wiberg, Mulliken;
        # open shell:   Mayer spin, Mayer mixed, Wiberg spin, Wiberg mixed, Mulliken spin.
        text = (refroot / stem / "nt1" / "stdout.txt").read_text()
        headings = list(re.finditer(
            r"^\s*Bond (?:orders with absolute value|order from mixed alpha&beta density matrix).*$",
            text, re.M))
        blocks = []
        for hi, match in enumerate(headings):
            end = headings[hi + 1].start() if hi + 1 < len(headings) else len(text)
            block_rows = []
            for line in text[match.end():end].splitlines():
                if not re.match(r"^\s*#\s*\d+:", line):
                    continue
                ids = re.findall(r"(\d+)\([A-Za-z]{1,2}\s*\)", line)
                # Drop the printed sequence number and the repeated atom indices.
                nums = [float(x) for x in NUM.findall(line)][3:]
                block_rows.append((int(ids[0]) - 1, int(ids[1]) - 1, nums))
            blocks.append(block_rows)
        if not blocks:
            raise RuntimeError(f"{stem}: no bond-order blocks found")
        nonempty = [b for b in blocks if b]
        if not nonempty:
            # Single-atom systems have no atom pairs to print.
            method_blocks = {1: [], 3: [], 4: []}
            open_shell = False
        else:
            open_shell = len(nonempty[0][0][2]) == 3
            expected = 5 if open_shell else 3
            if len(blocks) == expected:  # one heading per pass; a pass may list no pair (e.g. NaN Wiberg orders of a periodic S)
                nonempty = blocks
            if len(nonempty) != expected:
                raise RuntimeError(f"{stem}: expected {expected} nonempty bond-order blocks, got {len(nonempty)}")
            method_blocks = {
                1: nonempty[0:2] if open_shell else nonempty[0:1],
                3: nonempty[2:4] if open_shell else nonempty[1:2],
                4: nonempty[4:5] if open_shell else nonempty[2:3],
            }
        for method in (1, 3, 4):
            if not method_blocks[method]:
                continue
            r = run(a.cli, "bondorder", wfn, "--method", str(method), "--json")
            spin_rows = method_blocks[method][0]
            for row in spin_rows:
                if len(row) != 3:
                    raise RuntimeError(f"{stem}: malformed bond row {row!r}")
                i, j, nums = row
                if open_shell:
                    check(stem, f"bo{method}.alpha", f"{i},{j}", float(r["alpha"][i][j]), nums[0], 1e-6)
                    check(stem, f"bo{method}.beta", f"{i},{j}", float(r["beta"][i][j]), nums[1], 1e-6)
                    check(stem, f"bo{method}.total", f"{i},{j}",
                          float(r["alpha"][i][j] + r["beta"][i][j]), nums[2], 1e-6)
                else:
                    check(stem, f"bo{method}.total", f"{i},{j}", float(r["total"][i][j]), nums[-1], 1e-8)
            if open_shell and method in (1, 3):
                for row in method_blocks[method][1]:
                    if len(row) != 3:
                        raise RuntimeError(f"{stem}: malformed mixed bond row {row!r}")
                    i, j, nums = row
                    check(stem, f"bo{method}.mixed", f"{i},{j}", float(r["total"][i][j]), nums[-1], 1e-8)


        grid_ref = Path("/home/kasuga/scratch/openMTF_p0/experiments/2026-12-03_P3R_probe")
        if stem == "benzene.fch" and grid_ref.exists():
            import re as _re
            specs = [
                (1, "hirshfeld", r"^\s*Hirshfeld charge of atom\s+\d+\([A-Za-z]{1,2}\s*\)\s+is\s+(\S+)", "charge"),
                (2, "vdd", r"^\s*VDD charge of atom\s+\d+\([A-Za-z]{1,2}\s*\)\s+is\s+(\S+)", "charge"),
                (10, "becke", r"^\s*Becke charge of atom\s+\d+\([A-Za-z]{1,2}\s*\)\s+is\s+(\S+)", "charge"),
                (16, "cm5", r"^\s*Atom:\s*\d+[A-Za-z]{1,2}\s+CM5 charge:\s+(\S+)", "charge"),
                (20, "mbis", r"^\s*Atom\s+\d+\([A-Za-z]{1,2}\s*\):\s+(\S+)", "charge"),
            ]
            for method, folder, pattern, key in specs:
                path = grid_ref / folder / "stdout.txt"
                if not path.exists():
                    continue
                refs = [float(x) for x in _re.findall(pattern, path.read_text(errors="replace"), _re.M)]
                if len(refs) != nat:
                    continue
                got = run(a.cli, "charge", wfn, "--method", str(method), "--json")
                for i, ref in enumerate(refs):
                    check(stem, f"grid_charge{method}", i, float(got[key][i]), ref, 1e-5)

        if vals["mcbo"]:
            r = run(a.cli, "bondorder", wfn, "--method", "2", "--atoms", "1,2", "--json")
            check(stem, "mcbo", 0, float(r["mixed"]), vals["mcbo"][0]["val"][0], 1e-10)
        if vals["av1245"]:
            ring = ",".join(str(i) for i in range(1, min(nat, 6) + 1))
            r = run(a.cli, "bondorder", wfn, "--method", "11", "--atoms", ring, "--json")
            check(stem, "av1245", 0, float(r["av1245"]) * 1000.0, vals["av1245"][0]["val"][0], 1e-8)
            check(stem, "avmin", 0, float(r["avmin"]) * 1000.0, vals["av1245"][1]["val"][0], 1e-6)
        if vals["decomposition"]:
            r = run(a.cli, "bondorder", wfn, "--method", "5", "--atoms", "1,2", "--json")
            for i, item in enumerate(vals["decomposition"]):
                if i >= len(r["contributions"]):
                    break
                check(stem, "decomp", i, float(r["contributions"][i]["value"]), item["val"][-1], 1e-8)
        if vals["perturbation"]:
            r = run(a.cli, "bondorder", wfn, "--method", "6", "--atoms", "1,2", "--json")
            for i, item in enumerate(vals["perturbation"]):
                if i >= len(r["perturbations"]):
                    break
                check(stem, "perturb", i, float(r["perturbations"][i]["total"]), item["val"][-2], 1e-6)
                check(stem, "perturb_var", i, float(r["perturbations"][i]["variance"]), item["val"][-1], 1e-6)

    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["case", "group", "index", "got", "ref", "tol", "ok"])
        writer.writeheader()
        for r in rows:
            writer.writerow({**r, "got": format(r["got"], ".17g"), "ref": format(r["ref"], ".17g"),
                             "tol": format(r["tol"], ".3g"), "ok": int(r["ok"])})
    print(json.dumps({"values": len(rows), "failures": len(failures)}))
    if failures:
        for r in failures[:20]:
            print(json.dumps(r))
        raise SystemExit(1)


if __name__ == "__main__":
    main()

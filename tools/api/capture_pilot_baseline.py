#!/usr/bin/env python3
"""Capture P8 pilot command outputs before renderer migration."""
from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
from pathlib import Path

CASES = {
    "info_text": ["info", "{input}"],
    "info_json": ["info", "{input}", "--json-legacy"],
    "orthonorm_text": ["orthonorm", "{input}"],
    "orthonorm_json": ["orthonorm", "{input}", "--json-legacy"],
    "point_text": [
        "point", "{input}", "--xyz", "0", "0", "0", "--deriv", "2",
        "--orbitals", "1,2", "--nthreads", "1",
    ],
    "point_json": [
        "point", "{input}", "--xyz", "0", "0", "0", "--deriv", "2",
        "--orbitals", "1,2", "--nthreads", "1", "--json-legacy",
    ],
    "func_text": ["func", "{input}", "--func", "1", "--xyz", "0", "0", "0", "--nthreads", "1"],
    "func_json": ["func", "{input}", "--func", "1", "--xyz", "0", "0", "0", "--nthreads", "1", "--json-legacy"],
    "integrate_text": [
        "integrate", "{input}", "--func", "1", "--radpot", "2", "--sphpot", "6",
        "--radcut", "0", "--per-atom", "--nthreads", "1",
    ],
    "integrate_json": [
        "integrate", "{input}", "--func", "1", "--radpot", "2", "--sphpot", "6",
        "--radcut", "0", "--per-atom", "--nthreads", "1", "--json-legacy",
    ],
}


# Branches the H2O.fch cases above do not reach (ELF/LOL integrals, open shell, several points, Angstrom input,
# orbital functions, wfn/wfx input, ECP/EDF note, --with-coef). Inputs are Multiwfn example files, given by name and
# resolved against --examples; captured only when --examples is supplied.
EXTRA_CASES = {
    "integrate_elf_text": ["integrate", "H2O.fch", "--func", "9", "--radpot", "20", "--sphpot", "50", "--nthreads", "1"],
    "integrate_elf_json": ["integrate", "H2O.fch", "--func", "9", "--radpot", "20", "--sphpot", "50", "--nthreads", "1",
                           "--json-legacy"],
    "integrate_lol_text": ["integrate", "H2O.fch", "--func", "10", "--radpot", "20", "--sphpot", "50", "--nthreads", "1"],
    "info_coef_json": ["info", "H2O.fch", "--with-coef", "--json-legacy"],
    "info_open_text": ["info", "O2.fch"],
    "info_open_json": ["info", "O2.fch", "--json-legacy"],
    "orthonorm_open_text": ["orthonorm", "O2.fch"],
    "orthonorm_open_json": ["orthonorm", "O2.fch", "--json-legacy"],
    "point_open_text": ["point", "O2.fch", "--xyz", "0", "0", "0", "--xyz", "0.3", "-0.2", "1.1", "--deriv", "2",
                        "--orbitals", "8,9", "--nthreads", "1"],
    "point_open_json": ["point", "O2.fch", "--xyz", "0", "0", "0", "--xyz", "0.3", "-0.2", "1.1", "--deriv", "2",
                        "--orbitals", "8,9", "--nthreads", "1", "--json-legacy"],
    "point_deriv0_angstrom_text": ["point", "acetic_acid.wfn", "--xyz", "0.1", "0.2", "0.3", "--unit", "angstrom",
                                   "--deriv", "0", "--nthreads", "1"],
    "point_deriv1_json": ["point", "acetic_acid.wfn", "--xyz", "0.1", "0.2", "0.3", "--deriv", "1", "--nthreads", "1",
                          "--json-legacy"],
    "func_orbital_text": ["func", "O2.fch", "--func", "4", "--orbital", "9", "--xyz", "0", "0", "0.5", "--xyz", "1",
                          "0", "0", "--nthreads", "1"],
    "func_elf_json": ["func", "acetic_acid.wfn", "--func", "9", "--xyz", "0", "0", "0.5", "--xyz", "1", "0", "0",
                      "--nthreads", "1", "--json-legacy"],
    "info_wfn_text": ["info", "acetic_acid.wfn"],
    "info_wfn_json": ["info", "acetic_acid.wfn", "--json-legacy"],
    "info_ecp_text": ["info", "Pt_lanl2.wfx"],
    "info_ecp_json": ["info", "Pt_lanl2.wfx", "--json-legacy"],
    "integrate_wfn_text": ["integrate", "acetic_acid.wfn", "--func", "1", "--radpot", "10", "--sphpot", "26",
                           "--per-atom", "--nthreads", "1"],
}


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cli", required=True)
    parser.add_argument("--input", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--examples", help="Multiwfn examples directory; enables EXTRA_CASES")
    args = parser.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    manifest = {"schema_version": 1, "cli": args.cli, "input": args.input, "examples": args.examples, "cases": {}}
    commands = {name: [args.cli] + [part.format(input=args.input) for part in template]
                for name, template in CASES.items()}
    if args.examples:
        for name, template in EXTRA_CASES.items():
            commands[name] = [args.cli, template[0], str(Path(args.examples) / template[1])] + template[2:]
    for name, command in commands.items():
        proc = subprocess.run(command, capture_output=True)
        (out / f"{name}.stdout").write_bytes(proc.stdout)
        (out / f"{name}.stderr").write_bytes(proc.stderr)
        manifest["cases"][name] = {
            "command": command,
            "returncode": proc.returncode,
            "stdout_sha256": sha256(proc.stdout),
            "stderr_sha256": sha256(proc.stderr),
        }
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"captured {len(commands)} pilot cases in {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

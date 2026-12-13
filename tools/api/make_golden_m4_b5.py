#!/usr/bin/env python3
"""Build the P8-M4 batch-5 golden case set from existing P2-P6 case folders.

Usage: python3 -I tools/api/make_golden_m4_b5.py --experiments /home/kasuga/scratch/openMTF_p0/experiments
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

EXAMPLES = "/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples"
COMMANDS = {"export", "scfmon", "aom", "intgrid", "line", "plane", "grid", "aigm", "anci", "vdwpot",
            "fuzzy", "nbo", "point-report"}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--experiments", required=True, type=Path)
    ap.add_argument("--out", type=Path, default=Path(__file__).resolve().parent / "golden_m4_b5.json")
    a = ap.parse_args()
    E = a.experiments.resolve()

    def ph(t: str) -> str:
        return t.replace(EXAMPLES, "{ex}").replace(str(E), "{data}")

    def norm(args: list[str]) -> list[str]:
        return [("1" if i > 0 and args[i - 1] == "--nthreads" else ph(t)) for i, t in enumerate(args)]

    cases: dict = {}
    for d in sorted(E.glob("*/cases/*")):
        p = d / "cmd.txt"
        if not p.exists():
            continue
        cmd = p.read_text().strip()
        if cmd not in COMMANDS:
            continue
        main_file = (d / "main.txt").read_text().strip()
        if (d / "cpp_main.txt").exists():
            main_file = (d / "cpp_main.txt").read_text().strip()
        inp = main_file if main_file.startswith("/") else f"{EXAMPLES}/{main_file}"
        args = [cmd, inp]
        if (d / "cpp_args.txt").exists():
            args += (d / "cpp_args.txt").read_text().splitlines()
        links = {f.name: ph(os.path.realpath(f)) for f in sorted(d.iterdir()) if f.is_symlink()}
        if cmd == "export" and "molden" in args and "--date" not in args:
            args += ["--date", "2000-01-01"]  # molden embeds the current time; freeze it for byte comparison
        call = norm(args)
        cases[f"{d.parent.parent.name}_{d.name}"] = {"links": links, "calls": [call]} if links else call

    H2O, BZ = "{ex}/H2O.fch", "{ex}/benzene.fch"
    P4 = "{data}/2026-12-04_P4R_M2"
    cases.update({
        "manual_intgrid": ["intgrid", H2O, "--radpot", "5", "--sphpot", "26", "--out", "intpt.txt"],
        "manual_aom": ["aom", H2O, "--out", "AOM.txt"],
        "manual_nbo": ["nbo", "{ex}/H2CO_DMNAO.out"],
        "manual_nbo_json": ["nbo", "{ex}/H2CO_DMNAO.out", "--json-legacy"],
        "manual_point_report": ["point-report", H2O, "--atom", "1"],
        "manual_point_report_json": ["point-report", H2O, "--xyz", "0.1", "0.2", "0.3", "--json-legacy"],
        "manual_line": ["line", H2O, "--func", "1", "--atoms", "1,2", "--out", "line.txt"],
        "manual_plane": ["plane", H2O, "--func", "1", "--atoms", "1,2,3", "--n", "5,6", "--out", "plane.txt"],
        "manual_grid": ["grid", H2O, "--func", "1", "--quality", "low", "--cube", "rho.cub"],
        "manual_grid_json": ["grid", H2O, "--func", "1", "--quality", "low", "--cube", "rho.cub", "--json-legacy"],
        "manual_aigm": ["aigm", f"{P4}/gen/waterdimer_traj.xyz", "--grid-quality", "1", "--type", "1",
                        "--frag", "1-3", "--frag", "c", "--scatter", "--cubes", "--avgrdg", "--tfi", "--std"],
        "manual_anci": ["anci", f"{P4}/gen/waterdimer_traj.xyz", "--grid-quality", "1", "--frames", "1,4",
                        "--scatter", "--cubes", "--tfi", "--avgdens"],
        "manual_vdwpot": ["vdwpot", BZ, "--probe", "6", "--cubes"],
        "manual_fuzzy": ["fuzzy", H2O, "--task", "3"],
        "manual_fuzzy_json": ["fuzzy", H2O, "--task", "3", "--json-legacy"],
        "manual_export": ["export", H2O, "--format", "xyz", "--out", "new.xyz"],
        "manual_scfmon": ["scfmon", "{ex}/DFT_polar_static.out", "--last", "3"],
        # Usage errors and run failures
        "b5_unknown_option": ["line", H2O, "--func", "1", "--bogus"],
        "b5_missing_value": ["grid", H2O, "--func"],
        "b5_bad_integer": ["intgrid", H2O, "--radpot", "x"],
        "b5_missing_file": ["point-report", "/nonexistent/x.fch", "--atom", "1"],
    })
    a.out.write_text(json.dumps(cases, indent=0) + "\n")
    print(f"{len(cases)} cases -> {a.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

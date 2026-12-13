#!/usr/bin/env python3
"""Write tools/api/golden_m4_b3.json, the golden case set of P8-M4 batch 3 (gridproc, weak, igm, topo, basin,
surface), from the P4-R parity runners (their command lines are the ones checked against the original Multiwfn)
plus hand-written --json, usage-error and run-failure cases.

  python3 -I tools/api/make_golden_m4_b3.py --experiments /home/kasuga/scratch/openMTF_p0/experiments

Paths below the Multiwfn examples folder become {ex}/..., paths below the experiments folder {data}/...; every
--nthreads value becomes 1 (golden outputs must not depend on thread scheduling).
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import os
from pathlib import Path

EXAMPLES = "/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples"


def load(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--experiments", required=True, type=Path)
    ap.add_argument("--out", type=Path, default=Path(__file__).resolve().parent / "golden_m4_b3.json")
    a = ap.parse_args()
    E = a.experiments.resolve()

    def norm(args: list[str]) -> list[str]:
        out = []
        for i, t in enumerate(args):
            t = t.replace(EXAMPLES, "{ex}").replace(str(E), "{data}")
            if i > 0 and args[i - 1] == "--nthreads":
                t = "1"
            out.append(t)
        return out

    cases: dict[str, list] = {}
    # gridproc (P4-R M1)
    m1 = load(E / "2026-12-04_P4R_M1" / "run_cpp.py", "m1")
    for name, (main_file, args) in sorted(m1.C.items()):
        cases[f"gridproc_{name}"] = norm(["gridproc", main_file] + args)
    # weak and igm (P4-R M2)
    m2dir = E / "2026-12-04_P4R_M2"
    m2 = load(m2dir / "run_cpp.py", "m2")
    for name in sorted(os.listdir(m2dir / "cases")):
        main_file = (m2dir / "cases" / name / "main.txt").read_text().strip()
        base = ["--grid-quality", "1", "--nthreads", "1"]
        if name in m2.IGM:
            cases[f"igm_{name}"] = norm(["igm", f"{EXAMPLES}/{main_file}"] + base + m2.IGM[name])
        elif name in m2.AIGM or name in m2.TRAJ or name in m2.VDW:
            continue  # batch 5
        else:
            mol, kind, post = name.split("_")
            cases[f"weak_{name}"] = norm(["weak", f"{EXAMPLES}/{main_file}", "--option", m2.OPT[kind]] + base +
                                         m2.POST[post])
    # topo (M4), basin (M5), surface (M6)
    for cmd, d in (("topo", "2026-12-04_P4R_M4"), ("basin", "2026-12-05_P4R_M5"), ("surface", "2026-12-05_P4R_M6")):
        mod = load(E / d / "run_cpp.py", f"{cmd}_runner")
        for name in sorted(os.listdir(E / d / "cases")):
            cd = E / d / "cases" / name
            steps = (cd / "in.txt").read_text().split("\n")[:-1]
            main_file = os.path.join(mod.EX, (cd / "main.txt").read_text().strip())
            extra = [main_file.endswith(".cub")] if cmd == "basin" else []
            cases[f"{cmd}_{name}"] = norm([cmd, main_file] + mod.args_from_stdin(steps, *extra))

    H2O = "{ex}/H2O.fch"
    T1 = ["--nthreads", "1"]
    RHO = norm([m1.RHO])[0]
    hand = {
        # --json variants (the legacy object: command, report, files, fields)
        "weak_json": ["weak", H2O, "--option", "1", "--grid-quality", "1", *T1, "--scatter", "--cubes", "--json-legacy"],
        "weak_json_f2range": ["weak", H2O, "--option", "1", "--grid-quality", "1", *T1, "--scatter", "--f2-range",
                              "0.3,0.5", "--json-legacy"],
        "igm_json": ["igm", H2O, "--type", "2", "--frag", "1", "--frag", "2,3", "--grid-quality", "1", *T1,
                     "--cubes", "--pairs", "1,2", "--pdb", "--json-legacy"],
        "gridproc_json_17": ["gridproc", RHO, "--option", "17", "--region", "3", "--sphere", "0,0,0,1.5", "--json-legacy"],
        "gridproc_json_18": ["gridproc", RHO, "--option", "18", "--dir", "Z", "--interp", "1,0.3", "--json-legacy"],
        "gridproc_json_export": ["gridproc", RHO, "--option", "19", "--fractions", "0.4,-0.3,0", "--export",
                                 "out.cub", "--json-legacy"],
        "topo_json": ["topo", H2O, "--search", "2", "--search", "3", "--summary", "--cps-txt", "--paths", "8",
                      "--paths-txt", "--json-legacy"],
        "topo_json_nthreads": ["topo", H2O, "--nthreads", "1", "--func", "1", "--search", "2", "--cpprop", "0",
                               "--json-legacy"],
        "basin_json": ["basin", H2O, "--grid-mode", "1", "--gen", "1", "--info", "--export", "--integrate", "1",
                       "--json-legacy"],
        "basin_json_aim": ["basin", H2O, "--aim-charges", "1", "--chg", "--json-legacy"],
        "surface_json": ["surface", H2O, "--analyze", "--extrema-txt", "--json-legacy"],
        "surface_json_vtx": ["surface", H2O, "--spacing", "0.3", "--analyze", "--vtx-pdb", "--vtx-txt",
                             "--atom-props", "y", "--json-legacy"],
        # optional values, file round trips inside one run
        "topo_cps_roundtrip": ["topo", H2O, "--search", "2", "--search", "3", "--cps-txt", "--delete-cps", "-1",
                               "--load-cps", "CPs.txt", "--summary"],
        "topo_paths_roundtrip": ["topo", H2O, "--search", "2", "--search", "3", "--paths", "8", "--paths-txt",
                                 "--delete-paths", "0", "--load-paths", "paths.txt", "--paths-summary"],
        "basin_export_load": ["basin", H2O, "--grid-mode", "1", "--gen", "1", "--export", "--load", "--info"],
        "surface_toggle_elim": ["surface", H2O, "--toggle-elim", "--analyze"],
        "surface_toggle_elim_crit": ["surface", H2O, "--toggle-elim", "0.5", "--analyze"],
        "surface_vtx_pdb_scale": ["surface", H2O, "--analyze", "--vtx-pdb", "2", "--vtx-pdb-conect"],
        "surface_surf_cube_reuse": ["surface", H2O, "--analyze", "--mapfunc-cube", "--surface", "10:mapfunc.cub:0.01",
                                    "--analyze-nomap"],
        "basin_mixed_mp_noarg": ["basin", H2O, "--grid-mode", "1", "--gen", "1", "--mixed-multipoles"],
        # usage errors
        "weak_unknown_option": ["weak", H2O, "--option", "1", "--bogus"],
        "weak_missing_value": ["weak", H2O, "--option"],
        "weak_bad_int": ["weak", H2O, "--option", "x"],
        "weak_bad_int_json": ["weak", H2O, "--option", "x", "--json-legacy"],
        "igm_unknown_option_json": ["igm", H2O, "--type", "1", "--frag", "a", "--bogus", "--json-legacy"],
        "gridproc_unknown_option": ["gridproc", RHO, "--option", "1", "--bogus"],
        "gridproc_missing_value": ["gridproc", RHO, "--value"],
        "topo_unknown_option": ["topo", H2O, "--search", "2", "--bogus"],
        "topo_missing_value": ["topo", H2O, "--search"],
        "basin_unknown_option": ["basin", H2O, "--grid-mode", "1", "--gen", "1", "--bogus"],
        "basin_chg_alone": ["basin", H2O, "--chg"],
        "basin_mixed_mp_bad": ["basin", H2O, "--grid-mode", "1", "--gen", "1", "--mixed-multipoles", "n"],
        "surface_unknown_option": ["surface", H2O, "--analyze", "--bogus"],
        "surface_missing_value": ["surface", H2O, "--surface"],
        # run failures (partial output and files must stay as before)
        "weak_bad_triplet": ["weak", H2O, "--option", "1", "--grid-quality", "1", *T1, "--set-within", "1,2"],
        "weak_bad_triplet_json": ["weak", H2O, "--option", "1", "--grid-quality", "1", *T1, "--set-within", "1,2",
                                  "--json-legacy"],
        "weak_bad_option_value": ["weak", H2O, "--option", "3", "--grid-quality", "1", *T1],
        "igm_no_frag": ["igm", H2O, "--type", "1"],
        "igm_bad_pairs": ["igm", H2O, "--type", "1", "--frag", "1", "--frag", "2,3", "--grid-quality", "1", *T1,
                          "--cubes", "--pairs", "1"],
        "gridproc_no_option": ["gridproc", RHO],
        "gridproc_option0_noexport": ["gridproc", RHO, "--option", "0"],
        "gridproc_missing_input": ["gridproc", "no_such.cub", "--option", "1"],
        "gridproc_bad_range_json": ["gridproc", RHO, "--option", "5", "--range", "1", "--json-legacy"],
        "topo_load_missing": ["topo", H2O, "--search", "2", "--cps-txt", "--load-cps", "no_such.txt"],
        "topo_load_missing_json": ["topo", H2O, "--search", "2", "--cps-txt", "--load-cps", "no_such.txt", "--json-legacy"],
        "topo_bad_search": ["topo", H2O, "--search", "7"],
        "topo_bad_set": ["topo", H2O, "--set", "nosuch=1"],
        "topo_missing_input": ["topo", "no_such.fch", "--search", "2"],
        "basin_load_missing": ["basin", H2O, "--load"],
        "basin_export_then_fail": ["basin", H2O, "--grid-mode", "1", "--gen", "1", "--export", "--attfile", "3",
                                   "--integrate", "-1:no_such.cub"],
        "basin_export_then_fail_json": ["basin", H2O, "--grid-mode", "1", "--gen", "1", "--export", "--integrate",
                                        "-1:no_such.cub", "--json-legacy"],
        "surface_bad_type": ["surface", H2O, "--surface", "3:1"],
        "surface_write_then_fail": ["surface", H2O, "--analyze", "--extrema-txt", "--mapped", "3:no_such.chg"],
        "surface_write_then_fail_json": ["surface", H2O, "--analyze", "--extrema-txt", "--mapped", "3:no_such.chg",
                                         "--json-legacy"],
    }
    for k, v in hand.items():
        assert k not in cases, k
        cases[k] = v
    a.out.write_text(json.dumps(cases, indent=0) + "\n")
    print(f"{len(cases)} cases -> {a.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

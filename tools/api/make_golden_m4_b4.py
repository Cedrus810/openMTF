#!/usr/bin/env python3
"""Write tools/api/golden_m4_b4.json, the golden case set of P8-M4 batch 4 (geom, modwfn, adndp, cda, cdft,
etsnocv, other), from the P6-R case folders (their command lines are the ones checked against the original
Multiwfn by experiments/2026-12-05_P6R_M1/run_cpp.py) plus hand-written --json and usage-error cases.

  python3 -I tools/api/make_golden_m4_b4.py --experiments /home/kasuga/scratch/openMTF_p0/experiments

The command line is built as run_cpp.py builds it: cmd.txt (default geom), main.txt or cpp_main.txt, cpp_args.txt,
then "--export-EXT out.EXT" for every out.* reference file. Input files the case folder provides in the working
directory (symbolic links, the EDA-FF data files) become "links" of the case. Paths below the Multiwfn examples
folder become {ex}/..., below the experiments folder {data}/...; every --nthreads value becomes 1.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

EXAMPLES = "/home/kasuga/scratch/openMTF_p0/Multiwfn_2026.11.29_src_Linux/Multiwfn_2026.11.29_bin_Linux/examples"
COMMANDS = {"geom", "modwfn", "adndp", "cda", "cdft", "etsnocv", "other"}
MILESTONES = {"m1": "2026-12-05_P6R_M1", "m2": "2026-12-05_P6R_M2", "m5": "2026-12-07_P6R_M5",
              "m6": "2026-12-07_P6R_M6", "m7": "2026-12-08_P6R_M7"}
EFF_DATA = {"dimer.chg", "fragdef.txt", "mollist.txt"}  # EDA-FF text inputs make_cases.py writes into the case folder


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--experiments", required=True, type=Path)
    ap.add_argument("--out", type=Path, default=Path(__file__).resolve().parent / "golden_m4_b4.json")
    a = ap.parse_args()
    E = a.experiments.resolve()

    def ph(t: str) -> str:
        return t.replace(EXAMPLES, "{ex}").replace(str(E), "{data}")

    def norm(args: list[str]) -> list[str]:
        return [("1" if i > 0 and args[i - 1] == "--nthreads" else ph(t)) for i, t in enumerate(args)]

    cases: dict = {}
    for tag, mdir in MILESTONES.items():
        root = E / mdir / "cases"
        for name in sorted(os.listdir(root)):
            d = root / name
            cmd = (d / "cmd.txt").read_text().strip() if (d / "cmd.txt").exists() else "geom"
            if cmd not in COMMANDS:
                continue
            main_file = (d / "main.txt").read_text().strip()
            if (d / "cpp_main.txt").exists():
                main_file = (d / "cpp_main.txt").read_text().strip()
            inp = main_file if main_file.startswith("/") else f"{EXAMPLES}/{main_file}"
            args = [cmd, inp]
            if (d / "cpp_args.txt").exists():
                args += (d / "cpp_args.txt").read_text().split("\n")[:-1]
            for f in sorted(x for x in os.listdir(d) if x.startswith("out.")):
                args += ["--export-" + f.split(".")[1], f]
            links = {}
            for f in sorted(os.listdir(d)):
                p = d / f
                if p.is_symlink():
                    links[f] = ph(os.path.realpath(p))
                elif name.startswith("eff_") and f in EFF_DATA:
                    links[f] = ph(str(p))
            call = norm(args)
            cases[f"{tag}_{name}"] = {"links": links, "calls": [call]} if links else call

    H2O, BZ = "{ex}/H2O.fch", "{ex}/benzene.fch"
    cases.update({
        # --json variants of the commands that accept it
        "geom_json_props": ["geom", H2O, "--props", "all", "--json-legacy"],
        "geom_json_export": ["geom", H2O, "--size", "--export-xyz", "r.xyz", "--connect", "--connmat", "--json-legacy"],
        "modwfn_json_write": ["modwfn", H2O, "--write-wfn", "new.wfn", "--json-legacy"],
        "modwfn_json_listorb": ["modwfn", H2O, "--list-orb", "--json-legacy"],
        # usage errors and run failures
        "geom_unknown_option": ["geom", H2O, "--bogus"],
        "geom_unknown_option_json": ["geom", H2O, "--bogus", "--json-legacy"],
        "geom_missing_value": ["geom", H2O, "--rotate"],
        "geom_bad_list": ["geom", H2O, "--ring", "x"],
        "modwfn_unknown_option": ["modwfn", H2O, "--bogus"],
        "modwfn_missing_value": ["modwfn", H2O, "--write-wfn"],
        "modwfn_missing_value_json": ["modwfn", H2O, "--write-wfn", "--json-legacy"],
        "adndp_unknown_option": ["adndp", BZ, "--bogus"],
        "adndp_missing_value": ["adndp", BZ, "--actions"],
        "adndp_no_actions": ["adndp", BZ],
        "cda_unknown_option": ["cda", BZ, "--bogus"],
        "cda_no_frags": ["cda", BZ, "--actions", "1"],
        "cdft_unknown_option": ["cdft", BZ, "--bogus"],
        "cdft_json_flag": ["cdft", BZ, "--actions", "ddd=2||1,2/1,4/2,3", "--json-legacy"],
        "etsnocv_unknown_option": ["etsnocv", BZ, "--bogus"],
        "other_unknown_option": ["other", H2O, "--bogus"],
        "other_missing_value": ["other", H2O, "--actions"],
        "other_bad_action": ["other", H2O, "--actions", "nosuchaction"],
        "other_nthreads_bad": ["other", H2O, "--nthreads", "x", "--actions", "nosuchaction"],
        "missing_file": ["geom", "/nonexistent/x.fch", "--props"],
    })
    a.out.write_text(json.dumps(cases, indent=0) + "\n")
    n_links = sum(isinstance(v, dict) for v in cases.values())
    print(f"{len(cases)} cases ({n_links} with linked inputs) -> {a.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

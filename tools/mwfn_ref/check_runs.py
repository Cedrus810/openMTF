#!/usr/bin/env python3
"""Integrity check of run outputs for a stage (atoms|points): values.json parses, meta ok, and the number of
evaluated points matches what the case asked for. Prints bad case files (feed them to `mwfnref.py run --force`).

Usage: python3 -I tools/mwfn_ref/check_runs.py atoms|points [--nt 1]
"""
import argparse, json, sys, tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CASES = ROOT / "refdata" / "cases"
RUNS = ROOT / "refdata" / "runs"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["atoms", "points"])
    ap.add_argument("--nt", type=int, default=1)
    ap.add_argument("--verify-stdout", action="store_true")
    ap.add_argument("--list", default=None, help="write bad case paths to this file")
    a = ap.parse_args()
    ok, bad, notrun = 0, [], 0
    for f in sorted(set((CASES / a.stage).glob("*.toml"))):
        c = tomllib.loads(f.read_text())
        d = RUNS / a.stage / f.stem / f"nt{a.nt}"
        if not (d / "meta.json").exists():
            notrun += 1; continue
        try:
            meta = json.loads((d / "meta.json").read_text())
            if meta["status"] != "ok":
                bad.append((f, f"status {meta['status']}")); continue
            v = json.loads((d / "values.json").read_text())
        except Exception as e:
            bad.append((f, f"unreadable: {e!r}")); continue
        if a.stage == "atoms":
            want = c["stdin"].count("\na")            # one "aN" line per atom
        else:
            want = len(c["points_bohr"]) * len(c["orbitals"])
        got = {k: len(v[k]) for k in ("hessian", "grad", "orbval")}
        if a.stage == "atoms":
            got["atom_xyz"] = len(v["atom_xyz"])
        if any(n != want for n in got.values()):
            bad.append((f, f"want {want} points, got {got}")); continue
        if a.verify_stdout:   # stdout.txt must reproduce values.json exactly (catches torn writes of stdout.txt)
            sys.path.insert(0, str(Path(__file__).resolve().parent))
            import mwfnref
            rules = tomllib.loads(mwfnref.RULES.read_text())[c["rules"]]
            if json.loads(json.dumps(mwfnref.extract((d / "stdout.txt").read_text(), rules))) != v:
                bad.append((f, "stdout.txt does not reproduce values.json")); continue
        ok += 1
    print(f"{a.stage} nt{a.nt}: ok {ok}, bad {len(bad)}, not run {notrun}")
    for f, why in bad:
        print(f"BAD {f}  # {why}")
    if a.list:
        Path(a.list).write_text("".join(f"{f}\n" for f, _ in bad))


if __name__ == "__main__":
    main()

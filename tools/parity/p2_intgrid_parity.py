#!/usr/bin/env python3
"""P2-M4 parity: T5 Becke integration points (intpt.txt) and T4 whole-space integrals (main function 100 -> 4).

T5: openmtf intgrid vs refdata/runs/p2r_sub/<f>/nt1/intpt.txt (local only), column by column, in units of the
    last printed digit (E16.8); also the absolute difference of the Becke-weight column.
T4: openmtf integrate --json vs values.json of p2r_int (funcs 1, 3) and p2r_esp (8, 12):
    "Final result" (f20.10) and per-centre "Current center" (f20.10).
Criterion: 1 printed unit (refdata/tolerances.toml [rule]); nothing else is applied here, values beyond it are
listed with their size so that a criterion can be discussed with the user.

Usage: OMP_NUM_THREADS=1 python3 -I tools/parity/p2_intgrid_parity.py --cli CLI --refroot ROOT --out DIR
           [--t5] [--t4 int esp] [--jobs 16]

Since P8-M3 (2026-12-10) this script is a compatibility wrapper: it keeps its command line and runs suite(s)
p2.intgrid (--t5) and p2.integrals (--t4 GROUPS) of the unified parity engine (tools/parity/openmtf_parity; same as
`python3 -I tools/parity/parity.py run --suite ...`). Outputs are the engine's: OUTDIR/summary.json, summary.md,
cases.jsonl, failures.jsonl, reports.jsonl, coverage.json, logs/, work/. Exit codes 0 pass, 1 failures,
2 configuration error, 3 no runnable case.
"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from openmtf_parity.cli import main as engine  # noqa: E402


def common(a, suites):
    argv = ["run"]
    for s in suites:
        argv += ["--suite", s]
    argv += ["--cli", str(a.cli), "--refroot", str(a.refroot), "--out", str(a.out)]
    if getattr(a, "jobs", None):
        argv += ["--jobs", str(a.jobs)]
    if getattr(a, "files", None):
        argv += ["--files", *a.files]
    return argv


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--cli", required=True)
    ap.add_argument("--refroot", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--t5", action="store_true")
    ap.add_argument("--t4", nargs="*", default=[])
    ap.add_argument("--files", nargs="*")
    ap.add_argument("--jobs", type=int, default=16)
    a = ap.parse_args(argv)
    suites = (["p2.intgrid"] if a.t5 else []) + (["p2.integrals"] if a.t4 else [])
    if not suites:  # as before: nothing requested, nothing run
        print("nothing to do: give --t5 and/or --t4 GROUP ...", file=sys.stderr)
        return 0
    return engine(common(a, suites) + (["--groups", *a.t4] if a.t4 else []))

if __name__ == "__main__":
    sys.exit(main())

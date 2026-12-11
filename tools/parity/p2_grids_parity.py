#!/usr/bin/env python3
"""P2-M3 parity (T3): line.txt, plane.txt, density.cub and the printed statistics of main functions 3/4/5 vs the
P2-R subset (refdata/runs/p2r_sub, function 1). Criterion: 1 unit of the last printed digit of the reference
(refdata/tolerances.toml [rule]); text columns that are coordinates are compared the same way. Cube headers must be
identical text. Differences of both sides are computed exactly in decimal (both are printed text, except stdout
statistics where openMTF prints more digits).

Usage: OMP_NUM_THREADS=1 python3 -I tools/parity/p2_grids_parity.py --cli CLI --refroot ROOT --out DIR [--jobs 16]

Since P8-M3 (2026-12-10) this script is a compatibility wrapper: it keeps its command line and runs suite(s)
p2.grids of the unified parity engine (tools/parity/openmtf_parity; same as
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
    ap.add_argument("--jobs", type=int, default=16)
    ap.add_argument("--files", nargs="*")
    a = ap.parse_args(argv)
    return engine(common(a, ["p2.grids"]))

if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""P2 menu-1 parity: openmtf point-report vs P0 atoms/points stdout.

Every printed real number in each showptprop block is compared in order. Integer
menu/orbital labels are ignored; Atom coordinate lines are omitted because the
new CLI reports properties only. Criterion: one unit of the reference's last
printed digit (refdata/tolerances.toml); NaN must occur on both sides.

Since P8-M3 (2026-12-10) this script is a compatibility wrapper: it keeps its command line and runs suite(s)
p2.point_report of the unified parity engine (tools/parity/openmtf_parity; same as
`python3 -I tools/parity/parity.py run --suite ...`). Outputs are the engine's: OUTDIR/summary.json, summary.md,
cases.jsonl, failures.jsonl, reports.jsonl, coverage.json, logs/, work/. Exit codes 0 pass, 1 failures,
2 configuration error, 3 no runnable case.
"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from openmtf_parity.cli import main as engine  # noqa: E402
from openmtf_parity import numbers  # noqa: E402
from openmtf_parity.suites.p2 import pr_tokens as tokens  # noqa: E402

# Legacy P4 cmp2.py imports these two names; keep the old entry point usable after the P8-M3 wrapper migration.
parse_num = numbers.parse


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
    return engine(common(a, ["p2.point_report"]))

if __name__ == "__main__":
    sys.exit(main())

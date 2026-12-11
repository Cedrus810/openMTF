#!/usr/bin/env python3
"""P1 parity: openMTF CLI vs P0 reference data of the original Multiwfn (T1 load info, T2 point values).

Criterion (refdata/tolerances.toml, confirmed 2026-12-02): per value |ours - ref| <= 1 unit of the last printed
digit of the reference string.

Usage (run on LOCAL disk; refroot = tree holding refdata/ and the examples, e.g. /home/kasuga/scratch/openMTF_p0):
  python3 -I tools/parity/p1_parity.py --cli BUILD/apps/openmtf/openmtf --refroot R --out OUTDIR [--formats wfn]

Since P8-M3 (2026-12-10) this script is a compatibility wrapper: it keeps its command line and runs suite(s)
p1.load_points of the unified parity engine (tools/parity/openmtf_parity; same as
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
    ap.add_argument("--formats", nargs="+", default=["wfn"])
    ap.add_argument("--jobs", type=int, default=32)
    a = ap.parse_args(argv)
    return engine(common(a, ["p1.load_points"]) + ["--formats", *a.formats])

if __name__ == "__main__":
    sys.exit(main())

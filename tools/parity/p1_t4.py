#!/usr/bin/env python3
"""P1 T4 (REPORT ONLY, user decision 2026-12-02 "T4 改为只报告，积分另设硬检查"): orthonormality C S C^T = I
(S from libcint) for every example file with a basis-function layer. It reports input-file quality; correctness of
the integrals is checked by tests/test_integrals.cpp (libcint vs an independent Obara-Saika implementation).
Criterion and its derivation: `openmtf orthonorm` (apps/openmtf/main.cpp, cmd_orthonorm).

Usage: python3 -I tools/parity/p1_t4.py --cli BUILD/apps/openmtf/openmtf --refroot R --out OUTDIR

Since P8-M3 (2026-12-10) this script is a compatibility wrapper: it keeps its command line and runs suite(s)
p1.t4 of the unified parity engine (tools/parity/openmtf_parity; same as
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
    ap.add_argument("--jobs", type=int, default=32)
    a = ap.parse_args(argv)
    return engine(common(a, ["p1.t4"]))

if __name__ == "__main__":
    sys.exit(main())

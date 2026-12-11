#!/usr/bin/env python3
"""Compatibility wrapper for the archived P6 runner; dispatches to p6.m1-p6.m7."""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools" / "parity"))
from openmtf_parity.legacy import DEFAULT_REFROOT, p6_suites, refroot_from_run, run  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("run_dir")
    ap.add_argument("cli")
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--jobs", type=int, default=16)
    ap.add_argument("--out")
    a = ap.parse_args(argv)
    suites = p6_suites(a.run_dir)
    refroot = refroot_from_run(a.run_dir)
    out = a.out or str(Path(DEFAULT_REFROOT) / "p8_review" / "legacy" / ("_".join(suites)))
    return run(suites, a.cli, refroot, out, a.only, a.jobs)


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""Compatibility wrapper for P4-R M5 basin comparison; executes suite p4.m5."""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools" / "parity"))
from openmtf_parity.legacy import DEFAULT_CLI, DEFAULT_REFROOT, refroot_from_cases, run  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("cases")
    ap.add_argument("names", nargs="*")
    ap.add_argument("--rules", dest="cli", default=str(DEFAULT_CLI))
    ap.add_argument("--jobs", type=int, default=16)
    ap.add_argument("--out")
    a = ap.parse_args(argv)
    refroot = refroot_from_cases(a.cases)
    out = a.out or str(Path(DEFAULT_REFROOT) / "p8_review" / "legacy" / "p4_m5")
    return run(["p4.m5"], a.cli, refroot, out, a.names, a.jobs)


if __name__ == "__main__":
    sys.exit(main())

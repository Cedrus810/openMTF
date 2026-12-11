#!/usr/bin/env python3
"""Compatibility wrapper for P4-R M1; runs p4.m1 of the unified parity engine."""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools" / "parity"))
from openmtf_parity.legacy import DEFAULT_CLI, DEFAULT_REFROOT, run  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("names", nargs="*")
    ap.add_argument("--cli", default=str(DEFAULT_CLI))
    ap.add_argument("--refroot", default=str(DEFAULT_REFROOT))
    ap.add_argument("--out", default=str(Path(DEFAULT_REFROOT) / "p8_review" / "legacy" / "p4_m1"))
    ap.add_argument("--jobs", type=int, default=16)
    a = ap.parse_args(argv)
    return run(["p4.m1"], a.cli, a.refroot, a.out, a.names, a.jobs)


if __name__ == "__main__":
    sys.exit(main())

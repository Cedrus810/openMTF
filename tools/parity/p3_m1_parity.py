#!/usr/bin/env python3
"""P3-M1 parity compatibility wrapper.

Since P8-M5 this runs suite p3.m1 of the unified parity engine. The command line is unchanged; outputs are the
engine's summary.json/md, cases.jsonl, failures.jsonl, reports.jsonl, coverage.json and logs/.
"""
import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
from openmtf_parity.cli import main as engine  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--cli", required=True)
    ap.add_argument("--refroot", default=str(ROOT / "refdata" / "runs" / "p3r_m1"))
    ap.add_argument("--out", required=True)
    ap.add_argument("--jobs", type=int, default=16)
    a = ap.parse_args(argv)
    refroot = Path(a.refroot)
    if refroot.name == "p3r_m1" and refroot.parent.name == "runs":
        refroot = refroot.parents[2]  # old --refroot pointed at refdata/runs/p3r_m1
    return engine(["run", "--suite", "p3.m1", "--cli", a.cli, "--refroot", str(refroot),
                   "--out", a.out, "--jobs", str(a.jobs)])


if __name__ == "__main__":
    sys.exit(main())

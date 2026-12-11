"""Command line of the parity engine."""
from __future__ import annotations

import argparse
import sys

from .engine import run_suites
from .suites import load_all


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(prog="openmtf_parity", description=__doc__)
    sub = ap.add_subparsers(dest="action", required=True)
    sub.add_parser("list", help="list the suites")
    run = sub.add_parser("run", help="run suites")
    run.add_argument("--suite", action="append", required=True, help="suite name (repeatable)")
    run.add_argument("--cli", required=True, help="openmtf executable")
    run.add_argument("--refroot", required=True, help="tree holding refdata/ and the Multiwfn examples")
    run.add_argument("--out", required=True)
    run.add_argument("--files", nargs="*", help="only these cases (short names)")
    run.add_argument("--jobs", type=int, default=16, help="cases run in parallel (each CLI call uses 1 thread)")
    run.add_argument("--detail", choices=("failures", "all"), default="failures",
                     help="all: also write every compared value to values.jsonl")
    run.add_argument("--no-logs", action="store_true", help="do not keep per-case CLI logs")
    run.add_argument("--tolerances", default="", help="tolerances.toml (default: refdata/tolerances.toml of the repo)")
    for suite in load_all().values():
        suite.add_arguments(run)
    return ap


def main(argv: list[str] | None = None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    args = build_parser().parse_args(argv)
    if args.action == "list":
        for name, suite in sorted(load_all().items()):
            print(f"{name:18s} {suite.phase:3s} {suite.milestone:6s} {suite.description}")
        return 0
    return run_suites(args.suite, args, argv)

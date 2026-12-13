"""Helpers for compatibility wrappers around historical parity entry points."""
from __future__ import annotations

import os
import sys
from pathlib import Path

from .cli import main as engine

ROOT = Path(__file__).resolve().parents[3]
DEFAULT_CLI = Path(os.environ.get("OPENMTF_CLI", ROOT / "build/apps/openmtf/openmtf"))
DEFAULT_REFROOT = Path(os.environ.get("OPENMTF_REFROOT", ROOT))


def run(suites, cli, refroot, out, files=None, jobs=16):
    argv = ["run"]
    for suite in suites:
        argv += ["--suite", suite]
    argv += ["--cli", str(cli), "--refroot", str(refroot), "--out", str(out), "--jobs", str(jobs)]
    if files:
        argv += ["--files", *files]
    return engine(argv)


def refroot_from_cases(cases):
    path = Path(cases).resolve()
    return path.parents[2] if path.name == "cases" else path.parents[1]


def refroot_from_run(run):
    return Path(run).resolve().parents[1]


def p6_suites(run):
    name = Path(run).name
    if name == "2026-12-05_P6R_M1":
        return ["p6.m1"]
    if name == "2026-12-05_P6R_M2":
        return ["p6.m2", "p6.m3", "p6.m4"]
    if name == "2026-12-07_P6R_M5":
        return ["p6.m5"]
    if name == "2026-12-07_P6R_M6":
        return ["p6.m6"]
    if name == "2026-12-08_P6R_M7":
        return ["p6.m7"]
    raise SystemExit(f"unknown P6 run directory: {run}")


__all__ = ["engine", "run", "refroot_from_cases", "refroot_from_run", "p6_suites",
           "DEFAULT_CLI", "DEFAULT_REFROOT", "ROOT", "sys"]

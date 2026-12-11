"""Suites: a suite lists its cases (from a manifest or a legacy reference layout) and compares one case."""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

from ..report import CaseRecord

FORMATS = ("wfn", "wfx", "fch", "fchk", "molden", "mwfn")


def fmt_of(name: str) -> str:
    n = name.lower()
    for e in ("molden.input", "molden", "fchk", "fch", "wfn", "wfx", "mwfn"):
        if n.endswith("." + e):
            return "molden" if e.startswith("molden") else e
    return "?"


class ConfigError(Exception):
    """Bad arguments, environment or case list (exit 2)."""


@dataclass
class Context:
    cli: str
    refroot: Path
    out: Path
    runner: object
    tol: object
    scale: object
    files: list | None = None
    jobs: int = 16
    detail: str = "failures"
    options: object = None


@dataclass
class Case:
    id: str
    tags: dict = field(default_factory=dict)
    data: dict = field(default_factory=dict)


class Suite:
    name = ""
    phase = ""
    milestone = ""
    description = ""
    expected_coverage: dict = {}

    def add_arguments(self, parser) -> None:  # suite-specific options
        pass

    def cases(self, ctx: Context) -> list[Case]:
        raise NotImplementedError

    def record(self, ctx: Context, case: Case) -> CaseRecord:
        tags = {"phase": self.phase, "milestone": self.milestone, "status": "reference", **case.tags}
        return CaseRecord(self.name, case.id, tags=tags, keep_details=ctx.detail == "all")

    def run(self, ctx: Context, case: Case) -> CaseRecord:
        raise NotImplementedError

    def selected(self, ctx: Context, short_name: str) -> bool:
        return not ctx.files or short_name in ctx.files


SUITES: dict[str, Suite] = {}


def register(cls):
    SUITES[cls.name] = cls()
    return cls


def load_all() -> dict[str, Suite]:
    from . import manifest, p1, p2, p3, p3_nbo, p4, p4_basin, p4_gridproc, p4_surface, p4_topo, p6_m1, p6_m2, p6_m3, p6_m4, p6_m5, p6_m6, p6_m7  # noqa: F401  (registration side effect)
    return SUITES

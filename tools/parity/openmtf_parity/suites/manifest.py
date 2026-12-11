"""Cases described by TOML manifests (schema_version 1), e.g. refdata/parity/<suite>/<case>/case.toml:

    schema_version = 1
    id = "p2_func1_h2o"
    phase = "P2"
    milestone = "M2"
    command = ["func", "$INPUT", "--func", "1", "--xyz", "0", "0", "0"]
    inputs = { main = "$EXAMPLES/H2O.fch" }
    reference_dir = "."                      # relative to the manifest
    compare = [
      { kind = "screen", ref = "stdout.txt", rule = "text_skeleton_one_unit" },
      { kind = "file", name = "line.txt", rule = "columns_one_unit" },
      { kind = "file", name = "density.cub", rule = "cube" },
    ]
    tags = ["nonperiodic", "closed_shell", "fch"]
    status = "reference"

Placeholders: $INPUT (inputs.main), $EXAMPLES (--examples, default $REFROOT/Multiwfn_*/.../examples), $CASE (the
manifest directory), $REFROOT, $WORK (the case's working directory, where the CLI runs).
Report-only rules are applied by the special-rule modules; a manifest that names one that has no implementation is
a configuration error (exit 2), never a silent pass.
"""
from __future__ import annotations

import json
import tomllib
from pathlib import Path

from ..compare.cube import compare_cube
from ..compare.json import compare_json
from ..compare.text import column_lines, compare_columns, compare_tokens
from ..report import CASE_STATUSES, RUNNABLE_STATUSES
from . import Case, ConfigError, Suite, register

RULES = {"text_skeleton_one_unit", "columns_one_unit", "cube", "exact", "json"}
IMPLEMENTED_REPORT_ONLY: set[str] = set()


def default_examples(refroot: Path) -> Path:
    found = sorted(refroot.glob("Multiwfn_*/Multiwfn_*_bin_Linux/examples"))
    return found[0] if found else refroot / "examples"


def expand(text: str, env: dict) -> str:
    for k in sorted(env, key=len, reverse=True):
        text = text.replace("$" + k, str(env[k]))
    return text


@register
class Manifest(Suite):
    name = "manifest"
    phase, milestone = "", ""
    description = "cases from case.toml manifests (--cases DIR, default REFROOT/refdata/parity)"

    def add_arguments(self, parser):
        parser.add_argument("--cases", default="", help="manifest: directory searched for case.toml / *.case.toml")
        parser.add_argument("--examples", default="", help="manifest: value of $EXAMPLES")

    def cases(self, ctx):
        root = Path(ctx.options.cases) if ctx.options.cases else ctx.refroot / "refdata" / "parity"
        if not root.is_dir():
            raise ConfigError(f"manifest directory {root} not found")
        out = []
        for path in sorted(list(root.rglob("case.toml")) + list(root.rglob("*.case.toml"))):
            try:
                m = tomllib.loads(path.read_text())
            except tomllib.TOMLDecodeError as e:
                raise ConfigError(f"{path}: {e}") from e
            if m.get("schema_version") != 1:
                raise ConfigError(f"{path}: schema_version must be 1")
            for key in ("id", "command", "compare"):
                if key not in m:
                    raise ConfigError(f"{path}: missing '{key}'")
            status = m.get("status", "reference")
            if status not in CASE_STATUSES:
                raise ConfigError(f"{path}: status '{status}' not one of {CASE_STATUSES}")
            for entry in m["compare"]:
                if entry.get("rule", "text_skeleton_one_unit") not in RULES:
                    raise ConfigError(f"{path}: unknown rule {entry.get('rule')}")
                if entry.get("kind") not in ("screen", "file"):
                    raise ConfigError(f"{path}: compare kind must be screen or file")
            for r in m.get("report_only", []):
                if not ctx.tol.has(f"report_only.{r}"):
                    raise ConfigError(f"{path}: report_only '{r}' is not in tolerances.toml")
                if r not in IMPLEMENTED_REPORT_ONLY:
                    raise ConfigError(f"{path}: report_only '{r}' has no rule implementation in openmtf_parity.rules")
            if ctx.files and m["id"] not in ctx.files:
                continue
            tags = {"phase": m.get("phase", ""), "milestone": m.get("milestone", ""), "status": status,
                    "command": m["command"][0]}
            for t in m.get("tags", []):
                if t in ("periodic", "nonperiodic"):
                    tags["periodic"] = t
                elif t in ("closed_shell", "open_shell"):
                    tags["spin"] = t
                else:
                    tags.setdefault("format", t)
            out.append(Case(m["id"], tags, {"manifest": m, "dir": path.parent}))
        ids = [c.id for c in out]
        dup = {i for i in ids if ids.count(i) > 1}
        if dup:
            raise ConfigError(f"duplicate case ids: {sorted(dup)}")
        return out

    def record(self, ctx, case):
        rec = super().record(ctx, case)
        rec.tags.update(case.tags)
        return rec

    def run(self, ctx, case):
        rec = self.record(ctx, case)
        m, cdir = case.data["manifest"], case.data["dir"]
        if case.tags["status"] not in RUNNABLE_STATUSES:
            rec.skip(f"status {case.tags['status']}")
            if case.tags["status"] == "no_reference":
                rec.missing_reference += 1
            return rec
        work = ctx.out / "work" / case.id
        work.mkdir(parents=True, exist_ok=True)
        env = {"REFROOT": ctx.refroot, "CASE": cdir, "WORK": work,
               "EXAMPLES": ctx.options.examples or default_examples(ctx.refroot)}
        inputs = {k: expand(v, env) for k, v in m.get("inputs", {}).items()}
        env["INPUT"] = inputs.get("main", "")
        args = [expand(a, env) for a in m["command"]]
        proc = ctx.runner.run(args, case.id, cwd=work)
        if proc.returncode != m.get("exit_code", 0):
            rec.error(f"exit {proc.returncode}: {proc.stderr.strip()[-300:]}")
            return rec
        refdir = (cdir / expand(m.get("reference_dir", "."), env)).resolve()
        for entry in m["compare"]:
            rule = entry.get("rule", "text_skeleton_one_unit")
            if entry["kind"] == "screen":
                what, ref_path, ours = "screen", refdir / entry.get("ref", "stdout.txt"), proc.stdout
            else:
                what = entry["name"]
                ref_path = refdir / entry.get("ref", entry["name"])
                our_path = work / entry["name"]
                if not our_path.exists():
                    rec.value(what, "file", "present", "missing", False)
                    continue
                ours = our_path.read_text()
            if not ref_path.exists():
                rec.missing_reference += 1
                rec.value(what, "reference", str(ref_path), "missing", False)
                continue
            ref = ref_path.read_text()
            if entry["kind"] == "file":
                rec.artifacts_compared += 1
            if rule == "exact":
                rec.value(what, "bytes", len(ref), len(ours), ref == ours)
            elif rule == "columns_one_unit":
                compare_columns(rec, what, column_lines(ref), column_lines(ours))
            elif rule == "cube":
                compare_cube(rec, what, ref, ours)
            elif rule == "json":
                compare_json(rec, what, json.loads(ref), json.loads(ours))
            else:
                compare_tokens(rec, what, ref, ours)
        return rec

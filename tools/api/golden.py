#!/usr/bin/env python3
"""Golden outputs of CLI commands for the P8-M4 migration: capture before a command is migrated, compare after.

Every case runs in its own empty working directory; stdout, stderr, the exit code and every file the command
leaves in that directory are kept. `compare` requires all of them to be byte-identical (the migration must not
change any output), and reports each difference.

  python3 -I tools/api/golden.py capture --set m4_b2 --cli CLI --examples EXAMPLES --out DIR [--jobs 16]
  python3 -I tools/api/golden.py compare --set m4_b2 --cli CLI --examples EXAMPLES --golden DIR --out DIR2
  python3 -I tools/api/golden.py list

Placeholders in case arguments: {ex}/NAME = Multiwfn example file NAME; {data}/PATH = file below --data. Every CLI call gets OMP_NUM_THREADS=1.
A case may be a list of calls (setup calls, e.g. `aom` writing AOM.txt, then the captured call); the output of the
last call that ran is kept. A case may also be {"links": {NAME: PATH}, "calls": [...]}: the input files are linked into
the working directory first (they are not part of the captured files).
Exit codes: 0 identical, 1 differences, 2 usage error.
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from golden_cases import SETS  # noqa: E402


DATA: Path | None = None  # --data: folder replacing {data} (P4-R experiment inputs)


def expand(args: list[str], examples: Path) -> list[str]:
    out = [a.replace("{ex}", str(examples)) for a in args]
    if any("{data}" in a for a in out):
        if DATA is None:
            raise SystemExit("case needs --data")
        out = [a.replace("{data}", str(DATA)) for a in out]
    return out


def run_case(cli: str, examples: Path, case_id: str, args: list[str], out: Path) -> dict:
    work = out / case_id
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    env = dict(os.environ, OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    if isinstance(args, dict):  # input files the command reads from the working directory
        for name, src in args.get("links", {}).items():
            (work / name).symlink_to(expand([src], examples)[0])
        args = args["calls"]
    calls = args if args and isinstance(args[0], list) else [args]  # setup calls first; the last one is captured
    for call in calls:
        p = subprocess.run([cli, *expand(call, examples)], cwd=work, capture_output=True, env=env)
        if p.returncode != 0:
            break
    files = sorted(str(f.relative_to(work)) for f in work.rglob("*") if f.is_file() and not f.is_symlink())
    (out / f"{case_id}.stdout").write_bytes(p.stdout)
    (out / f"{case_id}.stderr").write_bytes(p.stderr)
    return {"id": case_id, "args": args, "exit": p.returncode, "files": files}


def capture(cli: str, examples: Path, cases: dict, out: Path, jobs: int) -> list[dict]:
    out.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(jobs) as ex:
        res = list(ex.map(lambda kv: run_case(cli, examples, kv[0], kv[1], out), cases.items()))
    (out / "index.json").write_text(json.dumps(res, indent=1) + "\n")
    return res


def compare(golden: Path, new: Path, res: list[dict]) -> list[str]:
    old = {r["id"]: r for r in json.loads((golden / "index.json").read_text())}
    diffs = []
    for r in res:
        o = old.get(r["id"])
        if o is None:
            diffs.append(f"{r['id']}: not in the golden set")
            continue
        if o["exit"] != r["exit"]:
            diffs.append(f"{r['id']}: exit {o['exit']} -> {r['exit']}")
        for kind in ("stdout", "stderr"):
            a, b = (golden / f"{r['id']}.{kind}").read_bytes(), (new / f"{r['id']}.{kind}").read_bytes()
            if a != b:
                diffs.append(f"{r['id']}: {kind} differs ({len(a)} -> {len(b)} bytes)")
        if o["files"] != r["files"]:
            diffs.append(f"{r['id']}: files {o['files']} -> {r['files']}")
        for f in set(o["files"]) & set(r["files"]):
            if (golden / r["id"] / f).read_bytes() != (new / r["id"] / f).read_bytes():
                diffs.append(f"{r['id']}: file {f} differs")
    return diffs


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="action", required=True)
    sub.add_parser("list")
    for name in ("capture", "compare"):
        p = sub.add_parser(name)
        p.add_argument("--set", required=True, action="append", help="case set (repeatable)")
        p.add_argument("--cli", required=True)
        p.add_argument("--examples", required=True, type=Path)
        p.add_argument("--out", required=True, type=Path)
        p.add_argument("--jobs", type=int, default=16)
        p.add_argument("--only", nargs="*", help="only these case ids")
        p.add_argument("--data", type=Path, help="folder replacing {data} in case arguments")
        if name == "compare":
            p.add_argument("--golden", required=True, type=Path)
    a = ap.parse_args()
    if a.action == "list":
        for k, v in SETS.items():
            print(f"{k:10s} {len(v)} cases")
        return 0
    global DATA
    DATA = a.data
    cases = {}
    for s in a.set:
        if s not in SETS:
            print(f"unknown set {s}", file=sys.stderr)
            return 2
        cases.update(SETS[s])
    if a.only:
        cases = {k: v for k, v in cases.items() if k in a.only}
    res = capture(a.cli, a.examples, cases, a.out, a.jobs)
    bad = [r["id"] for r in res if r["exit"] != 0]
    print(f"{len(res)} cases, {len(res) - len(bad)} exit 0, nonzero: {bad}")
    if a.action == "capture":
        return 0
    diffs = compare(a.golden, a.out, res)
    for d in diffs:
        print("DIFF", d)
    print(f"{len(res)} cases compared, {len(diffs)} differences")
    return 1 if diffs else 0


if __name__ == "__main__":
    sys.exit(main())

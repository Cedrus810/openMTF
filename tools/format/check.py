#!/usr/bin/env python3
"""Changed-file format and syntax checks for openMTF.

  python3 tools/format/check.py --changed
  python3 tools/format/check.py --base origin/main
  python3 tools/format/check.py --all

C++ uses clang-format and Python uses Ruff when those tools are installed. JSON/TOML parsing,
Python compilation, Markdown fences, conflict markers, trailing whitespace and final newlines are
always checked. Missing optional tools are reported as SKIP, not silently treated as success.
"""
from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
from pathlib import Path

import tomllib

ROOT = Path(__file__).resolve().parents[2]
CPP = {".c", ".cc", ".cpp", ".cxx", ".h", ".hh", ".hpp", ".hxx"}
TEXT = CPP | {".py", ".md", ".toml", ".json", ".yml", ".yaml"}


def git(source: Path, *args: str, input_text: str | None = None) -> str:
    proc = subprocess.run(["git", "-c", f"safe.directory={source}", "-C", str(source), *args],
                          input=input_text, capture_output=True, text=True)
    if proc.returncode:
        raise RuntimeError(proc.stderr.strip() or f"git {' '.join(args)} failed")
    return proc.stdout


def changed_files(source: Path, base: str, explicit: list[str]) -> list[Path]:
    if explicit:
        return [(source / name).resolve() for name in explicit]
    names = set(git(source, "diff", "--name-only", "--diff-filter=ACMR", base).splitlines())
    names.update(git(source, "diff", "--name-only", "--diff-filter=ACMR", "HEAD").splitlines())
    names.update(git(source, "ls-files", "--others", "--exclude-standard").splitlines())
    return [(source / name).resolve() for name in sorted(names)]


def all_files(source: Path) -> list[Path]:
    names = git(source, "ls-files").splitlines()
    names += git(source, "ls-files", "--others", "--exclude-standard").splitlines()
    return [(source / name).resolve() for name in sorted(set(names))]


def basic_check(path: Path, source: Path) -> list[str]:
    try:
        text = path.read_text(encoding="utf-8")
    except (OSError, UnicodeError) as exc:
        return [f"{path.relative_to(source)}: cannot read UTF-8 text: {exc}"]
    errors = []
    for number, line in enumerate(text.splitlines(), 1):
        if line.startswith(("<<<<<<<", ">>>>>>>")) or line == "=======":
            errors.append(f"{path.relative_to(source)}:{number}: conflict marker")
        if line != line.rstrip():
            errors.append(f"{path.relative_to(source)}:{number}: trailing whitespace")
    if text and not text.endswith("\n"):
        errors.append(f"{path.relative_to(source)}: missing final newline")
    if path.suffix == ".py":
        try:
            compile(text, str(path), "exec")
        except SyntaxError as exc:
            errors.append(f"{path.relative_to(source)}:{exc.lineno}: {exc.msg}")
    elif path.suffix == ".json":
        try:
            json.loads(text)
        except json.JSONDecodeError as exc:
            errors.append(f"{path.relative_to(source)}:{exc.lineno}: invalid JSON: {exc.msg}")
    elif path.suffix == ".toml":
        try:
            tomllib.loads(text)
        except tomllib.TOMLDecodeError as exc:
            errors.append(f"{path.relative_to(source)}: invalid TOML: {exc}")
    elif path.suffix == ".md":
        fences = sum(1 for line in text.splitlines() if line.lstrip().startswith("```"))
        if fences % 2:
            errors.append(f"{path.relative_to(source)}: unbalanced Markdown code fences")
    return errors


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument("--changed", action="store_true", help="check working-tree and untracked changes")
    group.add_argument("--base", default="", help="check changes since this git revision")
    group.add_argument("--all", action="store_true", help="check every tracked text file")
    ap.add_argument("--files", nargs="*", default=[], help="explicit paths (relative to --source)")
    ap.add_argument("--source", type=Path, default=ROOT)
    args = ap.parse_args(argv)
    source = args.source.resolve()
    try:
        base = args.base
        if base and set(base) == {"0"}:
            base = git(source, "hash-object", "-t", "tree", "--stdin", input_text="").strip()
        paths = all_files(source) if args.all else changed_files(source, base or "HEAD", args.files)
    except RuntimeError as exc:
        print(f"format: error: {exc}", file=sys.stderr)
        return 2
    paths = [path for path in paths if path.is_file() and path.suffix in TEXT]
    if not paths:
        print("format: no changed text files")
        return 0
    errors: list[str] = []
    for path in paths:
        errors.extend(basic_check(path, source))

    baseline_file = source / ".format-baseline.json"
    baseline = set()
    if baseline_file.is_file():
        baseline = set(json.loads(baseline_file.read_text()).get("clang_format", []))
    cpp = [path for path in paths if path.suffix in CPP]
    baseline_cpp = [path for path in cpp if str(path.relative_to(source)) in baseline]
    cpp = [path for path in cpp if str(path.relative_to(source)) not in baseline]
    if baseline_cpp:
        print("format: baseline skip clang-format for " + ", ".join(str(p.relative_to(source)) for p in baseline_cpp))
    python = [path for path in paths if path.suffix == ".py"]
    clang_format = shutil.which("clang-format")
    if cpp and clang_format:
        proc = subprocess.run([clang_format, "--dry-run", "--Werror", *map(str, cpp)], cwd=source,
                              capture_output=True, text=True)
        if proc.returncode:
            errors.extend((proc.stdout + proc.stderr).splitlines())
    elif cpp:
        print("format: SKIP clang-format (not installed)")
    ruff = shutil.which("ruff")
    if python and ruff:
        config = str(source / "ruff.toml")
        command = [ruff, "check", "--config", config, *map(str, python)]
        proc = subprocess.run(command, cwd=source, capture_output=True, text=True)
        if proc.returncode:
            errors.extend((proc.stdout + proc.stderr).splitlines())
    elif python:
        print("format: SKIP ruff (not installed); Python syntax was still checked")
    if errors:
        print("\n".join(errors), file=sys.stderr)
        print(f"format: FAIL ({len(errors)} diagnostics)", file=sys.stderr)
        return 1
    print(f"format: PASS ({len(paths)} files)")
    return 0


if __name__ == "__main__":
    sys.exit(main())

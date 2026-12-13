#!/usr/bin/env python3
"""Platform-independent openMTF CI driver.

Example:
  python3 tools/ci/run_checks.py --build-dir /local/scratch/openmtf-ci --jobs 8

The default path builds, runs CTest (including Python/parity tests), checks the API registry and
runs the self-contained smoke test. Full Multiwfn parity is opt-in because it needs reference data:
  python3 tools/ci/run_checks.py --refroot /local/scratch/openMTF_p0 --full-parity
"""
from __future__ import annotations

import argparse
import json
import os
import shlex
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def run_stage(name: str, command: list[str], *, cwd: Path, env: dict[str, str], logs: Path) -> None:
    logs.mkdir(parents=True, exist_ok=True)
    print(f"\n== {name} ==", flush=True)
    print(shlex.join(command), flush=True)
    started = time.monotonic()
    proc = subprocess.run(command, cwd=cwd, env=env, text=True, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT)
    (logs / f"{name}.log").write_text(proc.stdout)
    print(proc.stdout, end="" if proc.stdout.endswith("\n") else "\n")
    print(f"== {name}: {'PASS' if proc.returncode == 0 else 'FAIL'} "
          f"({time.monotonic() - started:.1f}s) ==", flush=True)
    if proc.returncode:
        raise RuntimeError(f"{name} failed with exit code {proc.returncode}; see {logs / (name + '.log')}")


def parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", type=Path, default=ROOT)
    ap.add_argument("--build-dir", type=Path, default=ROOT / "build-ci")
    ap.add_argument("--out", type=Path, default=None, help="report directory (default: <build-dir>/ci-reports)")
    ap.add_argument("--jobs", type=int, default=min(8, os.cpu_count() or 1))
    ap.add_argument("--python", default=sys.executable)
    ap.add_argument("--cmake", default="cmake")
    ap.add_argument("--generator", default="")
    ap.add_argument("--skip", action="append", default=[], help="stage to skip (repeatable)")
    ap.add_argument("--api-fixture", default="", help="run full CLI/Python behaviour cases with this fixture")
    ap.add_argument("--format-base", default="", help="git base for changed-file format checks")
    ap.add_argument("--refroot", default="", help="reference-data root; enables --full-parity")
    ap.add_argument("--full-parity", action="store_true", help="run all parity suites (requires --refroot)")
    ap.add_argument("--suite", action="append", default=[], help="parity suite for --full-parity (repeatable)")
    return ap


def main(argv: list[str] | None = None) -> int:
    args = parser().parse_args(argv)
    source = args.source.resolve()
    build = args.build_dir.resolve()
    out = (args.out or build / "ci-reports").resolve()
    skipped = set(args.skip)
    stages: list[dict] = []
    env = os.environ.copy()
    env.setdefault("OMP_NUM_THREADS", "1")
    env.setdefault("OPENBLAS_NUM_THREADS", "1")
    env["OPENMTF_PYTHONPATH"] = str(build / "python")
    env["OPENMTF_CLI"] = str(build / "apps/openmtf/openmtf")

    def stage(name: str, command: list[str], extra_env: dict[str, str] | None = None) -> None:
        if name in skipped:
            print(f"== {name}: SKIP ==", flush=True)
            stages.append({"name": name, "status": "skipped"})
            return
        try:
            stage_env = env | (extra_env or {})
            run_stage(name, command, cwd=source, env=stage_env, logs=out / "logs")
            stages.append({"name": name, "status": "passed"})
        except RuntimeError as exc:
            stages.append({"name": name, "status": "failed", "error": str(exc)})
            raise

    try:
        if "configure" not in skipped:
            command = [args.cmake, "-S", str(source), "-B", str(build), "-DCMAKE_BUILD_TYPE=Release",
                       "-DOPENMTF_BUILD_TESTS=ON", "-DOPENMTF_BUILD_PYTHON=ON",
                       f"-DPython3_EXECUTABLE={args.python}"]
            if args.generator:
                command += ["-G", args.generator]
            stage("configure", command)
        if "build" not in skipped:
            stage("build", [args.cmake, "--build", str(build), "--parallel", str(args.jobs)])
        if "ctest" not in skipped:
            stage("ctest", ["ctest", "--test-dir", str(build), "--output-on-failure",
                            "--parallel", str(args.jobs)])
        if "api" not in skipped:
            command = [args.python, "-I", str(source / "tools/api/check_consistency.py"),
                       "--cli", env["OPENMTF_CLI"], "--pythonpath", env["OPENMTF_PYTHONPATH"],
                       "--check", "--report", str(out / "api.json"), "--workdir", str(out)]
            command += ["--fixture", args.api_fixture] if args.api_fixture else ["--registry-only"]
            stage("api", command)
        if "smoke" not in skipped:
            stage("smoke", [args.python, "-I", str(source / "tests/test_ci_smoke.py")],
                  {"OPENMTF_TEST_WFN": str(source / "tests/data/minimal.wfn")})
        if "format" not in skipped:
            command = [args.python, "-I", str(source / "tools/format/check.py"),
                       "--source", str(source)]
            command += ["--base", args.format_base] if args.format_base else ["--changed"]
            stage("format", command)
        if args.full_parity:
            if not args.refroot:
                raise RuntimeError("--full-parity requires --refroot")
            suites = args.suite
            if not suites:
                listed = subprocess.run([args.python, "-I", str(source / "tools/parity/parity.py"), "list"],
                                        check=True, capture_output=True, text=True, env=env)
                suites = [line.split()[0] for line in listed.stdout.splitlines() if line.strip()]
            command = [args.python, "-I", str(source / "tools/parity/parity.py"), "run",
                       "--cli", env["OPENMTF_CLI"], "--refroot", args.refroot,
                       "--out", str(out / "parity"), "--jobs", str(args.jobs)]
            for suite in suites:
                command += ["--suite", suite]
            stage("parity", command)
        else:
            print("== parity: SKIP (no --full-parity; reference data not required for normal CI) ==", flush=True)
            stages.append({"name": "parity", "status": "skipped"})
    except (RuntimeError, subprocess.CalledProcessError) as exc:
        print(f"CI failed: {exc}", file=sys.stderr)
        return 1
    finally:
        out.mkdir(parents=True, exist_ok=True)
        (out / "summary.json").write_text(json.dumps({"stages": stages}, indent=2) + "\n")
    print(f"\nCI checks passed. Reports: {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

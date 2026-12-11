"""Starting openMTF: one place for subprocess calls, thread settings and per-case logs."""
from __future__ import annotations

import json
import os
import subprocess
import threading
from pathlib import Path


class CliError(RuntimeError):
    pass


class Runner:
    """Runs the openMTF CLI. Every call of a case is appended to logs/<case>.stdout.txt / .stderr.txt."""

    def __init__(self, cli: str, out: Path, threads_per_process: int | None = 1, keep_logs: bool = True):
        self.cli = str(cli)
        self.logdir = Path(out) / "logs"
        self.keep_logs = keep_logs
        self.env = dict(os.environ) if threads_per_process is None else dict(
            os.environ, OMP_NUM_THREADS=str(threads_per_process), MKL_NUM_THREADS=str(threads_per_process),
            OPENBLAS_NUM_THREADS=str(threads_per_process))
        self._lock = threading.Lock()
        if keep_logs:
            self.logdir.mkdir(parents=True, exist_ok=True)

    def _log(self, case_id: str, args: list[str], proc: subprocess.CompletedProcess) -> None:
        if not self.keep_logs or not case_id:
            return
        safe = case_id.replace("/", "_")
        head = f"$ openmtf {' '.join(args)}  (exit {proc.returncode})\n"
        with self._lock:
            with open(self.logdir / f"{safe}.stdout.txt", "a") as f:
                f.write(head + (proc.stdout if isinstance(proc.stdout, str) else "") + "\n")
            if proc.stderr:
                with open(self.logdir / f"{safe}.stderr.txt", "a") as f:
                    f.write(head + proc.stderr + "\n")

    def run(self, args: list[str], case_id: str = "", cwd: Path | None = None, check: bool = False):
        proc = subprocess.run([self.cli] + [str(a) for a in args], capture_output=True, text=True,
                              errors="replace", cwd=cwd, env=self.env)
        self._log(case_id, [str(a) for a in args], proc)
        if check and proc.returncode != 0:
            raise CliError(proc.stderr.strip()[-500:] or f"exit {proc.returncode}")
        return proc

    def json(self, args: list[str], case_id: str = "", cwd: Path | None = None):
        proc = self.run(args, case_id, cwd, check=True)
        return json.loads(proc.stdout)

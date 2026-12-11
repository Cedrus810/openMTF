#!/usr/bin/env python3
"""P2 T1/T2 parity: real-space functions at the P2-R point sets vs the original Multiwfn (pt_f<N>.txt, E20.10).

Criterion (refdata/tolerances.toml, confirmed 2026-12-02): |openMTF - ref| <= 1 unit of the last printed digit.
NaN printed by the original passes only if openMTF also gives NaN. Functions the CLI reports as "not implemented"
are recorded as failures, not silently omitted.

Usage: OMP_NUM_THREADS=1 python3 -I tools/parity/p2_parity.py --cli BUILD/apps/openmtf/openmtf            --refroot /home/kasuga/scratch/openMTF_p0 --out OUTDIR [--funcs 1 2 ...] [--files NAME ...] [--jobs 16]

Since P8-M3 (2026-12-10) this script is a compatibility wrapper: it keeps its command line and runs suite(s)
p2.points of the unified parity engine (tools/parity/openmtf_parity; same as
`python3 -I tools/parity/parity.py run --suite ...`). Outputs are the engine's: OUTDIR/summary.json, summary.md,
cases.jsonl, failures.jsonl, reports.jsonl, coverage.json, logs/, work/. Exit codes 0 pass, 1 failures,
2 configuration error, 3 no runnable case.
"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from openmtf_parity.cli import main as engine  # noqa: E402
from openmtf_parity.rules.scale import ScaleRules  # noqa: E402
from openmtf_parity.runner import Runner  # noqa: E402
from openmtf_parity.tolerances import Tolerances  # noqa: E402

_SCALE_CACHE = {}


def scale_bound(cli, wf, point, func, orbital=1):
    """Compatibility helper used by the archived P4-M4 comparator."""
    import tempfile
    if cli not in _SCALE_CACHE:
        tol = Tolerances()
        _SCALE_CACHE[cli] = (ScaleRules(tol), tempfile.TemporaryDirectory(prefix="openmtf_p2_scale_"))
    scale, tmp = _SCALE_CACHE[cli]
    return scale.p2_function_bound(Runner(cli, tmp.name, keep_logs=False), wf, point, func, orbital)


def common(a, suites):
    argv = ["run"]
    for s in suites:
        argv += ["--suite", s]
    argv += ["--cli", str(a.cli), "--refroot", str(a.refroot), "--out", str(a.out)]
    if getattr(a, "jobs", None):
        argv += ["--jobs", str(a.jobs)]
    if getattr(a, "files", None):
        argv += ["--files", *a.files]
    return argv


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--cli", required=True)
    ap.add_argument("--refroot", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--funcs", nargs="*", type=int)
    ap.add_argument("--files", nargs="*")
    ap.add_argument("--jobs", type=int, default=16)
    a = ap.parse_args(argv)
    return engine(common(a, ["p2.points"]) + (["--funcs", *map(str, a.funcs)] if a.funcs else []))

if __name__ == "__main__":
    sys.exit(main())

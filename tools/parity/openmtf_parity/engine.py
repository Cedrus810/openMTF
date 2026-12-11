"""Running suites: case listing, parallel execution, summaries, exit code."""
from __future__ import annotations

import datetime as dt
import json
import sys
import traceback
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from .report import Summary
from .rules.scale import ScaleRules
from .runner import Runner
from .suites import ConfigError, Context, load_all
from .tolerances import Tolerances


def log(msg: str) -> None:
    print(f"[{dt.datetime.now():%Y-%m-%d %H:%M:%S}] {msg}", flush=True)


def run_suites(names: list[str], args, argv: list[str]) -> int:
    suites = load_all()
    unknown = [n for n in names if n not in suites]
    if unknown:
        print(f"error: unknown suite(s) {unknown}; 'list' shows them", file=sys.stderr)
        return 2
    cli = Path(args.cli)
    if not cli.is_file():
        print(f"error: --cli {cli} not found", file=sys.stderr)
        return 2
    refroot = Path(args.refroot)
    if not refroot.is_dir():
        print(f"error: --refroot {refroot} not found", file=sys.stderr)
        return 2
    try:
        tol = Tolerances(args.tolerances) if args.tolerances else Tolerances()
    except (OSError, ValueError, KeyError) as e:
        print(f"error: tolerances: {e}", file=sys.stderr)
        return 2
    out = Path(args.out)
    scale = ScaleRules(tol)
    totals: dict = {}
    codes = []
    for name in names:
        suite = suites[name]
        sout = out / name if len(names) > 1 else out
        sout.mkdir(parents=True, exist_ok=True)
        runner = Runner(str(cli), sout, threads_per_process=getattr(suite, "threads_per_process", 1),
                        keep_logs=not args.no_logs)
        ctx = Context(cli=str(cli), refroot=refroot, out=sout, runner=runner, tol=tol, scale=scale,
                      files=args.files, jobs=args.jobs, detail=args.detail, options=args)
        try:
            cases = suite.cases(ctx)
        except ConfigError as e:
            print(f"error: {name}: {e}", file=sys.stderr)
            return 2
        log(f"START {name}: {len(cases)} cases, jobs={args.jobs}, cli={cli}")
        summary = Summary(name, sout, argv)

        def one(case):
            try:
                return suite.run(ctx, case)
            except Exception as e:  # noqa: BLE001 - a crash of one case is a case error, not a pass
                rec = suite.record(ctx, case)
                rec.error(f"{type(e).__name__}: {e} | {traceback.format_exc(limit=3)[-400:]}")
                return rec

        with ThreadPoolExecutor(max(1, args.jobs)) as ex:
            for rec in ex.map(one, cases):
                summary.add(rec)
        s = summary.write(suite.expected_coverage)
        codes.append(s["exit_code"])
        totals[name] = {k: s[k] for k in ("cases_total", "cases_passed", "cases_failed", "cases_skipped",
                                          "values_compared", "values_failed", "values_reported", "artifacts_compared",
                                          "missing_reference", "exit_code")}
        log(f"END   {name}: cases {s['cases_total']} (passed {s['cases_passed']}, failed {s['cases_failed']}, "
            f"skipped {s['cases_skipped']}), values {s['values_compared']} (failed {s['values_failed']}, "
            f"reported {s['values_reported']}) -> exit {s['exit_code']}")
    if len(names) > 1:
        agg = {k: sum(t[k] for t in totals.values()) for k in next(iter(totals.values())) if k != "exit_code"}
        code = 1 if 1 in codes else (3 if all(c == 3 for c in codes) else 0)
        (out / "summary.json").write_text(json.dumps({"schema_version": 1, "suites": totals, **agg, "exit_code": code},
                                                     indent=2) + "\n")
        cov = {name: json.loads((out / name / "coverage.json").read_text()) for name in names}
        (out / "coverage.json").write_text(json.dumps(cov, indent=2) + "\n")
        return code
    return codes[0]

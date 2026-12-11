"""openmtf_parity: the unified parity engine of openMTF (P8-M3).

    python3 -I -m openmtf_parity run --suite p2.points --cli CLI --refroot ROOT --out OUT
    python3 -I -m openmtf_parity list

(run with `PYTHONPATH=tools/parity` or from `tools/parity`.) Criteria come from refdata/tolerances.toml only;
reports are summary.json / summary.md / cases.jsonl / failures.jsonl / reports.jsonl / coverage.json.
Exit codes: 0 all passed (or skipped by status), 1 parity failures, 2 bad arguments/environment/case list,
3 no runnable case.
"""
SCHEMA_VERSION = 1

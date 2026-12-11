"""Case records, run summary, JSONL reports and coverage (one counting scheme for every suite)."""
from __future__ import annotations

import collections
import datetime as dt
import json
import math
from dataclasses import dataclass, field
from pathlib import Path

CASE_STATUSES = ("reference", "reference_bugfix", "no_reference", "suspended", "mapped", "deferred",
                 "visualization_only")
RUNNABLE_STATUSES = {"reference", "reference_bugfix"}
COVERAGE_KEYS = ("phase", "milestone", "command", "format", "periodic", "spin", "status")


def _json_value(x):
    if isinstance(x, float) and not math.isfinite(x):
        return repr(x)
    if isinstance(x, (str, int, float, bool)) or x is None:
        return x
    return str(x)


@dataclass
class CaseRecord:
    """Result of one case. Values are counted as compared / failed / reported (report_only rules)."""
    suite: str
    case_id: str
    tags: dict = field(default_factory=dict)
    outcome: str = "passed"  # passed | failed | skipped | error
    message: str = ""
    values_compared: int = 0
    values_failed: int = 0
    values_reported: int = 0
    artifacts_compared: int = 0
    missing_reference: int = 0
    passed_by_rule: collections.Counter = field(default_factory=collections.Counter)
    per_quantity: dict = field(default_factory=lambda: collections.defaultdict(collections.Counter))
    failures: list = field(default_factory=list)
    reports: list = field(default_factory=list)
    details: list = field(default_factory=list)
    keep_details: bool = False
    extra: dict = field(default_factory=dict)

    def value(self, quantity: str, where: str, ref, ours, ok: bool, *, rule: str | None = None,
              report_only: str | None = None, diff=None, unit=None) -> bool:
        """Record one compared value. `rule` names the criterion that let it pass (beyond one printed unit);
        `report_only` names a report-only rule of tolerances.toml under which a mismatch is reported, not failed."""
        self.values_compared += 1
        q = self.per_quantity[quantity]
        q["compared"] += 1
        if ok and not self.keep_details:  # fast path: nothing to write
            if rule:
                self.passed_by_rule[rule] += 1
                q["by_rule"] += 1
            return ok
        row = {"case": self.case_id, "quantity": quantity, "where": where, "reference": _json_value(ref),
               "openmtf": _json_value(ours), "diff": _json_value(diff), "unit": _json_value(unit)}
        if ok:
            if rule:
                self.passed_by_rule[rule] += 1
                q["by_rule"] += 1
        elif report_only:
            self.values_reported += 1
            q["reported"] += 1
            self.reports.append(dict(row, rule=report_only))
        else:
            self.values_failed += 1
            q["failed"] += 1
            self.failures.append(row)
        if self.keep_details:
            self.details.append(dict(row, ok=ok, rule=rule or report_only))
        return ok

    def passes(self, quantity: str, n: int) -> None:
        """n values that passed within one printed unit (bulk form of value(..., True) when details are not kept)."""
        self.values_compared += n
        self.per_quantity[quantity]["compared"] += n

    def equal(self, quantity: str, where: str, ref, ours) -> bool:
        return self.value(quantity, where, ref, ours, ref == ours)

    def error(self, message: str) -> None:
        """A case-level error (CLI failure, missing output, structure mismatch): counts as one failed value."""
        self.outcome = "error"
        self.message = message
        self.failures.append({"case": self.case_id, "quantity": "error", "where": "", "reference": "",
                              "openmtf": message, "diff": None, "unit": None})

    def skip(self, message: str) -> None:
        self.outcome = "skipped"
        self.message = message

    def finish(self) -> "CaseRecord":
        if self.outcome == "passed" and self.values_failed:
            self.outcome = "failed"
        return self


class Summary:
    def __init__(self, suite: str, out: Path, argv: list[str]):
        self.suite = suite
        self.out = Path(out)
        self.argv = argv
        self.records: list[CaseRecord] = []
        self.started = dt.datetime.now()

    def add(self, rec: CaseRecord) -> None:
        self.records.append(rec.finish())

    def counts(self) -> dict:
        c = {"cases_total": len(self.records),
             "cases_passed": sum(r.outcome == "passed" for r in self.records),
             "cases_failed": sum(r.outcome in ("failed", "error") for r in self.records),
             "cases_skipped": sum(r.outcome == "skipped" for r in self.records),
             "values_compared": sum(r.values_compared for r in self.records),
             "values_failed": sum(r.values_failed for r in self.records),
             "values_reported": sum(r.values_reported for r in self.records),
             "artifacts_compared": sum(r.artifacts_compared for r in self.records),
             "missing_reference": sum(r.missing_reference for r in self.records)}
        c["case_errors"] = sum(r.outcome == "error" for r in self.records)
        return c

    def exit_code(self) -> int:
        c = self.counts()
        if c["cases_total"] == 0 or c["cases_total"] == c["cases_skipped"]:
            return 3
        return 1 if c["cases_failed"] else 0

    def coverage(self, expected: dict | None = None) -> dict:
        cov: dict = {}
        for key in COVERAGE_KEYS:
            table: dict = collections.defaultdict(collections.Counter)
            for r in self.records:
                table[str(r.tags.get(key, ""))][r.outcome] += 1
            cov[key] = {k: dict(v) for k, v in sorted(table.items())}
        gaps = []
        for key, values in (expected or {}).items():
            seen = {str(r.tags.get(key, "")) for r in self.records if r.outcome != "skipped"}
            gaps += [{"dimension": key, "value": v} for v in values if str(v) not in seen]
        cov["expected_gaps"] = gaps
        return cov

    def write(self, expected_coverage: dict | None = None, extra: dict | None = None) -> dict:
        self.out.mkdir(parents=True, exist_ok=True)
        counts = self.counts()
        by_rule = collections.Counter()
        per_quantity: dict = collections.defaultdict(collections.Counter)
        for r in self.records:
            by_rule.update(r.passed_by_rule)
            for q, c in r.per_quantity.items():
                per_quantity[q].update(c)
        summary = {"schema_version": 1, "suite": self.suite, "argv": self.argv,
                   "started": self.started.isoformat(timespec="seconds"),
                   "finished": dt.datetime.now().isoformat(timespec="seconds"),
                   **counts, "passed_by_rule": dict(by_rule),
                   "per_quantity": {q: dict(c) for q, c in sorted(per_quantity.items())},
                   "exit_code": self.exit_code()}
        if extra:
            summary.update(extra)
        (self.out / "summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n")
        with open(self.out / "cases.jsonl", "w") as f:
            for r in self.records:
                f.write(json.dumps({"suite": r.suite, "case": r.case_id, "outcome": r.outcome, "message": r.message,
                                    "tags": r.tags, "values_compared": r.values_compared,
                                    "values_failed": r.values_failed, "values_reported": r.values_reported,
                                    "passed_by_rule": dict(r.passed_by_rule), **r.extra},
                                   ensure_ascii=False) + "\n")
        with open(self.out / "failures.jsonl", "w") as f:
            for r in self.records:
                for row in r.failures:
                    f.write(json.dumps(row, ensure_ascii=False) + "\n")
        with open(self.out / "reports.jsonl", "w") as f:
            for r in self.records:
                for row in r.reports:
                    f.write(json.dumps(row, ensure_ascii=False) + "\n")
        if any(r.keep_details for r in self.records):
            with open(self.out / "values.jsonl", "w") as f:
                for r in self.records:
                    for row in r.details:
                        f.write(json.dumps(row, ensure_ascii=False) + "\n")
        (self.out / "coverage.json").write_text(json.dumps(self.coverage(expected_coverage), ensure_ascii=False,
                                                           indent=2) + "\n")
        self._markdown(summary)
        return summary

    def _markdown(self, s: dict) -> None:
        L = [f"# 对照结果：{self.suite}（{s['finished']}，openmtf_parity）", "",
             "判据只取自 refdata/tolerances.toml；计数口径见 docs/plans/P8_engineering_consolidation.md §6.4。", "",
             "| 计数 | 值 |", "|---|---:|"]
        for k in ("cases_total", "cases_passed", "cases_failed", "cases_skipped", "values_compared", "values_failed",
                  "values_reported", "artifacts_compared", "missing_reference"):
            L.append(f"| {k} | {s[k]} |")
        if s["passed_by_rule"]:
            L += ["", "| 靠补充判据通过 | 个数 |", "|---|---:|"]
            L += [f"| {k} | {v} |" for k, v in sorted(s["passed_by_rule"].items())]
        L += ["", "| 量 | 比较 | 补充判据 | 只报告 | 不通过 |", "|---|---:|---:|---:|---:|"]
        for q, c in s["per_quantity"].items():
            L.append(f"| {q} | {c.get('compared', 0)} | {c.get('by_rule', 0)} | {c.get('reported', 0)} | "
                     f"{c.get('failed', 0)} |")
        bad = [r for r in self.records if r.outcome in ("failed", "error")]
        if bad:
            L += ["", "## 未通过的用例", "", "| 用例 | 结果 | 不通过 | 说明 |", "|---|---|---:|---|"]
            L += [f"| {r.case_id} | {r.outcome} | {r.values_failed} | {r.message[:200]} |" for r in bad]
        skipped = [r for r in self.records if r.outcome == "skipped"]
        if skipped:
            L += ["", "## 跳过的用例", ""] + [f"- {r.case_id}：{r.message}" for r in skipped]
        (self.out / "summary.md").write_text("\n".join(L) + "\n")

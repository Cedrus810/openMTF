"""Text comparators. Both sides are printed text, so differences are exact decimals (no float rounding)."""
from __future__ import annotations

import re
from decimal import Decimal

from .. import numbers

NONFINITE_RE = re.compile(r"(?i)(?:nan|inf(?:inity)?)")


def has_nonfinite(text: str) -> bool:
    """NaN/Inf anywhere in the text (cheap letter test first: the case-insensitive regex is slow on large files)."""
    return ("n" in text or "N" in text) and NONFINITE_RE.search(text) is not None


def column_lines(text: str) -> list[str]:
    return [line for line in text.split("\n") if line.strip()]


def compare_columns(rec, what: str, ref_lines: list[str], our_lines: list[str], expected_cols: int | None = None,
                    abs_tol_by_col: dict[int, Decimal] | None = None, abs_tol_rule: str = "",
                    exact_cols: frozenset[int] = frozenset()) -> None:
    """Whitespace-separated numeric columns, each value within one printed unit of the reference.
    Identical lines count as compared and passed (unless they contain NaN/Inf, which never pass); as in the legacy
    scripts they pass before the column-count check (the last line of each cube z-row is shorter than expected_cols).
    abs_tol_by_col: 0-based column -> absolute tolerance used when one unit is exceeded (rule `abs_tol_rule`).
    exact_cols: 0-based columns that must be identical text (e.g. atom indices)."""
    if len(ref_lines) != len(our_lines):
        rec.value(what, "line count", len(ref_lines), len(our_lines), False)
        return
    identical: list[str] = []
    for ln, (a, b) in enumerate(zip(ref_lines, our_lines), 1):
        if a == b and not rec.keep_details:
            identical.append(a)
            continue
        _compare_line(rec, what, ln, a, b, expected_cols, abs_tol_by_col, abs_tol_rule, exact_cols)
    if identical:
        text = "\n".join(identical)
        if has_nonfinite(text):  # rare: send the lines holding NaN/Inf through the full path, with their numbers
            keep = []
            for ln, (a, b) in enumerate(zip(ref_lines, our_lines), 1):
                if a != b:
                    continue
                if has_nonfinite(a):
                    _compare_line(rec, what, ln, a, b, expected_cols, abs_tol_by_col, abs_tol_rule, exact_cols)
                else:
                    keep.append(a)
            text = "\n".join(keep)
        rec.passes(what, len(text.split()))


def _compare_line(rec, what, ln, a, b, expected_cols, abs_tol_by_col, abs_tol_rule, exact_cols) -> None:
    xa, xb = a.split(), b.split()
    if a == b and not has_nonfinite(a):  # only reached when details are kept
        for c, t in enumerate(xa):
            rec.value(what, f"line {ln} col {c + 1}", t, t, True)
        return
    if len(xa) != len(xb) or (expected_cols is not None and len(xa) != expected_cols):
        rec.value(what, f"line {ln} columns", len(xa), len(xb), False)
        return
    if any(numbers.is_nonfinite(t) for c, t in enumerate(xa + xb) if c % len(xa) not in exact_cols):
        rec.value(what, f"line {ln} non-finite", a, b, False)
        return
    for c, (p, q) in enumerate(zip(xa, xb)):
        if c in exact_cols:
            rec.value(what, f"line {ln} col {c + 1}", p, q, p == q)
            continue
        if p == q and not rec.keep_details:
            rec.passes(what, 1)
            continue
        d = abs(numbers.to_decimal(p) - numbers.to_decimal(q))
        u = numbers.unit_decimal(p)
        if d <= u:
            rec.value(what, f"line {ln} col {c + 1}", p, q, True)
        elif abs_tol_by_col and c in abs_tol_by_col and d <= abs_tol_by_col[c]:
            rec.value(what, f"line {ln} col {c + 1}", p, q, True, rule=abs_tol_rule, diff=float(d), unit=float(u))
        else:
            rec.value(what, f"line {ln} col {c + 1}", p, q, False, diff=float(d), unit=float(u))


def compare_stat(rec, what: str, label: str, ref: str, ours: str, list_directed_rel: Decimal | None = None) -> None:
    """One printed statistic; with list_directed_rel the tolerance is max(one unit, rel*|ref|) ([list_directed])."""
    r, o = numbers.to_decimal(ref), numbers.to_decimal(ours)
    if not (r.is_finite() and o.is_finite()):
        rec.value(what, label, ref, ours, False)
        return
    d = abs(r - o)
    u = numbers.unit_decimal(ref)
    if d <= u:
        rec.value(what, label, ref, ours, True)
    elif list_directed_rel is not None and d <= list_directed_rel * abs(r):
        rec.value(what, label, ref, ours, True, rule="list_directed")
    else:
        rec.value(what, label, ref, ours, False, diff=float(d), unit=float(u))


def token_skeleton(text: str) -> tuple[list[str], list[str]]:
    """(numbers, skeleton) of free text: printed numbers are replaced by '#', whitespace runs collapsed."""
    nums = [m.group(0) for m in numbers.TOKEN.finditer(text)]
    skel = numbers.TOKEN.sub("#", text)
    return nums, [" ".join(line.split()) for line in skel.splitlines() if line.strip()]


def compare_tokens(rec, what: str, ref_text: str, our_text: str) -> None:
    """Text with the same wording; every printed number within one printed unit of the reference
    (rule text_skeleton_one_unit). The non-numeric skeleton must be identical."""
    rn, rs = token_skeleton(ref_text)
    on, os_ = token_skeleton(our_text)
    if rs != os_:
        first = next((i for i, (x, y) in enumerate(zip(rs, os_)) if x != y), min(len(rs), len(os_)))
        rec.value(what, f"text line {first + 1}", rs[first] if first < len(rs) else "<end>",
                  os_[first] if first < len(os_) else "<end>", False)
        return
    for k, (a, b) in enumerate(zip(rn, on), 1):
        if numbers.is_nonfinite(a) or numbers.is_nonfinite(b):
            rec.value(what, f"number {k}", a, b, a.upper() == b.upper() and "NAN" in a.upper())
            continue
        d = abs(numbers.to_decimal(a) - numbers.to_decimal(b))
        u = numbers.unit_decimal(a)
        rec.value(what, f"number {k}", a, b, d <= u, diff=float(d), unit=float(u))

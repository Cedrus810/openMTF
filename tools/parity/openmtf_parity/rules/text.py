"""Ordered skeleton matching for legacy screen/file comparators.

The skeleton replaces every printed number with ``#``. openMTF lines are matched in order to the next reference
line with the same skeleton; numeric tokens then use the reference's last printed digit. Non-finite tokens and
overflow stars must match exactly. This is the common machinery formerly duplicated in P4/P6 cmp scripts.
"""
from __future__ import annotations

import math
import re
from dataclasses import dataclass

from .. import numbers

NUM = re.compile(r"(?<![A-Za-z_])[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[EeDd][-+]?\d+|[-+]\d{3})?|NaN|-?Infinity|\*{3,}")


def skeleton(line: str) -> str:
    return " ".join(NUM.sub("#", line).split())


def compare_tokens(ours: str, ref: str) -> tuple[bool, float]:
    if ref.startswith("*") or ours.startswith("*"):
        return ours == ref, 0.0
    if numbers.is_nonfinite(ref) or numbers.is_nonfinite(ours):
        return ours.upper() == ref.upper(), 0.0
    rv, ru = numbers.to_decimal(ref), numbers.unit_decimal(ref)
    ov = numbers.to_decimal(ours)
    diff = abs(ov - rv)
    return diff <= ru, float(diff / ru) if ru else (0.0 if diff == 0 else math.inf)


@dataclass
class TokenDiff:
    ours_line: int
    ref_line: int
    index: int
    ours: str
    ref: str
    ok: bool
    units: float
    ours_text: str
    ref_text: str


def compare_lines(ours: list[str], ref: list[str]) -> tuple[list[TokenDiff], list[str]]:
    diffs: list[TokenDiff] = []
    failures: list[str] = []
    j = 0
    for i, line in enumerate(ours):
        tokens = NUM.findall(line)
        if not tokens:
            continue
        sk = skeleton(line)
        k = j
        while k < len(ref) and skeleton(ref[k]) != sk:
            k += 1
        if k == len(ref):
            failures.append(f"unmatched line {i + 1}: {line.rstrip()}")
            continue
        rtokens = NUM.findall(ref[k])
        for index, (a, b) in enumerate(zip(tokens, rtokens)):
            ok, units = compare_tokens(a, b)
            diffs.append(TokenDiff(i + 1, k + 1, index, a, b, ok, units, line, ref[k]))
        j = k + 1
    return diffs, failures

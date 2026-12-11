"""JSON documents: numbers compared exactly unless the reference holds printed strings (then one printed unit)."""
from __future__ import annotations

import math

from .. import numbers


def compare_json(rec, what: str, ref, ours, path: str = "$") -> None:
    if isinstance(ref, dict):
        if not isinstance(ours, dict) or set(ref) != set(ours):
            rec.value(what, path + " keys", sorted(ref) if isinstance(ref, dict) else ref,
                      sorted(ours) if isinstance(ours, dict) else ours, False)
            return
        for k in ref:
            compare_json(rec, what, ref[k], ours[k], f"{path}.{k}")
    elif isinstance(ref, list):
        if not isinstance(ours, list) or len(ref) != len(ours):
            rec.value(what, path + " length", len(ref), len(ours) if isinstance(ours, list) else ours, False)
            return
        for i, (a, b) in enumerate(zip(ref, ours)):
            compare_json(rec, what, a, b, f"{path}[{i}]")
    elif isinstance(ref, str) and numbers.is_number(ref) and isinstance(ours, (int, float)):
        r, u = numbers.parse(ref)
        if not (math.isfinite(r) and math.isfinite(ours)):
            rec.value(what, path, ref, ours, math.isnan(r) and math.isnan(ours))
        else:
            rec.value(what, path, ref, ours, abs(ours - r) <= u, diff=abs(ours - r), unit=u)
    else:
        rec.value(what, path, ref, ours, ref == ours)

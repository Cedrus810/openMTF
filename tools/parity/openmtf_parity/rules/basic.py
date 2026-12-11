"""The default criterion [rule] one_printed_unit and its float guard.

FLOAT_GUARD: comparisons of a printed reference with a double are done in floating point; the difference of two
numbers of size |x| carries a rounding error of ~|x|*2^-52, which near |x|/unit ~ 1e10 is ~1e-6 of a unit. The
guard is not a tolerance; legacy suites keep the guard their scripts used so that counts stay identical.
"""
from __future__ import annotations

import math

from .. import numbers


def within_units(diff: float, unit: float, units: float = 1.0, guard: float = 0.0) -> bool:
    return diff <= unit * units * (1.0 + guard)


def one_printed_unit(ref_token: str, ours: float, units: float = 1.0, guard: float = 0.0):
    """(ok, diff, unit). NaN passes only against NaN; infinities only against the same infinity."""
    ref, unit = numbers.parse(ref_token)
    if not (math.isfinite(ref) and math.isfinite(ours)):
        ok = (math.isnan(ref) and math.isnan(ours)) or (math.isinf(ref) and ref == ours)
        return ok, (0.0 if ok else math.inf), unit
    diff = abs(ours - ref)
    return within_units(diff, unit, units, guard), diff, unit


def strict_one_unit(ref_token: str, ours: float):
    """one_printed_unit for integrals (p2.integrals): a non-finite value on either side never passes."""
    ok, diff, unit = one_printed_unit(ref_token, ours)
    return ok and math.isfinite(ours) and math.isfinite(numbers.value(ref_token)), diff, unit

"""Printed (Fortran) numbers: value and the unit of the last printed digit.

Accepted forms: 1.234, -.5, 12, 0.1234E-05, 0.1234D+02, 0.1231098109-103 (Fortran E format with a 3-digit
exponent drops the 'E'), NaN, Infinity. All suites use these functions; there is no second parser.
"""
from __future__ import annotations

import math
import re
from decimal import Decimal

_NUM = re.compile(r"^([-+]?(?:\d+\.\d*|\.\d+|\d+))(?:[EeDd]([-+]?\d+)|([-+]\d{3}))?$")
_NAN = {"NAN", "+NAN", "-NAN"}
_INF = {"INF", "INFINITY", "+INF", "+INFINITY"}
_NINF = {"-INF", "-INFINITY"}
# A printed number inside free text (used by the token comparators).
TOKEN = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+)(?:[EeDd][-+]?\d+|[-+]\d{3})?|(?<![A-Za-z])NaN(?![A-Za-z])",
                   re.IGNORECASE)


def is_nonfinite(token: str) -> bool:
    t = token.strip().upper()
    return t in _NAN or t in _INF or t in _NINF


def is_number(token: str) -> bool:
    return bool(_NUM.match(token.strip())) or is_nonfinite(token)


def _split(token: str) -> tuple[str, int]:
    m = _NUM.match(token.strip())
    if not m:
        raise ValueError(f"not a printed number: {token!r}")
    return m.group(1), int(m.group(2) or m.group(3) or 0)


def normalize(token: str) -> str:
    """Python-parsable spelling: D -> E, 3-digit exponent without E -> E."""
    t = token.strip()
    if is_nonfinite(t):
        return t
    mant, e = _split(t)
    return f"{mant}E{e}" if (len(t) != len(mant)) else mant


def value(token: str) -> float:
    t = token.strip().upper()
    if t in _NAN:
        return math.nan
    if t in _INF:
        return math.inf
    if t in _NINF:
        return -math.inf
    return float(normalize(token))


def unit(token: str) -> float:
    """One unit of the last printed digit (0 for non-finite tokens)."""
    if is_nonfinite(token):
        return 0.0
    mant, e = _split(token)
    dec = len(mant.split(".")[1]) if "." in mant else 0
    return 10.0 ** (e - dec)


def parse(token: str) -> tuple[float, float]:
    return value(token), unit(token)


def to_decimal(token: str) -> Decimal:
    return Decimal(normalize(token))


def unit_decimal(token: str) -> Decimal:
    mant, e = _split(token)
    dec = len(mant.split(".")[1]) if "." in mant else 0
    return Decimal(10) ** (e - dec)

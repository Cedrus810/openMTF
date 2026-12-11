"""Gaussian cube files: header lines must be identical text, data values within one printed unit."""
from __future__ import annotations

from .text import column_lines, compare_columns


def compare_cube(rec, what: str, ref_text: str, our_text: str) -> None:
    ra, oa = ref_text.split("\n"), our_text.split("\n")
    try:
        nat = abs(int(ra[2].split()[0]))
    except (IndexError, ValueError):
        rec.error(f"{what}: reference is not a cube file")
        return
    ok = ra[:6 + nat] == oa[:6 + nat]
    rec.value(what, "header text", "" if ok else ra[2], "" if ok else oa[2], ok)
    compare_columns(rec, what + " data", column_lines("\n".join(ra[6 + nat:])), column_lines("\n".join(oa[6 + nat:])))

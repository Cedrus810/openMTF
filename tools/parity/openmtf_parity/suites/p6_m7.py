"""P6-R M7 remaining analyses and other functions."""
from . import register
from .p6_m2 import P6M2


@register
class P6M7(P6M2):
    name = "p6.m7"
    phase, milestone = "P6", "M7"
    run_dir = "2026-12-08_P6R_M7"
    include_prefixes = None
    exclude_prefixes = ()
    description = "remaining analyses and openmtf other commands"
    expected_coverage = {"format": ["wfn", "wfx", "fch", "fchk", "molden", "mwfn", "cub", "xyz"], "periodic": [True, False]}

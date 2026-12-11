"""P6-R M3 localization, aromaticity, AdNDP and CDA."""
from . import register
from .p6_m2 import P6M2


@register
class P6M3(P6M2):
    name = "p6.m3"
    phase, milestone = "P6", "M3"
    include_prefixes = ("l19_", "a25_", "ad_", "cd_")
    exclude_prefixes = ()
    description = "orbital localization, aromaticity, AdNDP and CDA/ECDA"
    expected_coverage = {"format": ["wfn", "wfx", "fch", "fchk", "molden", "mwfn"], "periodic": [False]}

"""P6-R M4 EDA, CDFT and ETS-NOCV."""
from . import register
from .p6_m2 import P6M2


@register
class P6M4(P6M2):
    name = "p6.m4"
    phase, milestone = "P6", "M4"
    include_prefixes = ("eff_", "sbl_", "cdft_", "nocv_")
    exclude_prefixes = ()
    description = "EDA-FF/EDA-SBL, CDFT and ETS-NOCV"
    expected_coverage = {"format": ["wfn", "wfx", "fch", "fchk", "molden", "mwfn"], "periodic": [False]}

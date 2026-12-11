"""P6-R M5 periodic wavefunctions, grids and periodic analysis branches."""
from . import register
from .p6_m2 import P6M2


@register
class P6M5(P6M2):
    name = "p6.m5"
    phase, milestone = "P6", "M5"
    run_dir = "2026-12-07_P6R_M5"
    include_prefixes = None
    exclude_prefixes = ()
    description = "periodic wavefunctions, grids, charges, topology, basins, surfaces and IGM"
    expected_coverage = {"format": ["wfn", "wfx", "fch", "fchk", "molden", "mwfn", "cub"], "periodic": [True]}

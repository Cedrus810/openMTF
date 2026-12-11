"""P6-R M6 wavefunction writers, templates and new file formats."""
from . import register
from .p6_m2 import P6M2


@register
class P6M6(P6M2):
    name = "p6.m6"
    phase, milestone = "P6", "M6"
    run_dir = "2026-12-07_P6R_M6"
    include_prefixes = None
    exclude_prefixes = ()
    description = "wavefunction writers, fixed/interactive templates, new readers and SCF monitoring"
    expected_coverage = {"format": ["wfn", "wfx", "fch", "fchk", "molden", "mwfn", "47", "gms", "31", "3x", "out", "inp", "vti", "dx", "grd", "chgcar"], "periodic": [True, False]}

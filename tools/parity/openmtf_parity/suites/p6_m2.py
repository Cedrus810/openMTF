"""P6-R M2 wavefunction and orbital tools."""
from . import register
from .p6_m1 import P6M1


@register
class P6M2(P6M1):
    name = "p6.m2"
    phase, milestone = "P6", "M2"
    run_dir = "2026-12-05_P6R_M2"
    threads_per_process = None  # archived P6 runner inherited the host BLAS/OpenMP environment
    exclude_prefixes = ("l19_", "a25_", "ad_", "cd_", "eff_", "sbl_", "cdft_", "nocv_")
    description = "wavefunction writers, matrix tools, orbital tools, multipoles and related analyses"
    expected_coverage = {"format": ["wfn", "wfx", "fch", "fchk", "molden", "mwfn", "47"], "periodic": [False]}

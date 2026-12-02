"""openMTF: C++20 rewrite of Multiwfn 2026.11.29 (Tian Lu).

Cite: T. Lu, F. Chen, J. Comput. Chem. 33, 580-592 (2012); T. Lu, J. Chem. Phys. 161, 082503 (2024).

    import openmtf
    w = openmtf.load("x.fch")
    d = w.density([[0.0, 0.0, 0.0]], deriv=2)      # rho, rho_alpha, rho_beta, grad, hess
    v = w.orbitals([[0.0, 0.0, 0.0]], [1, 2])       # orbital indices are 1-based, as in Multiwfn
"""
from ._core import ParseError, Unsupported, Wavefunction, load

__all__ = ["load", "Wavefunction", "ParseError", "Unsupported"]

// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Translation of the Levenberg-Marquardt part of Multiwfn's minpack.f90 (MINPACK by More, Garbow, Hillstrom;
// FORTRAN90 version by John Burkardt): lmdif1, lmdif, lmpar, qrfac, qrsolv, fdjac2 and the simplified enorm
// (sqrt(sum(x**2)), not enorm2). Operation order follows the Fortran statement by statement.
// lmdif1 here has Multiwfn's extra argument maxcall (Tian Lu), passed to lmdif as maxfev in place of the
// standard 200*(n+1).
#pragma once
#include <functional>

namespace openmtf::detail {

// Fortran: subroutine lmdif1 ( fcn, m, n, x, fvec, tol, maxcall, info ). Returns info.
// fcn(m, n, x, fvec, iflag): evaluate the m functions at x into fvec; set iflag < 0 to stop.
int lmdif1(const std::function<void(int m, int n, const double* x, double* fvec, int& iflag)>& fcn, int m, int n,
           double* x, double* fvec, double tol, int maxcall);

}  // namespace openmtf::detail

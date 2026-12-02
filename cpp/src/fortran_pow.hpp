// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Fortran x**n for a real*8 x and a non-constant integer n, as the official Multiwfn binary computes it: ifort calls
// the runtime routine __powr8i4, which (disassembly of the binary, 2026-12-03) sets the x87 precision control to
// 64-bit mantissa, takes 1/x for n < 0, does square-and-multiply in 80-bit extended precision and rounds to double
// once at the end. Callers in the binary: orbderv, fj, getAfac, Fmch, eleesp1, EDRcal. (Constant small exponents,
// e.g. x**2 or x**12, are inlined by ifort as SSE multiplications instead.)
#pragma once

namespace openmtf::detail {

inline double powr8i4(double x, int n) {
  static_assert(sizeof(long double) > sizeof(double), "needs x87 80-bit long double");
  long double base = x;
  if (n < 0) {
    base = 1.0L / base;
    n = -n;
  }
  long double r = 1.0L;
  while (true) {
    if (n & 1) r *= base;
    n >>= 1;
    if (n == 0) break;
    base *= base;
  }
  return static_cast<double>(r);
}

}  // namespace openmtf::detail

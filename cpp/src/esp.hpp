// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// ESP of the electrons at arbitrary points (Multiwfn eleesp with iESPcode=2, i.e. LIBRETA eleesp2), computed on the
// GTF layer with libcint int1e_rinv. Reproduces LIBRETA's set-up (libreta.f90 formshell / ean.f90 calcean):
//  * GTFs with identical (center, type, exponent) are merged (coefficients summed);
//  * merged GTFs with the same (center, exponent, l) form one primitive Cartesian shell;
//  * P = C^T diag(occ) C over the merged GTFs (no EDF: LIBRETA ignores it);
//  * a shell pair is skipped when max|P_ab| over its components <= ZeroTol = 1.E-7 (a single-precision literal in
//    ean.f90, i.e. 1.0000000116860974e-07). This screening changes results at the ~1e-7 * integral level, so it is
//    kept to agree with the original's printed digits.
#pragma once
#include <vector>

#include "openmtf/wavefunction.hpp"

namespace openmtf::detail {

class ElectronEsp {
 public:
  explicit ElectronEsp(const Wavefunction& w);
  /// -sum_ab P_ab <a| 1/|r - C| |b>  (sign of the electron charge included, as eleesp)
  double operator()(const Vec3& C) const;

 private:
  struct Pair {
    int a, b;
    double factor;            // 2 for a != b
    std::vector<double> P;    // ncart(a) x ncart(b), libcint component order, column-major like libcint output
  };
  std::vector<int> atm_, bas_;
  std::vector<double> env_;
  std::vector<int> ncart_;
  std::vector<Pair> pairs_;
  int natm_ = 0, nbas_ = 0;
};

}  // namespace openmtf::detail

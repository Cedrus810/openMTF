// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Multiwfn's "old slow code" for the electronic ESP (function.f90 eleesp1 with fj, getAfac, Fmch), used by the
// original whenever LIBRETA has not been initialized: main function 1 (showptprop) and main function 100 -> 4
// (intfunc). Ported literally: all GTF pairs i <= j, no screening; Fmch converges to 1e-8 and uses the 8-digit
// constant 0.88622692D0, which limits the accuracy of the original (reproduced on purpose).
// Pair quantities that do not depend on the point (P, PA, PB, prefactor, sum_imo occ C C) are precomputed with
// the same expressions, so the values are unchanged; the summation order (i outer, j inner) is the original's
// sequential order (nthreads = 1 / nested OpenMP region).
#pragma once
#include <vector>

#include "openmtf/wavefunction.hpp"

namespace openmtf::detail {

double Fmch(int m, double x, double expnx);  // Boys function of the old code (Cook book p281)

class OldEsp {
 public:
  explicit OldEsp(const Wavefunction& w);
  double operator()(const Vec3& C) const;  // eleesp1 (sign of electrons included)
  /// genGTFattmat: <i| 1/|r - C| |j> between all GTFs
  void integrals(const Vec3& C, Eigen::MatrixXd& V) const;

 private:
  struct Pair {
    int i, j;
    int Ai[3], Bi[3];
    double ep, P[3], PA[3], PB[3], prefac, addesp;
  };
  static double pair_integral(const Pair& q, const Vec3& C);  // without the prefactor
  std::vector<Pair> pairs_;
  std::vector<int> row_end_;  // pairs_ index where row i ends (espprivate is accumulated per i)
};

}  // namespace openmtf::detail

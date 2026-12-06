// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// util.f90 invmat (KROUT, Crout inversion with partial pivoting), shared by ESP fitting and topology analysis.
#pragma once
#include <cmath>
#include <utility>
#include <vector>

#include <Eigen/Dense>

namespace openmtf::detail {

// util.f90 invmat -> KROUT(MO=0, N, M=0); on a zero pivot the partially processed matrix is returned, as invmat does
inline Eigen::MatrixXd invmat_krout(const Eigen::MatrixXd& in) {
  const int N = static_cast<int>(in.rows());
  Eigen::MatrixXd A0 = in;
  auto A = [&](int i, int j) -> double& { return A0(i - 1, j - 1); };
  if (N < 2) {
    if (A(1, 1) != 0.0) A(1, 1) = 1.0 / A(1, 1);
    return A0;
  }
  std::vector<int> INDX(static_cast<size_t>(N), 0);
  std::vector<double> TEMP(static_cast<size_t>(N) + 1, 0.0);
  const int NM1 = N - 1;
  int KM1 = 0;
  for (int K = 1; K <= NM1; ++K) {
    const int KP1 = K + 1;
    double P = std::abs(A(K, K));
    int L = K;
    for (int i = KP1; i <= N; ++i) {
      const double T = std::abs(A(i, K));
      if (P >= T) continue;
      P = T;
      L = i;
    }
    if (P == 0.0) return A0;
    P = A(L, K);
    INDX[static_cast<size_t>(K)] = L;
    if (K != L)
      for (int J = 1; J <= N; ++J) std::swap(A(K, J), A(L, J));
    if (K <= 1) {
      for (int J = KP1; J <= N; ++J) A(K, J) = A(K, J) / P;
    } else {
      for (int J = KP1; J <= N; ++J) {
        double dp = 0;
        for (int q = 1; q <= KM1; ++q) dp = dp + A(K, q) * A(q, J);
        A(K, J) = (A(K, J) - dp) / P;
      }
    }
    for (int i = KP1; i <= N; ++i) {
      double dp = 0;
      for (int q = 1; q <= K; ++q) dp = dp + A(i, q) * A(q, KP1);
      A(i, KP1) = A(i, KP1) - dp;
    }
    KM1 = K;
  }
  if (A(N, N) == 0.0) return A0;
  for (int J = 1; J <= NM1; ++J) {
    A(J, J) = 1.0 / A(J, J);
    for (int i = J + 1; i <= N; ++i) {
      double dp = 0;
      for (int q = J; q <= i - 1; ++q) dp = dp + A(i, q) * A(q, J);
      A(i, J) = -dp / A(i, i);
    }
  }
  A(N, N) = 1.0 / A(N, N);
  for (int NMK = 1; NMK <= NM1; ++NMK) {
    const int K = N - NMK, KP1 = K + 1;
    for (int J = KP1; J <= N; ++J) {
      TEMP[static_cast<size_t>(J)] = A(K, J);
      A(K, J) = 0.0;
    }
    for (int J = 1; J <= N; ++J) {
      double dp = 0;
      for (int q = KP1; q <= N; ++q) dp = dp + TEMP[static_cast<size_t>(q)] * A(q, J);
      A(K, J) = A(K, J) - dp;
    }
  }
  for (int NMJ = 1; NMJ <= NM1; ++NMJ) {
    const int J = N - NMJ, K = INDX[static_cast<size_t>(J)];
    if (J == K) continue;
    for (int i = 1; i <= N; ++i) std::swap(A(i, J), A(i, K));
  }
  return A0;
}

}  // namespace openmtf::detail

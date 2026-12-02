// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Small linear-algebra routines reproduced exactly from Multiwfn util.f90, where results depend on the algorithm
// (not only on the mathematical answer).
#pragma once
#include <cmath>

#include <Eigen/Dense>

namespace openmtf::detail {

/// Multiwfn util.f90 `diagmat`: cyclic Jacobi with the largest |off-diagonal| (upper triangle, first max wins) as
/// pivot, stopping when it is below `thres` in ABSOLUTE value. With tiny matrices (e.g. a density Hessian far from
/// the molecule, all elements < thres) no rotation is done and the "eigenvalues" are the diagonal elements.
/// mat is overwritten; eigval = diag(mat); S = accumulated rotations (columns = vectors). Not sorted.
inline void diagmat(Eigen::MatrixXd& mat, Eigen::MatrixXd& S, Eigen::VectorXd& eigval, int maxcyc = 200,
                    double thres = 1e-9) {
  const Eigen::Index n = mat.rows();
  S = Eigen::MatrixXd::Identity(n, n);
  for (int k = 1; k <= maxcyc + 1; ++k) {
    Eigen::Index i = 0, j = 1;
    for (Eigen::Index ii = 0; ii < n; ++ii)
      for (Eigen::Index jj = ii + 1; jj < n; ++jj)
        if (std::abs(mat(ii, jj)) > std::abs(mat(i, j))) {
          i = ii;
          j = jj;
        }
    if (std::abs(mat(i, j)) < thres) break;
    const double phi = std::atan(2 * mat(i, j) / (mat(i, i) - mat(j, j))) / 2.0;
    Eigen::MatrixXd R = Eigen::MatrixXd::Identity(n, n);
    R(i, i) = std::cos(phi);
    R(j, j) = R(i, i);
    R(i, j) = -std::sin(phi);
    R(j, i) = -R(i, j);
    const Eigen::MatrixXd T = R.transpose() * mat;
    mat = T * R;
    S = S * R;
  }
  eigval = mat.diagonal();
}

/// Multiwfn util.f90 `sortr8` (mode 1): ascending exchange sort.
inline void sort_ascending(Eigen::VectorXd& a) {
  for (Eigen::Index i = 0; i + 1 < a.size(); ++i)
    for (Eigen::Index j = i + 1; j < a.size(); ++j)
      if (a(i) > a(j)) std::swap(a(i), a(j));
}

}  // namespace openmtf::detail

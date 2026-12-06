// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Internal per-point building blocks shared by density.cpp and realspace.cpp (Multiwfn orbderv / EDFrho).
#pragma once
#include <vector>

#include <Eigen/Dense>

#include "openmtf/wavefunction.hpp"

namespace openmtf::detail {

/// Columns of the per-point GTF block G (nprims x kNcol[deriv]):
/// 0 val | 1 dx 2 dy 3 dz | 4 dxx 5 dyy 6 dzz 7 dxy 8 dxz 9 dyz
inline constexpr int kNcol[3] = {1, 4, 10};
inline constexpr int kNcol3 = 20;

/// GTF values (and derivatives up to `deriv` <= 2) at p; a GTF is skipped when -a r^2 <= expcutoff (unless
/// expcutoff > 0), as Multiwfn orbderv. Orbital values/derivatives are then  Phi = wfn.gtf.coef * G.
void gtf_block(const Wavefunction& w, const Vec3& p, int deriv, double expcutoff, Eigen::MatrixXd& G);

/// Third-order extension of gtf_block. Columns after the first ten are
/// 10 xxx, 11 yyy, 12 zzz, 13 xxy, 14 xxz, 15 yyz, 16 xyy, 17 xzz, 18 yzz, 19 xyz.
void gtf_block3(const Wavefunction& w, const Vec3& p, double expcutoff, Eigen::MatrixXd& G);

/// EDF core density at p (Multiwfn EDFrho, runtype 4): value, gradient, Hessian (xx yy zz xy xz yz).
struct EdfValue {
  double v = 0;
  double g[3] = {0, 0, 0};
  double h[6] = {0, 0, 0, 0, 0, 0};
};
EdfValue edf_at(const Wavefunction& w, const Vec3& p, int deriv);

struct EdfValue3 : EdfValue {
  double t[10] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0};  // xxx yyy zzz xxy xxz yyz xyy xzz yzz xyz
};
EdfValue3 edf_at3(const Wavefunction& w, const Vec3& p);

/// calchessmat_dens(1, ...): electron density (EDF included) and its gradient at p. Defined in realspace.cpp.
void rho_grad_at(const Wavefunction& w, const Vec3& p, double expcutoff, double& rho, double g[3]);
/// UFF repulsion and dispersion parts of the vdW potential of a probe atom (kcal/mol), vdwpotfunc / vdwpotential.
void vdw_potential_parts(const Wavefunction& w, const Vec3& p, int probe, double& repul, double& disp);

/// Orbital values Phi = C G (nmo x ncol) for kernels that weight every orbital by its occupation: only the rows of
/// orbitals with nonzero occupation are multiplied, the others are set to 0 (they only ever enter as 0 * value).
/// Built once per wavefunction (and evaluation batch); when every orbital is occupied it is the plain product.
struct OccupiedOrbitals {
  bool all = true;
  std::vector<int> rows;
  Eigen::MatrixXd coef;  // rows of w.gtf.coef with occ != 0
  explicit OccupiedOrbitals(const Wavefunction& w) {
    const int nmo = static_cast<int>(w.gtf.coef.rows());
    for (int i = 0; i < nmo; ++i)
      if (w.occ[static_cast<size_t>(i)] != 0.0) rows.push_back(i);
    all = static_cast<int>(rows.size()) == nmo;
    if (!all) {
      coef.resize(static_cast<Eigen::Index>(rows.size()), w.gtf.coef.cols());
      for (size_t r = 0; r < rows.size(); ++r) coef.row(static_cast<Eigen::Index>(r)) = w.gtf.coef.row(rows[r]);
    }
  }
  /// Phi (nmo x G.cols()); tmp is scratch space
  void eval(const Wavefunction& w, const Eigen::MatrixXd& G, Eigen::MatrixXd& Phi, Eigen::MatrixXd& tmp) const {
    if (all) {
      Phi.noalias() = w.gtf.coef * G;
      return;
    }
    // per element sequential over GTFs, as orbderv accumulates (a reduced GEMM may reorder the sums, which shows
    // where the value is pure cancellation noise, e.g. H2 function 7 on the symmetry plane)
    tmp.setZero(coef.rows(), G.cols());
    for (Eigen::Index c = 0; c < G.cols(); ++c)
      for (Eigen::Index j = 0; j < G.rows(); ++j) {
        const double g = G(j, c);
        if (g != 0.0) tmp.col(c) += coef.col(j) * g;
      }
    Phi.setZero(w.gtf.coef.rows(), G.cols());
    for (size_t r = 0; r < rows.size(); ++r) Phi.row(rows[r]) = tmp.row(static_cast<Eigen::Index>(r));
  }
};

}  // namespace openmtf::detail

// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Internal per-point building blocks shared by density.cpp and realspace.cpp (Multiwfn orbderv / EDFrho).
#pragma once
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

}  // namespace openmtf::detail

// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Point-batch evaluation of orbitals and electron density (P1). Mirrors Multiwfn orbderv / fdens / fspindens /
// calchessmat_dens, including the exponent screening `expcutoff` (a GTF is skipped when -a r^2 <= expcutoff).
#pragma once
#include <span>
#include <vector>

#include <Eigen/Dense>

#include "openmtf/wavefunction.hpp"

namespace openmtf {

struct EvalOptions {
  double expcutoff = -40.0;  ///< Multiwfn settings.ini default; set > 0 to disable screening
  int nthreads = 1;          ///< OpenMP threads over points; caller decides
};

/// Orbital values: result(p, k) = phi_{orbitals[k]}(points[p]). Orbital indices are 0-based.
/// If abs_scale is given it receives sum_j |c_kj g_j(p)| (same shape): the magnitude the value cancels from,
/// used to judge whether a near-zero orbital value is at rounding level.
Eigen::MatrixXd orbital_values(const Wavefunction& wfn, std::span<const Vec3> points,
                               std::span<const int> orbitals, const EvalOptions& opt = {},
                               Eigen::MatrixXd* abs_scale = nullptr);

struct DensityResult {
  Eigen::VectorXd rho, rho_alpha, rho_beta;  ///< size npts
  Eigen::MatrixXd grad;                      ///< npts x 3 (deriv >= 1)
  std::vector<Eigen::Matrix3d> hess;         ///< npts (deriv == 2)
};

/// Electron density and its derivatives (deriv = 0, 1 or 2). Wavefunction::edf (if any) is added to rho, grad and
/// hess but not to rho_alpha / rho_beta, as Multiwfn does (so rho != rho_alpha + rho_beta near ECP atoms).
DensityResult density(const Wavefunction& wfn, std::span<const Vec3> points, int deriv,
                      const EvalOptions& opt = {});

}  // namespace openmtf

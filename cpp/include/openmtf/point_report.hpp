// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// All properties printed by Multiwfn main function 1 (sub.f90 showptprop). Coordinates are Bohr.
#pragma once
#include <array>
#include <string>
#include <vector>

#include <Eigen/Dense>

#include "openmtf/realspace.hpp"

namespace openmtf {

struct PointReportOptions {
  FuncParams par{};       ///< settings used by the individual real-space functions
  int iprintfunc = 1;     ///< function whose gradient/Hessian block is printed (1..25,44)
  int orbital = 0;        ///< 1-based orbital selection; 0 keeps FuncParams::orbital
  int skip_nucleus = -1;  ///< 1-based atom omitted from the second total ESP; -1 = none
  bool alie_decompose = false;  ///< iALIEdecomp = 1
  bool atomic_charges = false;  ///< ifiletype = 4: label nuclear ESP as atomic-charge ESP
  bool show_esp = true;         ///< ishowptESP: =false skips the electronic and total ESP (nuclear ESP still printed)
};

struct AlieOrbital {
  int orbital = 0;
  double energy = 0, occupation = 0, contribution = 0;
  int spin = 0;  ///< Spin enum value: 0 AB, 1 A, 2 B
};

struct FunctionDerivatives {
  double value = 0;
  Eigen::Vector3d grad{Eigen::Vector3d::Zero()};
  Eigen::Matrix3d hess{Eigen::Matrix3d::Zero()};
};

/// Values and derivative blocks of Multiwfn's point report. Fields follow the labels in showptprop.
struct PointReport {
  bool has_wavefunction = true;
  bool periodic = false;  ///< cell present: ESP lines replaced by the original's note (wavefunction case)
  double rho = 0, rho_alpha = 0, rho_beta = 0, spin = 0;
  double kinetic_g = 0, kinetic_k = 0, potential_energy = 0, energy_density = 0, laplacian = 0;
  std::array<double, 3> kinetic_g_xyz{};
  double elf = 0, lol = 0, info_entropy = 0, iri = 0, rdg = 0, rdg_promol = 0;
  double sign_l2_rho = 0, sign_l2_rho_promol = 0, pair = 0, source = 0, orbital_value = 0;
  double alie = 0, vdw = 0, delta_g_promol = 0, delta_g_hirshfeld = 0, user_function = 1.0;
  std::vector<AlieOrbital> alie_orbitals;
  double esp_nuclear = 0, esp_electrons = 0, esp_total = 0, esp_total_skip = 0;
  bool has_esp_skip = false;

  FunctionDerivatives selected;
  Eigen::Vector3d hessian_eigenvalues{Eigen::Vector3d::Zero()};
  Eigen::Matrix3d hessian_eigenvectors{Eigen::Matrix3d::Zero()};
  double hessian_determinant = 0;
  double ellipticity = 0, eta = 0, stiffness = 0;
  Eigen::Matrix3d stress{Eigen::Matrix3d::Zero()};
  Eigen::Vector3d stress_eigenvalues{Eigen::Vector3d::Zero()};
  Eigen::Matrix3d stress_eigenvectors{Eigen::Matrix3d::Zero()};
  double stress_stiffness = 0, stress_polarizability = 0;
};

PointReport point_report(const Wavefunction& wfn, const Vec3& r, const PointReportOptions& opt = {});
/// gencalchessmat(2, ifunc, ...) (function.f90:2088): value, gradient and Hessian of real-space function f at r, with
/// the original analytic / semi-analytic / numerical (diff = 8D-4) routes.
FunctionDerivatives function_derivatives(const Wavefunction& wfn, Func f, const Vec3& r, const FuncParams& par = {});
std::string format_point_report(const PointReport& report, const PointReportOptions& opt = {});

/// Orbital decomposition corresponding to sub.f90 decompptprop. Indices in the result are 1-based.
struct OrbitalContribution {
  int orbital = 0;
  double occupation = 0;
  double value = 0;
};
struct PointDecomposition {
  double total = 0;
  std::vector<OrbitalContribution> contributions;  ///< descending |value|, at most 10 for automatic selection
};
PointDecomposition decompose_point(const Wavefunction& wfn, const Vec3& r, Func func,
                                   const std::vector<int>& orbitals, const FuncParams& par = {});

}  // namespace openmtf

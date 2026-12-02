// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// One-electron integrals over the basis-function layer (P1), computed with libcint (Q. Sun, J. Comput. Chem. 36,
// 1664 (2015)). Basis functions follow Multiwfn's convention: each Cartesian component is a contraction of
// normgau-normalized primitives; spherical functions are gensphcartab combinations of those components.
#pragma once
#include <array>
#include <vector>

#include <Eigen/Dense>

#include "openmtf/wavefunction.hpp"

namespace openmtf {

/// Overlap matrix S (nbasis x nbasis) in the basis's own function order.
Eigen::MatrixXd overlap(const BasisSet& basis, const std::vector<Atom>& atoms);

/// Electric dipole integrals <i| r_c - origin_c |j>, c = x, y, z (each nbasis x nbasis).
std::array<Eigen::MatrixXd, 3> dipole(const BasisSet& basis, const std::vector<Atom>& atoms, const Vec3& origin);

/// Orbital overlap  M = C S C^T  (nmo x nmo) for a wavefunction with a basis layer; ideally the identity on
/// orbitals that exist in the file (P1 test T4). Throws std::invalid_argument if the wavefunction has no basis.
Eigen::MatrixXd orbital_overlap(const Wavefunction& wfn);

}  // namespace openmtf

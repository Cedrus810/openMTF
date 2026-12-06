// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// One-electron integrals over the basis-function layer (P1), computed with libcint (Q. Sun, J. Comput. Chem. 36,
// 1664 (2015)). Basis functions follow Multiwfn's convention: each Cartesian component is a contraction of
// normgau-normalized primitives; spherical functions are gensphcartab combinations of those components.
#pragma once
#include <array>
#include <string>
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

/// 1000 -> 87 (calc_HF_energy, 2eint.f90:3777): HF energy expression from the present density (basis-function layer,
/// or deduplicated primitive GTFs for files without basis functions) with libcint integrals. Returns the screen lines.
std::string hf_energy_report(const Wavefunction& wfn, int nthreads = 1);
/// 1000 -> 88 (showGTF_ERI, integral.f90:1289): (ij|kl) over four GTFs (1-based) as Multiwfn's unnormalized GTFs.
std::string gtf_eri_report(const Wavefunction& wfn, const std::vector<std::array<int, 4>>& quartets);
/// 1000 -> 89 (showorb_ERI, integral.f90:1230): (ij|kl) over four orbitals (1-based), through the GTFs. The original
/// accumulates into a shared variable inside its OpenMP loop (data race); here a proper reduction.
std::string orbital_eri_report(const Wavefunction& wfn, const std::vector<std::array<int, 4>>& quartets, int nthreads = 1);

}  // namespace openmtf

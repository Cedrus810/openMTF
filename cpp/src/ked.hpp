// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161,
// 082503 (2024).
//
// KEDall (function.f90:7082): kinetic energy densities 1..24 (iKEDsel) at one point; index 0 is unused.
#pragma once
#include <Eigen/Dense>
#include <array>

#include "openmtf/wavefunction.hpp"

namespace openmtf::detail {
/// Phi: orbital values and derivatives at p (nmo x 4, or nmo x 10 when `second`). Entries 1 (Hamiltonian) and 24 (GEA4)
/// need `second`, as does lapl_divisor (Multiwfn uservar): if nonzero, laplacian(rho)/lapl_divisor is added to all.
std::array<double, 25> kinetic_energy_densities(const Wavefunction& w, const Vec3& p, const Eigen::MatrixXd& Phi,
                                                double nelec, bool second, double lapl_divisor);
}  // namespace openmtf::detail

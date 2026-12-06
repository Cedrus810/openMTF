// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// sub.f90 delvirorb (idelvirorb = 1): virtual orbitals above LUMO+9 are discarded (only when basis-function
// coefficients exist, i.e. not for .wfn/.wfx, and not for post-HF wavefunctions).
#pragma once
#include <vector>

#include "openmtf/wavefunction.hpp"

namespace openmtf::detail {
/// 0-based indices of the orbitals delvirorb keeps, in their new order (U: alpha then beta); empty = nothing deleted.
std::vector<int> delvirorb_kept(const Wavefunction& w);
/// The wavefunction after delvirorb.
Wavefunction delvirorb(const Wavefunction& w, bool* deleted = nullptr);
}  // namespace openmtf::detail

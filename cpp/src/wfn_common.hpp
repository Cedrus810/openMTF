// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#pragma once
#include <vector>

#include "openmtf/wavefunction.hpp"

namespace openmtf::detail {

/// Determine Wavefunction::kind and ::spin from occupations, exactly as Multiwfn readwfn does
/// (energy/index discontinuity marks the first beta orbital; $MOSPIN values, if given, are used as-is
/// for the unrestricted branches; orbitals are regrouped alpha-then-beta for kind 4 with $MOSPIN).
/// `orbidx` are the orbital numbers from the file; `mospin` empty if no $MOSPIN field.
void infer_orbital_types(Wavefunction& w, const std::vector<long>& orbidx, const std::vector<int>& mospin);

}  // namespace openmtf::detail

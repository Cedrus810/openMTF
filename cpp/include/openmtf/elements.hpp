// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#pragma once
#include <string>
#include <string_view>

namespace openmtf {

/// Bohr -> Angstrom, 2018 CODATA (same constant as Multiwfn define.f90 `b2a`).
inline constexpr double kBohrToAngstrom = 0.529177210903;

/// Number of elements known (index 0 = Bq ghost atom), same as Multiwfn `nelesupp`.
inline constexpr int kNumElements = 150;

/// Element symbol for atomic number z (0 -> "Bq"; z > 120 -> "??"). Mirrors Multiwfn `ind2name`.
std::string_view element_symbol(int z);

/// Atomic number from a name, Multiwfn `elename2idx` semantics: only the first two characters count,
/// first upper-cased, second lower-cased; no match (or "Bq") gives 0.
int element_index(std::string_view name);

}  // namespace openmtf

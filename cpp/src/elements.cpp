// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#include "openmtf/elements.hpp"

#include <array>
#include <cctype>

namespace openmtf {
namespace {
// Multiwfn define.f90 ind2name(0:150); entries 121..150 are "??".
constexpr std::array<std::string_view, 121> kSymbols = {
    "Bq", "H",  "He", "Li", "Be", "B",  "C",  "N",  "O",  "F",  "Ne", "Na", "Mg", "Al", "Si", "P",
    "S",  "Cl", "Ar", "K",  "Ca", "Sc", "Ti", "V",  "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga",
    "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y",  "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag",
    "Cd", "In", "Sn", "Sb", "Te", "I",  "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu",
    "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W",  "Re", "Os", "Ir", "Pt", "Au",
    "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U",  "Np", "Pu", "Am",
    "Cm", "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds", "Rg",
    "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og", "Un", "Ux"};

// Fortran character*2 view: symbol padded to 2 chars with a blank.
std::array<char, 2> pad2(std::string_view s) {
  return {s.size() > 0 ? s[0] : ' ', s.size() > 1 ? s[1] : ' '};
}
}  // namespace

std::string_view element_symbol(int z) {
  if (z >= 0 && z < static_cast<int>(kSymbols.size())) return kSymbols[static_cast<size_t>(z)];
  return "??";
}

int element_index(std::string_view name) {
  auto n = pad2(name);
  n[0] = static_cast<char>(std::toupper(static_cast<unsigned char>(n[0])));
  n[1] = static_cast<char>(std::tolower(static_cast<unsigned char>(n[1])));
  for (int z = 1; z <= kNumElements; ++z) {  // loop starts at 1 as in Multiwfn: "Bq" -> 0 via no match
    if (pad2(element_symbol(z)) == n) return z;
  }
  return 0;
}

}  // namespace openmtf

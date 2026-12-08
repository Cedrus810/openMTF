// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#pragma once
#include <algorithm>
#include <string>
#include <vector>

#include "openmtf/gtf.hpp"
#include "openmtf/wavefunction.hpp"

namespace openmtf::detail {

/// GTFtype2name (define.f90:232), character(len=5) with trailing blanks
inline std::string type_name(int t) {
  static const char* sph[33] = {"",      "D-2  ", "D+2  ", "D-1  ", "D+1  ", "D 0  ", "F-3  ", "F+3  ", "F-2  ", "F+2  ", "F-1  ",
                                "F+1  ", "F 0  ", "G-4  ", "G+4  ", "G-3  ", "G+3  ", "G-2  ", "G+2  ", "G-1  ", "G+1  ", "G 0  ",
                                "H-5  ", "H+5  ", "H-4  ", "H+4  ", "H-3  ", "H+3  ", "H-2  ", "H+2  ", "H-1  ", "H+1  ", "H 0  "};
  if (t < 0 && t >= -32) return sph[-t];
  if (t == 0) return "     ";
  std::string n(gtf_name(t));
  return n + std::string(5 - std::min<size_t>(5, n.size()), ' ');
}

/// Multiwfn bastype of each basis function: Cartesian GTF type, or -1..-32 for pure functions (s2f of negative
/// shell types: D 0,D+1,D-1,D+2,D-2 = -5..-1, F = -12..-6, G = -21..-13, H = -32..-22)
inline std::vector<int> bastypes(const BasisSet& B) {
  static const int first[6] = {0, 0, -5, -12, -21, -32};
  std::vector<int> t;
  for (const auto& s : B.shells) {
    if (s.pure && s.l >= 2)
      for (int k = 0; k < 2 * s.l + 1; ++k) t.push_back(first[s.l] + k);
    else
      for (int c : s.cart_types) t.push_back(c);
  }
  return t;
}

/// shtype2name (define.f90:258) of a shell: pure l>=2 shells have negative types
inline char shell_type_name(const Shell& s) {
  static const char nm[11] = {'H', 'G', 'F', 'D', 'L', 'S', 'P', 'D', 'F', 'G', 'H'};
  const int t = s.pure && s.l >= 2 ? -s.l : s.l;
  return nm[t + 5];
}

}  // namespace openmtf::detail

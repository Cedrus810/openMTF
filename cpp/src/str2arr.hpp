// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#pragma once
#include <sstream>
#include <string>
#include <vector>

namespace openmtf::detail {

/// util.f90 str2arr: "2,4,13-16,20" -> 2,4,13,14,15,16,20. Each comma-separated part is read list-directed as one
/// word (the first blank-delimited token); a '-' in it makes a range low-high.
inline std::vector<int> str2arr(const std::string& s) {
  std::vector<int> v;
  std::stringstream ss(s);
  for (std::string part; std::getline(ss, part, ',');) {
    std::stringstream ps(part);
    std::string tok;
    if (!(ps >> tok)) continue;
    const auto h = tok.find('-');
    if (h == std::string::npos) {
      v.push_back(std::stoi(tok));
    } else {
      const int a = std::stoi(tok.substr(0, h)), b = std::stoi(tok.substr(h + 1));
      for (int k = a; k <= b; ++k) v.push_back(k);
    }
  }
  return v;
}

}  // namespace openmtf::detail

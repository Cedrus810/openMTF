// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
// getHOMOidx (sub.f90:4686), shared by 22 (CDFT) and 300 -> 9 (Fermi level).
#pragma once
#include <algorithm>
#include <cmath>
#include <string>
#include <utility>

#include "openmtf/wavefunction.hpp"

namespace openmtf::detail {

/// getHOMOidx (sub.f90): 1-based HOMO indices of alpha (or closed) and beta orbitals; 0 if undetermined
inline std::pair<int, int> homo_index(const Wavefunction& w, std::string* o) {
  const int nmo = w.nmo(), wt = static_cast<int>(w.kind);
  auto occ = [&](int i) { return static_cast<int>(std::lround(w.occ[static_cast<size_t>(i - 1)])); };
  int ia = 0, ib = 0;
  if (wt == 0) {
    for (ia = nmo; ia >= 1; --ia)
      if (occ(ia) == 2) break;
    ib = ia;
  } else if (wt == 1) {
    if (std::any_of(w.energy.begin(), w.energy.end(), [](double e) { return e != 0; })) {
      double ea = -1e20, eb = -1e20;
      for (int i = 1; i <= nmo; ++i) {
        if (occ(i) == 0) continue;
        const double e = w.energy[static_cast<size_t>(i - 1)];
        if (w.spin[static_cast<size_t>(i - 1)] == Spin::Alpha) {
          if (e >= ea) ia = i, ea = e;
        } else if (w.spin[static_cast<size_t>(i - 1)] == Spin::Beta) {
          if (e >= eb) ib = i, eb = e;
        }
      }
    } else {
      int it = nmo;
      for (; it >= 1; --it)
        if (w.spin[static_cast<size_t>(it - 1)] == Spin::Alpha) break;
      for (ia = it; ia >= 1; --ia)
        if (occ(ia) == 1) break;
      if (it == nmo) {
        ib = 0;
      } else {
        for (ib = nmo; ib >= it + 1; --ib)
          if (occ(ib) == 1) break;
      }
    }
  } else if (wt == 2) {
    for (ia = nmo; ia >= 1; --ia)
      if (occ(ia) == 1) break;
    for (ib = nmo; ib >= 1; --ib)
      if (occ(ib) == 2) break;
  } else if (o) {
    *o += "\n Note: Unable to determine HOMO index because this is not a single-determinant wavefunction. Perhaps the current wavefunction file "
          "records natural orbitals, or smearing is enabled when generating this file\n";
  }
  return {ia, ib};
}


}  // namespace openmtf::detail

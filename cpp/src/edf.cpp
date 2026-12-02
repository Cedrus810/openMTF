// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// EDF from the built-in library: Multiwfn fileIO.f90 `readEDFlib` (line 4067).
#include <cmath>
#include <string>

#include "openmtf/io.hpp"
#include "openmtf/tables.hpp"

namespace openmtf {

void attach_edf_library(Wavefunction& w) {
  w.edf.clear();
  w.edf_core_electrons.assign(w.atoms.size(), 0);
  for (size_t i = 0; i < w.atoms.size(); ++i) {
    const Atom& a = w.atoms[i];
    const int ncore = a.Z - static_cast<int>(std::lround(a.nuclear_charge));  // a%index - nint(a%charge)
    if (ncore == 0) continue;                                                  // full electron
    if (a.Z == 0 || a.nuclear_charge == 0) continue;                           // Bq
    const EdfFunctions* f = edf_lookup(a.Z, ncore);
    if (!f) {
      w.warnings.push_back("unable to find EDF information for atom " + std::to_string(i + 1) + " (" + a.symbol +
                           ", " + std::to_string(ncore) + " core electrons); no EDF added for it (as Multiwfn)");
      continue;
    }
    w.edf_core_electrons[i] = ncore;
    for (size_t k = 0; k < f->exps.size(); ++k) w.edf.push_back({static_cast<int>(i), f->exps[k], f->coefs[k]});
  }
  w.edf_source = "library";
}

}  // namespace openmtf

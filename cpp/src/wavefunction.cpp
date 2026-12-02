// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#include "openmtf/wavefunction.hpp"

#include <cmath>

namespace openmtf {

const char* to_string(WfnKind k) {
  switch (k) {
    case WfnKind::RestrictedSD: return "restricted closed-shell single-determinant wavefunction";
    case WfnKind::UnrestrictedSD: return "unrestricted single-determinant wavefunction";
    case WfnKind::RestrictedOpenShell: return "restricted open-shell wavefunction";
    case WfnKind::RestrictedMC: return "restricted multiconfiguration wavefunction";
    case WfnKind::UnrestrictedMC: return "unrestricted multiconfiguration wavefunction";
  }
  return "?";
}

bool Wavefunction::needs_edf() const {
  // Multiwfn: any(a%index /= nint(a%charge))
  for (const auto& a : atoms)
    if (a.Z != static_cast<int>(std::lround(a.nuclear_charge))) return true;
  return false;
}

double Wavefunction::n_alpha() const {
  if (declared_electrons) return (*declared_electrons)[0];
  double n = 0;
  for (size_t i = 0; i < occ.size(); ++i) {
    if (spin[i] == Spin::AlphaBeta) n += occ[i] / 2.0;
    else if (spin[i] == Spin::Alpha) n += occ[i];
  }
  return n;
}

double Wavefunction::n_beta() const {
  if (declared_electrons) return (*declared_electrons)[1];
  double n = 0;
  for (size_t i = 0; i < occ.size(); ++i) {
    if (spin[i] == Spin::AlphaBeta) n += occ[i] / 2.0;
    else if (spin[i] == Spin::Beta) n += occ[i];
  }
  return n;
}

}  // namespace openmtf

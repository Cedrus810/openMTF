// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#include "openmtf/io.hpp"

#include <algorithm>
#include <cctype>
#include <string>

#include "openmtf/errors.hpp"

namespace openmtf {

namespace {
bool ends_with_ci(const std::string& s, const std::string& suf) {
  if (s.size() < suf.size()) return false;
  return std::equal(suf.rbegin(), suf.rend(), s.rbegin(), [](char a, char b) {
    return std::tolower(static_cast<unsigned char>(a)) == std::tolower(static_cast<unsigned char>(b));
  });
}
}  // namespace

namespace {
Wavefunction dispatch(const std::string& path, const ReadOptions& o) {
  if (ends_with_ci(path, ".wfn")) return read_wfn(path);
  if (ends_with_ci(path, ".wfx")) return read_wfx(path, o.read_edf);
  if (ends_with_ci(path, ".fch") || ends_with_ci(path, ".fchk")) return read_fch(path);
  if (ends_with_ci(path, ".molden") || ends_with_ci(path, ".molden.input")) return read_molden(path);
  if (ends_with_ci(path, ".mwfn")) return read_mwfn(path);
  throw Unsupported(path + ": unknown wavefunction file extension");
}
}  // namespace

Wavefunction read_wavefunction(const std::string& path, const ReadOptions& o) {
  if (o.supply_edf != 0 && o.supply_edf != 2)
    throw Unsupported("supply_edf = " + std::to_string(o.supply_edf) + " is not supported (use 0 or 2)");
  Wavefunction w = dispatch(path, o);
  if (o.supply_edf == 0) return w;
  bool library_tried = false;
  // readwfn (fileIO.f90:3745): any(a%index /= nint(a%charge)) -> readEDFlib
  if (w.format == "wfn" && w.needs_edf()) {
    attach_edf_library(w);
    library_tried = true;
  }
  // readinfile (fileIO.f90:185): a non-Bq atom with a%index /= a%charge (real comparison) and nEDFprims == 0
  bool ecp = false;
  for (const auto& a : w.atoms)
    if (a.nuclear_charge != 0 && static_cast<double>(a.Z) != a.nuclear_charge) ecp = true;
  if (ecp && w.edf.empty() && !library_tried) attach_edf_library(w);
  return w;
}

}  // namespace openmtf

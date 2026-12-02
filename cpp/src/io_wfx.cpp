// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// AIM eXtended .wfx reader. Mirrors Multiwfn fileIO.f90 `readwfx`: every section is found with loclabel
// (search from the file start unless noted), the tag line is skipped and the values are read list-directed
// (possibly spanning several lines). The EDF section is loaded when read_edf (Multiwfn readEDF=1, fileIO.f90:3857).
#include <cmath>
#include <string>

#include "fortran_io.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/errors.hpp"
#include "openmtf/gtf.hpp"
#include "openmtf/io.hpp"

namespace openmtf {
using detail::LineReader;

namespace {

void seek(LineReader& r, const char* tag, bool from_start = true) {
  if (!r.locate(tag, from_start)) r.fail(std::string("section ") + tag + " not found");
  r.next(tag);  // the tag line itself
}

std::vector<double> list_reals(LineReader& r, const char* tag, size_t n) {
  seek(r, tag);
  return detail::read_list_reals(r, n, tag);
}

long list_int(LineReader& r, const char* tag) {
  auto v = list_reals(r, tag, 1);
  return std::lround(v[0]);
}

std::vector<std::string> list_tokens(LineReader& r, const char* tag, size_t n) {
  seek(r, tag);
  std::vector<std::string> out;
  while (out.size() < n)
    for (auto t : detail::tokens(r.next(tag))) {
      if (out.size() == n) break;
      out.emplace_back(t);
    }
  return out;
}

std::string trim(std::string s) {
  size_t a = s.find_first_not_of(" \t");
  size_t b = s.find_last_not_of(" \t");
  return a == std::string::npos ? std::string() : s.substr(a, b - a + 1);
}

}  // namespace

Wavefunction read_wfx(const std::string& path, bool read_edf) {
  LineReader r(path);
  Wavefunction w;
  w.source_path = path;
  w.format = "wfx";

  const long ncenter = list_int(r, "<Number of Nuclei>");
  const long nprims = list_int(r, "<Number of Primitives>");
  const long nmo = list_int(r, "<Number of Occupied Molecular Orbitals>");
  if (ncenter <= 0 || nprims < 0 || nmo < 0) r.fail("invalid counts");

  auto names = list_tokens(r, "<Nuclear Names>", static_cast<size_t>(ncenter));
  auto Z = list_reals(r, "<Atomic Numbers>", static_cast<size_t>(ncenter));
  auto q = list_reals(r, "<Nuclear Charges>", static_cast<size_t>(ncenter));
  seek(r, "<Nuclear Cartesian Coordinates>");
  w.atoms.resize(static_cast<size_t>(ncenter));
  for (size_t i = 0; i < w.atoms.size(); ++i) {
    auto xyz = detail::read_list_reals(r, 3, "coordinates");  // one record per atom (extra tokens ignored)
    auto& a = w.atoms[i];
    a.Z = static_cast<int>(std::lround(Z[i]));
    a.nuclear_charge = q[i];
    a.xyz_bohr = {xyz[0], xyz[1], xyz[2]};
    a.symbol = std::string(element_symbol(a.Z));
    (void)names;  // Multiwfn keeps the name only for printing; the element comes from <Atomic Numbers>
  }
  const double nelec = list_reals(r, "<Number of Electrons>", 1)[0];
  const double na = list_reals(r, "<Number of Alpha Electrons>", 1)[0];
  const double nb = list_reals(r, "<Number of Beta Electrons>", 1)[0];
  w.declared_electrons = std::array<double, 2>{na, nb};

  auto cen = list_reals(r, "<Primitive Centers>", static_cast<size_t>(nprims));
  auto typ = list_reals(r, "<Primitive Types>", static_cast<size_t>(nprims));
  auto ex = list_reals(r, "<Primitive Exponents>", static_cast<size_t>(nprims));
  w.gtf.prims.resize(static_cast<size_t>(nprims));
  std::vector<size_t> too_high;
  for (size_t j = 0; j < w.gtf.prims.size(); ++j) {
    long c = std::lround(cen[j]);
    if (c < 1 || c > ncenter) r.fail("primitive center out of range");
    int t = gtf_type_from_wfn_g(static_cast<int>(std::lround(typ[j])));
    if (t > kMaxGtfType) {  // Multiwfn: warn, treat as S and discard its contribution
      too_high.push_back(j);
      t = 1;
    }
    if (t < 1) r.fail("invalid primitive type");
    w.gtf.prims[j] = {static_cast<int>(c) - 1, t, ex[j]};
  }

  // EDF section (all s-type); Multiwfn stops with an error if any type index is > 1
  if (read_edf && r.locate("<Number of EDF Primitives>", true)) {
    const long nedf = list_int(r, "<Number of EDF Primitives>");
    if (nedf < 0) r.fail("invalid number of EDF primitives");
    auto ecen = list_reals(r, "<EDF Primitive Centers>", static_cast<size_t>(nedf));
    auto etyp = list_reals(r, "<EDF Primitive Types>", static_cast<size_t>(nedf));
    for (double t : etyp)
      if (std::lround(t) > 1) r.fail("all GTFs of electron density function must be S type");
    auto eexp = list_reals(r, "<EDF Primitive Exponents>", static_cast<size_t>(nedf));
    auto ecoe = list_reals(r, "<EDF Primitive Coefficients>", static_cast<size_t>(nedf));
    (void)list_reals(r, "<Number of Core Electrons>", 1);  // Multiwfn nEDFelec, only printed
    w.edf.resize(static_cast<size_t>(nedf));
    for (size_t k = 0; k < w.edf.size(); ++k) {
      long c = std::lround(ecen[k]);
      if (c < 1 || c > ncenter) r.fail("EDF primitive center out of range");
      w.edf[k] = {static_cast<int>(c) - 1, eexp[k], ecoe[k]};
    }
    w.edf_core_electrons.resize(w.atoms.size());
    for (size_t i = 0; i < w.atoms.size(); ++i)  // nEDFelecatm = a%index - a%charge (integer assignment truncates)
      w.edf_core_electrons[i] = static_cast<int>(static_cast<double>(w.atoms[i].Z) - w.atoms[i].nuclear_charge);
    w.edf_source = "wfx";
  }

  w.occ = list_reals(r, "<Molecular Orbital Occupation Numbers>", static_cast<size_t>(nmo));
  w.energy = list_reals(r, "<Molecular Orbital Energies>", static_cast<size_t>(nmo));
  seek(r, "<Molecular Orbital Spin Types>");
  w.spin.assign(static_cast<size_t>(nmo), Spin::AlphaBeta);
  for (auto& s : w.spin) {
    std::string f = trim(std::string(detail::field(r.next("spin type"), 0, 20)));  // read "(a20)", adjustl
    if (f == "Alpha and Beta") s = Spin::AlphaBeta;
    else if (f == "Alpha") s = Spin::Alpha;
    else if (f == "Beta") s = Spin::Beta;
  }
  seek(r, "<Molecular Orbital Primitive Coefficients>");
  w.gtf.coef.resize(nmo, nprims);
  for (long i = 0; i < nmo; ++i) {
    r.next("<MO Number>");
    r.next("MO number");
    r.next("</MO Number>");
    auto c = detail::read_list_reals(r, static_cast<size_t>(nprims), "MO coefficients");
    for (long j = 0; j < nprims; ++j) w.gtf.coef(i, j) = c[static_cast<size_t>(j)];
  }
  for (size_t j : too_high) w.gtf.coef.col(static_cast<Eigen::Index>(j)).setZero();
  if (!too_high.empty())
    w.warnings.push_back("angular momentum of " + std::to_string(too_high.size()) +
                         " GTF(s) exceeds h; their contributions were discarded (as Multiwfn does)");

  if (r.locate("<Energy = T + Vne + Vee + Vnn>", false)) {
    r.next();
    w.total_energy = detail::read_list_reals(r, 1, "energy")[0];
  } else {
    r.fail("section <Energy = T + Vne + Vee + Vnn> not found");
  }
  if (r.locate("<Virial Ratio (-V/T)>", false)) {
    r.next();
    w.virial_ratio = detail::read_list_reals(r, 1, "virial ratio")[0];
  } else {
    r.fail("section <Virial Ratio (-V/T)> not found");
  }

  // wfntype, Multiwfn readwfx rule
  bool all_int = true;
  for (double o : w.occ) all_int = all_int && (o == std::nearbyint(o));
  if (all_int) {
    w.kind = WfnKind::RestrictedOpenShell;
    if (nmo == std::lround(nelec)) w.kind = WfnKind::UnrestrictedSD;
    if (nmo == std::lround(nelec) / 2) w.kind = WfnKind::RestrictedSD;  // Fortran integer division
  } else {
    w.kind = (na == nb) ? WfnKind::RestrictedMC : WfnKind::UnrestrictedMC;
  }
  return w;
}

}  // namespace openmtf

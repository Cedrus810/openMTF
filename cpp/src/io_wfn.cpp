// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// AIMPAC .wfn reader. Mirrors Multiwfn fileIO.f90 `readwfn` record by record:
//   title | "GAUSSIAN nmo MOL ORBITALS nprims PRIMITIVES ncenter NUCLEI" (list-directed)
//   ncenter x "(a24,3f12.8,10x,f5.1)" | CENTRE "(20x,20i3)" | TYPE "(20x,20i3)" | EXPONENTS "(10x,5E14.7)"
//   [optional EDF CENTRE/TYPE/EXPONENTS block, skipped] | nmo x (MO header, "(5E16.8)" coefficients)
//   one skipped record ("END DATA") | energy/virial line | optional $MOSPIN | optional [Cell]
#include <cmath>
#include <string>

#include "fortran_io.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/errors.hpp"
#include "openmtf/gtf.hpp"
#include "openmtf/io.hpp"
#include "pbc.hpp"
#include "wfn_common.hpp"

namespace openmtf {
using detail::LineReader;

namespace {
double first_real_after(LineReader& r, const std::string& line, size_t pos, const char* what) {
  auto t = detail::tokens(std::string_view(line).substr(pos));
  double x;
  if (t.empty() || !detail::parse_fortran_real(t[0], x)) r.fail(std::string("cannot read ") + what);
  return x;
}
}  // namespace

Wavefunction read_wfn(const std::string& path) {
  LineReader r(path);
  Wavefunction w;
  w.source_path = path;
  w.format = "wfn";
  w.title = r.next("title");

  // read(10,*) c80tmp,nmo,c80tmp,c80tmp,nprims,c80tmp,ncenter
  const std::string& hdr = r.next("header");
  auto t = detail::tokens(hdr);
  long nmo = 0, nprims = 0, ncenter = 0;
  if (t.size() < 7 || !detail::parse_fortran_int(t[1], nmo) || !detail::parse_fortran_int(t[4], nprims) ||
      !detail::parse_fortran_int(t[6], ncenter))
    r.fail("cannot read 'nmo ... nprims ... ncenter' header");
  if (t[5].find("SLATER") != std::string_view::npos) throw Unsupported(path + ": Slater-type .wfn is not supported");
  if (nmo < 0 || nprims < 0 || ncenter <= 0) r.fail("invalid counts in header");

  // atoms: (a24,3f12.8,10x,f5.1)
  w.atoms.resize(static_cast<size_t>(ncenter));
  for (auto& a : w.atoms) {
    const std::string& line = r.next("atom");
    auto nt = detail::tokens(detail::field(line, 0, 24));
    std::string name = nt.empty() ? std::string() : std::string(nt[0].substr(0, 2));  // character*2
    double v[4];
    const size_t start[4] = {24, 36, 48, 70};
    const size_t width[4] = {12, 12, 12, 5};
    for (int k = 0; k < 4; ++k)
      if (!detail::parse_fortran_real(detail::field(line, start[k], width[k]), v[k])) r.fail("bad atom record");
    a.xyz_bohr = {v[0], v[1], v[2]};
    a.nuclear_charge = v[3];
    a.Z = element_index(name);
    a.symbol = std::string(element_symbol(a.Z));  // unknown names become Bq (Multiwfn: ind2name(0))
  }

  auto centers = detail::read_fixed_ints(r, 20, 3, 20, static_cast<size_t>(nprims), "CENTRE");
  auto types = detail::read_fixed_ints(r, 20, 3, 20, static_cast<size_t>(nprims), "TYPE");
  auto exps = detail::read_fixed_reals(r, 10, 14, 5, static_cast<size_t>(nprims), "EXPONENTS");
  w.gtf.prims.resize(static_cast<size_t>(nprims));
  for (size_t j = 0; j < w.gtf.prims.size(); ++j) {
    if (centers[j] < 1 || centers[j] > ncenter) r.fail("GTF center out of range");
    int ty = gtf_type_from_wfn_g(static_cast<int>(types[j]));
    if (ty < 1 || ty > kMaxGtfType) throw Unsupported(path + ": GTF type " + std::to_string(types[j]) + " not supported");
    w.gtf.prims[j] = {static_cast<int>(centers[j]) - 1, ty, exps[j]};
  }

  // Optional EDF block written by Gaussian >= 09 B.01: skipped exactly like Multiwfn (loclabel "MO" from here)
  {
    const std::string& peek = r.next("orbital header");
    if (peek.rfind("CENTRE", 0) == 0) {
      if (!r.locate("MO", /*from_start=*/false)) r.fail("cannot find first MO record after EDF block");
    } else {
      r.back();  // Fortran backspace: the header is read again below
    }
  }

  w.gtf.coef.resize(nmo, nprims);
  w.occ.resize(static_cast<size_t>(nmo));
  w.energy.resize(static_cast<size_t>(nmo));
  std::vector<long> orbidx(static_cast<size_t>(nmo));
  for (long i = 0; i < nmo; ++i) {
    const std::string& h = r.next("MO header");
    auto pmo = h.find("MO");
    auto peq1 = h.find('=');
    auto peq2 = h.rfind('=');
    if (pmo == std::string::npos || peq1 == std::string::npos) r.fail("bad MO header");
    {
      auto it = detail::tokens(std::string_view(h).substr(pmo + 2));
      if (it.empty() || !detail::parse_fortran_int(it[0], orbidx[static_cast<size_t>(i)])) r.fail("bad MO index");
    }
    w.occ[static_cast<size_t>(i)] = first_real_after(r, h, peq1 + 1, "occupation");
    w.energy[static_cast<size_t>(i)] = first_real_after(r, h, peq2 + 1, "orbital energy");
    auto c = detail::read_fixed_reals(r, 0, 16, 5, static_cast<size_t>(nprims), "MO coefficients");
    for (long j = 0; j < nprims; ++j) w.gtf.coef(i, j) = c[static_cast<size_t>(j)];
  }

  r.next("END DATA");
  {
    // energy after the first '=', virial after the last '=' within the first 80 columns
    std::string last = r.eof() ? std::string() : r.next("energy line");
    if (last.size() > 80) last.resize(80);
    auto p1 = last.find('=');
    auto p2 = last.rfind('=');
    w.total_energy = 0.0;
    w.virial_ratio = 2.0;
    if (p1 != std::string::npos) w.total_energy = first_real_after(r, last, p1 + 1, "total energy");
    if (p2 != std::string::npos) w.virial_ratio = first_real_after(r, last, p2 + 1, "virial ratio");
  }

  std::vector<int> mospin;
  if (r.locate("$MOSPIN", true)) {
    r.next("$MOSPIN");
    auto v = detail::read_list_reals(r, static_cast<size_t>(nmo), "$MOSPIN");
    for (double x : v) mospin.push_back(static_cast<int>(x) == 3 ? 0 : static_cast<int>(x));
  }
  if (r.locate("[Cell]", true) || r.locate("[cell]", true) || r.locate("[CELL]", true)) {  // 1/2/3-dimensional cell
    r.next();
    std::vector<std::string> cl;
    for (int k = 0; k < 3 && !r.eof(); ++k) cl.push_back(r.next());
    w.cell = detail::read_cell_section(cl, false, false);
    init_pbc_cell(w.cell);
  }

  detail::infer_orbital_types(w, orbidx, mospin);
  return w;
}

}  // namespace openmtf

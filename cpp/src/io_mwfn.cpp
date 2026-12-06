// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Multiwfn native .mwfn reader. Mirrors Multiwfn fileIO.f90 `readmwfn`: "Key= value" entries found with loclabel,
// list-directed arrays, coordinates in Angstrom, basis-function order as .fch (gensphcartab prog 1),
// wfntype / orbital spin / electron counts taken from the file. Multi-frame files (@Nframe; Multiwfn asks which
// frame interactively) are not supported in P1. Periodic files: Ndim= and cellv1..3= (Angstrom).
#include <cmath>
#include <string>

#include "fortran_io.hpp"
#include "gtf_build.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/errors.hpp"
#include "openmtf/io.hpp"
#include "pbc.hpp"

namespace openmtf {
using detail::LineReader;

namespace {

bool within(const std::string& path, const char* label, int maxline) {
  LineReader p(path);
  for (int i = 0; i < maxline && !p.eof(); ++i)
    if (p.next().find(label) != std::string::npos) return true;
  return false;
}

/// "Key= value": read(10,*) c80tmp, value  on the located line
double key_value(LineReader& r, const char* key) {
  if (!r.locate(key)) r.fail(std::string(key) + " not found");
  auto t = detail::tokens(r.next(key));
  double v;
  if (t.size() < 2 || !detail::parse_fortran_real(t[1], v)) r.fail(std::string("cannot read ") + key);
  return v;
}

std::vector<double> section(LineReader& r, const char* tag, size_t n) {
  if (!r.locate(tag)) r.fail(std::string(tag) + " not found");
  r.next(tag);
  return detail::read_list_reals(r, n, tag);
}

/// list-directed READ of one character token: skips blank records
std::string next_token_line(LineReader& r, bool& ok) {
  while (!r.eof()) {
    const std::string& l = r.next();
    if (!detail::tokens(l).empty()) {
      ok = true;
      return l;
    }
  }
  ok = false;
  return {};
}

}  // namespace

Wavefunction read_mwfn(const std::string& path) {
  LineReader r(path);
  Wavefunction w;
  w.source_path = path;
  w.format = "mwfn";
  if (within(path, "@Nframe", 10)) throw Unsupported(path + ": multi-frame .mwfn is not supported in P1");

  const int wfntype = static_cast<int>(std::lround(key_value(r, "Wfntype=")));
  if (wfntype < 0 || wfntype > 4) r.fail("Wfntype must be 0..4");
  const double na = key_value(r, "Naelec=");
  const double nb = key_value(r, "Nbelec=");
  w.total_energy = within(path, "E_tot=", 100) ? key_value(r, "E_tot=") : 0.0;
  w.virial_ratio = within(path, "VT_ratio=", 100) ? key_value(r, "VT_ratio=") : 0.0;  // Multiwfn default 0 here
  if (within(path, "Ndim", 100)) {  // periodic: Ndim= and cellv1..3= in Angstrom
    w.cell.dims = static_cast<int>(std::lround(key_value(r, "Ndim")));
    if (w.cell.dims < 0 || w.cell.dims > 3) r.fail("Ndim must be 0..3");
    for (int k = 0; k < w.cell.dims; ++k) {
      const std::string key = "cellv" + std::to_string(k + 1);
      if (!r.locate(key)) r.fail(key + " not found");
      auto t = detail::tokens(r.next(key.c_str()));
      for (size_t c = 0; c < 3; ++c) {
        double v = 0;
        if (t.size() < 4 || !detail::parse_fortran_real(t[c + 1], v)) r.fail("cannot read " + key);
        w.cell.v[static_cast<size_t>(k)][c] = v / kBohrToAngstrom;
      }
    }
    init_pbc_cell(w.cell);
  }
  w.declared_electrons = std::array<double, 2>{na, nb};

  const long ncenter = std::lround(key_value(r, "Ncenter="));
  if (!r.locate("$Centers")) r.fail("$Centers not found");
  r.next();
  w.atoms.resize(static_cast<size_t>(ncenter));
  bool dummy = false;
  for (auto& a : w.atoms) {
    auto t = detail::tokens(r.next("$Centers"));
    double z, q, x, y, zz;
    if (t.size() < 7 || !detail::parse_fortran_real(t[2], z) || !detail::parse_fortran_real(t[3], q) ||
        !detail::parse_fortran_real(t[4], x) || !detail::parse_fortran_real(t[5], y) ||
        !detail::parse_fortran_real(t[6], zz))
      r.fail("bad $Centers record");
    a.Z = static_cast<int>(std::lround(z));
    a.symbol = std::string(element_symbol(a.Z));
    a.nuclear_charge = q;
    a.xyz_bohr = {x / kBohrToAngstrom, y / kBohrToAngstrom, zz / kBohrToAngstrom};
    dummy = dummy || a.Z == 0;
  }
  if (dummy) w.warnings.push_back("dummy atoms present: all loaded (Multiwfn asks interactively whether to load them)");

  const long nbasis = std::lround(key_value(r, "Nbasis="));
  const long nind = std::lround(key_value(r, "Nindbasis="));
  const long nshell = std::lround(key_value(r, "Nshell="));
  const long nprimshell = std::lround(key_value(r, "Nprimshell="));
  auto types = section(r, "$Shell types", static_cast<size_t>(nshell));
  auto centers = section(r, "$Shell centers", static_cast<size_t>(nshell));
  auto con = section(r, "$Shell contraction degrees", static_cast<size_t>(nshell));
  auto ex = section(r, "$Primitive exponents", static_cast<size_t>(nprimshell));
  auto cc = section(r, "$Contraction coefficients", static_cast<size_t>(nprimshell));
  std::vector<detail::RawShell> shells;
  size_t ip = 0;
  for (long i = 0; i < nshell; ++i) {
    detail::RawShell s;
    s.type = static_cast<int>(std::lround(types[static_cast<size_t>(i)]));
    if (s.type > 5 || s.type < -5) throw Unsupported(path + ": GTFs with angular momentum higher than h");
    if (s.type == -1) throw Unsupported(path + ": SP shells in .mwfn are not supported");
    const long c = std::lround(centers[static_cast<size_t>(i)]);
    if (c < 1 || c > ncenter) r.fail("shell center out of range");
    s.center = static_cast<int>(c) - 1;
    const auto n = static_cast<size_t>(std::lround(con[static_cast<size_t>(i)]));
    if (ip + n > ex.size()) r.fail("contraction degrees exceed Nprimshell");
    s.exps.assign(ex.begin() + static_cast<long>(ip), ex.begin() + static_cast<long>(ip + n));
    s.coefs.assign(cc.begin() + static_cast<long>(ip), cc.begin() + static_cast<long>(ip + n));
    ip += n;
    shells.push_back(std::move(s));
  }

  // ---- orbitals ----
  const bool res = (wfntype == 0 || wfntype == 2 || wfntype == 3);
  const long nmo = res ? nbasis : 2 * nbasis;
  const long nload = res ? nind : 2 * nind;
  w.occ.assign(static_cast<size_t>(nmo), 0.0);
  w.energy.assign(static_cast<size_t>(nmo), 0.0);
  std::vector<int> motype(static_cast<size_t>(nmo), 0);
  w.basis_coef = Eigen::MatrixXd::Zero(nmo, nbasis);
  w.n_indep_basis = static_cast<int>(nind);
  w.orbital_sym.assign(static_cast<size_t>(nmo), "?");
  if (!r.locate("Index=         1", /*from_start=*/false)) r.fail("first orbital (Index=         1) not found");
  long ia = 0, ib = 0;
  auto value_after_key = [&](const char* what) {
    bool ok;
    auto l = next_token_line(r, ok);
    auto t = detail::tokens(l);
    double v;
    if (!ok || t.size() < 2 || !detail::parse_fortran_real(t[1], v)) r.fail(std::string("cannot read ") + what);
    return v;
  };
  for (long iorb = 0; iorb < nload; ++iorb) {
    bool ok;
    std::string l = next_token_line(r, ok);
    if (!ok || l.find("Index=") == std::string::npos) {
      w.warnings.push_back(std::to_string(iorb) + " orbitals were actually loaded");
      break;
    }
    const int t = static_cast<int>(std::lround(value_after_key("Type=")));
    long row;
    if (res) row = iorb;
    else if (t == 1) row = ia++;
    else if (t == 2) row = nbasis + ib++;
    else r.fail("orbital Type must be 1 or 2 in an unrestricted .mwfn");
    if (row >= nmo || (!res && ((t == 1 && ia > nbasis) || (t == 2 && ib > nbasis)))) r.fail("too many orbitals");
    motype[static_cast<size_t>(row)] = t;
    w.energy[static_cast<size_t>(row)] = value_after_key("Energy=");
    w.occ[static_cast<size_t>(row)] = value_after_key("Occ=");
    {  // read(10,*) c80tmp,MOsym(iorb): second list-directed item, character(len=4)
      const std::string sl = next_token_line(r, ok);
      const auto st = detail::tokens(sl);
      if (ok && st.size() >= 2) w.orbital_sym[static_cast<size_t>(row)] = std::string(st[1]).substr(0, 4);
    }
    r.next("$Coeff");          // read(10,*) : one record
    auto c = detail::read_list_reals(r, static_cast<size_t>(nbasis), "orbital coefficients");
    for (long j = 0; j < nbasis; ++j) w.basis_coef(row, j) = c[static_cast<size_t>(j)];
  }
  if (!res) {
    for (long i = ia; i < nbasis; ++i) motype[static_cast<size_t>(i)] = 1;
    for (long i = nbasis + ib; i < 2 * nbasis; ++i) motype[static_cast<size_t>(i)] = 2;
  }
  w.kind = static_cast<WfnKind>(wfntype);
  w.spin.resize(motype.size());
  for (size_t i = 0; i < motype.size(); ++i) w.spin[i] = static_cast<Spin>(motype[i]);

  try {
    detail::expand_shells(w, shells, 1);
  } catch (const std::runtime_error& e) {
    throw ParseError(path, 0, e.what());
  }
  return w;
}

}  // namespace openmtf

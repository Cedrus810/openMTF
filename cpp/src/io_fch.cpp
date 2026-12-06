// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Gaussian formatted checkpoint (.fch/.fchk) reader. Mirrors Multiwfn fileIO.f90 `readfch`:
// fixed formats "(49x,i12)", "(49x,f12.0)", "(49x,1PE22.15)", "(6i12)", "(5(1PE16.8))"; wfntype from column 11
// of the second line plus Multiwfn's corrections; occupations assigned from electron counts; spherical shells
// expanded to Cartesian GTFs with the gensphcartab matrices; GTF coefficient = basis coefficient * contraction
// coefficient * normgau(type, exponent). "Translation vectors" give the cell (Multiwfn ifPBC, cellv1..3).
#include <cmath>
#include <string>

#include "basis_tools.hpp"
#include "gtf_build.hpp"
#include "fortran_io.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/errors.hpp"
#include "openmtf/gtf.hpp"
#include "openmtf/io.hpp"
#include "pbc.hpp"

namespace openmtf {
using detail::LineReader;

namespace {

bool locate(LineReader& r, const char* label) { return r.locate(label, true); }

long header_int(LineReader& r, const char* label) {  // "(49x,i12)" on the label line itself
  const std::string& l = r.next(label);
  long v;
  if (!detail::parse_fortran_int(detail::field(l, 49, 12), v)) r.fail(std::string("cannot read value of ") + label);
  return v;
}

double header_real(LineReader& r, const char* label, int width) {
  const std::string& l = r.next(label);
  double v;
  if (!detail::parse_fortran_real(detail::field(l, 49, static_cast<size_t>(width)), v))
    r.fail(std::string("cannot read value of ") + label);
  return v;
}

std::vector<long> ints6(LineReader& r, size_t n, const char* what) { return detail::read_fixed_ints(r, 0, 12, 6, n, what); }
std::vector<double> reals5(LineReader& r, size_t n, const char* what) {
  return detail::read_fixed_reals(r, 0, 16, 5, n, what);
}

}  // namespace

Wavefunction read_fch(const std::string& path) {
  LineReader r(path);
  Wavefunction w;
  w.source_path = path;
  w.format = "fch";
  w.title = r.next("title");
  w.level = r.next("level line");
  auto has = [&](const char* s) { return w.title.find(s) != std::string::npos; };
  const bool saveNBOocc = has("saveNBOocc") || has("SaveNBOocc");
  const bool saveNBOene = has("saveNBOene") || has("SaveNBOene");
  const bool saveNO = has("saveNO") || has("SaveNO");
  if (w.level.find("  ZDO") != std::string::npos)
    w.warnings.push_back("semi-empirical (ZDO) fch: Multiwfn warns that wavefunction analysis is meaningless");

  int wfntype = 0;  // Multiwfn global default
  if (w.level.size() > 10 && w.level[10] == 'R') wfntype = 0;
  if (w.level.size() > 10 && w.level[10] == 'U') wfntype = 1;
  if (w.level.size() > 11 && w.level.compare(10, 2, "RO") == 0) wfntype = 2;

  if (!locate(r, "Number of electrons")) r.fail("'Number of electrons' not found");
  const double nelec = header_real(r, "Number of electrons", 12);
  const double na = header_real(r, "Number of alpha electrons", 12);
  const double nb = header_real(r, "Number of beta electrons", 12);
  if (na == nb && wfntype == 2) wfntype = 0;
  if (na != nb && wfntype == 0) wfntype = 1;
  if (w.level.find("CASSCF") != std::string::npos && na != nb && !saveNO) wfntype = 2;
  if (saveNBOocc || saveNBOene || saveNO) {
    if (wfntype == 0) wfntype = 3;
    if (wfntype == 1) wfntype = 4;
  }
  w.declared_electrons = std::array<double, 2>{na, nb};
  (void)nelec;

  if (!locate(r, "Number of basis functions")) r.fail("'Number of basis functions' not found");
  const long nbasis = header_int(r, "Number of basis functions");
  long nind = nbasis;
  if (locate(r, "Number of independent functions") || locate(r, "Number of independant functions"))
    nind = header_int(r, "Number of independent functions");
  w.n_indep_basis = static_cast<int>(nind);
  long ntvec = 0;
  {
    // Multiwfn searches 'Number of translation vectors' within the first 1000 lines; the value is ifPBC
    LineReader probe(path);
    for (int i = 0; i < 1000 && !probe.eof(); ++i) {
      const std::string& l = probe.next();
      if (l.find("Number of translation vectors") != std::string::npos) {
        detail::parse_fortran_int(detail::field(l, 49, 12), ntvec);
        break;
      }
    }
  }
  if (locate(r, "Virial Ratio")) w.virial_ratio = header_real(r, "Virial Ratio", 22);
  if (locate(r, "Total Energy")) w.total_energy = header_real(r, "Total Energy", 22);

  if (!locate(r, "Atomic numbers")) r.fail("'Atomic numbers' not found");
  const long ncenter = header_int(r, "Atomic numbers");
  auto Z = ints6(r, static_cast<size_t>(ncenter), "Atomic numbers");
  w.atoms.resize(static_cast<size_t>(ncenter));
  bool ghost = false;
  for (size_t i = 0; i < w.atoms.size(); ++i) {
    w.atoms[i].Z = static_cast<int>(Z[i]);
    w.atoms[i].symbol = std::string(element_symbol(w.atoms[i].Z));
    ghost = ghost || Z[i] == 0;
  }
  if (ghost)
    w.warnings.push_back("ghost atoms (Bq) present: all loaded (Multiwfn asks interactively whether to load them)");
  if (!locate(r, "Nuclear charges")) r.fail("'Nuclear charges' not found");
  r.next();
  auto q = reals5(r, static_cast<size_t>(ncenter), "Nuclear charges");
  if (!locate(r, "Current cartesian coordinates")) r.fail("'Current cartesian coordinates' not found");
  r.next();
  auto xyz = reals5(r, static_cast<size_t>(3 * ncenter), "coordinates");
  for (size_t i = 0; i < w.atoms.size(); ++i) {
    w.atoms[i].nuclear_charge = q[i];
    w.atoms[i].xyz_bohr = {xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]};
  }
  if (ntvec > 0) {  // cell vectors in Bohr (list-directed read of 3 x ifPBC values)
    if (ntvec > 3) r.fail("bad 'Number of translation vectors'");
    if (!locate(r, "Translation vectors")) r.fail("'Translation vectors' not found");
    r.next();
    auto tv = detail::read_list_reals(r, static_cast<size_t>(3 * ntvec), "Translation vectors");
    w.cell.dims = static_cast<int>(ntvec);
    for (size_t k = 0; k < static_cast<size_t>(3 * ntvec); ++k) w.cell.v[k / 3][k % 3] = tv[k];
    init_pbc_cell(w.cell);
  }

  if (!locate(r, "Shell types")) r.fail("'Shell types' not found");
  const long nshell = header_int(r, "Shell types");
  auto shelltype = ints6(r, static_cast<size_t>(nshell), "Shell types");
  for (long t : shelltype)
    if (t > 5 || t < -5) throw Unsupported(path + ": GTFs with angular momentum higher than h");
  if (!locate(r, "Number of primitives per shell")) r.fail("'Number of primitives per shell' not found");
  r.next();
  auto shellcon = ints6(r, static_cast<size_t>(nshell), "Number of primitives per shell");
  if (!locate(r, "Shell to atom map")) r.fail("'Shell to atom map' not found");
  r.next();
  auto shell2atom = ints6(r, static_cast<size_t>(nshell), "Shell to atom map");
  if (!locate(r, "Primitive exponents")) r.fail("'Primitive exponents' not found");
  const long nprimshell = header_int(r, "Primitive exponents");
  auto primexp = reals5(r, static_cast<size_t>(nprimshell), "Primitive exponents");
  if (!locate(r, "Contraction coefficients")) r.fail("'Contraction coefficients' not found");
  r.next();
  auto concoeff = reals5(r, static_cast<size_t>(nprimshell), "Contraction coefficients");
  std::vector<double> spcoeff;
  if (!r.eof()) {
    const std::string& l = r.next();
    if (l.find("P(S=P) Contraction coefficients") != std::string::npos)
      spcoeff = reals5(r, static_cast<size_t>(nprimshell), "P(S=P) Contraction coefficients");
  }

  // ---- orbitals ----
  const bool unres = (wfntype == 1 || wfntype == 4);
  const long nmo = unres ? 2 * nbasis : nbasis;
  w.occ.assign(static_cast<size_t>(nmo), 0.0);
  w.energy.assign(static_cast<size_t>(nmo), 0.0);
  std::vector<int> motype(static_cast<size_t>(nmo), 0);
  w.basis_coef = Eigen::MatrixXd::Zero(nmo, nbasis);
  auto read_block = [&](long row0) {
    auto c = reals5(r, static_cast<size_t>(nbasis * nind), "MO coefficients");
    for (long i = 0; i < nind; ++i)
      for (long j = 0; j < nbasis; ++j) w.basis_coef(row0 + i, j) = c[static_cast<size_t>(i * nbasis + j)];
  };
  auto read_ene = [&](long off) {
    auto e = reals5(r, static_cast<size_t>(nind), "orbital energies");
    for (long i = 0; i < nind; ++i) w.energy[static_cast<size_t>(off + i)] = e[static_cast<size_t>(i)];
  };
  if (!unres) {
    if (wfntype == 0 || wfntype == 3) {
      for (long i = 0; i < std::lround(nelec / 2.0) && i < nmo; ++i) w.occ[static_cast<size_t>(i)] = 2.0;
    } else {  // RO
      for (long i = 0; i < std::lround(nb) && i < nmo; ++i) w.occ[static_cast<size_t>(i)] = 2.0;
      for (long i = std::lround(nb + 1) - 1; i < std::lround(na) && i < nmo; ++i) {
        w.occ[static_cast<size_t>(i)] = 1.0;
        motype[static_cast<size_t>(i)] = 1;
      }
    }
    if (!locate(r, "Alpha Orbital Energies") && !locate(r, "orbital energies"))
      r.fail("unable to find orbital information");
    r.next();
    read_ene(0);
    if (!locate(r, "Alpha MO coefficients") && !locate(r, "MO coefficients")) r.fail("MO coefficients not found");
    r.next();
    read_block(0);
  } else {
    for (long i = 0; i < std::lround(na) && i < nbasis; ++i) w.occ[static_cast<size_t>(i)] = 1.0;
    for (long i = 0; i < std::lround(nb) && i < nbasis; ++i) w.occ[static_cast<size_t>(nbasis + i)] = 1.0;
    for (long i = 0; i < nmo; ++i) motype[static_cast<size_t>(i)] = i < nbasis ? 1 : 2;
    if (!locate(r, "Alpha Orbital Energies") && !locate(r, "alpha orbital energies"))
      r.fail("alpha orbital energies not found");
    r.next();
    read_ene(0);
    if (!locate(r, "Beta Orbital Energies") && !locate(r, "beta orbital energies"))
      r.fail("Beta orbital information was not found but expected");
    r.next();
    read_ene(nbasis);
    if (!locate(r, "lpha MO coefficients")) r.fail("alpha MO coefficients not found");
    r.next();
    read_block(0);
    if (!locate(r, "eta MO coefficients")) r.fail("beta MO coefficients not found");
    r.next();
    read_block(nbasis);
  }
  if (saveNBOocc || saveNO) {
    w.occ = w.energy;
    std::fill(w.energy.begin(), w.energy.end(), 0.0);
  }
  if (saveNBOene) std::fill(w.occ.begin(), w.occ.end(), 0.0);
  for (double& o : w.occ)
    if (o == 1000.0) o = 0.0;
  for (double& e : w.energy)
    if (e == 1000.0) e = 0.0;
  w.kind = static_cast<WfnKind>(wfntype);
  w.spin.resize(motype.size());
  for (size_t i = 0; i < motype.size(); ++i) w.spin[i] = static_cast<Spin>(motype[i]);

  // ---- basis layer (SP split into S and P) and GTF expansion ----
  std::vector<detail::RawShell> shells;
  size_t iexp = 0;
  for (long i = 0; i < nshell; ++i) {
    const long c = shell2atom[static_cast<size_t>(i)];
    if (c < 1 || c > ncenter) r.fail("shell to atom map out of range");
    const auto ncon = static_cast<long>(shellcon[static_cast<size_t>(i)]);
    detail::RawShell sh;
    sh.center = static_cast<int>(c) - 1;
    sh.type = static_cast<int>(shelltype[static_cast<size_t>(i)]);
    sh.exps.assign(primexp.begin() + static_cast<long>(iexp), primexp.begin() + static_cast<long>(iexp) + ncon);
    sh.coefs.assign(concoeff.begin() + static_cast<long>(iexp), concoeff.begin() + static_cast<long>(iexp) + ncon);
    if (sh.type == -1) {
      if (spcoeff.empty()) r.fail("SP shell without 'P(S=P) Contraction coefficients'");
      sh.sp_coefs.assign(spcoeff.begin() + static_cast<long>(iexp), spcoeff.begin() + static_cast<long>(iexp) + ncon);
    }
    shells.push_back(std::move(sh));
    iexp += static_cast<size_t>(ncon);
  }
  try {
    detail::expand_shells(w, shells, 1);
  } catch (const std::runtime_error& e) {
    r.fail(e.what());
  }
  return w;
}

}  // namespace openmtf

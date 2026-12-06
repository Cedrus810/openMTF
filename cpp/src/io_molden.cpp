// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Molden input (.molden / .molden.input) reader. Mirrors Multiwfn fileIO.f90 `readmolden`, including the
// program-specific treatments it applies:
//   ORCA  ("orca" before [GTO]) : contraction coefficients divided by renormgau_ORCA, all shells spherical,
//                                 sign of F(+3,-3), G(+3,-3,+4,-4), H(+3,-3,+4,-4; alpha only) coefficients inverted,
//                                 optional [Pseudo] after [Atoms] (ORCA >= 6)
//   xtb   (first lines "[Molden Format]","[Title]","[Atoms] AU"): ORCA-like coefficients; core electrons removed
//                                 from the nuclear charges
//   CFour ("cfour" before [GTO]): Cartesian d/f/g coefficients rescaled
//   zero contraction coefficients (Molpro) dropped; every contracted shell renormalized (renormmoldengau)
// Only the ORCA path is covered by Multiwfn reference data in P0 (all 4 example .molden files are ORCA).
#include <algorithm>
#include <cctype>
#include <cmath>
#include <string>

#include "basis_tools.hpp"
#include "fortran_io.hpp"
#include "gtf_build.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/errors.hpp"
#include "openmtf/io.hpp"
#include "pbc.hpp"
#include "wfn_common.hpp"

namespace openmtf {
using detail::LineReader;

namespace {

bool blank(const std::string& s) { return s.find_first_not_of(" \t") == std::string::npos; }
std::string rtrim(std::string s) {
  while (!s.empty() && (s.back() == ' ' || s.back() == '\t')) s.pop_back();
  return s;
}
std::string lower(std::string s) {
  for (char& c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
  return s;
}
bool to_real(std::string_view t, double& x) { return detail::parse_fortran_real(t, x); }
bool to_int(std::string_view t, long& x) { return detail::parse_fortran_int(t, x); }

/// loclabel with maxline: search `label` only within the first `maxline` lines of the file
bool locate_within(LineReader& r, const char* label, int maxline) {
  LineReader probe(r.path());
  for (int i = 0; i < maxline && !probe.eof(); ++i)
    if (probe.next().find(label) != std::string::npos) return r.locate(label, true);
  return false;
}

/// Multiwfn element matching used in readmolden: first char upper, second lower, digit -> blank; loop includes Bq
int molden_element(std::string_view name) {
  char a = name.size() > 0 ? name[0] : ' ', b = name.size() > 1 ? name[1] : ' ';
  a = static_cast<char>(std::toupper(static_cast<unsigned char>(a)));
  b = static_cast<char>(std::tolower(static_cast<unsigned char>(b)));
  if (b >= '0' && b <= '9') b = ' ';
  for (int z = 0; z <= kNumElements; ++z) {
    auto s = element_symbol(z);
    if (a == (s.size() > 0 ? s[0] : ' ') && b == (s.size() > 1 ? s[1] : ' ')) return z;
  }
  return -1;
}

}  // namespace

Wavefunction read_molden(const std::string& path) {
  LineReader r(path);
  Wavefunction w;
  w.source_path = path;
  w.format = "molden";

  // [Cell] within the first 50 lines: cell parameters or A/B/C vectors, Angstrom unless "AU" is on the label line.
  // (Without it the original asks whether to load [Cell].txt of the current folder; not done here.)
  if (locate_within(r, "[Cell]", 50) || locate_within(r, "[cell]", 50) || locate_within(r, "[CELL]", 50)) {
    const std::string lab = r.next();
    const bool bohr = lab.find("AU") != std::string::npos || lab.find("Au") != std::string::npos;
    std::vector<std::string> cl;
    for (int k = 0; k < 3 && !r.eof(); ++k) cl.push_back(r.next());
    w.cell = detail::read_cell_section(cl, true, bohr);
    init_pbc_cell(w.cell);
  }

  // ---- [Atoms] ----
  if (!r.locate("[Atoms]") && !r.locate("[ATOMS]")) r.fail("[Atoms] not found");
  const bool angstrom = r.next("[Atoms]").find("Angs") != std::string::npos;
  std::vector<std::string> atom_lines;
  while (!r.eof()) {
    const std::string& l = r.next();
    if (blank(l) || l.find('[') != std::string::npos) break;
    atom_lines.push_back(l);
  }
  const long ncenter = static_cast<long>(atom_lines.size());
  if (ncenter == 0) r.fail("no atoms in [Atoms]");
  w.atoms.resize(atom_lines.size());
  for (size_t i = 0; i < atom_lines.size(); ++i) {
    auto t = detail::tokens(atom_lines[i]);
    if (t.size() < 6) throw ParseError(path, 0, "bad [Atoms] line: " + atom_lines[i]);
    auto& a = w.atoms[i];
    double q = 0, x, y, z;
    if (!to_real(t[2], q)) {
      q = 0;  // Multiwfn leaves the charge undefined here
      w.warnings.push_back("atom " + std::to_string(i + 1) + ": third column is not numeric; charge set to 0");
    }
    if (!to_real(t[3], x) || !to_real(t[4], y) || !to_real(t[5], z))
      throw ParseError(path, 0, "bad coordinates in [Atoms] line: " + atom_lines[i]);
    a.nuclear_charge = q;
    a.xyz_bohr = angstrom ? Vec3{x / kBohrToAngstrom, y / kBohrToAngstrom, z / kBohrToAngstrom} : Vec3{x, y, z};
    int e = molden_element(t[0]);
    if (e < 0) {
      w.warnings.push_back("unknown element '" + std::string(t[0]) + "' recognized as Bq");
      e = 0;
    }
    a.Z = e;
    a.symbol = std::string(element_symbol(e));
  }

  // ---- [Nval] (user-specified valence electrons per element) ----
  if (locate_within(r, "[Nval]", 500) || r.locate("[nval]")) {
    r.next();
    while (!r.eof()) {
      const std::string& l = r.next();
      if (blank(l) || l.find('[') != std::string::npos) break;
      auto t = detail::tokens(l);
      int e = t.empty() ? -1 : molden_element(t[0]);
      long chg;
      if (e >= 0 && t.size() >= 2 && to_int(t[1], chg))
        for (auto& a : w.atoms)
          if (a.Z == e) a.nuclear_charge = static_cast<double>(chg);
    }
  }

  // ---- which program wrote the file ----
  bool orca = false, cfour = false, xtb = false;
  {
    LineReader p(path);
    while (!p.eof()) {
      std::string l = p.next();
      if (l.find("[GTO]") != std::string::npos) break;
      l = lower(l);
      if (l.find("orca") != std::string::npos) {
        orca = true;
        break;
      }
      if (l.find("cfour") != std::string::npos) {
        cfour = true;
        break;
      }
    }
    if (!orca && !cfour) {
      LineReader q(path);
      if (!q.eof() && rtrim(q.next()) == "[Molden Format]" && !q.eof() && rtrim(q.next()) == "[Title]" && !q.eof() &&
          rtrim(q.next()) == "[Atoms] AU")
        xtb = true;
    }
  }

  // ---- [Pseudo] ----
  if (orca) {
    r.locate("[Atoms]");
    for (long i = 0; i < ncenter + 1 && !r.eof(); ++i) r.next();
    if (!r.eof()) {
      auto t = detail::tokens(r.next());
      if (!t.empty() && t[0].find("[Pseudo]") != std::string_view::npos) {
        while (!r.eof()) {
          const std::string& l = r.next();
          if (blank(l) || l.find('[') != std::string::npos) break;
          auto u = detail::tokens(l);
          long idx, chg;
          if (u.size() >= 3 && to_int(u[1], idx) && to_int(u[2], chg) && idx >= 1 && idx <= ncenter)
            w.atoms[static_cast<size_t>(idx - 1)].nuclear_charge = static_cast<double>(chg);
        }
      }
    }
  } else if (locate_within(r, "[Pseudo]", static_cast<int>(ncenter) + 20)) {
    r.next();
    for (long i = 0; i < ncenter; ++i) {
      auto u = detail::tokens(r.next("[Pseudo]"));
      long idx, chg;
      if (u.size() >= 3 && to_int(u[1], idx) && to_int(u[2], chg) && idx >= 1 && idx <= ncenter)
        w.atoms[static_cast<size_t>(idx - 1)].nuclear_charge = static_cast<double>(chg);
    }
  }

  // ---- [GTO] ----
  if (!r.locate("[GTO]")) throw Unsupported(path + ": [GTO] field not found ([STO] is not supported)");
  r.next();
  std::vector<detail::RawShell> shells;
  for (;;) {
    std::string atomline;
    do atomline = r.next("[GTO] atom line");  // list-directed READ skips blank records
    while (blank(atomline));
    long iatm;
    auto at = detail::tokens(atomline);
    if (at.empty() || !to_int(at[0], iatm) || iatm < 1 || iatm > ncenter) r.fail("bad atom index in [GTO]");
    for (;;) {
      const std::string sl = r.next("shell line");
      if (blank(sl)) break;
      auto st = detail::tokens(sl);
      long ncon;
      if (st.size() < 2 || !to_int(st[1], ncon)) r.fail("bad shell line in [GTO]");
      const std::string lab(st[0]);
      auto has = [&](const char* a, const char* b) {
        return lab.find(a) != std::string::npos || lab.find(b) != std::string::npos;
      };
      int type;
      if (has("sp", "SP")) type = -1;
      else if (has("s", "S")) type = 0;
      else if (has("p", "P")) type = 1;
      else if (has("d", "D")) type = 2;
      else if (has("f", "F")) type = 3;
      else if (has("g", "G")) type = 4;
      else if (has("h", "H")) type = 5;
      else if (has("i", "I")) throw Unsupported(path + ": basis functions with angular momentum i are not supported");
      else r.fail("unknown shell label '" + lab + "'");
      detail::RawShell sh;
      sh.center = static_cast<int>(iatm) - 1;
      sh.type = type;
      std::vector<std::vector<double>> prim_lines;
      for (long i = 0; i < ncon; ++i) {
        auto v = detail::tokens(r.next("primitive"));
        std::vector<double> x;
        for (auto t : v) {
          double d;
          if (!to_real(t, d)) r.fail("bad primitive line in [GTO]");
          x.push_back(d);
        }
        if (x.size() < 2) r.fail("primitive line needs exponent and coefficient");
        prim_lines.push_back(std::move(x));
      }
      for (const auto& x : prim_lines) {
        double c = x[1];
        if (c == 0.0) continue;  // Molpro-style zero coefficients are dropped
        if (orca || xtb) c /= detail::renormgau_orca(x[0], type);
        sh.exps.push_back(x[0]);
        sh.coefs.push_back(c);
      }
      if (type != -1) {
        detail::renorm_molden_shell(type, sh.exps, sh.coefs);
      } else {
        detail::renorm_molden_shell(0, sh.exps, sh.coefs);
        for (const auto& x : prim_lines) {
          if (x.size() < 3) r.fail("SP primitive line needs a P coefficient");
          if (x[2] == 0.0) continue;
          sh.sp_coefs.push_back(x[2]);
        }
        if (sh.sp_coefs.size() != sh.exps.size()) r.fail("SP shell with inconsistent zero coefficients");
        detail::renorm_molden_shell(1, sh.exps, sh.sp_coefs);
      }
      shells.push_back(std::move(sh));
      const std::string& nx = r.next("[GTO]");
      if (blank(nx)) break;
      r.back();
    }
    if (r.eof()) break;
    const std::string& nx = r.next();
    if (blank(nx) || nx.find('[') != std::string::npos) break;
    r.back();
  }
  // Multiwfn splits SP shells into S and P right away in readmolden
  {
    std::vector<detail::RawShell> split;
    for (auto& s : shells) {
      if (s.type != -1) {
        split.push_back(std::move(s));
        continue;
      }
      detail::RawShell S = s, P = s;
      S.type = 0;
      S.sp_coefs.clear();
      P.type = 1;
      P.coefs = s.sp_coefs;
      P.sp_coefs.clear();
      split.push_back(std::move(S));
      split.push_back(std::move(P));
    }
    shells = std::move(split);
  }

  // ---- Cartesian or spherical ----
  bool s5d = false, s7f = false, s9g = false, s11h = false;
  if (orca) {
    s5d = s7f = s9g = s11h = true;
  } else {
    int maxl = 0;
    for (const auto& s : shells) maxl = std::max(maxl, s.type);
    if (maxl >= 2) {
      bool l10f = false;
      LineReader p(path);
      while (!p.eof()) {
        const std::string& l = p.next();
        if (l.find("[5D") != std::string::npos || l.find("[5d") != std::string::npos) s5d = true;
        if (l.find("[7F") != std::string::npos || l.find("[7f") != std::string::npos) s7f = true;
        if (l.find("10F") != std::string::npos) l10f = true;
        if (l.find("9G") != std::string::npos || l.find("9g") != std::string::npos) s9g = true;
        if (l.find("11H") != std::string::npos || l.find("11h") != std::string::npos) s11h = true;
        if (l.find("[MO]") != std::string::npos) break;
      }
      if (s5d) s7f = !l10f;
      if (maxl == 4 && s7f && !s9g) s9g = true;
      if (maxl == 5 && s9g && !s11h) s11h = true;
    }
  }
  for (auto& s : shells) {
    if ((s.type == 2 && s5d) || (s.type == 3 && s7f) || (s.type == 4 && s9g) || (s.type == 5 && s11h)) s.type = -s.type;
  }
  long nbasis = 0;
  for (const auto& s : shells) nbasis += detail::shell_nbas(s.type);

  // ---- [MO] ----
  if (!r.locate("[MO]")) r.fail("[MO] not found");
  bool beta = false;
  while (!r.eof()) {
    const std::string& l = r.next();
    if (l.find("OCCUP=") != std::string::npos || l.find("Occup=") != std::string::npos) {
      auto t = detail::tokens(l);
      double o;
      if (t.size() >= 2 && to_real(t[1], o) && o < 1.05) beta = true;
      break;
    }
  }
  const long nmo = beta ? 2 * nbasis : nbasis;
  w.occ.assign(static_cast<size_t>(nmo), 0.0);
  w.energy.assign(static_cast<size_t>(nmo), 0.0);
  w.basis_coef = Eigen::MatrixXd::Zero(nmo, nbasis);
  w.orbital_sym.assign(static_cast<size_t>(nmo), " ");  // MOsym=" "
  r.locate("[MO]");
  r.next();
  long ia = 0, ib = 0;
  while (!r.eof()) {
    std::string symtmp = "?";
    {
      const std::string& l = r.next("orbital header");
      if (l.find("Sym") == std::string::npos && l.find("SYM") == std::string::npos) {
        r.back();
      } else {  // read(c80(ieq+1:),*) symtmp (character*10), then drop leading digits (23B1 -> B1)
        const auto eq = l.find('=');
        const auto t = detail::tokens(std::string_view(l).substr(eq == std::string::npos ? l.size() : eq + 1));
        symtmp = t.empty() ? std::string() : std::string(t[0]).substr(0, 10);
        size_t j = 0;
        while (j < symtmp.size() && symtmp[j] >= '0' && symtmp[j] <= '9') ++j;
        symtmp = symtmp.substr(j);
      }
    }
    double ene = 0;
    {
      const std::string& l = r.next("Ene=");
      auto eq = l.find('=');
      auto t = detail::tokens(std::string_view(l).substr(eq == std::string::npos ? 0 : eq + 1));
      if (t.empty() || !to_real(t[0], ene)) r.fail("cannot read orbital energy");
    }
    const bool isbeta = r.next("Spin=").find("Beta") != std::string::npos;
    double occ = 0;
    {
      const std::string& l = r.next("Occup=");
      auto t = detail::tokens(l);
      if (t.size() >= 2 && to_real(t[1], occ)) {
      } else {
        auto eq = l.find('=');
        auto u = detail::tokens(std::string_view(l).substr(eq == std::string::npos ? 0 : eq + 1));
        if (u.empty() || !to_real(u[0], occ)) r.fail("cannot read occupation");
      }
    }
    long row;
    if (!isbeta) {
      if (ia >= nbasis) r.fail("more alpha orbitals than basis functions");
      row = ia++;
    } else {
      if (!beta) r.fail("Beta orbital found in a file detected as restricted");
      if (ib >= nbasis) r.fail("more beta orbitals than basis functions");
      row = nbasis + ib++;
    }
    w.occ[static_cast<size_t>(row)] = occ;
    w.energy[static_cast<size_t>(row)] = ene;
    {  // corrsymlab: from the first letter on; first letter upper case, the other letters lower case; len 4
      size_t i = 0;
      while (i < symtmp.size() && !std::isalpha(static_cast<unsigned char>(symtmp[i]))) ++i;
      std::string sn = symtmp.substr(i);
      while (!sn.empty() && sn.back() == ' ') sn.pop_back();
      if (!sn.empty() && sn[0] >= 'a' && sn[0] <= 'z') sn[0] = static_cast<char>(sn[0] - 32);
      for (size_t k = 1; k < sn.size(); ++k)
        if (sn[k] >= 'A' && sn[k] <= 'Z') sn[k] = static_cast<char>(sn[k] + 32);
      w.orbital_sym[static_cast<size_t>(row)] = sn.empty() ? " " : sn.substr(0, 4);
    }
    while (!r.eof()) {
      const std::string& l = r.next();
      auto t = detail::tokens(l);
      long idx;
      double v;
      if (t.size() < 2 || !to_int(t[0], idx) || !to_real(t[1], v)) {
        r.back();
        break;
      }
      if (idx < 1 || idx > nbasis) r.fail("basis function index out of range in [MO]");
      w.basis_coef(row, idx - 1) = v;
    }
    if (r.eof()) break;
    const std::string& nx = r.next();
    if (blank(nx) || nx.find('[') != std::string::npos) break;
    r.back();
  }

  // ---- program-specific coefficient fixes (on the file's basis) ----
  if (orca) {
    Eigen::Index ibas = 0;
    for (const auto& s : shells) {
      if (s.type == -3) w.basis_coef.middleCols(ibas + 5, 2) *= -1.0;
      if (s.type == -4) w.basis_coef.middleCols(ibas + 5, 4) *= -1.0;
      if (s.type == -5) w.basis_coef.block(0, ibas + 5, beta ? nbasis : nmo, 4) *= -1.0;  // Multiwfn: alpha only
      ibas += detail::shell_nbas(s.type);
    }
  }
  if (cfour) {
    Eigen::Index ibas = 0;
    for (const auto& s : shells) {
      if (s.type == 2) w.basis_coef.middleCols(ibas, 3) *= std::sqrt(3.0);
      if (s.type == 3) {
        w.basis_coef.middleCols(ibas, 3) *= std::sqrt(15.0);
        w.basis_coef.middleCols(ibas + 3, 6) *= std::sqrt(3.0);
      }
      if (s.type == 4) {
        w.basis_coef.middleCols(ibas, 3) *= std::sqrt(105.0);
        w.basis_coef.middleCols(ibas + 3, 6) *= std::sqrt(15.0);
        w.basis_coef.middleCols(ibas + 9, 3) *= 3.0;
        w.basis_coef.middleCols(ibas + 12, 3) *= std::sqrt(3.0);
      }
      ibas += detail::shell_nbas(s.type);
    }
  }
  if (xtb) {
    for (auto& a : w.atoms) {
      const int z = a.Z;
      if (z > 2 && z <= 10) a.nuclear_charge -= 2;
      if (z >= 11 && z <= 18) a.nuclear_charge -= 10;
      if (z >= 19 && z <= 29) a.nuclear_charge -= 18;
      if (z >= 30 && z <= 36) a.nuclear_charge -= 28;
      if (z >= 37 && z <= 47) a.nuclear_charge -= 36;
      if (z >= 48 && z <= 54) a.nuclear_charge -= 46;
      // (Multiwfn's Cs/Ba line uses .and. and never applies)
      if (z >= 57 && z <= 71) a.nuclear_charge = 3;
      if (z >= 72 && z <= 79) a.nuclear_charge -= 68;
      if (z >= 80 && z <= 86) a.nuclear_charge -= 78;
    }
  }

  // ---- wavefunction type ----
  std::vector<int> motype(static_cast<size_t>(nmo), 0);
  auto nonint = std::any_of(w.occ.begin(), w.occ.end(), [](double o) { return o != std::nearbyint(o); });
  if (!beta) {
    w.kind = WfnKind::RestrictedSD;
    if (nonint) {
      w.kind = WfnKind::RestrictedMC;
    } else if (std::any_of(w.occ.begin(), w.occ.end(), [](double o) { return o == 1.0; })) {
      w.kind = WfnKind::RestrictedOpenShell;
      for (size_t i = 0; i < motype.size(); ++i)
        if (w.occ[i] == 1.0) motype[i] = 1;
    }
  } else {
    w.kind = nonint ? WfnKind::UnrestrictedMC : WfnKind::UnrestrictedSD;
    for (long i = 0; i < nmo; ++i) motype[static_cast<size_t>(i)] = i < nbasis ? 1 : 2;
  }
  w.spin.resize(motype.size());
  for (size_t i = 0; i < motype.size(); ++i) w.spin[i] = static_cast<Spin>(motype[i]);

  try {
    detail::expand_shells(w, shells, 2);
  } catch (const std::runtime_error& e) {
    throw ParseError(path, 0, e.what());
  }
  return w;
}

}  // namespace openmtf

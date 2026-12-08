// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// GAMESS-US / Firefly output files (fileIO.f90:5050 readgms, 5497 readgmsLCAO): atoms, Cartesian basis set (L shells
// split into S and P), the final eigenvectors of one (R/RO) or two (U) orbital sets, ECP core charges.
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <string>

#include "basis_tools.hpp"
#include "fortran_io.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/errors.hpp"
#include "openmtf/io.hpp"

namespace openmtf {

namespace {

struct Text {
  std::vector<std::string> L;
  size_t p = 0;  // next record
  /// loclabel: from `from` (or the start), within maxline records; on success p points at the label line
  bool locate(const std::string& lab, bool rewind = true, long maxline = -1) {
    const size_t s = rewind ? 0 : p;
    for (size_t i = s; i < L.size(); ++i) {
      if (maxline >= 0 && static_cast<long>(i - s) >= maxline) break;
      if ((L[i].substr(0, std::min<size_t>(L[i].size(), 200)) + std::string(200, ' ')).substr(0, 200).find(lab) != std::string::npos) {  // character*200
        p = i;
        return true;
      }
    }
    return false;
  }
  const std::string& next() {
    if (p >= L.size()) throw ParseError("", static_cast<long>(p), "unexpected end of file");
    return L[p++];
  }
};

bool blank(const std::string& s) { return s.find_first_not_of(' ') == std::string::npos; }
std::string c80(const std::string& s) { return s.substr(0, std::min<size_t>(80, s.size())); }
bool letter2(const std::string& s) {  // iachar(c80(2:2))>=65 .or. c80(2:2)=='*'
  const char c = s.size() >= 2 ? s[1] : ' ';
  return static_cast<unsigned char>(c) >= 65 || c == '*';
}
double fixed_real(const std::string& l, size_t start, size_t width) {
  double x = 0;
  if (!detail::parse_fortran_real(detail::field(l, start, width), x)) throw ParseError("", 0, "bad number in: " + l);
  return x;
}

}  // namespace

Wavefunction read_gms(const std::string& path) {
  static const int s2f[6][21] = {{1},
                                 {2, 3, 4},
                                 {5, 6, 7, 8, 9, 10},
                                 {11, 12, 13, 14, 15, 17, 16, 18, 19, 20},
                                 {35, 25, 21, 34, 33, 29, 24, 26, 22, 32, 30, 23, 31, 28, 27},
                                 {56, 41, 36, 55, 54, 46, 40, 42, 37, 53, 51, 50, 39, 47, 38, 52, 45, 43, 49, 48, 44}};
  Text t;
  {
    std::ifstream in(path);
    if (!in) throw ParseError(path, 0, "cannot open file");
    for (std::string l; std::getline(in, l);) {
      if (!l.empty() && l.back() == '\r') l.pop_back();
      t.L.push_back(l);
    }
  }
  Wavefunction w;
  w.source_path = path;
  w.format = "gms";
  const bool firefly = t.locate("Firefly Project", true, 100);
  if (t.locate("RUNTYP=OPTIMIZE", true, 10000))
    w.warnings.push_back("This is an optimization task, only wavefunction corresponding to initial geometry will be loaded");
  if (!t.locate("THE POINT GROUP OF THE MOLECULE IS C1", true, 1000))
    throw Unsupported("Error: The point group is not C1, Multiwfn does not support this case");
  // atoms (Bohr)
  t.locate("TOTAL NUMBER OF ATOMS");
  const int nat = static_cast<int>(fixed_real(t.next(), firefly ? 38 : 47, 5));
  t.locate("ATOM      ATOMIC");
  t.next();
  t.next();
  for (int i = 0; i < nat; ++i) {
    auto tk = detail::tokens(t.next());
    if (tk.size() < 5) throw ParseError(path, static_cast<long>(t.p), "bad atom line");
    double z, x, y, zz;
    detail::parse_fortran_real(tk[1], z);
    detail::parse_fortran_real(tk[2], x);
    detail::parse_fortran_real(tk[3], y);
    detail::parse_fortran_real(tk[4], zz);
    Atom a;
    a.Z = static_cast<int>(z);
    a.nuclear_charge = a.Z;
    a.symbol = std::string(element_symbol(a.Z));
    a.xyz_bohr = {x, y, zz};
    w.atoms.push_back(a);
  }
  // basis set
  struct Sh {
    int type = 0, cen = 0;
    std::vector<double> e, c;
  };
  std::vector<Sh> sh;
  if (!t.locate(firefly ? "SHELL TYPE PRIM" : "SHELL TYPE  PRIMITIVE")) throw ParseError(path, 0, "Error: Unable to find basis set definition section!");
  t.next();
  t.next();
  for (int ia = 1; ia <= nat; ++ia) {
    t.next();  // atom name
    t.next();
    Sh cur;
    std::vector<size_t> plines;  // record indices of the primitives of the current shell
    while (true) {
      const std::string l = c80(t.next());
      if (blank(l)) {  // shell finished
        if (cur.type == -1) {  // L: S part, then P from the 6th column of the same records
          Sh p;
          p.type = 1;
          p.cen = cur.cen;
          p.e = cur.e;
          for (size_t r : plines) {
            auto tk = detail::tokens(firefly ? c80(t.L[r]) : t.L[r]);
            double x = 0;
            if (firefly) x = fixed_real(c80(t.L[r]), 68, 10);
            else if (tk.size() >= 6) detail::parse_fortran_real(tk[5], x);
            p.c.push_back(x);
          }
          cur.type = 0;
          sh.push_back(cur);
          sh.push_back(p);
        } else {
          sh.push_back(cur);
        }
        cur = Sh();
        plines.clear();
        const std::string nx = t.p < t.L.size() ? c80(t.L[t.p]) : "";
        if (letter2(nx) || blank(nx)) break;
      } else {
        if (letter2(l)) {
          --t.p;
          break;
        }
        auto tk = detail::tokens(l);
        if (tk.size() < 4) throw ParseError(path, static_cast<long>(t.p), "bad primitive line");
        double ex = 0, co = 0;
        detail::parse_fortran_real(tk[3], ex);
        if (firefly) co = fixed_real(l, 42, 10);
        else if (tk.size() >= 5) detail::parse_fortran_real(tk[4], co);
        const std::string ty(tk[1]);
        cur.cen = ia;
        if (ty == "L") cur.type = -1;
        else if (ty == "S") cur.type = 0;
        else if (ty == "P") cur.type = 1;
        else if (ty == "D") cur.type = 2;
        else if (ty == "F") cur.type = 3;
        else if (ty == "G") cur.type = 4;
        else if (ty == "H") cur.type = 5;
        cur.e.push_back(ex);
        cur.c.push_back(co);
        plines.push_back(t.p - 1);
      }
    }
  }
  int nbasis = 0;
  for (const Sh& s : sh) nbasis += (s.type + 1) * (s.type + 2) / 2;
  // number of orbitals
  int nact = nbasis;
  if (!firefly) {
    if (t.locate("TOTAL NUMBER OF MOS IN VARIATION SPACE=")) nact = static_cast<int>(fixed_real(t.L[t.p], 40, 8));
  } else {
    int nrem = 0;
    if (t.locate("TOTAL NUMBER OF CONTAMINANTS DROPPED")) {
      const std::string& l = t.L[t.p];
      nrem = std::stoi(l.substr(l.find('=') + 1));
    }
    nact = nbasis - nrem;
  }
  const bool beta = t.locate("----- BETA SET -----");
  const int nmo = beta ? 2 * nbasis : nbasis;
  w.basis_coef = Eigen::MatrixXd::Zero(nmo, nbasis);
  w.energy.assign(static_cast<size_t>(nmo), 100.0);
  w.orbital_sym.assign(static_cast<size_t>(nmo), "?");
  auto lcao = [&](int off) {  // readgmsLCAO
    t.next();
    t.next();
    const int nt = (nact + 4) / 5;
    for (int f = 0; f < nt; ++f) {
      t.next();
      const int ns = f * 5, ne = f == nt - 1 ? nact : f * 5 + 5;
      t.next();
      const std::string& el = t.next();
      for (int j = ns; j < ne; ++j) w.energy[static_cast<size_t>(off + j)] = fixed_real(el, static_cast<size_t>(15 + 11 * (j - ns)), 11);
      auto sy = detail::tokens(t.next());
      for (int j = ns; j < ne && static_cast<size_t>(j - ns) < sy.size(); ++j) w.orbital_sym[static_cast<size_t>(off + j)] = std::string(sy[static_cast<size_t>(j - ns)]).substr(0, 4);
      for (int k = 0; k < nbasis; ++k) {
        const std::string& l = t.next();
        for (int j = ns; j < ne; ++j) w.basis_coef(off + j, k) = fixed_real(l, static_cast<size_t>(15 + 11 * (j - ns)), 11);
      }
    }
  };
  if (!t.locate("          EIGENVECTORS"))
    throw ParseError(path, 0, "Error: Unable to find orbital coefficients field! The NPRINT parameter must be set to default value");
  lcao(0);
  if (beta) {
    if (!t.locate("          EIGENVECTORS", false)) throw ParseError(path, 0, "beta eigenvectors not found");
    lcao(nbasis);
  }
  // electrons and ECP core charges
  t.locate("NUMBER OF OCCUPIED ORBITALS (ALPHA)");
  double na = fixed_real(t.L[t.p], firefly ? 38 : 47, 5);
  t.locate("NUMBER OF OCCUPIED ORBITALS (BETA )");
  double nb = fixed_real(t.L[t.p], firefly ? 38 : 47, 5);
  if (t.locate("THE ECP RUN REMOVES", true, 10000)) {
    std::vector<int> zcore(static_cast<size_t>(nat), 0);
    t.p = 0;
    while (t.locate("WITH ZCORE", false, 10000)) {
      const std::string& l = t.L[t.p++];
      const int ia = std::stoi(l.substr(l.find("ATOM") + 4));
      zcore.at(static_cast<size_t>(ia - 1)) = std::stoi(l.substr(l.find("ZCORE") + 5));
    }
    t.p = 0;
    while (t.locate("ARE THE SAME AS ATOM", false, 10000)) {
      const std::string& l = t.L[t.p++];
      const int ia = std::stoi(l.substr(l.find("ATOM") + 4));
      const int ja = std::stoi(l.substr(l.rfind("ATOM") + 4));
      zcore.at(static_cast<size_t>(ia - 1)) = zcore.at(static_cast<size_t>(ja - 1));
    }
    int sz = 0;
    for (int i = 0; i < nat; ++i) {
      w.atoms[static_cast<size_t>(i)].nuclear_charge -= zcore[static_cast<size_t>(i)];
      sz += zcore[static_cast<size_t>(i)];
    }
    na -= sz / 2;
    nb -= sz / 2;
  }
  w.occ.assign(static_cast<size_t>(nmo), 0.0);
  w.spin.assign(static_cast<size_t>(nmo), Spin::AlphaBeta);
  if (!beta) {
    if (na != nb) {
      w.kind = WfnKind::RestrictedOpenShell;
      for (int i = 0; i < static_cast<int>(std::lround(nb)); ++i) w.occ[static_cast<size_t>(i)] = 2.0;
      for (int i = static_cast<int>(std::lround(nb)); i < static_cast<int>(std::lround(na)); ++i) w.occ[static_cast<size_t>(i)] = 1.0, w.spin[static_cast<size_t>(i)] = Spin::Alpha;
    } else {
      w.kind = WfnKind::RestrictedSD;
      for (int i = 0; i < static_cast<int>(std::lround(na)); ++i) w.occ[static_cast<size_t>(i)] = 2.0;
    }
  } else {
    w.kind = WfnKind::UnrestrictedSD;
    for (int i = 0; i < nbasis; ++i) w.spin[static_cast<size_t>(i)] = Spin::Alpha;
    for (int i = nbasis; i < nmo; ++i) w.spin[static_cast<size_t>(i)] = Spin::Beta;
    for (int i = 0; i < static_cast<int>(std::lround(na)); ++i) w.occ[static_cast<size_t>(i)] = 1.0;
    for (int i = 0; i < static_cast<int>(std::lround(nb)); ++i) w.occ[static_cast<size_t>(nbasis + i)] = 1.0;
  }
  // basis layer and GTFs
  BasisSet B;
  std::vector<Primitive> prims;
  std::vector<std::array<double, 2>> pc;  // per GTF: basis function index, contraction x normalization
  int ib = 0;
  for (const Sh& s : sh) {
    Shell S;
    S.center = s.cen - 1;
    S.l = s.type;
    S.pure = false;
    S.exps = s.e;
    S.coefs = s.c;
    const int n = (s.type + 1) * (s.type + 2) / 2;
    for (int j = 0; j < n; ++j) S.cart_types.push_back(s2f[s.type][j]);
    for (int j = 0; j < n; ++j, ++ib)
      for (size_t k = 0; k < s.e.size(); ++k) {
        const int ty = s2f[s.type][j];
        prims.push_back({s.cen - 1, ty, s.e[k]});
        pc.push_back({static_cast<double>(ib), s.c[k] * detail::normgau(ty, s.e[k])});
      }
    B.shells.push_back(S);
  }
  w.basis = B;
  w.n_indep_basis = nbasis;
  w.gtf.prims = prims;
  w.gtf.coef.resize(nmo, static_cast<Eigen::Index>(prims.size()));
  for (size_t g = 0; g < prims.size(); ++g)
    for (int m = 0; m < nmo; ++m) w.gtf.coef(m, static_cast<Eigen::Index>(g)) = w.basis_coef(m, static_cast<Eigen::Index>(pc[g][0])) * pc[g][1];
  return w;
}

}  // namespace openmtf

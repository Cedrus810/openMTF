// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// File writers of 100 -> 2 (fileIO.f90): pqr, outpdb_PBC, chg, cml, gro, POSCAR, wfx, molden, mkl, .47, vti, VASP grid.
#include "openmtf/export.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <ctime>
#include <stdexcept>
#include <vector>

#include "basis_names.hpp"
#include "basis_tools.hpp"
#include "fortran_fmt.hpp"
#include "gtf_integrals.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/errors.hpp"
#include "openmtf/geometry.hpp"
#include "openmtf/integrals.hpp"
#include "openmtf/matrix_analysis.hpp"
#include "openmtf/tables.hpp"
#include "pbc.hpp"
#include "showmat.hpp"

namespace openmtf {

namespace {

constexpr double b2a = kBohrToAngstrom;
using detail::fmt_1PE;
using detail::fmt_E;
using detail::fmt_F;
std::string I(long long v, int w) { return detail::fmt_I(v, w); }
size_t U(long long i) { return static_cast<size_t>(i); }

std::string ind2name(int z) {  // character*2
  std::string s(element_symbol(z));
  s.resize(2, ' ');
  return s;
}
std::string upper(std::string s) {
  for (char& c : s) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
  return s;
}
std::string adjustr(const std::string& s) {
  const size_t e = s.find_last_not_of(' ');
  if (e == std::string::npos) return std::string(s.size(), ' ');
  return std::string(s.size() - e - 1, ' ') + s.substr(0, e + 1);
}
std::string trim(const std::string& s) {
  const size_t b = s.find_first_not_of(' ');
  if (b == std::string::npos) return "";
  return s.substr(b, s.find_last_not_of(' ') - b + 1);
}
/// "(a)" of a character*n variable: padded or cut to n
std::string fixed(std::string s, size_t n) {
  s.resize(n, ' ');
  return s;
}
/// right-justified "aN" of a shorter string (Fortran pads on the left)
std::string aw(const std::string& s, size_t n) { return s.size() >= n ? s.substr(0, n) : std::string(n - s.size(), ' ') + s; }

/// Records of "(n<item>)": n items per line
template <class F>
void rows(std::string& o, int per, long long n, F item) {
  for (long long i = 0; i < n; i += per) {
    for (long long j = i; j < std::min(n, i + per); ++j) o += item(j);
    o += "\n";
  }
}

bool has_res(const Atom& a) { return !a.resname.empty(); }
std::string resname4(const Atom& a) { return fixed(a.resname, 4); }
int resid_of(const Atom& a) { return has_res(a) ? a.resid : 1; }  // iresinfo=0: resid 1 (readinfile)

std::string prefixname(const Atom& a) {  // getprefixname
  static const char* protein[] = {"ASP", "GLU", "HIS", "LYS", "ARG", "ASN", "GLN", "SER", "THR", "CYS",
                                  "VAL", "ALA", "LEU", "PHE", "TYR", "MET", "ILE", "PRO", "GLY", "TRP"};
  std::string r = resname4(a);
  const size_t b = r.find_first_not_of(' ');
  std::string adj = b == std::string::npos ? std::string() : r.substr(b);
  adj = fixed(adj, 3);
  for (const char* p : protein)
    if (adj == p) return "ATOM  ";
  return "HETATM";
}

std::string cryst1(const Cell& c) {
  const CellParameters p = cell_parameters(c);
  return "CRYST1" + fmt_F(p.a, 9, 3) + fmt_F(p.b, 9, 3) + fmt_F(p.c, 9, 3) + fmt_F(p.alpha, 7, 2) + fmt_F(p.beta, 7, 2) +
         fmt_F(p.gamma, 7, 2) + "\n";
}

const std::vector<double>& vdwr_bohr() {
  static const std::vector<double> v = [] {
    std::vector<double> t(kNumElements + 1, 0.0);
    for (const auto& row : data_table("element_vdwr")) t[static_cast<size_t>(row.at(0))] = row.at(1) / b2a;
    return t;
  }();
  return v;
}

/// genconnmat(1,0) (sub.f90): bonded if distance < 1.15 x sum of covalent radii
std::vector<std::vector<int>> conn_matrix(const Wavefunction& w) {
  if (!w.connectivity.empty()) return w.connectivity;
  static const std::vector<double> covr = [] {
    std::vector<double> t(kNumElements + 1, 0.0);
    for (const auto& row : data_table("element_covr")) t[static_cast<size_t>(row.at(0))] = row.at(1) / b2a;
    return t;
  }();
  const int n = w.natoms();
  std::vector<std::vector<int>> c(U(n), std::vector<int>(U(n), 0));
  for (int i = 0; i < n; ++i)
    for (int j = i + 1; j < n; ++j) {
      const Vec3& a = w.atoms[U(i)].xyz_bohr;
      const Vec3& b = w.atoms[U(j)].xyz_bohr;
      const double d = std::sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2]));
      if (d < 1.15 * (covr[U(w.atoms[U(i)].Z)] + covr[U(w.atoms[U(j)].Z)])) c[U(i)][U(j)] = c[U(j)][U(i)] = 1;
    }
  return c;
}

/// write(c,*) i; trim(adjustl(c))
std::string itoa(long long v) { return std::to_string(v); }

std::string pdb_atom_line(const std::string& prefix, int serial, const Atom& a, const Vec3& r, int resid) {
  const std::string up = upper(ind2name(a.Z));
  const std::string res = trim(resname4(a)).empty() ? "MOL" : resname4(a).substr(0, 3);
  return prefix + I(serial, 5) + " " + " " + up + " " + " " + res + " " + "A" + I(resid, 4) + "    " + fmt_F(r[0] * b2a, 8, 3) +
         fmt_F(r[1] * b2a, 8, 3) + fmt_F(r[2] * b2a, 8, 3) + fmt_F(1.0, 6, 2) + fmt_F(0.0, 6, 2) + std::string(10, ' ') + adjustr(up) + "\n";
}

std::string poscar_body(const Wavefunction& w, const Cell& cell, const Vec3& shift, const std::string& title) {
  std::string o = title + "; Created by Multiwfn\n1.0\n";
  for (int k = 0; k < 3; ++k) o += fmt_F(cell.v[U(k)][0] * b2a, 16, 8) + fmt_F(cell.v[U(k)][1] * b2a, 16, 8) + fmt_F(cell.v[U(k)][2] * b2a, 16, 8) + "\n";
  std::vector<int> nat(kNumElements + 1, 0);
  for (const Atom& a : w.atoms)
    if (a.Z >= 1 && a.Z <= kNumElements) ++nat[U(a.Z)];
  for (int z = 1; z <= kNumElements; ++z)
    if (nat[U(z)]) o += aw(ind2name(z), 6);
  o += "\n";
  for (int z = 1; z <= kNumElements; ++z)
    if (nat[U(z)]) o += I(nat[U(z)], 6);
  o += "\nDirect\n";
  for (int z = 1; z <= kNumElements; ++z)
    for (const Atom& a : w.atoms)
      if (a.Z == z) {
        const Vec3 r{a.xyz_bohr[0] - shift[0], a.xyz_bohr[1] - shift[1], a.xyz_bohr[2] - shift[2]};
        const Vec3 f = cart2fract(cell, r);
        o += fmt_F(f[0], 16, 8) + fmt_F(f[1], 16, 8) + fmt_F(f[2], 16, 8) + "\n";
      }
  return o;
}

void need_basis(const Wavefunction& w) {
  if (!w.basis) throw std::invalid_argument("This function works only when input file contains basis function information");
}

/// Multiwfn shell arrays (shtype, shcon, shcen 1-based) and the primitive-shell exponents/coefficients
struct Shells {
  std::vector<int> type, con, cen;
  std::vector<double> exp, coef;
};
Shells shells(const BasisSet& B) {
  Shells s;
  for (const auto& sh : B.shells) {
    s.type.push_back(sh.pure && sh.l >= 2 ? -sh.l : sh.l);
    s.con.push_back(static_cast<int>(sh.exps.size()));
    s.cen.push_back(sh.center + 1);
    s.exp.insert(s.exp.end(), sh.exps.begin(), sh.exps.end());
    s.coef.insert(s.coef.end(), sh.coefs.begin(), sh.coefs.end());
  }
  return s;
}
int shtype2nbas(int t) {
  static const int n[11] = {11, 9, 7, 5, 4, 1, 3, 6, 10, 15, 21};
  return n[t + 5];
}
char shtype2name(int t) {
  static const char nm[11] = {'H', 'G', 'F', 'D', 'L', 'S', 'P', 'D', 'F', 'G', 'H'};
  return nm[t + 5];
}

std::string now_text() {
  const std::time_t t = std::time(nullptr);
  std::tm tm{};
  localtime_r(&t, &tm);
  char b[64];
  std::strftime(b, sizeof b, "Date: %Y-%m-%d Time: %H:%M:%S", &tm);
  return b;
}

}  // namespace

std::string pqr_text(const Wavefunction& w) {
  std::string o = "REMARK   Generated by Multiwfn, Totally" + I(w.natoms(), 10) + " atoms\n";
  if (w.cell.dims > 0) o += cryst1(w.cell);
  const auto& vdwr = vdwr_bohr();
  for (int i = 0; i < w.natoms(); ++i) {
    const Atom& a = w.atoms[U(i)];
    const std::string up = upper(ind2name(a.Z));
    o += prefixname(a) + I(i + 1, 5) + " " + " " + up + " " + " " + resname4(a).substr(0, 3) + " " + "A" + I(resid_of(a), 4) + "    " +
         fmt_F(a.xyz_bohr[0] * b2a, 8, 3) + fmt_F(a.xyz_bohr[1] * b2a, 8, 3) + fmt_F(a.xyz_bohr[2] * b2a, 8, 3) +
         fmt_F(a.nuclear_charge, 13, 8) + fmt_F(vdwr[U(a.Z)] * b2a, 9, 4) + adjustr(up) + "\n";
  }
  return o + "END\n";
}

std::string pdb_boundary_text(const Wavefunction& w) {
  if (w.cell.dims == 0) throw std::invalid_argument("The system has no cell information");
  Cell c = w.cell;
  init_pbc_cell(c);
  const CellParameters p = cell_parameters(c);
  constexpr double devthres = 1e-2;
  const double asz = p.a / b2a, bsz = p.b / b2a, csz = p.c / b2a;
  const double fa = devthres / asz, fb = devthres / bsz, fc = devthres / csz;
  struct Img {
    int idx;
    Vec3 r;
  };
  std::vector<Img> add;
  const int n = w.natoms();
  for (int i = 0; i < n; ++i) {
    const Vec3 f = cart2fract(c, w.atoms[U(i)].xyz_bohr);
    const double xd = asz * std::abs(f[0] - std::nearbyint(f[0])), yd = bsz * std::abs(f[1] - std::nearbyint(f[1])),
                 zd = csz * std::abs(f[2] - std::nearbyint(f[2]));
    if (!(xd < devthres || yd < devthres || zd < devthres)) continue;
    for (int ix = -1; ix <= 1; ++ix)
      for (int iy = -1; iy <= 1; ++iy)
        for (int iz = -1; iz <= 1; ++iz) {
          if (ix == 0 && iy == 0 && iz == 0) continue;
          const Vec3 t{f[0] + ix, f[1] + iy, f[2] + iz};
          if (!(t[0] > -fa && t[0] < 1 + fa && t[1] > -fb && t[1] < 1 + fb && t[2] > -fc && t[2] < 1 + fc)) continue;
          const Vec3 r = fract2cart(c, t);
          bool ok = true;
          for (int j = 0; j < n && ok; ++j) {
            if (j == i) continue;
            const Vec3& q = w.atoms[U(j)].xyz_bohr;
            if (std::sqrt((r[0] - q[0]) * (r[0] - q[0]) + (r[1] - q[1]) * (r[1] - q[1]) + (r[2] - q[2]) * (r[2] - q[2])) < devthres) ok = false;
          }
          if (ok) add.push_back({i, r});
        }
  }
  std::string o = "REMARK   Generated by Multiwfn, Totally" + I(n + static_cast<long long>(add.size()), 10) + " atoms\n";
  o += cryst1(w.cell);
  for (int i = 0; i < n; ++i) o += pdb_atom_line(prefixname(w.atoms[U(i)]), i + 1, w.atoms[U(i)], w.atoms[U(i)].xyz_bohr, i + 1);
  for (size_t k = 0; k < add.size(); ++k)
    o += pdb_atom_line(prefixname(w.atoms[U(add[k].idx)]), n + static_cast<int>(k) + 1, w.atoms[U(add[k].idx)], add[k].r, add[k].idx + 1);
  return o + "END\n";
}

std::string chg_text(const Wavefunction& w) {
  std::string o;
  for (const Atom& a : w.atoms)
    o += ind2name(a.Z) + fmt_F(a.xyz_bohr[0] * b2a, 16, 8) + fmt_F(a.xyz_bohr[1] * b2a, 16, 8) + fmt_F(a.xyz_bohr[2] * b2a, 16, 8) +
         fmt_F(a.nuclear_charge, 16, 8) + "\n";
  return o;
}

std::string cml_text(const Wavefunction& w, bool bohr) {
  const auto conn = conn_matrix(w);
  const double fac = bohr ? 1.0 : b2a;
  std::string o = "<molecule>\n <atomArray>\n";
  for (int i = 0; i < w.natoms(); ++i) {
    const Atom& a = w.atoms[U(i)];
    o += "  <atom id=\"a" + itoa(i + 1) + "\" elementType=\"" + trim(ind2name(a.Z)) + "\" x3=\"" + trim(fmt_F(a.xyz_bohr[0] * fac, 12, 6)) +
         "\" y3=\"" + trim(fmt_F(a.xyz_bohr[1] * fac, 12, 6)) + "\" z3=\"" + trim(fmt_F(a.xyz_bohr[2] * fac, 12, 6)) + "\"/>\n";
  }
  o += " </atomArray>\n <bondArray>\n";
  for (int i = 0; i < w.natoms(); ++i)
    for (int j = i + 1; j < w.natoms(); ++j)
      if (conn[U(i)][U(j)] > 0)
        o += "  <bond atomRefs2=\"a" + itoa(i + 1) + " a" + itoa(j + 1) + "\" order=\"" + itoa(conn[U(i)][U(j)]) + "\"/>\n";
  return o + " </bondArray>\n</molecule>\n";
}

std::string gro_text(const Wavefunction& w) {
  std::string o = "Generated by Multiwfn\n" + I(w.natoms(), 12) + "\n";
  for (int i = 0; i < w.natoms(); ++i) {
    const Atom& a = w.atoms[U(i)];
    const std::string res = trim(resname4(a)).empty() ? "MOL" : resname4(a).substr(0, 3);
    o += I(resid_of(a), 5) + res + aw(ind2name(a.Z), 7) + I(i + 1, 5) + fmt_F(a.xyz_bohr[0] * b2a / 10, 8, 3) +
         fmt_F(a.xyz_bohr[1] * b2a / 10, 8, 3) + fmt_F(a.xyz_bohr[2] * b2a / 10, 8, 3) + "\n";
  }
  const auto& v = w.cell.v;  // cellv as stored (zero for unused vectors of a structure without cell)
  auto c = [&](int k, int d) { return fmt_F(v[U(k)][U(d)] * b2a / 10, 12, 6); };
  if (w.cell.dims == 0) {
    for (int k = 0; k < 9; ++k) o += fmt_F(0.0, 12, 6);
  } else {
    o += c(0, 0) + c(1, 1) + c(2, 2) + c(0, 1) + c(0, 2) + c(1, 0) + c(1, 2) + c(2, 0) + c(2, 1);
  }
  return o + "\n";
}

std::string poscar_text(const Wavefunction& w, const std::string& title) {
  if (w.cell.dims == 0)
    throw std::invalid_argument("Error: POSCAR cannot be generated, because the loaded file does not contain cell information!");
  return poscar_body(w, w.cell, {0, 0, 0}, title);
}

std::string wfx_text(const Wavefunction& w) {
  static const int convG[36] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
                                23, 29, 32, 27, 22, 28, 35, 34, 26, 31, 33, 30, 25, 24, 21};
  const int na = w.natoms(), np = w.nprims(), nmo = w.nmo();
  int nzero = 0;
  for (double x : w.occ) nzero += x == 0.0 ? 1 : 0;
  double sumq = 0;
  for (const Atom& a : w.atoms) sumq += a.nuclear_charge;
  const double nel = w.n_electrons(), nae = w.n_alpha(), nbe = w.n_beta();
  int nedfelec = 0;
  for (int x : w.edf_core_electrons) nedfelec += x;
  auto tag = [](const std::string& t, const std::string& body) { return "<" + t + ">\n" + body + "</" + t + ">\n"; };
  auto e20 = [](double x) { return fmt_E(x, 20, 12); };
  std::string o = tag("Title", " Generated by Multiwfn\n") + tag("Keywords", " GTO\n");
  o += tag("Number of Nuclei", I(na, 6) + "\n");
  o += tag("Number of Occupied Molecular Orbitals", I(nmo - nzero, 6) + "\n");
  o += tag("Number of Perturbations", I(0, 6) + "\n");
  o += tag("Net Charge", I(std::lround(sumq - nel), 6) + "\n");
  o += tag("Number of Electrons", I(std::lround(nel), 6) + "\n");
  o += tag("Number of Alpha Electrons", I(std::lround(nae), 6) + "\n");
  o += tag("Number of Beta Electrons", I(std::lround(nbe), 6) + "\n");
  o += tag("Electronic Spin Multiplicity", I(std::lround(nae - nbe) + 1, 6) + "\n");
  o += tag("Number of Core Electrons", I(nedfelec, 6) + "\n");
  std::string b;
  for (int i = 0; i < na; ++i) b += " " + trim(fixed(w.atoms[U(i)].symbol, 2)) + itoa(i + 1) + "\n";
  o += tag("Nuclear Names", b);
  b.clear();
  for (const Atom& a : w.atoms) b += I(a.Z, 3) + "\n";
  o += tag("Atomic Numbers", b);
  b.clear();
  for (const Atom& a : w.atoms) b += e20(a.nuclear_charge) + "\n";
  o += tag("Nuclear Charges", b);
  b.clear();
  for (const Atom& a : w.atoms) b += e20(a.xyz_bohr[0]) + e20(a.xyz_bohr[1]) + e20(a.xyz_bohr[2]) + "\n";
  o += tag("Nuclear Cartesian Coordinates", b);
  o += tag("Number of Primitives", I(np, 6) + "\n");
  b.clear();
  rows(b, 5, np, [&](long long j) { return I(w.gtf.prims[U(j)].center + 1, 20); });
  o += tag("Primitive Centers", b);
  b.clear();
  rows(b, 5, np, [&](long long j) {
    int t = w.gtf.prims[U(j)].type;
    if (t >= 21 && t <= 35) t = convG[t];
    return I(t, 20);
  });
  o += tag("Primitive Types", b);
  b.clear();
  rows(b, 5, np, [&](long long j) { return e20(w.gtf.prims[U(j)].exp); });
  o += tag("Primitive Exponents", b);
  if (!w.edf.empty()) {
    const long long ne = static_cast<long long>(w.edf.size());
    std::string e = tag("Number of EDF Primitives", I(ne, 6) + "\n");
    b.clear();
    rows(b, 5, ne, [&](long long j) { return I(w.edf[U(j)].center + 1, 20); });
    e += tag("EDF Primitive Centers", b);
    b.clear();
    rows(b, 5, ne, [&](long long) { return I(1, 20); });
    e += tag("EDF Primitive Types", b);
    b.clear();
    rows(b, 5, ne, [&](long long j) { return e20(w.edf[U(j)].exp); });
    e += tag("EDF Primitive Exponents", b);
    b.clear();
    rows(b, 5, ne, [&](long long j) { return e20(w.edf[U(j)].coef); });
    e += tag("EDF Primitive Coefficients", b);
    o += tag("Additional Electron Density Function (EDF)", e);
  }
  b.clear();
  for (int i = 0; i < nmo; ++i)
    if (w.occ[U(i)] != 0.0) b += e20(w.occ[U(i)]) + "\n";
  o += tag("Molecular Orbital Occupation Numbers", b);
  b.clear();
  for (int i = 0; i < nmo; ++i)
    if (w.occ[U(i)] != 0.0) b += e20(w.energy[U(i)]) + "\n";
  o += tag("Molecular Orbital Energies", b);
  b.clear();
  for (int i = 0; i < nmo; ++i)
    if (w.occ[U(i)] != 0.0) {
      const Spin s = w.spin[U(i)];
      b += s == Spin::AlphaBeta ? " Alpha and Beta\n" : s == Spin::Alpha ? " Alpha\n" : " Beta\n";
    }
  o += tag("Molecular Orbital Spin Types", b);
  b.clear();
  int k = 0;
  for (int i = 0; i < nmo; ++i) {
    if (w.occ[U(i)] == 0.0) continue;
    b += "<MO Number>\n" + I(++k, 6) + "\n</MO Number>\n";
    rows(b, 4, np, [&](long long j) { return e20(w.gtf.coef(i, static_cast<Eigen::Index>(j))); });
  }
  o += tag("Molecular Orbital Primitive Coefficients", b);
  o += tag("Energy = T + Vne + Vee + Vnn", e20(w.total_energy) + "\n");
  o += tag("Virial Ratio (-V/T)", e20(w.virial_ratio) + "\n");
  return o;
}

std::string molden_text(const Wavefunction& w, const std::string& date_time) {
  need_basis(w);
  const BasisSet& B = *w.basis;
  const Shells S = shells(B);
  const int nb = B.nbasis(), nmo = w.nmo(), kind = static_cast<int>(w.kind);
  std::string o = "[Molden Format]\n";
  if (w.cell.dims > 0) {
    o += "[Cell]\n";
    for (int k = 0; k < w.cell.dims; ++k)
      o += fmt_F(w.cell.v[U(k)][0] * b2a, 12, 6) + fmt_F(w.cell.v[U(k)][1] * b2a, 12, 6) + fmt_F(w.cell.v[U(k)][2] * b2a, 12, 6) + "\n";
  }
  o += "[Title]\nGenerated by Multiwfn  " + (date_time.empty() ? now_text() : date_time) + "\n[Atoms] AU\n";
  for (int i = 0; i < w.natoms(); ++i) {
    const Atom& a = w.atoms[U(i)];
    o += fixed(a.symbol, 2) + I(i + 1, 7) + I(a.Z, 4) + fmt_F(a.xyz_bohr[0], 14, 7) + fmt_F(a.xyz_bohr[1], 14, 7) + fmt_F(a.xyz_bohr[2], 14, 7) + "\n";
  }
  o += "[GTO]\n";
  std::vector<size_t> start(S.type.size(), 0);
  for (size_t s = 1; s < S.type.size(); ++s) start[s] = start[s - 1] + U(S.con[s - 1]);
  for (int ia = 1; ia <= w.natoms(); ++ia) {
    o += I(ia, 6) + I(0, 6) + "\n";
    for (size_t s = 0; s < S.type.size(); ++s) {
      if (S.cen[s] != ia) continue;
      o += std::string(1, static_cast<char>(std::tolower(shtype2name(S.type[s])))) + I(S.con[s], 4) + " 1.0\n";
      for (size_t p = start[s]; p < start[s] + U(S.con[s]); ++p) o += fmt_1PE(S.exp[p], 16, 8, 2) + fmt_1PE(S.coef[p], 16, 8, 2) + "\n";
    }
    o += " \n";
  }
  o += " \n";
  auto any = [&](int t) { return std::find(S.type.begin(), S.type.end(), t) != S.type.end(); };
  if (any(-2) && any(-3)) o += "[5D]\n";
  else if (any(-2)) o += "[5D10F]\n";
  else if (any(-3)) o += "[7F]\n";
  if (any(-4)) o += "[9G]\n";
  if (any(-5)) o += "[11H]\n";
  o += "[MO]\n";
  auto orb = [&](int imo, const char* spin, int row) {
    o += "Ene=" + fmt_F(w.energy[U(imo)], 16, 8) + "\nSpin= " + spin + "\nOccup=" + fmt_F(w.occ[U(imo)], 10, 6) + "\n";
    for (int ib = 0; ib < nb; ++ib) o += I(ib + 1, 6) + fmt_F(row < w.basis_coef.rows() ? w.basis_coef(row, ib) : 0.0, 18, 10) + "\n";
  };
  if (kind == 0 || kind == 2 || kind == 3) {
    for (int i = 0; i < nmo; ++i) orb(i, "Alpha", i);
  } else {
    int isep = 0;  // last orbital with MOtype 1
    for (int i = nmo; i >= 1; --i)
      if (w.spin[U(i - 1)] == Spin::Alpha) {
        isep = i;
        break;
      }
    for (int i = 0; i < isep; ++i) orb(i, "Alpha", i);
    for (int i = isep; i < nmo; ++i) orb(i, "Beta", nb + (i - isep));
  }
  return o;
}

std::string mkl_text(const Wavefunction& w, bool for_orca) {
  need_basis(w);
  const BasisSet& B = *w.basis;
  const std::vector<int> bt = detail::bastypes(B);
  const int nb = B.nbasis(), nmo = w.nmo(), kind = static_cast<int>(w.kind);
  if (for_orca && std::any_of(bt.begin(), bt.end(), [](int t) { return t >= 5; }))
    throw std::invalid_argument(
        "Error: Some basis functions are Cartesian type, however, ORCA only supports spherical-harmonic basis functions");
  const Shells S = shells(B);
  double sumq = 0;
  for (const Atom& a : w.atoms) sumq += a.nuclear_charge;
  const double nae = w.n_alpha(), nbe = w.n_beta();
  std::string o = "$MKL\n#\n# MKL format file produced by Multiwfn\n#\n$CHAR_MULT\n";
  o += I(std::lround(sumq - nae - nbe), 3) + I(std::lround(nae - nbe + 1), 3) + "\n$END\n \n$COORD\n";
  for (const Atom& a : w.atoms)
    o += I(a.Z, 4) + " " + fmt_F(a.xyz_bohr[0] * b2a, 11, 6) + fmt_F(a.xyz_bohr[1] * b2a, 11, 6) + fmt_F(a.xyz_bohr[2] * b2a, 11, 6) + "\n";
  o += "$END\n \n$BASIS\n";
  std::vector<size_t> start(S.type.size(), 0);
  for (size_t s = 1; s < S.type.size(); ++s) start[s] = start[s - 1] + U(S.con[s - 1]);
  for (int ia = 1; ia <= w.natoms(); ++ia) {
    for (size_t s = 0; s < S.type.size(); ++s) {
      if (S.cen[s] != ia) continue;
      o += I(shtype2nbas(S.type[s]), 2) + " " + shtype2name(S.type[s]) + fmt_F(1.0, 4, 1) + "\n";
      for (size_t p = start[s]; p < start[s] + U(S.con[s]); ++p) o += fmt_F(S.exp[p], 19, 9) + fmt_F(S.coef[p], 17, 9) + "\n";
    }
    if (ia != w.natoms()) o += "$$\n";
  }
  o += "$END\n \n";
  auto flip = [&](int t) { return for_orca && (t == -6 || t == -7 || (t >= -16 && t <= -13) || (t >= -29 && t <= -26)); };
  auto coeff_block = [&](int off) {  // off: first orbital (0 alpha, nb beta)
    const int nframe = (nb + 4) / 5;
    for (int f = 0; f < nframe; ++f) {
      const int ncol = f != nframe - 1 ? 5 : nb - (nframe - 1) * 5;
      const int beg = f * 5;
      // "(n(a,1x))": the trailing 1x of the record writes nothing
      for (int c = 0; c < ncol; ++c) o += std::string(c ? " " : "") + " a1g";
      o += "\n";
      for (int c = 0; c < ncol; ++c) o += (c ? " " : "") + fmt_F(off + beg + c < nmo ? w.energy[U(off + beg + c)] : 0.0, 13, 7);
      o += "\n";
      for (int ib = 0; ib < nb; ++ib) {
        const double sg = flip(bt[U(ib)]) ? -1.0 : 1.0;
        for (int c = 0; c < ncol; ++c) {
          const int row = off + beg + c;
          o += (c ? " " : "") + fmt_F(sg * (row < w.basis_coef.rows() ? w.basis_coef(row, ib) : 0.0), 12, 7);
        }
        o += "\n";
      }
    }
  };
  auto occ_block = [&](int off) {
    rows(o, 5, nb, [&](long long i) { return fmt_F(off + i < nmo ? w.occ[U(off + i)] : 0.0, 12, 7); });
  };
  o += "$COEFF_ALPHA\n";
  coeff_block(0);
  o += " $END\n \n$OCC_ALPHA\n";
  occ_block(0);
  o += " $END\n";
  if (kind == 1 || kind == 4) {
    o += " \n$COEFF_BETA\n";
    coeff_block(nb);
    o += " $END\n \n$OCC_BETA\n";
    rows(o, 5, nmo - nb, [&](long long i) { return fmt_F(w.occ[U(nb + i)], 12, 7); });
    o += " $END\n";
  }
  return o;
}

std::string nbo47_text(const Wavefunction& w, const std::optional<FockMatrices>& fock) {
  need_basis(w);
  const BasisSet& B = *w.basis;
  const Shells S = shells(B);
  for (int t : S.type)
    if (t < -3)
      throw std::invalid_argument("Error: This function cannot be used if any spherical-harmonic basis function has >=g angular moment!");
  const std::vector<int> bt = detail::bastypes(B);
  const int nb = B.nbasis(), nmo = w.nmo(), kind = static_cast<int>(w.kind);
  const long long nsh = static_cast<long long>(S.type.size()), npsh = static_cast<long long>(S.exp.size());
  auto nbo_label = [](int t) {
    switch (t) {
      case -12: return 351; case -11: return 352; case -10: return 353; case -9: return 354; case -8: return 355;
      case -7: return 356; case -6: return 357; case -5: return 255; case -4: return 252; case -3: return 253;
      case -2: return 254; case -1: return 251; case 1: return 1; case 2: return 101; case 3: return 102;
      case 4: return 103; case 5: return 201; case 8: return 202; case 9: return 203; case 6: return 204;
      case 10: return 205; case 7: return 206; case 11: return 301; case 14: return 302; case 15: return 303;
      case 17: return 304; case 20: return 305; case 18: return 306; case 12: return 307; case 16: return 308;
      case 19: return 309; case 13: return 310; case 35: return 401; case 34: return 402; case 33: return 403;
      case 32: return 404; case 31: return 405; case 30: return 406; case 29: return 407; case 28: return 408;
      case 27: return 409; case 26: return 410; case 25: return 411; case 24: return 412; case 23: return 413;
      case 22: return 414; case 21: return 415;
      default: return 0;  // bastype2NBO is not set for other types (uninitialized in the original)
    }
  };
  std::string o = " $GENNBO NATOMS=" + itoa(w.natoms()) + " NBAS=" + itoa(nb) + (kind == 0 || kind == 3 ? " UPPER BODM $END\n" : " UPPER BODM OPEN $END\n");
  o += " $NBO $END\n $COORD\n Generated by Multiwfn\n";
  for (const Atom& a : w.atoms)
    o += I(a.Z, 6) + I(static_cast<long long>(a.nuclear_charge), 6) + fmt_F(a.xyz_bohr[0] * b2a, 12, 6) + fmt_F(a.xyz_bohr[1] * b2a, 12, 6) +
         fmt_F(a.xyz_bohr[2] * b2a, 12, 6) + "\n";
  o += " $END\n $BASIS\n CENTER =\n";
  std::vector<int> bascen;
  for (const auto& sh : B.shells)
    for (int k = 0; k < sh.size(); ++k) bascen.push_back(sh.center + 1);
  rows(o, 10, nb, [&](long long i) { return I(bascen[U(i)], 6); });
  o += " LABEL =\n";
  rows(o, 10, nb, [&](long long i) { return I(nbo_label(bt[U(i)]), 6); });
  o += " $END\n $CONTRACT\n NSHELL =" + I(nsh, 6) + "\n   NEXP =" + I(npsh, 6) + "\n  NCOMP =\n";
  rows(o, 10, nsh, [&](long long i) { return I(shtype2nbas(S.type[U(i)]), 6); });
  o += "  NPRIM =\n";
  rows(o, 10, nsh, [&](long long i) { return I(S.con[U(i)], 6); });
  std::vector<int> nptr(U(nsh), 1);
  for (long long s = 1; s < nsh; ++s) nptr[U(s)] = nptr[U(s - 1)] + S.con[U(s - 1)];
  o += "   NPTR =\n";
  rows(o, 10, nsh, [&](long long i) { return I(nptr[U(i)], 6); });
  o += "    EXP =\n";
  auto e16 = [](double x) { return fmt_E(x, 16, 7); };
  rows(o, 4, npsh, [&](long long i) { return e16(S.exp[U(i)]); });
  int maxl = 0;
  for (int t : S.type) maxl = std::max(maxl, std::abs(t));
  static const char* lab[5] = {"     CS =", "     CP =", "     CD =", "     CF =", "     CG ="};
  static const int ntype[5] = {1, 2, 5, 11, 21};
  for (int l = 0; l <= maxl; ++l) {
    std::vector<double> c(U(npsh), 0.0);
    if (l <= 4) {
      o += std::string(lab[l]) + "\n";
      for (long long s = 0; s < nsh; ++s)
        if (std::abs(S.type[U(s)]) == l)
          for (int k = 0; k < S.con[U(s)]; ++k) {
            const size_t p = U(nptr[U(s)] - 1 + k);
            c[p] = S.coef[p] * detail::normgau(ntype[l], S.exp[p]);
          }
    }
    rows(o, 4, npsh, [&](long long i) { return e16(c[U(i)]); });
  }
  o += " $END\n";
  auto e15 = [](double x) { return fmt_E(x, 15, 7); };
  auto half = [&](const Eigen::MatrixXd& m, double fac = 1.0) {
    std::vector<double> v;
    for (int i = 0; i < nb; ++i)
      for (int j = 0; j <= i; ++j) v.push_back(m(i, j) * fac);
    rows(o, 5, static_cast<long long>(v.size()), [&](long long i) { return e15(v[U(i)]); });
  };
  o += " $OVERLAP\n";
  half(detail::basis_overlap(w));  // Sbas (genSbas_curr; periodic systems: image sum)
  o += " $END\n $DENSITY\n";
  if (kind == 0 || kind == 3) {
    half(density_matrix(w, Spin::AlphaBeta));
  } else {
    half(density_matrix(w, Spin::Alpha));
    half(density_matrix(w, Spin::Beta));
  }
  o += " $END\n";
  if (fock) {
    o += " $FOCK\n";
    half(fock->alpha);
    if (kind == 1) half(fock->beta);
    o += " $END\n";
  }
  o += " $LCAOMO\n";
  auto orb = [&](int row) {
    rows(o, 5, nb, [&](long long ib) { return e15(row < w.basis_coef.rows() ? w.basis_coef(row, static_cast<Eigen::Index>(ib)) : 0.0); });
  };
  if (kind == 0 || kind == 2 || kind == 3) {
    for (int i = 0; i < nmo; ++i) orb(i);
    if (kind == 2)
      for (int i = 0; i < nmo; ++i) orb(i);
  } else {
    for (int i = 0; i < nb; ++i) orb(i);
    for (int i = 0; i < nb; ++i) orb(nb + i);
  }
  o += " $END\n $DIPOLE\n";
  // Dbas = <i|-r|j> (genDbas_curr). Periodic systems: the original writes a Dbas that is partly unfilled (values like
  // 1e-42 among the integrals, see the P6-R ledger); openMTF writes the integrals of the cell's basis functions.
  if (w.cell.dims == 0) {
    const auto D = detail::basis_dipole(w);
    for (int c = 0; c < 3; ++c) half(D[U(c)], -b2a);
  } else {
    const auto D = dipole(B, w.atoms, {0, 0, 0});
    for (int c = 0; c < 3; ++c) half(D[U(c)], b2a);
  }
  o += " $END\n";
  return o;
}

std::string cp2k_overlap_text(const Wavefunction& w) {
  need_basis(w);
  return detail::showmatgau(detail::basis_overlap(w), "Overlap matrix", 1, "1PE14.5E3");
}

std::string vti_text(const GridSpec& g, const Eigen::VectorXd& v) {
  const auto ax = g.axes();
  std::string o = "<?xml version=\"1.0\"?>\n <VTKFile type=\"ImageData\" version=\"0.1\" byte_order=\"LittleEndian\">\n";
  const std::string ext = I(0, 5) + I(g.nx - 1, 5) + I(0, 5) + I(g.ny - 1, 5) + I(0, 5) + I(g.nz - 1, 5);
  o += "  <ImageData WholeExtent=\"" + ext + " \" Origin=\"" + fmt_F(g.org[0], 12, 6) + fmt_F(g.org[1], 12, 6) + fmt_F(g.org[2], 12, 6) +
       " \" Spacing=\"" + fmt_F(ax[0][0], 12, 6) + fmt_F(ax[1][1], 12, 6) + fmt_F(ax[2][2], 12, 6) + " \">\n";
  o += "  <Piece Extent=\"" + ext + " \">\n  <PointData Scalars=\"scalars\">\n";
  o += "  <DataArray Name=\"scalars\" type=\"Float64\" NumberOfComponents=\"1\" Format=\"ascii\">\n";
  rows(o, 4, static_cast<long long>(g.size()), [&](long long i) { return fmt_E(v(static_cast<Eigen::Index>(i)), 14, 6); });
  o += "    </DataArray>\n    </PointData>\n    </Piece>\n    </ImageData>\n </VTKFile>\n";
  return o;
}

std::string vasp_grid_text(const Wavefunction& w, const GridSpec& g, const Eigen::VectorXd& v, const std::string& title) {
  Cell c = w.cell;
  bool zero = true;
  for (double x : c.v[0]) zero = zero && x == 0.0;
  if (zero) {  // all(cellv1==0): grid vectors x counts
    const auto ax = g.axes();
    const int n[3] = {g.nx, g.ny, g.nz};
    for (int k = 0; k < 3; ++k)
      for (int d = 0; d < 3; ++d) c.v[U(k)][U(d)] = ax[U(k)][U(d)] * n[k];
  }
  std::string o = poscar_body(w, c, g.org, title);
  o += "\n" + I(g.nx, 6) + I(g.ny, 6) + I(g.nz, 6) + "\n";
  rows(o, 5, static_cast<long long>(g.size()), [&](long long i) { return fmt_E(v(static_cast<Eigen::Index>(i)), 18, 11); });
  return o;
}

}  // namespace openmtf

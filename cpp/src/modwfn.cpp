// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Main menu 6 (sub.f90 modwfn).
#include "openmtf/modwfn.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <Eigen/Eigenvalues>

#include "showmat.hpp"
#include "str2arr.hpp"
#include "basis_names.hpp"
#include "fortran_fmt.hpp"
#include "gtf_integrals.hpp"
#include "openmtf/gtf.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/matrix_analysis.hpp"
#include "openmtf/errors.hpp"
#include "fortran_io.hpp"
#include "krout.hpp"
#include <sstream>

namespace openmtf {

namespace {

using detail::bastypes;
using detail::type_name;

using detail::fmt_1PE;
using detail::fmt_E;
using detail::fmt_F;
constexpr double au2eV = 27.2113838;

std::string fI(long long v, int w) {
  return detail::fmt_I(v, w);
}
std::string a2(const std::string& s) { return s.size() >= 2 ? s.substr(0, 2) : s + std::string(2 - s.size(), ' '); }

/// showmatgau (util.f90:2071), 5 columns; form "1PE14.5E3" (default) or "f14.8"
std::string showmatgau(const Eigen::MatrixXd& m, const std::string& label, int semi, bool fixed = false) {
  return detail::showmatgau(m, label, semi, fixed ? "f14.8" : "1PE14.5E3");
}

const BasisSet& need_basis(const Wavefunction& w) {
  if (!w.basis) throw std::invalid_argument("This function works only when input file contains basis function information");
  return *w.basis;
}

}  // namespace

std::string list_gtfs(const Wavefunction& w) {
  std::string o;
  double large = 0;
  int il = 0;
  for (int i = 0; i < w.nprims(); ++i) {
    const Primitive& g = w.gtf.prims[static_cast<size_t>(i)];
    o += fI(i + 1, 6) + " Center:" + fI(g.center + 1, 5) + "(" + a2(w.atoms[static_cast<size_t>(g.center)].symbol) + ")   Type: " + type_name(g.type) +
         "   Exponent:" + fmt_E(g.exp, 16, 7) + "\n";
    if (g.exp > large) {
      il = i + 1;
      large = g.exp;
    }
  }
  o += "\n Largest exponent is" + fmt_E(large, 16, 7) + " of GTF" + fI(il, 6) + "\n";
  return o;
}

std::string list_basis_functions(const Wavefunction& w) {
  const BasisSet& B = need_basis(w);
  const auto bt = bastypes(B);
  bool sph = false;
  for (const auto& s : B.shells) sph = sph || s.pure;
  std::string o;
  int ib = 0, k = 0;
  for (size_t is = 0; is < B.shells.size(); ++is) {
    const Shell& s = B.shells[is];
    const int ncon = static_cast<int>(s.exps.size());
    for (int c = 0; c < s.size(); ++c, ++ib) {
      o += " Basis:" + fI(ib + 1, 5) + "   Shell:" + fI(static_cast<long long>(is) + 1, 5) + "   Center:" + fI(s.center + 1, 5) + "(" +
           a2(w.atoms[static_cast<size_t>(s.center)].symbol) + ")   Type:" + type_name(bt[static_cast<size_t>(ib)]);
      if (!sph) {
        o += "  GTF:" + fI(k + 1, 6) + " to" + fI(k + ncon, 6);
        k += ncon;
      }
      o += "\n";
    }
  }
  return o;
}

std::string list_orbitals(const Wavefunction& w) {
  static const char* otype[3] = {"A+B", " A ", " B "};
  std::string o = " Basic information of all orbitals:\n";
  int naorb = 0;
  bool anyb = false;
  for (auto s : w.spin) {
    naorb += s == Spin::Alpha ? 1 : 0;
    anyb = anyb || s == Spin::Beta;
  }
  const int kind = static_cast<int>(w.kind);
  for (int i = 0; i < w.nmo(); ++i) {
    std::string sym = "      ";
    if (!w.orbital_sym.empty()) {
      std::string s4 = w.orbital_sym[static_cast<size_t>(i)];
      s4 = s4.size() >= 4 ? s4.substr(0, 4) : s4 + std::string(4 - s4.size(), ' ');
      sym = "(" + s4 + ")";
    }
    const int t = static_cast<int>(w.spin[static_cast<size_t>(i)]);
    const double e = w.energy[static_cast<size_t>(i)], oc = w.occ[static_cast<size_t>(i)];
    if (kind == 0 || kind == 2 || kind == 3)
      o += " Orb:" + fI(i + 1, 6) + " Ene(au/eV):" + fmt_F(e, 13, 6) + fmt_F(e * au2eV, 13, 4) + " Occ:" + fmt_F(oc, 9, 6) + " Type:" + otype[t] + " " + sym + "\n";
    else if (t == 1)
      o += fI(i + 1, 6) + "         " + " E(au/eV):" + fmt_F(e, 12, 5) + fmt_F(e * au2eV, 13, 4) + " Occ:" + fmt_F(oc, 9, 6) + " Typ:" + otype[t] + " " + sym + "\n";
    else
      o += fI(i + 1, 6) + " (" + fI(i + 1 - naorb, 6) + ")" + " E(au/eV):" + fmt_F(e, 12, 5) + fmt_F(e * au2eV, 13, 4) + " Occ:" + fmt_F(oc, 9, 6) + " Typ:" + otype[t] + " " +
           sym + "\n";
  }
  if (anyb) o += " Note: For beta orbitals, the index in the parenthese shown above is the index counted from the first beta orbital\n";
  return o;
}

std::string orbital_details(const Wavefunction& w, int i) {
  if (i < 1 || i > w.nmo())
    return " Invalid orbital index, should within range of" + fI(1, 5) + " and " + fI(w.nmo(), 5) + "\n";
  const size_t k = static_cast<size_t>(i - 1);
  std::string o = " Occupation number is " + fmt_F(w.occ[k], 12, 7) + "     Energy is" + fmt_F(w.energy[k], 12, 6) + " Hartree\n";
  const int t = static_cast<int>(w.spin[k]);
  if (t == 0) o += " This is a closed-shell orbital\n";
  if (t == 1) o += " This is an alpha orbital\n";
  if (t == 2) o += " This is a beta orbital\n";
  o += " \n";
  for (int j = 0; j < w.nprims(); ++j) {
    const Primitive& g = w.gtf.prims[static_cast<size_t>(j)];
    o += " GTF:" + fI(j + 1, 6) + " Cen:" + fI(g.center + 1, 5) + "(" + a2(w.atoms[static_cast<size_t>(g.center)].symbol) + ") Type: " + type_name(g.type) +
         " Coeff:" + fmt_1PE(w.gtf.coef(static_cast<Eigen::Index>(k), j), 16, 8, 2) + " Exp: " + fmt_1PE(g.exp, 13, 7, 2) + "\n";
  }
  o += " Note: The \"coeff.\" are expansion coefficients of orbitals with respect to GTFs, including normalization constant\n\n";
  if (w.basis) {
    const auto bt = bastypes(*w.basis);
    int ib = 0;
    for (size_t is = 0; is < w.basis->shells.size(); ++is) {
      const Shell& s = w.basis->shells[is];
      for (int c = 0; c < s.size(); ++c, ++ib) {
        const double cv = w.basis_coef(static_cast<Eigen::Index>(k), ib);  // CObasa(:,i) / CObasb(:,i-nbasis): the stacked row
        o += " Basis func:" + fI(ib + 1, 6) + "  Cen:" + fI(s.center + 1, 5) + "(" + a2(w.atoms[static_cast<size_t>(s.center)].symbol) + ") Shell:" +
             fI(static_cast<long long>(is) + 1, 5) + " Type: " + type_name(bt[static_cast<size_t>(ib)]) + " Coeff:" + fmt_F(cv, 12, 8) + "\n";
      }
    }
  }
  o += " Note: The \"coeff.\" are expansion coefficients of orbitals with respect to basis functions, which are normalized functions\n\n";
  return o;
}

std::string coefficient_matrix_text(const Wavefunction& w) {
  const BasisSet& B = need_basis(w);
  const int nb = B.nbasis(), kind = static_cast<int>(w.kind);
  std::string o = " Note: (i,j) element means coefficient of ith basis function in jth orbital\n";
  auto cob = [&](int off) {  // CObasa / CObasb: nbasis x nbasis, column = orbital
    Eigen::MatrixXd C = Eigen::MatrixXd::Zero(nb, nb);
    for (int imo = 0; imo < nb; ++imo)
      if (off + imo < w.basis_coef.rows()) C.col(imo) = w.basis_coef.row(off + imo).transpose();
    return C;
  };
  if (kind == 0 || kind == 2 || kind == 3) {
    o += showmatgau(cob(0), "Coefficient matrix", 0);
  } else {
    o += showmatgau(cob(0), "Alpha coefficient matrix", 0);
    o += showmatgau(cob(nb), "Beta coefficient matrix", 0);
  }
  return o;
}

std::string density_matrix_text(const Wavefunction& w) {
  need_basis(w);
  const int kind = static_cast<int>(w.kind);
  const Eigen::MatrixXd P = density_matrix(w, Spin::AlphaBeta), S = detail::basis_overlap(w);
  std::string o = showmatgau(P, "Total density matrix", 1);
  double tr = 0;
  for (Eigen::Index i = 0; i < P.rows(); ++i) tr = tr + P(i, i);
  o += "\n Trace of density matrix:" + fmt_F(tr, 14, 6) + "\n";
  o += " Trace of density matrix multiplied by overlap matrix:" + fmt_F((P.array() * S.array()).sum(), 14, 6) + "\n";
  if (kind == 1 || kind == 2 || kind == 4) {
    const Eigen::MatrixXd Pa = density_matrix(w, Spin::Alpha), Pb = density_matrix(w, Spin::Beta);
    double sa = 0, sb = 0;
    for (Eigen::Index i = 0; i < Pa.rows(); ++i) {
      sa = sa + Pa(i, i);
      sb = sb + Pb(i, i);
    }
    o += " \n" + showmatgau(Pa - Pb, "Spin density matrix", 1);
    o += " \n" + showmatgau(Pa, "Alpha density matrix", 1);
    o += " \n" + showmatgau(Pb, "Beta density matrix", 1);
    o += " \n Trace of alpha and beta density matrix:" + fmt_F(sa, 14, 6) + fmt_F(sb, 14, 6) + "\n";
    o += " Trace of density matrix multiplied by overlap matrix:\n Alpha:" + fmt_F((Pa.array() * S.array()).sum(), 14, 6) + "     Beta:" +
         fmt_F((Pb.array() * S.array()).sum(), 14, 6) + "\n";
  }
  return o;
}

std::string integral_matrix_text(const Wavefunction& w, int type) {
  need_basis(w);
  std::string o;
  const char* xyz[3] = {"X", "Y", "Z"};
  if (type == 1) {
    const Eigen::MatrixXd S = detail::basis_overlap(w);
    o += showmatgau(S, "Overlap matrix", 1);
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(S);
    o += " \n Eigenvalues:\n";
    const auto& ev = es.eigenvalues();
    for (Eigen::Index i = 0; i < ev.size(); i += 6) {
      for (Eigen::Index j = i; j < std::min<Eigen::Index>(ev.size(), i + 6); ++j) o += fmt_F(ev[j], 12, 8);
      o += "\n";
    }
  } else if (type == 2) {
    const auto D = detail::basis_dipole(w);
    for (int c = 0; c < 3; ++c) o += " \n" + showmatgau(D[static_cast<size_t>(c)], std::string("Electric dipole moment matrix (") + xyz[c] + " component)", 1);
  } else if (type == 3) {
    const auto M = detail::basis_magnetic(w);
    for (int c = 0; c < 3; ++c) o += " \n" + showmatgau(M[static_cast<size_t>(c)], std::string("Magnetic dipole moment matrix (") + xyz[c] + " component)", 0);
  } else if (type == 4) {
    const auto V = detail::basis_velocity(w);
    for (int c = 0; c < 3; ++c) o += " \n" + showmatgau(V[static_cast<size_t>(c)], std::string("Velocity matrix (") + xyz[c] + " component)", 0);
  } else if (type == 5) {
    o += " \n" + showmatgau(detail::basis_kinetic(w), "Kinetic energy matrix", 1);
  } else if (type >= 6 && type <= 8) {
    const auto M = detail::basis_multipoles(w);
    static const char* q[6] = {"XX", "YY", "ZZ", "XY", "YZ", "XZ"};
    static const char* oc[10] = {"XXX", "YYY", "ZZZ", "YZZ", "XZZ", "XXZ", "YYZ", "XXY", "XYY", "XYZ"};
    static const char* hx[15] = {"XXXX", "YYYY", "ZZZZ", "XXXY", "XXXZ", "YYYX", "YYYZ", "ZZZX", "ZZZY", "XXYY", "XXZZ", "YYZZ", "XXYZ", "YYXZ", "ZZXY"};
    const int n = type == 6 ? 6 : type == 7 ? 10 : 15, off = type == 6 ? 3 : type == 7 ? 9 : 19;
    const std::string nm = type == 6 ? "Quadrupole" : type == 7 ? "Octopole" : "Hexadecapole";
    for (int c = 0; c < n; ++c) {
      if (c > 0) o += " \n";
      o += showmatgau(M[static_cast<size_t>(off + c)], nm + " moment matrix (" + (type == 6 ? q[c] : type == 7 ? oc[c] : hx[c]) + " component)", 1);
    }
  } else {
    throw std::invalid_argument("integral matrix type must be 1-8");
  }
  return o;
}

FockMatrices fock_from_orbitals(const Wavefunction& w, std::string* note) {
  const BasisSet& B = need_basis(w);
  const int kind = static_cast<int>(w.kind);
  if (kind == 3 || kind == 4) throw std::invalid_argument("Fock/KS matrix is only available for single-determinant wavefunction");
  const int nb = B.nbasis();
  long nzero = 0;
  for (double e : w.energy) nzero += e == 0.0 ? 1 : 0;
  if (nzero > 0) {
    if (nzero == nb)
      throw std::invalid_argument("All orbital energies are zero, hence Fock/KS matrix cannot be generated based on orbital energies and expansion coefficients");
    throw std::invalid_argument(std::to_string(nzero) + " orbital energies are zero, hence Fock/KS matrix cannot be generated based on orbital energies and expansion coefficients");
  }
  const Eigen::MatrixXd S = detail::basis_overlap(w);
  if (note) *note += " Generating Fock/KS matrix based on orbital energies, expansion coefficients and overlap matrix...\n";
  auto one = [&](int off) {
    Eigen::MatrixXd C(nb, nb);  // CObasa / CObasb: column = orbital
    for (int imo = 0; imo < nb; ++imo) C.col(imo) = w.basis_coef.row(off + imo).transpose();
    const Eigen::MatrixXd Ci = detail::invmat_krout(C);
    Eigen::MatrixXd T = S * C;
    for (int imo = 0; imo < nb; ++imo) T.col(imo) *= w.energy[static_cast<size_t>(off + imo)];
    return Eigen::MatrixXd(T * Ci);
  };
  FockMatrices f;
  f.alpha = one(0);
  if (kind == 1) f.beta = one(nb);
  if (note) *note += " Fock/KS matrix has been successfully generated!\n";
  return f;
}

namespace {
/// list-directed read of n reals starting at the current position (records may hold any number of items)
bool read_reals(std::istream& in, std::vector<double>& v, size_t n) {
  v.clear();
  std::string line;
  while (v.size() < n && std::getline(in, line)) {
    for (auto t : detail::tokens(line)) {
      double x;
      if (!detail::parse_fortran_real(t, x)) return false;
      v.push_back(x);
      if (v.size() == n) break;
    }
  }
  return v.size() == n;
}
Eigen::MatrixXd lower_to_full(const std::vector<double>& v, int nb) {
  Eigen::MatrixXd F(nb, nb);
  size_t k = 0;
  for (int i = 0; i < nb; ++i)
    for (int j = 0; j <= i; ++j) F(i, j) = v[k++];
  for (int i = 0; i < nb; ++i)
    for (int j = i + 1; j < nb; ++j) F(i, j) = F(j, i);
  return F;
}
bool skip_to(std::istream& in, const std::string& label) {  // loclabel, then the caller skips that line
  std::string line;
  std::streampos pos = in.tellg();
  while (std::getline(in, line)) {
    if (line.find(label) != std::string::npos) {
      in.clear();
      in.seekg(pos);
      std::getline(in, line);
      return true;
    }
    pos = in.tellg();
  }
  return false;
}

bool blank(const std::string& line) {
  return line.find_first_not_of(" \t\r\n") == std::string::npos;
}

std::vector<std::string> read_text_lines(const std::string& path) {
  std::ifstream in(path);
  if (!in) throw std::invalid_argument("Unable to find this file! (" + path + ")");
  std::vector<std::string> lines;
  for (std::string line; std::getline(in, line);) lines.push_back(line);
  return lines;
}

Eigen::MatrixXd parse_orca_matrix(const std::vector<std::string>& lines, std::size_t title, int nb) {
  Eigen::MatrixXd m = Eigen::MatrixXd::Zero(nb, nb);
  std::size_t row = title + 1;
  constexpr int ncol = 6;
  for (int first = 0; first < nb; first += ncol) {
    while (row < lines.size() && blank(lines[row])) ++row;
    if (row >= lines.size()) throw std::runtime_error("incomplete ORCA Fock matrix");
    ++row;  // column-number header
    const int last = std::min(nb, first + ncol);
    for (int i = 0; i < nb; ++i) {
      while (row < lines.size() && blank(lines[row])) ++row;
      if (row >= lines.size()) throw std::runtime_error("incomplete ORCA Fock matrix");
      std::istringstream ss(lines[row++]);
      int marker = 0;
      if (!(ss >> marker)) throw std::runtime_error("invalid ORCA Fock matrix row");
      for (int j = first; j < last; ++j) {
        std::string token;
        double value = 0.0;
        if (!(ss >> token) || !detail::parse_fortran_real(token, value))
          throw std::runtime_error("invalid ORCA Fock matrix element");
        m(i, j) = value;
      }
    }
  }
  return m;
}

std::vector<int> orca_basis_permutation(const BasisSet& b) {
  std::vector<int> p;
  int off = 0;
  for (const auto& s : b.shells) {
    if (s.l == 1 && s.size() == 3) {
      p.push_back(off + 1);
      p.push_back(off + 2);
      p.push_back(off);
    } else {
      for (int i = 0; i < s.size(); ++i) p.push_back(off + i);
    }
    off += s.size();
  }
  return p;
}

void reorder_orca_matrix(const BasisSet& b, Eigen::MatrixXd& m) {
  const auto p = orca_basis_permutation(b);
  const Eigen::MatrixXd old = m;
  for (int i = 0; i < m.rows(); ++i)
    for (int j = 0; j < m.cols(); ++j) m(i, j) = old(p[static_cast<std::size_t>(i)], p[static_cast<std::size_t>(j)]);
  int off = 0;
  for (const auto& s : b.shells) {
    if (s.pure && s.l == 3) {
      for (int k : {5, 6}) {
        m.row(off + k) *= -1.0;
        m.col(off + k) *= -1.0;
      }
    } else if (s.pure && (s.l == 4 || s.l == 5)) {
      for (int k : {5, 6, 7, 8}) {
        m.row(off + k) *= -1.0;
        m.col(off + k) *= -1.0;
      }
    }
    off += s.size();
  }
}

Eigen::MatrixXd parse_cp2k_csr(const std::string& path, int nb) {
  std::ifstream in(path);
  if (!in) throw std::invalid_argument("Unable to find this file! (" + path + ")");
  Eigen::MatrixXd m = Eigen::MatrixXd::Zero(nb, nb);
  std::string line;
  while (std::getline(in, line)) {
    if (blank(line)) continue;
    std::istringstream ss(line);
    int i = 0, j = 0;
    std::string token;
    double value = 0.0;
    if (!(ss >> i >> j >> token) || !detail::parse_fortran_real(token, value))
      throw std::runtime_error("invalid CP2K CSR matrix line");
    if (i < 1 || i > nb || j < 1 || j > nb) throw std::runtime_error("CP2K CSR matrix index out of range");
    m(i - 1, j - 1) = value;
  }
  for (int i = 0; i < nb; ++i)
    for (int j = i; j < nb; ++j) m(j, i) = m(i, j);
  return m;
}

std::vector<int> cp2k_basis_permutation(const BasisSet& b) {
  std::vector<int> p;
  int off = 0;
  for (const auto& s : b.shells) {
    std::vector<int> local;
    if (s.l == 0) {
      local = {0};
    } else if (s.l == 1) {
      local = {2, 0, 1};
    } else if (!s.pure) {
      throw Unsupported("CP2K CSR reordering for Cartesian shells with l >= 2 is not implemented");
    } else if (s.l == 2) {
      local = {2, 3, 1, 4, 0};
    } else if (s.l == 3) {
      local = {3, 4, 2, 5, 1, 6, 0};
    } else if (s.l == 4) {
      local = {4, 5, 3, 6, 2, 7, 1, 8, 0};
    } else if (s.l == 5) {
      local = {5, 6, 4, 7, 3, 8, 2, 9, 1, 10, 0};
    } else {
      throw Unsupported("CP2K CSR reordering for angular momentum higher than h is not implemented");
    }
    for (int i : local) p.push_back(off + i);
    off += s.size();
  }
  return p;
}

void reorder_cp2k_matrix(const BasisSet& b, Eigen::MatrixXd& m) {
  const auto p = cp2k_basis_permutation(b);
  const Eigen::MatrixXd old = m;
  for (int i = 0; i < m.rows(); ++i)
    for (int j = 0; j < m.cols(); ++j) m(i, j) = old(p[static_cast<std::size_t>(i)], p[static_cast<std::size_t>(j)]);
}
}  // namespace

FockMatrices load_fock_file(const Wavefunction& w, const std::string& path, std::string* note,
                            const std::string& beta_path) {
  const BasisSet& B = need_basis(w);
  const int nb = B.nbasis(), kind = static_cast<int>(w.kind);
  const bool unres = kind == 1 || kind == 4;
  std::ifstream in(path);
  if (!in) throw std::invalid_argument("Unable to find this file! (" + path + ")");
  bool orca = false;
  {
    std::string line;
    std::ifstream probe(path);
    for (int i = 0; i < 200 && std::getline(probe, line); ++i)
      if (line.find("O   R   C   A") != std::string::npos) orca = true;
  }
  std::string msg;
  FockMatrices f;
  if (orca) {
    const auto lines = read_text_lines(path);
    std::size_t alpha = std::string::npos, beta = std::string::npos;
    for (std::size_t i = 0; i < lines.size(); ++i) {
      if (lines[i].find("Fock matrix for operator 0") != std::string::npos) alpha = i;
      if (lines[i].find("Fock matrix for operator 1") != std::string::npos) beta = i;
    }
    if (alpha == std::string::npos) throw std::invalid_argument("Unable to locate \"Fock matrix for operator 0\" in this file!");
    msg += "This file is recognized as an ORCA output file\n";
    msg += unres ? "Loading alpha Fock/KS matrix (Fock matrix for operator 0)...\n"
                 : "Loading Fock/KS matrix (Fock matrix for operator 0)...\n";
    f.alpha = parse_orca_matrix(lines, alpha, nb);
    reorder_orca_matrix(B, f.alpha);
    if (unres) {
      if (beta == std::string::npos) throw std::invalid_argument("Unable to locate \"Fock matrix for operator 1\" in this file!");
      msg += "Loading beta Fock/KS matrix (Fock matrix for operator 1)...\n";
      f.beta = parse_orca_matrix(lines, beta, nb);
      reorder_orca_matrix(B, f.beta);
    }
    msg += "Fock/KS matrix has been loaded successfully!\n";
    if (note) *note += msg;
    return f;
  }
  if (path.find(".csr") != std::string::npos) {
    if (unres && beta_path.empty())
      throw Unsupported("unrestricted CP2K CSR input requires a separate beta matrix path");
    msg += "Loading CP2K KS matrix...\n";
    f.alpha = parse_cp2k_csr(path, nb);
    reorder_cp2k_matrix(B, f.alpha);
    if (unres) {
      msg += "Loading beta CP2K KS matrix...\n";
      f.beta = parse_cp2k_csr(beta_path, nb);
      reorder_cp2k_matrix(B, f.beta);
    }
    msg += "Fock/KS matrix has been loaded successfully!\n";
    if (note) *note += msg;
    return f;
  }
  const size_t ntri = static_cast<size_t>(nb) * static_cast<size_t>(nb + 1) / 2;
  const bool is47 = path.find(".47") != std::string::npos, ismwfn = path.find(".mwfn") != std::string::npos;
  if (is47) {
    msg += unres ? " Trying to load alpha Fock/KS matrix from .47 file...\n" : " Trying to load Fock/KS matrix from .47 file...\n";
    if (!skip_to(in, "$FOCK")) throw std::invalid_argument("Unable to find $FOCK field in this file!");
  } else if (ismwfn) {
    msg += unres ? " Trying to load alpha Fock/KS matrix from .mwfn file...\n" : " Trying to load Fock/KS matrix from .mwfn file...\n";
    if (!skip_to(in, "1-e Hamiltonian matrix")) throw std::invalid_argument("Unable to find 1-e Hamiltonian matrix in this file!");
  }
  std::vector<double> v;
  if (!read_reals(in, v, ntri)) throw ParseError(path, 0, "cannot read the lower triangle of the Fock/KS matrix");
  f.alpha = lower_to_full(v, nb);
  if (unres) {
    msg += " Trying to load beta Fock/KS matrix from the file...\n";
    if (ismwfn) skip_to(in, "Beta 1-e Hamiltonian matrix");
    if (read_reals(in, v, ntri)) {
      f.beta = lower_to_full(v, nb);
    } else {
      msg += " Warning: Unable to load Fock/KS matrix of beta spin! Now the beta Fock/KS matrix has been set to alpha Fock/KS instead\n";
      f.beta = f.alpha;
    }
  }
  msg += " Fock/KS matrix has been loaded successfully!\n";
  if (note) *note += msg;
  return f;
}

std::string fock_matrix_text(const Wavefunction& w, const FockMatrices& f) {
  const int kind = static_cast<int>(w.kind);
  std::string o = " \n";
  if (kind == 0 || kind == 2) {
    o += showmatgau(f.alpha, "Fock/KS matrix", 1);
  } else if (kind == 1) {
    o += showmatgau(f.alpha, "Fock/KS matrix of alpha spin", 1);
    o += " \n" + showmatgau(f.beta, "Fock/KS matrix of beta spin", 1);
  }
  return o;
}

namespace {

using detail::str2arr;

/// Orbital selection of 26/27/28: "0..." = all orbitals, otherwise str2arr with range check
std::vector<int> orbital_selection(const Wavefunction& w, const std::string& t) {
  std::vector<int> v;
  if (!t.empty() && t[0] == '0') {
    for (int i = 1; i <= w.nmo(); ++i) v.push_back(i);
    return v;
  }
  v = str2arr(t);
  for (int i : v)
    if (i < 1 || i > w.nmo()) throw std::invalid_argument("One or more orbital indices exceeded valid range!");
  return v;
}

void updatenelec(Wavefunction& w) { w.declared_electrons.reset(); }

double first_real(const std::string& t) {  // list-directed read of one real
  const auto tk = detail::tokens(t);
  double x;
  if (tk.empty() || !detail::parse_fortran_real(tk[0], x)) throw std::invalid_argument("cannot read a number from \"" + t + "\"");
  return x;
}

void check_gtf(const Wavefunction& w, int i) {
  if (i < 1 || i > w.nprims()) throw std::invalid_argument("GTF index out of range");
}

std::string type_letter(int t) {  // type2ang for Cartesian types; spherical types by their name (fix of the original)
  if (t < 0) return std::string(1, type_name(t)[0]);
  const int l = gtf_l(t);
  return std::string(1, "SPDFGH"[l]);
}

bool type_matches(int t, const std::string& sel) {
  std::string nm = type_name(t);
  while (!nm.empty() && nm.back() == ' ') nm.pop_back();
  return nm == sel || type_letter(t) == sel;
}

std::string wfntype_note(int k) {
  if (k == 3) return " Note: Now the wavefunction is recognized as a restricted multiconfiguration wavefunction\n";
  return " Note: Now the wavefunction is recognized as an unrestricted multiconfiguration wavefunction\n";
}

}  // namespace

void enter_modwfn(Wavefunction& w) { updatenelec(w); }

std::string wfn_keep_gtfs_of_atoms(Wavefunction& w, const std::string& atoms, bool exclude) {
  const auto list = str2arr(atoms);
  std::vector<char> in(static_cast<size_t>(w.natoms()) + 1, 0);
  for (int a : list)
    if (a >= 1 && a <= w.natoms()) in[static_cast<size_t>(a)] = 1;
  std::vector<int> keep;
  for (int i = 0; i < w.nprims(); ++i) {
    const bool sel = in[static_cast<size_t>(w.gtf.prims[static_cast<size_t>(i)].center + 1)] != 0;
    if (sel != exclude) keep.push_back(i);
  }
  const int np = w.nprims(), nk = static_cast<int>(keep.size());
  std::vector<Primitive> p;
  Eigen::MatrixXd c(w.gtf.coef.rows(), nk);
  for (int k = 0; k < nk; ++k) {
    p.push_back(w.gtf.prims[static_cast<size_t>(keep[static_cast<size_t>(k)])]);
    c.col(k) = w.gtf.coef.col(keep[static_cast<size_t>(k)]);
  }
  w.gtf.prims = p;
  w.gtf.coef = c;
  return " Done," + fI(np - nk, 8) + " GTFs have been discarded," + fI(nk, 8) + " GTFs reserved\n";
}

std::string wfn_swap_gtfs(Wavefunction& w, int i, int j, int what) {
  check_gtf(w, i);
  check_gtf(w, j);
  Primitive& a = w.gtf.prims[static_cast<size_t>(i - 1)];
  Primitive& b = w.gtf.prims[static_cast<size_t>(j - 1)];
  if (what == 1) std::swap(a, b);
  else if (what == 2) std::swap(a.center, b.center);
  else if (what == 3) std::swap(a.type, b.type);
  else if (what == 4) std::swap(a.exp, b.exp);
  if (what == 1 || what == 5) w.gtf.coef.col(i - 1).swap(w.gtf.coef.col(j - 1));
  return " Exchanging finished!\n";
}

std::string wfn_set_gtf_center(Wavefunction& w, int gtf, int center) {
  check_gtf(w, gtf);
  if (center <= w.natoms() && center > 0) {
    w.gtf.prims[static_cast<size_t>(gtf - 1)].center = center - 1;
    return " Done!\n";
  }
  return " Error: The center index should >0 and <=" + fI(w.natoms(), 7) + "\n";
}

std::string wfn_set_gtf_type(Wavefunction& w, int gtf, const std::string& name) {
  check_gtf(w, gtf);
  for (int t = 1; t <= kMaxGtfType; ++t)
    if (std::string(gtf_name(t)) == name) {
      w.gtf.prims[static_cast<size_t>(gtf - 1)].type = t;
      return " Done!\n";
    }
  return " Error: Cannot recognize this type\n";
}

std::string wfn_set_gtf_exponent(Wavefunction& w, int gtf, double exp) {
  check_gtf(w, gtf);
  w.gtf.prims[static_cast<size_t>(gtf - 1)].exp = exp;
  return " Done!\n";
}

std::string wfn_set_gtf_coefficient(Wavefunction& w, int gtf, int orbital, double value) {
  if (gtf <= w.nprims() && gtf > 0 && orbital <= w.nmo() && orbital > 0) {
    w.gtf.coef(orbital - 1, gtf - 1) = value;
    return " Done!\n";
  }
  return " Error: The index of the GTF or orbital exceeded valid range!\n";
}

std::string wfn_set_coefficients(Wavefunction& w, int mode, const std::string& indices, const std::string& atoms, const std::string& type,
                                 const std::string& orbitals, double value) {
  if (mode == 2) need_basis(w);
  std::vector<int> center, ftype;
  if (mode == 1) {
    for (const auto& g : w.gtf.prims) {
      center.push_back(g.center + 1);
      ftype.push_back(g.type);
    }
  } else {
    ftype = bastypes(*w.basis);
    for (const auto& s : w.basis->shells)
      for (int k = 0; k < s.size(); ++k) center.push_back(s.center + 1);
  }
  const int n = static_cast<int>(center.size());
  std::vector<char> sel(static_cast<size_t>(n), 1);
  if (!indices.empty()) {
    const auto v = str2arr(indices);
    for (int i = 1; i <= n; ++i)
      if (std::find(v.begin(), v.end(), i) == v.end()) sel[static_cast<size_t>(i - 1)] = 0;
  }
  if (!atoms.empty()) {
    const auto v = str2arr(atoms);
    for (int i = 1; i <= n; ++i)
      if (std::find(v.begin(), v.end(), center[static_cast<size_t>(i - 1)]) == v.end()) sel[static_cast<size_t>(i - 1)] = 0;
  }
  if (!type.empty()) {
    const bool neg = type[0] == '-';
    const std::string t = neg ? type.substr(1) : type;
    for (int i = 0; i < n; ++i) {
      const bool m = type_matches(ftype[static_cast<size_t>(i)], t);
      if (neg ? m : !m) sel[static_cast<size_t>(i)] = 0;
    }
  }
  long nsel = 0;
  for (char c : sel) nsel += c;
  std::string o = std::string(" Coefficient of") + fI(nsel, 8) + (mode == 1 ? " GTFs have been selected\n" : " basis functions have been selected\n");
  std::vector<int> orbs;
  if (orbitals.empty())
    for (int i = 1; i <= w.nmo(); ++i) orbs.push_back(i);
  else
    orbs = str2arr(orbitals);
  for (int i = 0; i < n; ++i) {
    if (!sel[static_cast<size_t>(i)]) continue;
    for (int io : orbs) {
      if (io < 1 || io > (mode == 1 ? w.nmo() : static_cast<int>(w.basis_coef.rows()))) throw std::invalid_argument("orbital index out of range");
      if (mode == 1) w.gtf.coef(io - 1, i) = value;
      else w.basis_coef(io - 1, i) = value;
    }
  }
  return o + " Done!\n";
}

std::string wfn_fod(Wavefunction& w, const std::vector<int>& orbitals) {
  double fod = 0;
  const double nelec = w.n_electrons();
  if (w.kind == WfnKind::RestrictedMC) {
    const long ih = std::lround(nelec / 2);
    for (int i : orbitals) {
      double& n = w.occ[static_cast<size_t>(i - 1)];
      if (i <= ih) n = 2 - n;
      fod += n;
    }
  } else {
    int it = w.nmo();  // the last alpha orbital (0 when there is none)
    for (; it >= 1; --it)
      if (w.spin[static_cast<size_t>(it - 1)] == Spin::Alpha) break;
    const long na = std::lround(w.n_alpha()), nb = std::lround(w.n_beta());
    for (int i : orbitals) {
      double& n = w.occ[static_cast<size_t>(i - 1)];
      if (i <= it) {
        if (i <= na) n = 1 - n;
      } else if (i - it <= nb) {
        n = 1 - n;
      }
      fod += n;
    }
  }
  std::string o = " Done!\n";
  if (!w.edf.empty()) {
    w.edf.clear();
    w.edf_core_electrons.clear();
    w.edf_source.clear();
    o += "\n NOTE: EDF information has been removed to avoid their unexpected influence on subsequent calculation of electron density (corresponding to FOD in the present context)\n";
  }
  o += (static_cast<int>(orbitals.size()) == w.nmo() ? " N_FOD is" : " Sum of occupation numbers of selected orbitals:") + detail::fmt_F(fod, 12, 6) + "\n";
  return o;
}

std::string wfn_fod_all(Wavefunction& w) {
  std::vector<int> all;
  for (int i = 1; i <= w.nmo(); ++i) all.push_back(i);
  std::string o = wfn_fod(w, all);
  if (w.basis) o += " Updating density matrix...\n Density matrix has been updated\n";  // genP
  return o;
}

std::string wfn_set_occupations(Wavefunction& w, const std::string& orbitals, const std::string& value, const Wavefunction& initial) {
  const int kind = static_cast<int>(w.kind);
  std::string o;
  if (orbitals.find("noa") != std::string::npos || orbitals.find("nob") != std::string::npos) {
    const bool a = orbitals.find("noa") != std::string::npos;
    for (int i = 0; i < w.nmo(); ++i)
      if (w.spin[static_cast<size_t>(i)] == (a ? Spin::Alpha : Spin::Beta)) w.occ[static_cast<size_t>(i)] = 0;
    return a ? " Done, occupancy of all alpha orbitals has been set to zero\n" : " Done, occupancy of all beta orbitals has been set to zero\n";
  }
  const auto sel = orbital_selection(w, orbitals);
  if (value.find("odd") != std::string::npos) {
    if (kind != 3)
      return " Error: This function is usable only when the wavefunction is represented in terms of spatial (spinless) natural orbitals\n";
    double odd = 0;
    for (int i : sel) {
      double& n = w.occ[static_cast<size_t>(i - 1)];
      n = std::min(2 - n, n);
      odd = odd + n;
    }
    o += " Done!\n Sum of occupation numbers of selected orbitals:" + fmt_F(odd, 12, 6) + "\n";
    if (!w.edf.empty()) {
      w.edf.clear();
      w.edf_core_electrons.clear();
      w.edf_source.clear();
      o += "\n NOTE: EDF information has been removed to avoid their unexpected influence on subsequent calculation of electron density (corresponding to odd electron density in the present context)\n";
    }
  } else if (value.find("fod") != std::string::npos) {
    o += wfn_fod(w, sel);
  } else if (value.find('i') != std::string::npos) {
    for (int i : sel) w.occ[static_cast<size_t>(i - 1)] = initial.occ[static_cast<size_t>(i - 1)];
    o += " The occupation numbers have been recovered\n";
  } else if (!value.empty() && (value[0] == '+' || value[0] == '-' || value[0] == '*' || value[0] == '/')) {
    const double x = first_real(value.substr(1));
    for (int i : sel) {
      double& n = w.occ[static_cast<size_t>(i - 1)];
      if (value[0] == '+') n = n + x;
      if (value[0] == '-') n = n - x;
      if (value[0] == '*') n = n * x;
      if (value[0] == '/') n = n / x;
    }
    o += " Done!\n";
  } else {
    const double x = first_real(value);
    for (int i : sel) w.occ[static_cast<size_t>(i - 1)] = x;
    o += " Done!\n";
  }
  updatenelec(w);
  bool frac = false;
  for (double n : w.occ) frac = frac || n != std::trunc(n);
  if (frac) {
    if (kind == 0 || kind == 2) {
      if (kind == 2) std::fill(w.spin.begin(), w.spin.end(), Spin::AlphaBeta);
      w.kind = WfnKind::RestrictedMC;
      o += wfntype_note(3);
    } else if (kind == 1) {
      w.kind = WfnKind::UnrestrictedMC;
      o += wfntype_note(4);
    }
  }
  return o;
}

std::string wfn_set_orbital_types(Wavefunction& w, const std::string& orbitals, int type) {
  for (int i : orbital_selection(w, orbitals)) w.spin[static_cast<size_t>(i - 1)] = static_cast<Spin>(type);
  updatenelec(w);
  std::string o = " Done!\n";
  bool all0 = true, any0 = false, all_not0 = true, all_not2 = true, allint = true, anyfrac = false;
  for (int i = 0; i < w.nmo(); ++i) {
    const int t = static_cast<int>(w.spin[static_cast<size_t>(i)]);
    all0 = all0 && t == 0;
    any0 = any0 || t == 0;
    all_not0 = all_not0 && t != 0;
    all_not2 = all_not2 && t != 2;
    const double n = w.occ[static_cast<size_t>(i)];
    const bool isint = n == std::round(n);
    allint = allint && isint;
    anyfrac = anyfrac || !isint;
  }
  if (all0) {
    w.kind = allint ? WfnKind::RestrictedSD : WfnKind::RestrictedMC;
    o += allint ? " Note: Now the wavefunction is recognized as a restricted closed-shell single-determinant wavefunction\n"
                : " Note: Now the wavefunction is recognized as a restricted multiconfiguration wavefunction\n";
  } else if (anyfrac && all_not0) {
    w.kind = WfnKind::UnrestrictedMC;
    o += " Note: Now the wavefunction is recognized as an unrestricted multiconfiguration wavefunction\n";
  } else if (allint && all_not0) {
    w.kind = WfnKind::UnrestrictedSD;
    o += " Note: Now the wavefunction is recognized as an unrestricted single-determinant wavefunction\n";
  } else if (allint && any0 && all_not2) {
    w.kind = WfnKind::RestrictedOpenShell;
    o += " Note: Now the wavefunction is recognized as a restricted open-shell wavefunction\n";
  } else {
    o += " Warning: The type of present wavefunction cannot be identified! You need to reset orbital types\n";
  }
  return o;
}

std::string wfn_set_energies(Wavefunction& w, const std::string& orbitals, int op, double value, const Wavefunction& initial) {
  for (int i : orbital_selection(w, orbitals)) {
    double& e = w.energy[static_cast<size_t>(i - 1)];
    if (op == 0) e = initial.energy[static_cast<size_t>(i - 1)];
    else if (op == 1) e = value / au2eV;
    else if (op == 2) e = e + value / au2eV;
    else if (op == 3) e = e - value / au2eV;
    else if (op == 4) e = e * value;
    else if (op == 5) e = e / value;
  }
  return " Done!\n";
}

std::string wfn_swap_orbitals(Wavefunction& w, int i, int j) {
  if (i < 1 || i > w.nmo() || j < 1 || j > w.nmo()) throw std::invalid_argument("orbital index out of range");
  if (w.spin[static_cast<size_t>(i - 1)] != w.spin[static_cast<size_t>(j - 1)])
    return " Error: In order to alter information, the two orbitals must have the same type!\n";
  std::swap(w.energy[static_cast<size_t>(i - 1)], w.energy[static_cast<size_t>(j - 1)]);
  std::swap(w.occ[static_cast<size_t>(i - 1)], w.occ[static_cast<size_t>(j - 1)]);  // the original writes the energy here (bug, fixed)
  w.gtf.coef.row(i - 1).swap(w.gtf.coef.row(j - 1));
  if (w.basis && w.basis_coef.rows() >= std::max(i, j)) w.basis_coef.row(i - 1).swap(w.basis_coef.row(j - 1));
  if (!w.orbital_sym.empty()) {
    // MOsym is not exchanged by the original
  }
  return " Done!\n";
}

std::string wfn_exchange_energies_occupations(Wavefunction& w, int unit) {
  const std::vector<double> occ = w.occ;
  for (size_t i = 0; i < w.occ.size(); ++i) {
    if (unit == 1) w.occ[i] = w.energy[i] * au2eV;
    else if (unit == 2) w.occ[i] = w.energy[i];
  }
  w.energy = occ;
  std::string o = " Orbital energies and occupation numbers have been exchanged with each other\n";
  bool frac = false;
  for (double n : w.occ) frac = frac || n != std::trunc(n);
  const int kind = static_cast<int>(w.kind);
  if (frac) {
    if (kind == 0) {
      w.kind = WfnKind::RestrictedMC;
      o += wfntype_note(3);
    } else if (kind == 1 || kind == 2) {
      w.kind = WfnKind::UnrestrictedMC;
      o += wfntype_note(4);
    }
  }
  updatenelec(w);
  return o;
}

std::string wfn_translate(Wavefunction& w, const Vec3& v, bool angstrom) {
  const Vec3 t = angstrom ? Vec3{v[0] / kBohrToAngstrom, v[1] / kBohrToAngstrom, v[2] / kBohrToAngstrom} : v;
  for (auto& a : w.atoms)
    for (int k = 0; k < 3; ++k) a.xyz_bohr[static_cast<size_t>(k)] = a.xyz_bohr[static_cast<size_t>(k)] + t[static_cast<size_t>(k)];
  return "";
}

std::string wfn_translate_duplicate(Wavefunction& w, const Vec3& v, bool angstrom, int copies) {
  const Vec3 t = angstrom ? Vec3{v[0] / kBohrToAngstrom, v[1] / kBohrToAngstrom, v[2] / kBohrToAngstrom} : v;
  const double na = w.n_alpha(), nb = w.n_beta();
  const auto atoms = w.atoms;
  const auto prims = w.gtf.prims;
  const Eigen::MatrixXd co = w.gtf.coef;
  const int nc = static_cast<int>(atoms.size()), np = static_cast<int>(prims.size());
  w.atoms.clear();
  w.gtf.prims.clear();
  w.gtf.coef.resize(co.rows(), static_cast<Eigen::Index>(np) * (copies + 1));
  for (int d = 0; d <= copies; ++d) {
    for (Atom a : atoms) {
      for (int k = 0; k < 3; ++k) a.xyz_bohr[static_cast<size_t>(k)] = a.xyz_bohr[static_cast<size_t>(k)] + t[static_cast<size_t>(k)] * d;
      w.atoms.push_back(a);
    }
    for (Primitive p : prims) {
      p.center += nc * d;
      w.gtf.prims.push_back(p);
    }
    w.gtf.coef.middleCols(static_cast<Eigen::Index>(np) * d, np) = co;
  }
  w.declared_electrons = std::array<double, 2>{na * (copies + 1), nb * (copies + 1)};
  return "";
}

namespace {
void rotate_orbital(Wavefunction& w, int orb) {
  const Eigen::RowVectorXd org = w.gtf.coef.row(orb - 1);
  for (int i = 0; i < w.nprims(); ++i) {
    const Primitive& gi = w.gtf.prims[static_cast<size_t>(i)];
    const GtfPowers p = gtf_powers(gi.type);
    for (int j = 0; j < w.nprims(); ++j) {
      const Primitive& gj = w.gtf.prims[static_cast<size_t>(j)];
      const GtfPowers q = gtf_powers(gj.type);
      if (q.ix == p.iz && q.iy == p.ix && q.iz == p.iy && gj.exp == gi.exp && gj.center == gi.center) w.gtf.coef(orb - 1, j) = org[i];
    }
  }
  if (w.basis && orb <= w.basis_coef.rows()) {
    const auto bt = bastypes(*w.basis);
    const Eigen::RowVectorXd cb = w.basis_coef.row(orb - 1);
    std::vector<int> shell_of;
    for (size_t is = 0; is < w.basis->shells.size(); ++is)
      for (int k = 0; k < w.basis->shells[is].size(); ++k) shell_of.push_back(static_cast<int>(is));
    for (size_t ib = 0; ib < bt.size(); ++ib) {
      if (bt[ib] < 0) continue;  // pure functions: the original reads type2ix out of bounds; left unchanged here
      const GtfPowers p = gtf_powers(bt[ib]);
      for (size_t jb = 0; jb < bt.size(); ++jb) {
        if (bt[jb] < 0 || shell_of[jb] != shell_of[ib]) continue;
        const GtfPowers q = gtf_powers(bt[jb]);
        if (q.ix == p.iz && q.iy == p.ix && q.iz == p.iy) w.basis_coef(orb - 1, static_cast<Eigen::Index>(jb)) = cb[static_cast<Eigen::Index>(ib)];
      }
    }
  }
}
}  // namespace

std::string wfn_rotate_xyz(Wavefunction& w, int orbital, bool rotate_coordinates) {
  std::string o;
  if (orbital != 0) {
    if (orbital < 1 || orbital > w.nmo()) throw std::invalid_argument("orbital index out of range");
    rotate_orbital(w, orbital);
  } else {
    o += " Please wait...\n";
    for (int i = 1; i <= w.nmo(); ++i) rotate_orbital(w, i);
    if (rotate_coordinates)
      for (auto& a : w.atoms) {
        const double x = a.xyz_bohr[0];
        a.xyz_bohr[0] = a.xyz_bohr[2];
        a.xyz_bohr[2] = a.xyz_bohr[1];
        a.xyz_bohr[1] = x;
      }
  }
  return o + " Done!\n";
}

std::string wfn_zero_inner_occupations(Wavefunction& w) {
  std::string o;
  int ninner = 0;
  for (int i = 0; i < w.natoms(); ++i) {
    const Atom& a = w.atoms[static_cast<size_t>(i)];
    if (static_cast<int>(a.nuclear_charge) != a.Z) {
      o += " Note: Atom" + fI(i + 1, 5) + " is not taken into account since it utilizes pseudopotential\n";
      continue;
    }
    const int z = a.Z;
    if (z > 2 && z <= 10) ninner += 2;
    if (z > 10 && z <= 18) ninner += 10;
    if (z > 18 && z <= 36) ninner += 18;
    if (z > 36 && z <= 54) ninner += 36;
    if (z > 54 && z <= 86) ninner += 54;
    if (z > 86) ninner += 86;
  }
  const double na = w.n_alpha() - ninner / 2, nb = w.n_beta() - ninner / 2;
  const int kind = static_cast<int>(w.kind);
  if (kind == 1 || kind == 4) {
    for (int i = 0; i < ninner / 2 && i < w.nmo(); ++i) w.occ[static_cast<size_t>(i)] = 0;
    int j = 0;
    while (j < w.nmo() && w.spin[static_cast<size_t>(j)] != Spin::Beta) ++j;
    for (int i = j; i < j + ninner / 2 && i < w.nmo(); ++i) w.occ[static_cast<size_t>(i)] = 0;
    o += " The occupation of" + fI(ninner, 7) + " lowest energy orbitals have been set to zero\n";
  } else {
    for (int i = 0; i < ninner / 2 && i < w.nmo(); ++i) w.occ[static_cast<size_t>(i)] = 0;
    o += " The occupation of" + fI(ninner / 2, 7) + " lowest energy orbitals have been set to zero\n";
  }
  if (kind == 3 || kind == 4) o += " Warning: Discarding inner orbitals for multiconfiguration wavefunction will lead to unexpected result!\n";
  w.declared_electrons = std::array<double, 2>{na, nb};
  return o;
}

std::string wfn_select_irreps(Wavefunction& w, const std::vector<std::string>& actions, const Wavefunction& initial) {
  if (w.orbital_sym.empty()) throw std::invalid_argument("Orbital symmetry labels are not available (6 -> 35 needs a .molden/.mwfn file)");
  const int kind = static_cast<int>(w.kind);
  if (kind != 0 && kind != 1) return " Error: This function only works for RHF or UHF wavefunctions (or the DFT counterparts)\n";
  auto s4 = [&](int i) {
    std::string t = w.orbital_sym[static_cast<size_t>(i)];
    return t.size() >= 4 ? t.substr(0, 4) : t + std::string(4 - t.size(), ' ');
  };
  std::vector<std::string> lab;
  for (int i = 0; i < w.nmo(); ++i) {
    if (initial.occ[static_cast<size_t>(i)] == 0.0) continue;
    if (std::find(lab.begin(), lab.end(), s4(i)) == lab.end()) lab.push_back(s4(i));
  }
  std::vector<int> norb(lab.size(), 0);
  for (int i = 0; i < w.nmo(); ++i) {
    if (initial.occ[static_cast<size_t>(i)] == 0.0) continue;
    for (size_t k = 0; k < lab.size(); ++k)
      if (s4(i) == lab[k]) ++norb[k];
  }
  std::vector<std::string> stat(lab.size(), "Normal");
  bool modified = false;
  for (int i = 0; i < w.nmo(); ++i) modified = modified || w.occ[static_cast<size_t>(i)] != initial.occ[static_cast<size_t>(i)];
  w.occ = initial.occ;
  std::string o;
  if (modified) o += " Note: Original occupation status has been recovered\n";
  o += " Note: Only the orbitals that originally occupied are taken into account here\n";
  auto table = [&]() {
    std::string t = " \n Information of various irreducible representations:\n";
    for (size_t k = 0; k < lab.size(); ++k)
      t += fI(static_cast<long long>(k) + 1, 5) + "  Sym: " + lab[k] + "  N_orb:" + fI(norb[k], 5) + "    Status: " + stat[k] + "\n";
    return t;
  };
  for (const auto& a : actions) {
    o += table();
    if (a == "2") {
      w.occ = initial.occ;
      std::fill(stat.begin(), stat.end(), "Normal");
    } else if (a == "3" || a.rfind("1:", 0) == 0) {
      if (a == "3") {
        for (auto& x : stat) x = x == "Normal" ? "Discarded" : "Normal";
      } else {
        for (int k : str2arr(a.substr(2))) {
          if (k < 1 || k > static_cast<int>(lab.size())) throw std::invalid_argument("irreducible representation index out of range");
          stat[static_cast<size_t>(k - 1)] = "Discarded";
        }
      }
      for (int i = 0; i < w.nmo(); ++i) {
        if (initial.occ[static_cast<size_t>(i)] == 0.0) continue;
        for (size_t k = 0; k < lab.size(); ++k)
          if (s4(i) == lab[k]) {
            w.occ[static_cast<size_t>(i)] = stat[k] == "Normal" ? initial.occ[static_cast<size_t>(i)] : 0.0;
            break;
          }
      }
    } else {
      throw std::invalid_argument("6 -> 35 action must be 1:LIST, 2 or 3");
    }
    o += " Done!\n";
  }
  o += table();
  updatenelec(w);
  o += " The current orbital occupation status has been saved\n Updating density matrix...\n Density matrix has been updated\n";
  return o;
}

std::string wfn_invert_phases(Wavefunction& w, const std::string& orbitals) {
  for (int i : str2arr(orbitals)) {
    if (i < 1 || i > w.nmo()) throw std::invalid_argument("orbital index out of range");
    w.gtf.coef.row(i - 1) = -w.gtf.coef.row(i - 1);
    if (w.basis && i <= w.basis_coef.rows()) w.basis_coef.row(i - 1) = -w.basis_coef.row(i - 1);
  }
  return " Done!\n";
}

std::string wfn_split_spins(Wavefunction& w) {
  const int kind = static_cast<int>(w.kind);
  if (kind == 1 || kind == 4) throw std::invalid_argument("The current wavefunction is already unrestricted!");
  const int n = w.nmo();
  const auto occ = w.occ, ene = w.energy;
  const Eigen::MatrixXd co = w.gtf.coef;
  w.occ.assign(static_cast<size_t>(2 * n), 0.0);
  w.energy.assign(static_cast<size_t>(2 * n), 0.0);
  w.spin.assign(static_cast<size_t>(2 * n), Spin::Alpha);
  for (int i = n; i < 2 * n; ++i) w.spin[static_cast<size_t>(i)] = Spin::Beta;
  w.gtf.coef.resize(2 * n, co.cols());
  for (int i = 0; i < n; ++i) {
    w.energy[static_cast<size_t>(i)] = w.energy[static_cast<size_t>(i + n)] = ene[static_cast<size_t>(i)];
    if (kind == 2) {
      if (occ[static_cast<size_t>(i)] == 2) w.occ[static_cast<size_t>(i)] = w.occ[static_cast<size_t>(i + n)] = 1;
      else if (occ[static_cast<size_t>(i)] == 1) w.occ[static_cast<size_t>(i)] = 1;
    } else {
      w.occ[static_cast<size_t>(i)] = w.occ[static_cast<size_t>(i + n)] = occ[static_cast<size_t>(i)] / 2;
    }
    w.gtf.coef.row(i) = co.row(i);
    w.gtf.coef.row(i + n) = co.row(i);
  }
  w.kind = kind == 3 ? WfnKind::UnrestrictedMC : WfnKind::UnrestrictedSD;
  if (w.basis) {
    const Eigen::MatrixXd cb = w.basis_coef;
    w.basis_coef.resize(2 * cb.rows(), cb.cols());
    w.basis_coef.topRows(cb.rows()) = cb;
    w.basis_coef.bottomRows(cb.rows()) = cb;
  }
  if (!w.orbital_sym.empty()) {  // not extended by the original (out of bounds); duplicated here
    const auto s = w.orbital_sym;
    w.orbital_sym.insert(w.orbital_sym.end(), s.begin(), s.end());
  }
  return " Finished!\n";
}

std::string wfn_aufbau_occupations(Wavefunction& w) {
  const int kind = static_cast<int>(w.kind);
  std::string o;
  const double na0 = w.n_alpha(), nb0 = w.n_beta();
  std::fill(w.occ.begin(), w.occ.end(), 0.0);
  if (kind == 0 || kind == 3) {
    double nelec = na0 + nb0;
    const double diffint = std::abs(nelec - std::round(nelec));
    if (diffint < 1e-5) {
      o += " Note: The difference between number of electrons (" + fmt_F(diffint, 16, 8) + ") and integer is less than 1E-5, so number of electrons is set to exact integer\n";
      nelec = std::round(nelec);
    } else {
      o += " Warning: The total number of electrons deviates significantly from an integer by" + fmt_F(diffint, 12, 6) +
           "! If this is not a         wavefunction produced by a fractional occupation number calculation, then this wavefunction should be wrong!\n";
    }
    const int nint = static_cast<int>(std::floor(nelec / 2.0));
    for (int i = 0; i < nint && i < w.nmo(); ++i) w.occ[static_cast<size_t>(i)] = 2;
    o += " Refilling orbital occupations by Aufbau principle finished!\n";
    if (diffint < 1e-5 && kind == 3) {
      w.kind = WfnKind::RestrictedSD;
      o += " Note: The wavefunction has been set to single-determinant closed-shell type\n";
    } else if (nint < w.nmo()) {
      w.occ[static_cast<size_t>(nint)] = std::fmod(nelec, 2.0);
    }
    w.declared_electrons = std::array<double, 2>{na0, nb0};
  } else if (kind == 1 || kind == 4) {
    double na = na0, nb = nb0;
    const double da = std::abs(na - std::round(na)), db = std::abs(nb - std::round(nb));
    o += " Number of alpha electrons:" + fmt_F(na, 20, 8) + "\n Number of beta electrons: " + fmt_F(nb, 20, 8) + "\n";
    if (da < 1e-5 && db < 1e-5) {
      o += " Note: The difference between number of alpha/beta electrons and integer is less than 1E-5, so the number of alpha/beta electrons is set to exact integer\n";
      na = std::round(na);
      nb = std::round(nb);
    } else {
      o += " Warning: The number of alpha or beta electrons deviates significantly from an integer! Your wavefunction file may be problematic, please double check\n";
    }
    const int ia = static_cast<int>(std::floor(na)), ib = static_cast<int>(std::floor(nb));
    int ibeta = 0;
    while (ibeta < w.nmo() && w.spin[static_cast<size_t>(ibeta)] != Spin::Beta) ++ibeta;
    for (int i = 0; i < ia; ++i) w.occ[static_cast<size_t>(i)] = 1;
    for (int i = ibeta; i < ibeta + ib && i < w.nmo(); ++i) w.occ[static_cast<size_t>(i)] = 1;
    o += " Refilling orbital occupations by Aufbau principle finished!\n";
    if (da < 1e-5 && db < 1e-5 && kind == 4) {
      w.kind = WfnKind::UnrestrictedSD;
      o += " Note: The wavefunction has been set to single-determinant unrestricted open-shell type\n";
    } else {
      if (ia < w.nmo()) w.occ[static_cast<size_t>(ia)] = std::fmod(na, 1.0);
      if (ibeta + ib < w.nmo()) w.occ[static_cast<size_t>(ibeta + ib)] = std::fmod(nb, 1.0);
    }
    w.declared_electrons = std::array<double, 2>{na, nb};
  } else {  // restricted open-shell: the original zeroes every occupation (bug); Aufbau with doubly and singly occupied orbitals
    const int nb = static_cast<int>(std::lround(nb0)), na = static_cast<int>(std::lround(na0));
    for (int i = 0; i < na && i < w.nmo(); ++i) w.occ[static_cast<size_t>(i)] = i < nb ? 2 : 1;
    o += " Refilling orbital occupations by Aufbau principle finished!\n";
    w.declared_electrons = std::array<double, 2>{na0, nb0};
  }
  return o;
}

}  // namespace openmtf

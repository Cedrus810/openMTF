// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Cell transformations of main menu 26 -> 2 -> 29-33 (PBC.f90:839 cell_trans_driver and its contained routines).
// Matrices follow the original: H has the cell vectors as columns (H(:,1) = cellv1), Mat3 m[i][j] = Fortran
// M(i+1,j+1); matmul sums over the inner index in ascending order.
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "fortran_fmt.hpp"
#include "linalg3.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/errors.hpp"
#include "openmtf/geometry.hpp"
#include "pbc.hpp"
#include "mwfn_linalg.hpp"
#include <limits>
#include <Eigen/Dense>

namespace openmtf {

namespace {

constexpr double b2a = kBohrToAngstrom;
using detail::fmt_F;
using detail::Mat3;
using detail::invmat_3x3;

std::string I(long v, int w) {
  return detail::fmt_I(v, w);
}
std::string Isp(long v, int w) {  // SP edit descriptor: always a sign
  std::string s = (v >= 0 ? "+" : "-") + std::to_string(std::labs(v));
  if (static_cast<int>(s.size()) > w) return std::string(static_cast<size_t>(w), '*');
  return std::string(static_cast<size_t>(w) - s.size(), ' ') + s;
}
std::string Fsp(double v, int w, int d) {
  std::string s = fmt_F(v, w, d);
  const size_t p = s.find_first_not_of(' ');
  if (p != std::string::npos && s[p] != '-') {
    if (p == 0) return std::string(static_cast<size_t>(w), '*');
    s[p - 1] = '+';
  }
  return s;
}

Mat3 matmul(const Mat3& a, const Mat3& b) {
  Mat3 c{};
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) {
      double t = 0;
      for (int k = 0; k < 3; ++k) t += a[static_cast<size_t>(i)][static_cast<size_t>(k)] * b[static_cast<size_t>(k)][static_cast<size_t>(j)];
      c[static_cast<size_t>(i)][static_cast<size_t>(j)] = t;
    }
  return c;
}
Vec3 matvec(const Mat3& a, const Vec3& v) {
  Vec3 r;
  for (int i = 0; i < 3; ++i) {
    double t = 0;
    for (int k = 0; k < 3; ++k) t += a[static_cast<size_t>(i)][static_cast<size_t>(k)] * v[static_cast<size_t>(k)];
    r[static_cast<size_t>(i)] = t;
  }
  return r;
}
Mat3 transpose(const Mat3& a) {
  Mat3 t{};
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) t[static_cast<size_t>(i)][static_cast<size_t>(j)] = a[static_cast<size_t>(j)][static_cast<size_t>(i)];
  return t;
}
Vec3 col(const Mat3& a, int j) { return {a[0][static_cast<size_t>(j)], a[1][static_cast<size_t>(j)], a[2][static_cast<size_t>(j)]}; }
double norm(const Vec3& v) { return std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]); }

double det3(const Mat3& M) {
  return M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0]) +
         M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]);
}

double vecang(const Vec3& a, const Vec3& b) {  // util.f90 vecang_arr
  const double pi = 3.141592653589793;
  double c = (a[0] * b[0] + a[1] * b[1] + a[2] * b[2]) / norm(a) / norm(b);
  if (c > 1) c = 1;
  else if (c < -1) c = -1;
  return std::acos(c) / pi * 180;
}

Mat3 cell_H(const Cell& c) {
  Mat3 h{};
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) h[static_cast<size_t>(i)][static_cast<size_t>(j)] = c.v[static_cast<size_t>(j)][static_cast<size_t>(i)];
  return h;
}

/// ct_init_and_check
std::string init_and_check(const Wavefunction& w, Mat3& H) {
  if (w.cell.dims != 2 && w.cell.dims != 3) throw std::invalid_argument("This function only supports 2D and 3D periodic systems!");
  Cell c = w.cell;
  init_pbc_cell(c);
  H = cell_H(c);
  std::string o;
  if (c.dims == 3) {
    if (std::abs(det3(H)) < 1e-10) throw std::invalid_argument("Current 3D cell vectors are linearly dependent (zero cell volume)!");
    const double al = vecang(col(H, 1), col(H, 2)), be = vecang(col(H, 0), col(H, 2)), ga = vecang(col(H, 0), col(H, 1));
    o += "\n Current 3D cell parameters:\n";
    o += "   a=" + fmt_F(norm(c.v[0]) * b2a, 10, 5) + "  b=" + fmt_F(norm(c.v[1]) * b2a, 10, 5) + "  c=" + fmt_F(norm(c.v[2]) * b2a, 10, 5) + " Angstrom\n";
    o += "   Alpha=" + fmt_F(al, 9, 4) + "  Beta=" + fmt_F(be, 9, 4) + "  Gamma=" + fmt_F(ga, 9, 4) + " degree\n";
  } else {
    const Vec3 e3 = vecprod(c.v[0], c.v[1]);
    if (norm(e3) < 1e-10) throw std::invalid_argument("Current 2D cell vectors are collinear (zero cell area)!");
    o += "\n Current 2D cell parameters:\n";
    o += "   a=" + fmt_F(norm(c.v[0]) * b2a, 10, 5) + "  b=" + fmt_F(norm(c.v[1]) * b2a, 10, 5) + " Angstrom   Gamma=" +
         fmt_F(vecang(c.v[0], c.v[1]), 9, 4) + " degree\n";
  }
  return o;
}

/// ct_align_rotmat
Mat3 align_cell(const Mat3& H) {
  Vec3 e1 = col(H, 0);
  const double n1 = std::sqrt(e1[0] * e1[0] + e1[1] * e1[1] + e1[2] * e1[2]);
  for (auto& x : e1) x = x / n1;
  Vec3 e3 = vecprod(col(H, 0), col(H, 1));
  const double n3 = std::sqrt(e3[0] * e3[0] + e3[1] * e3[1] + e3[2] * e3[2]);
  for (auto& x : e3) x = x / n3;
  const Vec3 e2 = vecprod(e3, e1);
  const Mat3 R{{{e1[0], e1[1], e1[2]}, {e2[0], e2[1], e2[2]}, {e3[0], e3[1], e3[2]}}};
  Mat3 A = matmul(R, H);
  for (auto& r : A)
    for (auto& x : r)
      if (std::abs(x) < 1e-10) x = 0;
  return A;
}

/// ct_hnf_3xn for ncols = 3 (column operations, int64)
std::array<std::array<long long, 3>, 3> hnf3(const std::array<std::array<long long, 3>, 3>& A) {
  auto W = A;  // W[row][col]
  auto swapc = [&](int a, int b) {
    for (int r = 0; r < 3; ++r) std::swap(W[static_cast<size_t>(r)][static_cast<size_t>(a)], W[static_cast<size_t>(r)][static_cast<size_t>(b)]);
  };
  auto negc = [&](int a) {
    for (int r = 0; r < 3; ++r) W[static_cast<size_t>(r)][static_cast<size_t>(a)] = -W[static_cast<size_t>(r)][static_cast<size_t>(a)];
  };
  auto subc = [&](int a, long long q, int b) {
    for (int r = 0; r < 3; ++r) W[static_cast<size_t>(r)][static_cast<size_t>(a)] -= q * W[static_cast<size_t>(r)][static_cast<size_t>(b)];
  };
  auto sgn = [](long long x) { return x >= 0 ? 1LL : -1LL; };
  // row 3 (index 2), pivot column 3
  for (int it = 0; it < 4000; ++it) {
    long long mn = std::numeric_limits<long long>::max();
    int pc = -1;
    for (int j = 0; j < 3; ++j)
      if (W[2][static_cast<size_t>(j)] != 0 && std::llabs(W[2][static_cast<size_t>(j)]) < mn) {
        mn = std::llabs(W[2][static_cast<size_t>(j)]);
        pc = j;
      }
    if (pc < 0) break;
    if (pc != 2) swapc(2, pc);
    if (W[2][2] < 0) negc(2);
    if (W[2][0] == 0 && W[2][1] == 0) break;
    for (int j = 0; j < 3; ++j) {
      if (j == 2 || W[2][static_cast<size_t>(j)] == 0) continue;
      long long q = W[2][static_cast<size_t>(j)] / W[2][2];
      if (q == 0) q = sgn(W[2][static_cast<size_t>(j)]);
      subc(j, q, 2);
    }
  }
  for (int it = 0; it < 4000; ++it) {
    long long mn = std::numeric_limits<long long>::max();
    int pc = -1;
    for (int j = 0; j < 3; ++j) {
      if (j == 2) continue;
      if (W[1][static_cast<size_t>(j)] != 0 && std::llabs(W[1][static_cast<size_t>(j)]) < mn) {
        mn = std::llabs(W[1][static_cast<size_t>(j)]);
        pc = j;
      }
    }
    if (pc < 0) break;
    if (pc != 1) swapc(1, pc);
    if (W[1][1] < 0) negc(1);
    if (W[1][0] == 0) break;
    long long q = W[1][0] / W[1][1];
    if (q == 0) q = sgn(W[1][0]);
    subc(0, q, 1);
  }
  for (int it = 0; it < 4000; ++it) {
    if (W[0][0] == 0) break;
    if (W[0][0] < 0) negc(0);
    break;
  }
  if (W[1][1] > 0) subc(2, static_cast<long long>(std::floor(static_cast<double>(W[1][2]) / static_cast<double>(W[1][1]))), 1);
  if (W[0][0] > 0) {
    subc(1, static_cast<long long>(std::floor(static_cast<double>(W[0][1]) / static_cast<double>(W[0][0]))), 0);
    subc(2, static_cast<long long>(std::floor(static_cast<double>(W[0][2]) / static_cast<double>(W[0][0]))), 0);
  }
  return W;
}

using IMat = std::array<std::array<long long, 3>, 3>;

/// ct_populate_int_cell: atoms of the supercell P (integer) in the new cell H_new, placed with H_aligned.
long long populate_int_cell(Wavefunction& w, const Mat3& Hold, const IMat& P, const Mat3& Hnew, const Mat3& Ha) {
  const auto Hn = hnf3(P);
  const long long nmult = Hn[0][0] * Hn[1][1] * Hn[2][2];
  const Mat3 Hinv = invmat_3x3(Hnew);
  const int dims = w.cell.dims;
  const auto old = w.atoms;
  std::vector<Atom> a;
  for (long long t1 = 0; t1 < Hn[0][0]; ++t1)
    for (long long t2 = 0; t2 < Hn[1][1]; ++t2)
      for (long long t3 = 0; t3 < Hn[2][2]; ++t3) {
        Vec3 tv;
        for (int d = 0; d < 3; ++d)
          tv[static_cast<size_t>(d)] = static_cast<double>(t1) * Hold[static_cast<size_t>(d)][0] + static_cast<double>(t2) * Hold[static_cast<size_t>(d)][1] +
                                       static_cast<double>(t3) * Hold[static_cast<size_t>(d)][2];
        for (Atom x : old) {
          const Vec3 r{x.xyz_bohr[0] + tv[0], x.xyz_bohr[1] + tv[1], x.xyz_bohr[2] + tv[2]};
          Vec3 f = matvec(Hinv, r);
          for (int d = 0; d < dims; ++d) {
            f[static_cast<size_t>(d)] = f[static_cast<size_t>(d)] - std::floor(f[static_cast<size_t>(d)]);
            if (std::abs(f[static_cast<size_t>(d)]) < 1e-10 || std::abs(f[static_cast<size_t>(d)] - 1.0) < 1e-10) f[static_cast<size_t>(d)] = 0;
          }
          x.xyz_bohr = matvec(Ha, f);
          a.push_back(x);
        }
      }
  w.atoms = a;
  return nmult;
}

/// ct_update_pbc_globals
void update_cell(Wavefunction& w, const Mat3& Ha, double nelec_fac) {
  w.cell.v[0] = col(Ha, 0);
  w.cell.v[1] = col(Ha, 1);
  w.cell.v[2] = w.cell.dims == 3 ? col(Ha, 2) : Vec3{0, 0, 0};
  init_pbc_cell(w.cell);
  if (w.declared_electrons)
    w.declared_electrons = std::array<double, 2>{(*w.declared_electrons)[0] * nelec_fac, (*w.declared_electrons)[1] * nelec_fac};
  w.connectivity.clear();
}

/// ct_print_trans_summary
std::string trans_summary(const Wavefunction& w, const Mat3& M, bool is_int, int nold, double det, const std::string& label = "") {
  std::string o = " \n Transformation completed!\n";
  if (!label.empty()) o += label + "   (Number of atoms:" + I(nold, 7) + " ->" + I(w.natoms(), 7) + ")\n";
  else o += " Determinant det(M):" + fmt_F(det, 10, 5) + "   (Number of atoms:" + I(nold, 7) + " ->" + I(w.natoms(), 7) + ")\n";
  o += " Transformation matrix M (new cell vectors = M * old cell vectors):\n";
  const char* lab[3] = {"a", "b", "c"};
  const int n = w.cell.dims;
  for (int i = 0; i < n; ++i) {
    o += std::string("   ") + lab[i] + "' =";
    for (int j = 0; j < n; ++j) {
      const double m = M[static_cast<size_t>(i)][static_cast<size_t>(j)];
      o += (is_int ? (j == 0 ? I(std::lround(m), 4) : Isp(std::lround(m), 4)) : (j == 0 ? fmt_F(m, 9, 5) : Fsp(m, 9, 5))) + "*" + lab[j];
    }
    o += "\n";
  }
  for (int i = 0; i < n; ++i) {
    o += "   ";
    for (int j = 0; j < n; ++j) o += is_int ? I(std::lround(M[static_cast<size_t>(i)][static_cast<size_t>(j)]), 6) : fmt_F(M[static_cast<size_t>(i)][static_cast<size_t>(j)], 11, 5);
    o += "\n";
  }
  o += " New cell vectors (in Angstrom):\n";
  for (int k = 0; k < (n == 3 ? 3 : 2); ++k)
    o += "   Cell vector " + std::to_string(k + 1) + ":" + fmt_F(w.cell.v[static_cast<size_t>(k)][0] * b2a, 11, 5) +
         fmt_F(w.cell.v[static_cast<size_t>(k)][1] * b2a, 11, 5) + fmt_F(w.cell.v[static_cast<size_t>(k)][2] * b2a, 11, 5) + "   Norm:" +
         fmt_F(norm(w.cell.v[static_cast<size_t>(k)]) * b2a, 11, 5) + "\n";
  if (n == 3) {
    const CellParameters p = cell_parameters(w.cell);
    o += " New cell angles:  Alpha=" + fmt_F(p.alpha, 9, 4) + "  Beta=" + fmt_F(p.beta, 9, 4) + "  Gamma=" + fmt_F(p.gamma, 9, 4) + " degree\n";
  } else {
    o += " New cell angle:   Gamma=" + fmt_F(vecang(w.cell.v[0], w.cell.v[1]), 9, 4) + " degree\n";
  }
  return o;
}

}  // namespace

std::string geom_transform_cell(Wavefunction& w, const Mat33& Min, bool align, bool allow_negative, bool force) {
  Mat3 Hold;
  std::string o = init_and_check(w, Hold);
  const int dims = w.cell.dims;
  Mat3 Mrow{};
  Mrow[2][2] = 1;
  for (int i = 0; i < dims; ++i)
    for (int j = 0; j < dims; ++j) Mrow[static_cast<size_t>(i)][static_cast<size_t>(j)] = Min[static_cast<size_t>(i)][static_cast<size_t>(j)];
  const Mat3 P = transpose(Mrow);
  const double detM = det3(P);
  if (std::abs(detM) < 1e-10) return o + " Error: The transformation matrix is singular (determinant = 0)!\n";
  if (detM < 0) {
    o += "\n Warning: Determinant of transformation matrix is negative (" + fmt_F(detM, 10, 5) + "),\n          which reverses the handedness of the cell axes!\n";
    if (!allow_negative) return o + " Cancelled.\n";
  }
  const Mat3 Hnew = matmul(Hold, P);
  const Mat3 Ha = align ? align_cell(Hnew) : Hnew;
  bool is_int = true;
  for (const auto& r : P)
    for (double x : r) is_int = is_int && std::abs(x - std::round(x)) < 1e-8;
  const int nold = w.natoms();
  if (is_int) {
    IMat Pi{};
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) Pi[static_cast<size_t>(i)][static_cast<size_t>(j)] = std::llround(P[static_cast<size_t>(i)][static_cast<size_t>(j)]);
    const long long nmult = populate_int_cell(w, Hold, Pi, Hnew, Ha);
    update_cell(w, Ha, static_cast<double>(nmult));
  } else {
    const Mat3 Hinv = invmat_3x3(Hold), Pinv = invmat_3x3(P);
    std::vector<Vec3> fo;
    for (const auto& x : w.atoms) {
      Vec3 f = matvec(Hinv, x.xyz_bohr);
      for (int d = 0; d < dims; ++d) {
        f[static_cast<size_t>(d)] = f[static_cast<size_t>(d)] - std::floor(f[static_cast<size_t>(d)]);
        if (std::abs(f[static_cast<size_t>(d)]) < 1e-10 || std::abs(f[static_cast<size_t>(d)] - 1.0) < 1e-10) f[static_cast<size_t>(d)] = 0;
      }
      fo.push_back(f);
    }
    int tlo[3] = {0, 0, 0}, thi[3] = {0, 0, 0};
    for (int d = 0; d < dims; ++d) {
      const auto& r = P[static_cast<size_t>(d)];
      const double pmin = std::min(0.0, r[0]) + std::min(0.0, r[1]) + std::min(0.0, r[2]);
      const double pmax = std::max(0.0, r[0]) + std::max(0.0, r[1]) + std::max(0.0, r[2]);
      tlo[d] = static_cast<int>(std::floor(pmin)) - 1;
      thi[d] = static_cast<int>(std::ceil(pmax)) + 1;
    }
    if (static_cast<long long>(thi[0] - tlo[0] + 1) * (thi[1] - tlo[1] + 1) * (thi[2] - tlo[2] + 1) > 1000000)
      return o + " Error: Transformation matrix entries are too large for fractional cell enumeration!\n";
    const double expn = std::abs(detM) * nold;
    std::vector<Vec3> fk;
    std::vector<int> ek, sk;
    int nconf = 0;
    for (int t1 = tlo[0]; t1 <= thi[0]; ++t1)
      for (int t2 = tlo[1]; t2 <= thi[1]; ++t2)
        for (int t3 = tlo[2]; t3 <= thi[2]; ++t3)
          for (int i = 0; i < nold; ++i) {
            const Vec3 r{fo[static_cast<size_t>(i)][0] + t1, fo[static_cast<size_t>(i)][1] + t2, fo[static_cast<size_t>(i)][2] + t3};
            Vec3 f = matvec(Pinv, r);
            bool outside = false;
            for (int d = 0; d < dims; ++d) outside = outside || f[static_cast<size_t>(d)] < -1e-4 || f[static_cast<size_t>(d)] > 1.0 + 1e-4;
            if (outside) continue;
            for (int d = 0; d < dims; ++d) {
              f[static_cast<size_t>(d)] = f[static_cast<size_t>(d)] - std::floor(f[static_cast<size_t>(d)]);
              if (std::abs(f[static_cast<size_t>(d)]) < 1e-7 || std::abs(f[static_cast<size_t>(d)] - 1.0) < 1e-7) f[static_cast<size_t>(d)] = 0;
            }
            bool dup = false;
            for (size_t j = 0; j < fk.size(); ++j) {
              Vec3 df{f[0] - fk[j][0], f[1] - fk[j][1], f[2] - fk[j][2]};
              for (int d = 0; d < dims; ++d) df[static_cast<size_t>(d)] = df[static_cast<size_t>(d)] - std::round(df[static_cast<size_t>(d)]);
              const Vec3 dr = matvec(Hnew, df);
              if (dr[0] * dr[0] + dr[1] * dr[1] + dr[2] * dr[2] < 2.5e-3) {
                dup = true;
                if (w.atoms[static_cast<size_t>(i)].Z != ek[j]) ++nconf;
                break;
              }
            }
            if (dup) continue;
            fk.push_back(f);
            ek.push_back(w.atoms[static_cast<size_t>(i)].Z);
            sk.push_back(i);
          }
    if (nconf > 0 || std::abs(static_cast<double>(fk.size()) - expn) > 1e-3) {
      o += " \n Warning: This fractional transformation matrix does not preserve the exact\n          translational symmetry of the current atomic coordinates!\n";
      o += "          Expected atoms (|det(M)|*N_old):" + fmt_F(expn, 10, 3) + ", unique atoms found:" + I(static_cast<long>(fk.size()), 7) + "\n";
      if (nconf > 0) o += "          Detected" + I(nconf, 7) + " overlapping site(s) with different element types.\n";
      if (!force) return o + " Cancelled.\n";
    }
    const auto old = w.atoms;
    w.atoms.clear();
    for (size_t i = 0; i < fk.size(); ++i) {
      Atom x = old[static_cast<size_t>(sk[i])];
      x.xyz_bohr = matvec(Ha, fk[i]);
      w.atoms.push_back(x);
    }
    update_cell(w, Ha, std::abs(detM));
  }
  return o + trans_summary(w, Mrow, is_int, nold, detM);
}

}  // namespace openmtf

namespace openmtf {
namespace {

using IVec = std::array<long long, 3>;

long long gcd2(long long a, long long b) {
  long long x = std::llabs(a), y = std::llabs(b);
  while (y != 0) {
    const long long t = x % y;
    x = y;
    y = t;
  }
  return x;
}
long long gcd3(long long a, long long b, long long c) { return gcd2(gcd2(a, b), c); }
long long det3i(const IMat& M) {
  return M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0]) +
         M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]);
}
IMat imatmul(const IMat& a, const IMat& b) {
  IMat c{};
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) {
      long long t = 0;
      for (int k = 0; k < 3; ++k) t += a[static_cast<size_t>(i)][static_cast<size_t>(k)] * b[static_cast<size_t>(k)][static_cast<size_t>(j)];
      c[static_cast<size_t>(i)][static_cast<size_t>(j)] = t;
    }
  return c;
}
Mat3 dbl(const IMat& a) {
  Mat3 r{};
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) r[static_cast<size_t>(i)][static_cast<size_t>(j)] = static_cast<double>(a[static_cast<size_t>(i)][static_cast<size_t>(j)]);
  return r;
}
double dot(const Vec3& a, const Vec3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
Vec3 scale(double f, const Vec3& v) { return {f * v[0], f * v[1], f * v[2]}; }
Vec3 sub(const Vec3& a, const Vec3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
double rad2ang(double r) { return r / 3.141592653589793 * 180.0; }
double ang2rad(double a) { return a / 180.0 * 3.141592653589793; }

/// ct_cell_angles_3d: alpha(H2,H3), beta(H1,H3), gamma(H1,H2), max |angle - 90|
void cell_angles(const Mat3& H, double& al, double& be, double& ga, double& dev) {
  al = vecang(col(H, 1), col(H, 2));
  be = vecang(col(H, 0), col(H, 2));
  ga = vecang(col(H, 0), col(H, 1));
  dev = std::max({std::abs(al - 90.0), std::abs(be - 90.0), std::abs(ga - 90.0)});
}

/// ct_gauss_2d: Lagrange-Gauss reduction of two vectors; U (2x2, columns) maps old to reduced
void gauss_2d(const Vec3& v1, const Vec3& v2, Vec3& u1, Vec3& u2, long long U[2][2]) {
  u1 = v1;
  u2 = v2;
  U[0][0] = 1; U[0][1] = 0; U[1][0] = 0; U[1][1] = 1;
  for (int it = 0; it < 1000; ++it) {
    double n1 = dot(u1, u1), n2 = dot(u2, u2);
    if (n2 < n1 - 1e-12 * std::max(n1, 1.0)) {
      std::swap(u1, u2);
      std::swap(U[0][0], U[0][1]);
      std::swap(U[1][0], U[1][1]);
      n1 = dot(u1, u1);
      n2 = dot(u2, u2);
    }
    if (n1 < 1e-16) break;
    const long long mu = std::lround(dot(u1, u2) / n1);
    if (mu == 0) break;
    const Vec3 un = sub(u2, scale(static_cast<double>(mu), u1));
    if (dot(un, un) >= n2 - 1e-12 * n1) break;
    u2 = un;
    U[0][1] -= mu * U[0][0];
    U[1][1] -= mu * U[1][0];
  }
  if (U[0][0] * U[1][1] - U[0][1] * U[1][0] < 0) {
    u2 = scale(-1.0, u2);
    U[0][1] = -U[0][1];
    U[1][1] = -U[1][1];
  }
}

/// ct_gs_3x3
void gs3(const Mat3& B, Mat3& Bs, double mu[3][3], double bn2[3]) {
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) mu[i][j] = 0;
  for (int i = 0; i < 3; ++i) {
    for (int r = 0; r < 3; ++r) Bs[static_cast<size_t>(r)][static_cast<size_t>(i)] = B[static_cast<size_t>(r)][static_cast<size_t>(i)];
    for (int j = 0; j < i; ++j) {
      mu[i][j] = bn2[j] > 1e-16 ? dot(col(B, i), col(Bs, j)) / bn2[j] : 0.0;
      for (int r = 0; r < 3; ++r)
        Bs[static_cast<size_t>(r)][static_cast<size_t>(i)] = Bs[static_cast<size_t>(r)][static_cast<size_t>(i)] - mu[i][j] * Bs[static_cast<size_t>(r)][static_cast<size_t>(j)];
    }
    bn2[i] = dot(col(Bs, i), col(Bs, i));
  }
}

/// ct_lll_3d (delta 0.99)
void lll_3d(const Mat3& H, Mat3& B, IMat& U) {
  B = H;
  U = IMat{};
  U[0][0] = U[1][1] = U[2][2] = 1;
  Mat3 Bs{};
  double mu[3][3], bn2[3] = {0, 0, 0};
  int k = 1;  // 0-based (Fortran k = 2)
  for (int it = 0; it < 2000; ++it) {
    if (k > 2) break;
    gs3(B, Bs, mu, bn2);
    for (int j = k - 1; j >= 0; --j) {
      if (std::abs(mu[k][j]) > 0.5 + 1e-9) {
        const long long q = std::lround(mu[k][j]);
        for (int r = 0; r < 3; ++r) {
          B[static_cast<size_t>(r)][static_cast<size_t>(k)] = B[static_cast<size_t>(r)][static_cast<size_t>(k)] - static_cast<double>(q) * B[static_cast<size_t>(r)][static_cast<size_t>(j)];
          U[static_cast<size_t>(r)][static_cast<size_t>(k)] -= q * U[static_cast<size_t>(r)][static_cast<size_t>(j)];
        }
        gs3(B, Bs, mu, bn2);
      }
    }
    if (bn2[k] >= (0.99 - mu[k][k - 1] * mu[k][k - 1]) * bn2[k - 1] - 1e-12 * bn2[k - 1]) {
      ++k;
    } else {
      for (int r = 0; r < 3; ++r) {
        std::swap(B[static_cast<size_t>(r)][static_cast<size_t>(k - 1)], B[static_cast<size_t>(r)][static_cast<size_t>(k)]);
        std::swap(U[static_cast<size_t>(r)][static_cast<size_t>(k - 1)], U[static_cast<size_t>(r)][static_cast<size_t>(k)]);
      }
      k = std::max(k - 1, 1);
    }
  }
  if (det3i(U) < 0)
    for (int r = 0; r < 3; ++r) {
      B[static_cast<size_t>(r)][2] = -B[static_cast<size_t>(r)][2];
      U[static_cast<size_t>(r)][2] = -U[static_cast<size_t>(r)][2];
    }
}

/// ortho_orient_P: signed permutation of the columns of P that best keeps the original axis directions
double orient_P(const Mat3& H, IMat& P, int ndim) {
  static const int perms3[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
  Vec3 uo[3];
  for (int k = 0; k < 3; ++k) {
    const Vec3 c = col(H, k);
    const double n = std::sqrt(c[0] * c[0] + c[1] * c[1] + c[2] * c[2]);
    uo[k] = n > 1e-14 ? Vec3{c[0] / n, c[1] / n, c[2] / n} : Vec3{0, 0, 0};
  }
  double best = -1e99;
  IMat Pb = P;
  auto setcol = [](IMat& M, int c, const IVec& v) {
    for (int r = 0; r < 3; ++r) M[static_cast<size_t>(r)][static_cast<size_t>(c)] = v[static_cast<size_t>(r)];
  };
  auto getcol = [](const IMat& M, int c, long long s) {
    return IVec{s * M[0][static_cast<size_t>(c)], s * M[1][static_cast<size_t>(c)], s * M[2][static_cast<size_t>(c)]};
  };
  auto sumsq = [](const IMat& M) {
    long long t = 0;
    for (const auto& r : M)
      for (long long x : r) t += x * x;
    return t;
  };
  auto unit = [](const Vec3& v) {
    const double n = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
    return Vec3{v[0] / n, v[1] / n, v[2] / n};
  };
  if (ndim == 2) {
    const Vec3 no = vecprod(col(H, 0), col(H, 1));
    for (int ip = 0; ip < 2; ++ip) {
      const int perm[2] = {ip == 0 ? 0 : 1, ip == 0 ? 1 : 0};
      for (int s1 = -1; s1 <= 1; s1 += 2)
        for (int s2 = -1; s2 <= 1; s2 += 2) {
          IMat Pt{};
          setcol(Pt, 0, getcol(P, perm[0], s1));
          setcol(Pt, 1, getcol(P, perm[1], s2));
          setcol(Pt, 2, IVec{0, 0, 1});
          const Mat3 Ht = matmul(H, dbl(Pt));
          if (dot(vecprod(col(Ht, 0), col(Ht, 1)), no) <= 0) continue;
          const double sc = 1.0001 * dot(unit(col(Ht, 0)), uo[0]) + 1.0000 * dot(unit(col(Ht, 1)), uo[1]) - 1e-6 * static_cast<double>(sumsq(Pt));
          if (sc > best) {
            best = sc;
            Pb = Pt;
          }
        }
    }
  } else {
    const int sdet = det3(H) < 0 ? -1 : 1;
    for (const auto& perm : perms3)
      for (int s1 = -1; s1 <= 1; s1 += 2)
        for (int s2 = -1; s2 <= 1; s2 += 2)
          for (int s3 = -1; s3 <= 1; s3 += 2) {
            IMat Pt{};
            setcol(Pt, 0, getcol(P, perm[0], s1));
            setcol(Pt, 1, getcol(P, perm[1], s2));
            setcol(Pt, 2, getcol(P, perm[2], s3));
            if (sdet * det3i(Pt) <= 0) continue;
            const Mat3 Ht = matmul(H, dbl(Pt));
            const double sc = 1.0001 * dot(unit(col(Ht, 0)), uo[0]) + 1.0000 * dot(unit(col(Ht, 1)), uo[1]) +
                              1.0002 * dot(unit(col(Ht, 2)), uo[2]) - 1e-6 * static_cast<double>(sumsq(Pt));
            if (sc > best) {
              best = sc;
              Pb = Pt;
            }
          }
  }
  P = Pb;
  return best;
}

struct OrthoTable {
  int nmax;
  std::vector<char> found;
  std::vector<IMat> P;
  std::vector<double> ang, lsum, align;
  explicit OrthoTable(int n) : nmax(n), found(static_cast<size_t>(n + 1), 0), P(static_cast<size_t>(n + 1)), ang(static_cast<size_t>(n + 1), 999.0),
                               lsum(static_cast<size_t>(n + 1), 1e99), align(static_cast<size_t>(n + 1), -1e99) {}
};

/// ortho_consider_cand
void consider(const Mat3& H, const IMat& Pc, int ndim, OrthoTable& T) {
  const long long nd = std::llabs(det3i(Pc));
  if (nd < 1 || nd > T.nmax) return;
  const size_t N = static_cast<size_t>(nd);
  const Mat3 Ht = matmul(H, dbl(Pc));
  double angerr, ls;
  if (ndim == 2) {
    angerr = std::abs(vecang(col(Ht, 0), col(Ht, 1)) - 90.0);
    ls = norm(col(Ht, 0)) + norm(col(Ht, 1));
  } else {
    double a1, a2, a3;
    cell_angles(Ht, a1, a2, a3, angerr);
    ls = norm(col(Ht, 0)) + norm(col(Ht, 1)) + norm(col(Ht, 2));
  }
  if (T.found[N]) {
    if (angerr > T.ang[N] + 1e-4) return;
    if (std::abs(angerr - T.ang[N]) <= 1e-4 && ls > T.lsum[N] + 1e-5) return;
  }
  IMat Po = Pc;
  const double asc = orient_P(H, Po, ndim);
  if (T.found[N] && std::abs(angerr - T.ang[N]) <= 1e-4 && std::abs(ls - T.lsum[N]) <= 1e-5 && asc <= T.align[N] + 1e-9) return;
  T.found[N] = 1;
  T.P[N] = Po;
  T.ang[N] = angerr;
  T.lsum[N] = ls;
  T.align[N] = asc;
}

/// ortho_search_2d
void search_2d(const Mat3& H, OrthoTable& T) {
  Vec3 u1, u2;
  long long U[2][2];
  gauss_2d(col(H, 0), col(H, 1), u1, u2, U);
  const double g11 = dot(u1, u1), g12 = dot(u1, u2), g22 = dot(u2, u2);
  IMat P3{};
  P3[0][0] = U[0][0]; P3[0][1] = U[0][1]; P3[1][0] = U[1][0]; P3[1][1] = U[1][1]; P3[2][2] = 1;
  consider(H, P3, 2, T);
  const int L = T.nmax > 32 ? 16 : 12;
  for (int p1 = 0; p1 <= L; ++p1)
    for (int q1 = -L; q1 <= L; ++q1) {
      if (p1 == 0 && q1 != 1) continue;
      if (p1 > 0 && gcd2(p1, q1) != 1) continue;
      const Vec3 vA{p1 * u1[0] + q1 * u2[0], p1 * u1[1] + q1 * u2[1], p1 * u1[2] + q1 * u2[2]};
      const double nA2 = dot(vA, vA);
      if (nA2 < 1e-14) continue;
      const double c1 = p1 * g11 + q1 * g12, c2 = p1 * g12 + q1 * g22;
      for (int kN = 1; kN <= T.nmax; ++kN) {
        const double x1 = -static_cast<double>(kN) * c2 / nA2, x2 = static_cast<double>(kN) * c1 / nA2;
        if (std::abs(x1) > 1e4 || std::abs(x2) > 1e4) break;
        for (long long p2 = static_cast<long long>(std::floor(x1)); p2 <= static_cast<long long>(std::ceil(x1)); ++p2)
          for (long long q2 = static_cast<long long>(std::floor(x2)); q2 <= static_cast<long long>(std::ceil(x2)); ++q2) {
            if (p2 == 0 && q2 == 0) continue;
            const long long g = gcd2(p2, q2), p2u = p2 / g, q2u = q2 / g;
            const long long nd = std::llabs(p1 * q2u - q1 * p2u);
            if (nd < 1 || nd > T.nmax) continue;
            const Vec3 vB{p2u * u1[0] + q2u * u2[0], p2u * u1[1] + q2u * u2[1], p2u * u1[2] + q2u * u2[2]};
            if (T.found[static_cast<size_t>(nd)] && std::abs(vecang(vA, vB) - 90.0) > T.ang[static_cast<size_t>(nd)] + 1e-4) continue;
            const long long Q[2][2] = {{p1, p2u}, {q1, q2u}};  // Q(row, col)
            IMat Pc{};
            for (int i = 0; i < 2; ++i)
              for (int j = 0; j < 2; ++j) Pc[static_cast<size_t>(i)][static_cast<size_t>(j)] = U[i][0] * Q[0][j] + U[i][1] * Q[1][j];
            Pc[2][2] = 1;
            consider(H, Pc, 2, T);
          }
      }
    }
}

/// ortho_search_3d
void search_3d(const Mat3& H, OrthoTable& T, int auto_nmax, double exact_tol) {
  Mat3 Hr;
  IMat U;
  lll_3d(H, Hr, U);
  consider(H, U, 3, T);
  if (T.found[1] && T.ang[1] <= 1e-3) return;
  double a23, a13, a12, mdev;
  cell_angles(Hr, a23, a13, a12, mdev);
  int ko = -1, i1 = -1, i2 = -1;
  if (std::abs(a13 - 90) <= 1e-2 && std::abs(a23 - 90) <= 1e-2) { ko = 2; i1 = 0; i2 = 1; }
  else if (std::abs(a12 - 90) <= 1e-2 && std::abs(a23 - 90) <= 1e-2) { ko = 1; i1 = 0; i2 = 2; }
  else if (std::abs(a12 - 90) <= 1e-2 && std::abs(a13 - 90) <= 1e-2) { ko = 0; i1 = 1; i2 = 2; }
  if (ko >= 0) {
    Mat3 H2{};
    for (int r = 0; r < 3; ++r) {
      H2[static_cast<size_t>(r)][0] = Hr[static_cast<size_t>(r)][static_cast<size_t>(i1)];
      H2[static_cast<size_t>(r)][1] = Hr[static_cast<size_t>(r)][static_cast<size_t>(i2)];
      H2[static_cast<size_t>(r)][2] = Hr[static_cast<size_t>(r)][static_cast<size_t>(ko)];
    }
    OrthoTable T2(T.nmax);
    search_2d(H2, T2);
    for (int k = 1; k <= T.nmax; ++k) {
      if (!T2.found[static_cast<size_t>(k)]) continue;
      const IMat& b = T2.P[static_cast<size_t>(k)];
      IMat Q{};
      Q[static_cast<size_t>(i1)][0] = b[0][0]; Q[static_cast<size_t>(i2)][0] = b[1][0];
      Q[static_cast<size_t>(i1)][1] = b[0][1]; Q[static_cast<size_t>(i2)][1] = b[1][1];
      Q[static_cast<size_t>(ko)][2] = 1;
      consider(H, imatmul(U, Q), 3, T);
    }
    return;
  }
  const int L = T.nmax > 32 ? 6 : 5;
  std::vector<IVec> vi;
  std::vector<Vec3> vc, vu;
  std::vector<double> vl;
  for (int i = -L; i <= L; ++i)
    for (int j = -L; j <= L; ++j)
      for (int k = -L; k <= L; ++k) {
        if (i == 0 && j == 0 && k == 0) continue;
        if (i < 0) continue;
        if (i == 0 && j < 0) continue;
        if (i == 0 && j == 0 && k < 0) continue;
        if (gcd3(i, j, k) != 1) continue;
        Vec3 c;
        for (int r = 0; r < 3; ++r)
          c[static_cast<size_t>(r)] = static_cast<double>(i) * Hr[static_cast<size_t>(r)][0] + static_cast<double>(j) * Hr[static_cast<size_t>(r)][1] +
                                      static_cast<double>(k) * Hr[static_cast<size_t>(r)][2];
        const double l = std::sqrt(c[0] * c[0] + c[1] * c[1] + c[2] * c[2]);
        vi.push_back({i, j, k});
        vc.push_back(c);
        vl.push_back(l);
        vu.push_back({c[0] / l, c[1] / l, c[2] / l});
      }
  const size_t nv = vi.size();
  std::vector<size_t> idx(nv);
  for (size_t i = 0; i < nv; ++i) idx[i] = i;
  for (size_t i = 0; i + 1 < nv; ++i)  // sortr8 with list
    for (size_t j = i + 1; j < nv; ++j)
      if (vl[i] > vl[j]) {
        std::swap(vl[i], vl[j]);
        std::swap(idx[i], idx[j]);
      }
  {
    std::vector<IVec> a(nv);
    std::vector<Vec3> b(nv), c(nv);
    for (size_t i = 0; i < nv; ++i) {
      a[i] = vi[idx[i]];
      b[i] = vc[idx[i]];
      c[i] = vu[idx[i]];
    }
    vi = a;
    vc = b;
    vu = c;
  }
  const Mat3 Hri = invmat_3x3(Hr);
  const double passes[3] = {0.05, 5.0, 15.0};
  for (int ip = 0; ip < 3; ++ip) {
    const double tol = passes[ip];
    if (ip == 1) {
      bool any = false;
      for (int n = 1; n <= std::min(T.nmax, auto_nmax); ++n) any = any || (T.found[static_cast<size_t>(n)] && T.ang[static_cast<size_t>(n)] <= exact_tol);
      if (any) break;
    } else if (ip == 2) {
      bool any = false;
      for (int n = 1; n <= T.nmax; ++n) any = any || (T.found[static_cast<size_t>(n)] && T.ang[static_cast<size_t>(n)] <= 5.0);
      if (any) break;
    }
    const double sin_tol = std::sin(ang2rad(tol));
    for (size_t iv = 0; iv + 1 < nv; ++iv)
      for (size_t jv = iv + 1; jv < nv; ++jv) {
        const double cij = dot(vu[iv], vu[jv]);
        if (std::abs(cij) > sin_tol) continue;
        const double aij = std::abs(rad2ang(std::acos(std::max(-1.0, std::min(1.0, cij)))) - 90.0);
        const IVec& A = vi[iv];
        const IVec& B = vi[jv];
        const IVec g{A[1] * B[2] - A[2] * B[1], A[2] * B[0] - A[0] * B[2], A[0] * B[1] - A[1] * B[0]};
        const long long dg = gcd3(g[0], g[1], g[2]);
        if (dg == 0 || dg > T.nmax) continue;
        const Vec3 d = vecprod(vc[iv], vc[jv]);
        const Vec3 f = matvec(Hri, d);
        const double s0 = f[0] * static_cast<double>(g[0]) + f[1] * static_cast<double>(g[1]) + f[2] * static_cast<double>(g[2]);
        if (std::abs(s0) < 1e-14) continue;
        const long long kmax = T.nmax / dg;
        for (long long kd = 1; kd <= kmax; ++kd) {
          const double fac = static_cast<double>(kd * dg) / s0;
          const Vec3 x = scale(fac, f);
          if (std::max({std::abs(x[0]), std::abs(x[1]), std::abs(x[2])}) > 1e4) break;
          for (long long ix = static_cast<long long>(std::floor(x[0])); ix <= static_cast<long long>(std::ceil(x[0])); ++ix)
            for (long long iy = static_cast<long long>(std::floor(x[1])); iy <= static_cast<long long>(std::ceil(x[1])); ++iy)
              for (long long iz = static_cast<long long>(std::floor(x[2])); iz <= static_cast<long long>(std::ceil(x[2])); ++iz) {
                if (ix == 0 && iy == 0 && iz == 0) continue;
                const long long g3 = gcd3(ix, iy, iz);
                const IVec n3{ix / g3, iy / g3, iz / g3};
                const long long nd = std::llabs(n3[0] * g[0] + n3[1] * g[1] + n3[2] * g[2]);
                if (nd < 1 || nd > T.nmax) continue;
                const size_t N = static_cast<size_t>(nd);
                if (T.found[N] && aij > T.ang[N] + 1e-4) continue;
                Vec3 v3;
                for (int r = 0; r < 3; ++r)
                  v3[static_cast<size_t>(r)] = static_cast<double>(n3[0]) * Hr[static_cast<size_t>(r)][0] + static_cast<double>(n3[1]) * Hr[static_cast<size_t>(r)][1] +
                                               static_cast<double>(n3[2]) * Hr[static_cast<size_t>(r)][2];
                const double v3n = std::sqrt(v3[0] * v3[0] + v3[1] * v3[1] + v3[2] * v3[2]);
                if (v3n < 1e-12) continue;
                const Vec3 v3u{v3[0] / v3n, v3[1] / v3n, v3[2] / v3n};
                const double aik = std::abs(rad2ang(std::acos(std::max(-1.0, std::min(1.0, dot(vu[iv], v3u))))) - 90.0);
                if (aik > tol) continue;
                const double ajk = std::abs(rad2ang(std::acos(std::max(-1.0, std::min(1.0, dot(vu[jv], v3u))))) - 90.0);
                if (ajk > tol) continue;
                const double ae = std::max({aij, aik, ajk});
                if (T.found[N] && ae > T.ang[N] + 1e-4) continue;
                IMat Q{};
                for (int r = 0; r < 3; ++r) {
                  Q[static_cast<size_t>(r)][0] = A[static_cast<size_t>(r)];
                  Q[static_cast<size_t>(r)][1] = B[static_cast<size_t>(r)];
                  Q[static_cast<size_t>(r)][2] = n3[static_cast<size_t>(r)];
                }
                consider(H, imatmul(U, Q), 3, T);
              }
        }
      }
  }
}

/// ortho_apply_and_update
double ortho_apply(Wavefunction& w, const Mat3& H, const IMat& P, bool force) {
  const Mat3 Hnew = matmul(H, dbl(P));
  Mat3 Ha = align_cell(Hnew);
  double strain = 0;
  if (force) {
    const Mat3 Hu = Ha;
    if (w.cell.dims == 3) {
      Ha[0][1] = Ha[0][2] = Ha[1][0] = Ha[1][2] = Ha[2][0] = Ha[2][1] = 0;
    } else {
      Ha[0][1] = Ha[1][0] = 0;
    }
    const Mat3 F = matmul(Ha, invmat_3x3(Hu));
    const Mat3 C = matmul(transpose(F), F);
    Eigen::MatrixXd m(3, 3), v;
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) m(i, j) = C[static_cast<size_t>(i)][static_cast<size_t>(j)];
    Eigen::VectorXd ev;
    detail::diagmat(m, v, ev, 300, 1e-12);
    for (int i = 0; i < 3; ++i) strain = std::max(strain, std::abs(std::sqrt(std::max(ev(i), 0.0)) - 1.0));
    strain = 100.0 * strain;
  }
  const long long nm = populate_int_cell(w, H, P, Hnew, Ha);
  update_cell(w, Ha, static_cast<double>(nm));
  return strain;
}

std::string mult_label(int dims, long long n) {
  return (dims == 3 ? " Cell volume multiplier:" : " Cell area multiplier:  ") + I(n, 4);
}

}  // namespace

std::string geom_orthogonal_cell(Wavefunction& w, const std::vector<int>& nmax_list, int select, bool force_ortho) {
  Mat3 Hold;
  std::string o = init_and_check(w, Hold);
  const int dims = w.cell.dims;
  const double exact_tol = 1e-2, already = 1e-3;
  const int auto_exact = 12, cap = 200;
  double orig;
  if (dims == 3) {
    double a1, a2, a3;
    cell_angles(Hold, a1, a2, a3, orig);
  } else {
    orig = std::abs(vecang(w.cell.v[0], w.cell.v[1]) - 90.0);
  }
  if (orig <= already) {
    const auto& c = w.cell.v;
    double off;
    bool aligned;
    if (dims == 3) {
      off = std::max({std::abs(c[0][1]), std::abs(c[0][2]), std::abs(c[1][0]), std::abs(c[1][2]), std::abs(c[2][0]), std::abs(c[2][1])});
      aligned = off < 1e-6 && c[0][0] > 0 && c[1][1] > 0 && c[2][2] > 0;
    } else {
      off = std::max({std::abs(c[0][1]), std::abs(c[0][2]), std::abs(c[1][0]), std::abs(c[1][2])});
      aligned = off < 1e-6 && c[0][0] > 0 && c[1][1] > 0;
    }
    if (aligned) return o + " The current cell is already orthogonal and aligned with Cartesian axes.\n";
    o += " The current cell is already orthogonal in angles, aligning cell vectors with Cartesian axes...\n";
    IMat Pid{};
    Pid[0][0] = Pid[1][1] = Pid[2][2] = 1;
    if (dims == 3 && det3(Hold) < 0) Pid[2][2] = -1;
    const int nold = w.natoms();
    ortho_apply(w, Hold, Pid, false);
    return o + trans_summary(w, transpose(dbl(Pid)), true, nold, 1.0, mult_label(dims, 1));
  }
  std::vector<int> rounds = nmax_list.empty() ? std::vector<int>{24} : nmax_list;
  for (size_t ir = 0; ir < rounds.size(); ++ir) {
    int nmax = rounds[ir];
    if (ir > 0) {  // option -1 with a new value
      if (nmax < 2) nmax = 2;
      if (nmax > cap) {
        o += " Note: Capping maximum cell size multiplier to" + I(cap, 4) + "\n";
        nmax = cap;
      }
    }
    OrthoTable T(nmax);
    o += "\n Searching for orthogonal supercell (max cell size multiplier:" + I(nmax, 4) + ")...\n";
    if (dims == 2) search_2d(Hold, T);
    else search_3d(Hold, T, auto_exact, exact_tol);
    for (int i = 1; i <= std::min(nmax, auto_exact); ++i)
      if (T.found[static_cast<size_t>(i)] && T.ang[static_cast<size_t>(i)] <= exact_tol) {
        IMat P = T.P[static_cast<size_t>(i)];
        orient_P(Hold, P, dims);
        const int nold = w.natoms();
        ortho_apply(w, Hold, P, false);
        return o + trans_summary(w, transpose(dbl(P)), true, nold, static_cast<double>(i), mult_label(dims, i));
      }
    std::vector<int> pn;
    std::vector<IMat> pp;
    std::vector<double> pa;
    double best = orig - 1e-3;
    for (int i = 1; i <= nmax; ++i) {
      if (!T.found[static_cast<size_t>(i)]) continue;
      if (T.ang[static_cast<size_t>(i)] < best - 1e-3) {
        pn.push_back(i);
        pp.push_back(T.P[static_cast<size_t>(i)]);
        pa.push_back(T.ang[static_cast<size_t>(i)]);
        best = T.ang[static_cast<size_t>(i)];
        if (T.ang[static_cast<size_t>(i)] <= 1e-3) break;
      }
    }
    if (!pn.empty() && pa.back() <= 5.0) {
      std::vector<int> n2;
      std::vector<IMat> p2;
      std::vector<double> a2;
      for (size_t i = 0; i < pn.size(); ++i)
        if (pa[i] <= 5.0) {
          n2.push_back(pn[i]);
          p2.push_back(pp[i]);
          a2.push_back(pa[i]);
        }
      pn = n2;
      pp = p2;
      pa = a2;
    }
    o += " \n";
    if (pn.empty()) {
      o += " No orthogonal or improved quasi-orthogonal cell was found within multiplier <=" + I(nmax, 4) + ".\n";
    } else {
      o += " No exact orthogonal cell (<= 0.01 deg) was found with multiplier <=" + I(std::min(nmax, auto_exact), 4) + ".\n";
      o += " Best orthogonal / quasi-orthogonal supercell candidates found:\n";
      o += dims == 3 ? "   Idx  Mult   Atoms       a(A)      b(A)      c(A)    Alpha     Beta    Gamma   MaxDev(deg)\n"
                     : "   Idx  Mult   Atoms       a(A)      b(A)     Gamma   MaxDev(deg)\n";
      for (size_t i = 0; i < pn.size(); ++i) {
        orient_P(Hold, pp[i], dims);
        const Mat3 Ht = matmul(Hold, dbl(pp[i]));
        const double L1 = norm(col(Ht, 0)) * b2a, L2 = norm(col(Ht, 1)) * b2a;
        if (dims == 3) {
          double a1, a2, a3, md;
          cell_angles(Ht, a1, a2, a3, md);
          o += I(static_cast<long>(i + 1), 5) + I(pn[i], 6) + I(static_cast<long>(w.natoms()) * pn[i], 8) + fmt_F(L1, 10, 4) + fmt_F(L2, 10, 4) +
               fmt_F(norm(col(Ht, 2)) * b2a, 10, 4) + fmt_F(a1, 9, 3) + fmt_F(a2, 9, 3) + fmt_F(a3, 9, 3) + fmt_F(md, 11, 4) + "\n";
        } else {
          const double g = vecang(col(Ht, 0), col(Ht, 1));
          o += I(static_cast<long>(i + 1), 5) + I(pn[i], 6) + I(static_cast<long>(w.natoms()) * pn[i], 8) + fmt_F(L1, 10, 4) + fmt_F(L2, 10, 4) +
               fmt_F(g, 9, 3) + fmt_F(std::abs(g - 90.0), 11, 4) + "\n";
        }
      }
    }
    if (ir + 1 < rounds.size()) continue;  // the user chose -1: search again with the next value
    if (select == 0) return o;
    if (select < 1 || select > static_cast<int>(pn.size())) throw std::invalid_argument("candidate index out of range");
    const int N = pn[static_cast<size_t>(select - 1)];
    const IMat P = pp[static_cast<size_t>(select - 1)];
    const Mat3 Ht = matmul(Hold, dbl(P));
    double a1 = 90, a2 = 90, a3, md;
    if (dims == 3) {
      cell_angles(Ht, a1, a2, a3, md);
    } else {
      a3 = vecang(col(Ht, 0), col(Ht, 1));
      md = std::abs(a3 - 90.0);
    }
    bool fo = false;
    if (md > exact_tol) {
      o += " \n This supercell is quasi-orthogonal (max deviation from 90 deg:" + fmt_F(md, 8, 4) + " deg).\n";
      fo = force_ortho;
    }
    const int nold = w.natoms();
    const double strain = ortho_apply(w, Hold, P, fo);
    o += trans_summary(w, transpose(dbl(P)), true, nold, static_cast<double>(N), mult_label(dims, N));
    if (fo) {
      if (dims == 3) {
        o += " Note: Slight shear deformation applied to enforce exact 90 deg angles\n";
        o += "       Max linear strain:" + fmt_F(strain, 8, 4) + "%  (unstrained supercell angles:" + fmt_F(a1, 9, 4) + fmt_F(a2, 9, 4) + fmt_F(a3, 9, 4) + " deg)\n";
      } else {
        o += " Note: Slight shear deformation applied to enforce exact 90 deg angle\n";
        o += "       Max linear strain:" + fmt_F(strain, 8, 4) + "%  (unstrained supercell angle:" + fmt_F(a3, 9, 4) + " deg)\n";
      }
    }
    return o;
  }
  return o;
}

}  // namespace openmtf

namespace openmtf {
namespace {

/// ct_hnf_3xn: column-style Hermite normal form of a 3 x n integer matrix (int64), returns the first 3 columns
IMat hnf_3xn(std::vector<IVec> W) {  // W[col][row]
  const int n = static_cast<int>(W.size());
  auto sgn = [](long long x) { return x >= 0 ? 1LL : -1LL; };
  auto sub = [&](int a, long long q, int b) {
    for (int r = 0; r < 3; ++r) W[static_cast<size_t>(a)][static_cast<size_t>(r)] -= q * W[static_cast<size_t>(b)][static_cast<size_t>(r)];
  };
  auto neg = [&](int a) {
    for (int r = 0; r < 3; ++r) W[static_cast<size_t>(a)][static_cast<size_t>(r)] = -W[static_cast<size_t>(a)][static_cast<size_t>(r)];
  };
  auto rest_zero = [&](int row) {
    for (int j = 3; j < n; ++j)
      if (W[static_cast<size_t>(j)][static_cast<size_t>(row)] != 0) return false;
    return true;
  };
  // row 3 (index 2): pivot column 3 (index 2), candidates all columns
  for (int it = 0; it < 4000; ++it) {
    long long mn = std::numeric_limits<long long>::max();
    int pc = -1;
    for (int j = 0; j < n; ++j)
      if (W[static_cast<size_t>(j)][2] != 0 && std::llabs(W[static_cast<size_t>(j)][2]) < mn) {
        mn = std::llabs(W[static_cast<size_t>(j)][2]);
        pc = j;
      }
    if (pc < 0) break;
    if (pc != 2) std::swap(W[2], W[static_cast<size_t>(pc)]);
    if (W[2][2] < 0) neg(2);
    if (W[0][2] == 0 && W[1][2] == 0 && rest_zero(2)) break;
    for (int j = 0; j < n; ++j) {
      if (j == 2 || W[static_cast<size_t>(j)][2] == 0) continue;
      long long q = W[static_cast<size_t>(j)][2] / W[2][2];
      if (q == 0) q = sgn(W[static_cast<size_t>(j)][2]);
      sub(j, q, 2);
    }
  }
  for (int it = 0; it < 4000; ++it) {
    long long mn = std::numeric_limits<long long>::max();
    int pc = -1;
    for (int j = 0; j < n; ++j) {
      if (j == 2) continue;
      if (W[static_cast<size_t>(j)][1] != 0 && std::llabs(W[static_cast<size_t>(j)][1]) < mn) {
        mn = std::llabs(W[static_cast<size_t>(j)][1]);
        pc = j;
      }
    }
    if (pc < 0) break;
    if (pc != 1) std::swap(W[1], W[static_cast<size_t>(pc)]);
    if (W[1][1] < 0) neg(1);
    if (W[0][1] == 0 && rest_zero(1)) break;
    for (int j = 0; j < n; ++j) {
      if (j == 1 || j == 2 || W[static_cast<size_t>(j)][1] == 0) continue;
      long long q = W[static_cast<size_t>(j)][1] / W[1][1];
      if (q == 0) q = sgn(W[static_cast<size_t>(j)][1]);
      sub(j, q, 1);
    }
  }
  for (int it = 0; it < 4000; ++it) {
    long long mn = std::numeric_limits<long long>::max();
    int pc = -1;
    for (int j = 0; j < n; ++j) {
      if (j == 1 || j == 2) continue;
      if (W[static_cast<size_t>(j)][0] != 0 && std::llabs(W[static_cast<size_t>(j)][0]) < mn) {
        mn = std::llabs(W[static_cast<size_t>(j)][0]);
        pc = j;
      }
    }
    if (pc < 0) break;
    if (pc != 0) std::swap(W[0], W[static_cast<size_t>(pc)]);
    if (W[0][0] < 0) neg(0);
    if (rest_zero(0)) break;
    for (int j = 3; j < n; ++j) {
      if (W[static_cast<size_t>(j)][0] == 0) continue;
      long long q = W[static_cast<size_t>(j)][0] / W[0][0];
      if (q == 0) q = sgn(W[static_cast<size_t>(j)][0]);
      sub(j, q, 0);
    }
  }
  if (W[1][1] > 0) sub(2, static_cast<long long>(std::floor(static_cast<double>(W[2][1]) / static_cast<double>(W[1][1]))), 1);
  if (W[0][0] > 0) {
    sub(1, static_cast<long long>(std::floor(static_cast<double>(W[1][0]) / static_cast<double>(W[0][0]))), 0);
    sub(2, static_cast<long long>(std::floor(static_cast<double>(W[2][0]) / static_cast<double>(W[0][0]))), 0);
  }
  IMat H{};
  for (int r = 0; r < 3; ++r)
    for (int c = 0; c < 3; ++c) H[static_cast<size_t>(r)][static_cast<size_t>(c)] = W[static_cast<size_t>(c)][static_cast<size_t>(r)];
  return H;
}

void setcolv(Mat3& M, int c, const Vec3& v) {
  for (int r = 0; r < 3; ++r) M[static_cast<size_t>(r)][static_cast<size_t>(c)] = v[static_cast<size_t>(r)];
}
void setcoli(IMat& M, int c, const IVec& v) {
  for (int r = 0; r < 3; ++r) M[static_cast<size_t>(r)][static_cast<size_t>(c)] = v[static_cast<size_t>(r)];
}
IVec coli(const IMat& M, int c) { return {M[0][static_cast<size_t>(c)], M[1][static_cast<size_t>(c)], M[2][static_cast<size_t>(c)]}; }

/// prim_reduce_basis
void prim_reduce_basis(const Mat3& Hraw, const Mat3& Horig, int ndim, Mat3& Ho, IMat& Uo) {
  Uo = IMat{};
  Uo[0][0] = Uo[1][1] = Uo[2][2] = 1;
  if (ndim == 2) {
    Vec3 u1, u2;
    long long U[2][2];
    gauss_2d(col(Hraw, 0), col(Hraw, 1), u1, u2, U);
    const Vec3 no = vecprod(col(Horig, 0), col(Horig, 1)), nn = vecprod(u1, u2);
    if (dot(nn, no) < 0) {
      u2 = scale(-1.0, u2);
      U[0][1] = -U[0][1];
      U[1][1] = -U[1][1];
    }
    const double g = vecang(u1, u2);
    if (std::abs(norm(u1) - norm(u2)) < 1e-3 && std::abs(g - 60.0) < 0.1) {
      u2 = sub(u2, u1);
      U[0][1] -= U[0][0];
      U[1][1] -= U[1][0];
    }
    Ho = Hraw;
    setcolv(Ho, 0, u1);
    setcolv(Ho, 1, u2);
    Uo[0][0] = U[0][0]; Uo[0][1] = U[0][1]; Uo[1][0] = U[1][0]; Uo[1][1] = U[1][1];
    return;
  }
  lll_3d(Hraw, Ho, Uo);
  for (int it = 0; it < 50; ++it) {
    bool changed = false;
    double len2[3];
    for (int i = 0; i < 3; ++i) len2[i] = dot(col(Ho, i), col(Ho, i));
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j) {
        if (j == i) continue;
        for (int s1 = -1; s1 <= 1; s1 += 2) {
          const Vec3 cj = col(Ho, j), ci = col(Ho, i);
          const Vec3 vt{ci[0] + s1 * cj[0], ci[1] + s1 * cj[1], ci[2] + s1 * cj[2]};
          if (dot(vt, vt) < len2[i] - 1e-10 * len2[i]) {
            setcolv(Ho, i, vt);
            for (int r = 0; r < 3; ++r) Uo[static_cast<size_t>(r)][static_cast<size_t>(i)] += s1 * Uo[static_cast<size_t>(r)][static_cast<size_t>(j)];
            len2[i] = dot(vt, vt);
            changed = true;
          }
        }
      }
      for (int j = 0; j < 3; ++j) {
        if (j == i) continue;
        const int k = 3 - i - j;
        if (k <= j) continue;
        for (int s1 = -1; s1 <= 1; s1 += 2)
          for (int s2 = -1; s2 <= 1; s2 += 2) {
            const Vec3 ci = col(Ho, i), cj = col(Ho, j), ck = col(Ho, k);
            const Vec3 vt{ci[0] + s1 * cj[0] + s2 * ck[0], ci[1] + s1 * cj[1] + s2 * ck[1], ci[2] + s1 * cj[2] + s2 * ck[2]};
            if (dot(vt, vt) < len2[i] - 1e-10 * len2[i]) {
              setcolv(Ho, i, vt);
              for (int r = 0; r < 3; ++r)
                Uo[static_cast<size_t>(r)][static_cast<size_t>(i)] += s1 * Uo[static_cast<size_t>(r)][static_cast<size_t>(j)] + s2 * Uo[static_cast<size_t>(r)][static_cast<size_t>(k)];
              len2[i] = dot(vt, vt);
              changed = true;
            }
          }
      }
    }
    if (!changed) break;
  }
  for (int i = 0; i < 2; ++i)
    for (int j = i + 1; j < 3; ++j)
      if (dot(col(Ho, j), col(Ho, j)) < dot(col(Ho, i), col(Ho, i)) - 1e-10) {
        const Vec3 t = col(Ho, i);
        setcolv(Ho, i, col(Ho, j));
        setcolv(Ho, j, t);
        const IVec ti = coli(Uo, i);
        setcoli(Uo, i, coli(Uo, j));
        setcoli(Uo, j, ti);
      }
  if (det3(Ho) < 0) {
    setcolv(Ho, 2, scale(-1.0, col(Ho, 2)));
    for (int r = 0; r < 3; ++r) Uo[static_cast<size_t>(r)][2] = -Uo[static_cast<size_t>(r)][2];
  }
  static const int signs4[4][3] = {{1, 1, 1}, {1, -1, -1}, {-1, 1, -1}, {-1, -1, 1}};
  const double d23 = dot(col(Ho, 1), col(Ho, 2)), d13 = dot(col(Ho, 0), col(Ho, 2)), d12 = dot(col(Ho, 0), col(Ho, 1));
  const double prod = d23 * d13 * d12;
  int bs[3] = {1, 1, 1};
  for (const auto& sg : signs4) {
    bool ok;
    if (prod > 1e-12) ok = sg[1] * sg[2] * d23 >= -1e-10 && sg[0] * sg[2] * d13 >= -1e-10 && sg[0] * sg[1] * d12 >= -1e-10;
    else ok = sg[1] * sg[2] * d23 <= 1e-10 && sg[0] * sg[2] * d13 <= 1e-10 && sg[0] * sg[1] * d12 <= 1e-10;
    if (ok) {
      bs[0] = sg[0]; bs[1] = sg[1]; bs[2] = sg[2];
      break;
    }
  }
  for (int i = 0; i < 3; ++i) {
    setcolv(Ho, i, scale(static_cast<double>(bs[i]), col(Ho, i)));
    for (int r = 0; r < 3; ++r) Uo[static_cast<size_t>(r)][static_cast<size_t>(i)] = bs[i] * Uo[static_cast<size_t>(r)][static_cast<size_t>(i)];
  }
  auto permute = [&](int p0, int p1, int p2) {
    const Mat3 Hc = Ho;
    const IMat Uc = Uo;
    setcolv(Ho, 0, col(Hc, p0)); setcolv(Ho, 1, col(Hc, p1)); setcolv(Ho, 2, col(Hc, p2));
    setcoli(Uo, 0, coli(Uc, p0)); setcoli(Uo, 1, coli(Uc, p1)); setcoli(Uo, 2, coli(Uc, p2));
  };
  double a1, a2, a3, dv;
  cell_angles(Ho, a1, a2, a3, dv);
  if (std::abs(a2 - 90) < 0.1 && std::abs(a3 - 90) < 0.1 && std::abs(norm(col(Ho, 1)) - norm(col(Ho, 2))) < 1e-3 &&
      (std::abs(a1 - 60) < 0.1 || std::abs(a1 - 120) < 0.1))
    permute(1, 2, 0);
  else if (std::abs(a1 - 90) < 0.1 && std::abs(a3 - 90) < 0.1 && std::abs(norm(col(Ho, 0)) - norm(col(Ho, 2))) < 1e-3 &&
           (std::abs(a2 - 60) < 0.1 || std::abs(a2 - 120) < 0.1))
    permute(2, 0, 1);
  cell_angles(Ho, a1, a2, a3, dv);
  if (std::abs(a1 - 90) < 0.1 && std::abs(a2 - 90) < 0.1 && std::abs(norm(col(Ho, 0)) - norm(col(Ho, 1))) < 1e-3 && std::abs(a3 - 60) < 0.1) {
    setcolv(Ho, 1, sub(col(Ho, 1), col(Ho, 0)));
    for (int r = 0; r < 3; ++r) Uo[static_cast<size_t>(r)][1] -= Uo[static_cast<size_t>(r)][0];
  }
}

}  // namespace

std::string geom_primitive_cell(Wavefunction& w, double symprec) {
  Mat3 Hold;
  std::string o = init_and_check(w, Hold);
  if (!(symprec > 0)) throw std::invalid_argument("Please input a positive real number (in Angstrom)!");
  const int dims = w.cell.dims, n = w.natoms();
  const double tol0 = symprec / b2a;
  Mat3 Hr;
  IMat Ui{};
  Ui[0][0] = Ui[1][1] = Ui[2][2] = 1;
  if (dims == 3) {
    lll_3d(Hold, Hr, Ui);
  } else {
    Vec3 u1, u2;
    long long U2[2][2];
    gauss_2d(col(Hold, 0), col(Hold, 1), u1, u2, U2);
    Hr = Hold;
    setcolv(Hr, 0, u1);
    setcolv(Hr, 1, u2);
    Ui[0][0] = U2[0][0]; Ui[0][1] = U2[0][1]; Ui[1][0] = U2[1][0]; Ui[1][1] = U2[1][1];
  }
  const Mat3 Hri = invmat_3x3(Hr);
  std::vector<Vec3> fr(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) {
    Vec3 f = matvec(Hri, w.atoms[static_cast<size_t>(i)].xyz_bohr);
    for (int d = 0; d < dims; ++d) {
      f[static_cast<size_t>(d)] = f[static_cast<size_t>(d)] - std::floor(f[static_cast<size_t>(d)]);
      if (std::abs(f[static_cast<size_t>(d)]) < 1e-10 || std::abs(f[static_cast<size_t>(d)] - 1.0) < 1e-10) f[static_cast<size_t>(d)] = 0;
    }
    fr[static_cast<size_t>(i)] = f;
  }
  auto Z = [&](int i) { return w.atoms[static_cast<size_t>(i)].Z; };
  int cnt_min = n + 1, ele_min = Z(0), anchor = 0;
  for (int i = 0; i < n; ++i) {
    int c = 0;
    for (int j = 0; j < n; ++j) c += Z(j) == Z(i) ? 1 : 0;
    if (c < cnt_min) {
      cnt_min = c;
      ele_min = Z(i);
      anchor = i;
    }
  }
  if (cnt_min <= 1) return o + "\n The current cell is already a primitive cell (no smaller periodic cell exists).\n";
  double tol = tol0;
  bool ok_group = false;
  int ntrans = 1;
  Mat3 Pprim{}, Hprim{};
  IMat Ufin{};
  std::vector<Vec3> fmerged;
  std::vector<int> src;
  for (int itry = 0; itry < 15; ++itry) {
    std::vector<Vec3> tl;
    for (int j = 0; j < n; ++j) {
      if (Z(j) != ele_min) continue;
      if (dims == 2 && std::abs(fr[static_cast<size_t>(j)][2] - fr[static_cast<size_t>(anchor)][2]) > tol) continue;
      Vec3 t{0, 0, 0};
      for (int d = 0; d < dims; ++d) {
        t[static_cast<size_t>(d)] = fr[static_cast<size_t>(j)][static_cast<size_t>(d)] - fr[static_cast<size_t>(anchor)][static_cast<size_t>(d)];
        t[static_cast<size_t>(d)] = t[static_cast<size_t>(d)] - std::floor(t[static_cast<size_t>(d)]);
        if (std::abs(t[static_cast<size_t>(d)]) < 1e-10 || std::abs(t[static_cast<size_t>(d)] - 1.0) < 1e-10) t[static_cast<size_t>(d)] = 0;
      }
      bool okt = true;
      for (int k = 0; k < n && okt; ++k) {
        Vec3 fs{fr[static_cast<size_t>(k)][0] + t[0], fr[static_cast<size_t>(k)][1] + t[1], fr[static_cast<size_t>(k)][2] + t[2]};
        for (int d = 0; d < dims; ++d) fs[static_cast<size_t>(d)] = fs[static_cast<size_t>(d)] - std::floor(fs[static_cast<size_t>(d)]);
        bool okm = false;
        for (int m = 0; m < n; ++m) {
          if (Z(m) != Z(k)) continue;
          if (dims == 2 && std::abs(fs[2] - fr[static_cast<size_t>(m)][2]) > tol) continue;
          Vec3 df = sub(fs, fr[static_cast<size_t>(m)]);
          for (int d = 0; d < dims; ++d) df[static_cast<size_t>(d)] = df[static_cast<size_t>(d)] - std::round(df[static_cast<size_t>(d)]);
          const Vec3 dr = matvec(Hr, df);
          if (dr[0] * dr[0] + dr[1] * dr[1] + dr[2] * dr[2] <= tol * tol) {
            okm = true;
            break;
          }
        }
        if (!okm) okt = false;
      }
      if (okt) tl.push_back(t);
    }
    ntrans = static_cast<int>(tl.size());
    if (ntrans <= 1) {
      ok_group = true;
      break;
    }
    if (n % ntrans != 0) {
      tol = tol * 0.7;
      continue;
    }
    bool okq = true;
    for (int i = 0; i < ntrans && okq; ++i)
      for (int d = 0; d < dims; ++d) {
        const double x = static_cast<double>(ntrans) * tl[static_cast<size_t>(i)][static_cast<size_t>(d)];
        if (std::abs(x - static_cast<double>(std::lround(x))) > 0.15) {
          okq = false;
          break;
        }
      }
    if (!okq) {
      tol = tol * 0.7;
      continue;
    }
    std::vector<IVec> A(static_cast<size_t>(3 + ntrans), IVec{0, 0, 0});
    A[0][0] = ntrans;
    A[1][1] = ntrans;
    A[2][2] = dims == 3 ? ntrans : 1;
    for (int i = 0; i < ntrans; ++i)
      for (int d = 0; d < dims; ++d)
        A[static_cast<size_t>(3 + i)][static_cast<size_t>(d)] = std::lround(static_cast<double>(ntrans) * tl[static_cast<size_t>(i)][static_cast<size_t>(d)]);
    const IMat Hn = hnf_3xn(A);
    const long long deth = Hn[0][0] * Hn[1][1] * Hn[2][2];
    const long long nt = ntrans;
    const long long kact = (dims == 3 ? nt * nt * nt : nt * nt) / deth;
    if (kact != nt) {
      tol = tol * 0.7;
      continue;
    }
    Pprim = Mat3{};
    for (int i = 0; i < dims; ++i)
      for (int j = 0; j < dims; ++j)
        Pprim[static_cast<size_t>(i)][static_cast<size_t>(j)] = static_cast<double>(Hn[static_cast<size_t>(i)][static_cast<size_t>(j)]) / static_cast<double>(ntrans);
    if (dims == 2) Pprim[2][2] = 1;
    prim_reduce_basis(matmul(Hr, Pprim), Hold, dims, Hprim, Ufin);
    const Mat3 Hpi = invmat_3x3(Hprim);
    std::vector<Vec3> fp(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
      Vec3 f = matvec(Hpi, w.atoms[static_cast<size_t>(i)].xyz_bohr);
      for (int d = 0; d < dims; ++d) f[static_cast<size_t>(d)] = f[static_cast<size_t>(d)] - std::floor(f[static_cast<size_t>(d)]);
      fp[static_cast<size_t>(i)] = f;
    }
    std::vector<char> asg(static_cast<size_t>(n), 0);
    fmerged.clear();
    src.clear();
    bool err = false;
    for (int i = 0; i < n; ++i) {
      if (asg[static_cast<size_t>(i)]) continue;
      asg[static_cast<size_t>(i)] = 1;
      int nmem = 1;
      Vec3 dsum{0, 0, 0};
      for (int j = i + 1; j < n; ++j) {
        if (asg[static_cast<size_t>(j)] || Z(j) != Z(i)) continue;
        if (dims == 2 && std::abs(fp[static_cast<size_t>(j)][2] - fp[static_cast<size_t>(i)][2]) > tol) continue;
        Vec3 df = sub(fp[static_cast<size_t>(j)], fp[static_cast<size_t>(i)]);
        for (int d = 0; d < dims; ++d) df[static_cast<size_t>(d)] = df[static_cast<size_t>(d)] - std::round(df[static_cast<size_t>(d)]);
        const Vec3 dr = matvec(Hprim, df);
        if (dr[0] * dr[0] + dr[1] * dr[1] + dr[2] * dr[2] <= (1.5 * tol) * (1.5 * tol)) {
          asg[static_cast<size_t>(j)] = 1;
          ++nmem;
          for (int d = 0; d < 3; ++d) dsum[static_cast<size_t>(d)] = dsum[static_cast<size_t>(d)] + df[static_cast<size_t>(d)];
        }
      }
      if (nmem != ntrans) {
        err = true;
        break;
      }
      Vec3 fm;
      for (int d = 0; d < 3; ++d) fm[static_cast<size_t>(d)] = fp[static_cast<size_t>(i)][static_cast<size_t>(d)] + dsum[static_cast<size_t>(d)] / static_cast<double>(ntrans);
      for (int d = 0; d < dims; ++d) {
        fm[static_cast<size_t>(d)] = fm[static_cast<size_t>(d)] - std::floor(fm[static_cast<size_t>(d)]);
        if (std::abs(fm[static_cast<size_t>(d)]) < 1e-10 || std::abs(fm[static_cast<size_t>(d)] - 1.0) < 1e-10) fm[static_cast<size_t>(d)] = 0;
      }
      fmerged.push_back(fm);
      src.push_back(i);
    }
    if (!err && static_cast<int>(fmerged.size()) * ntrans == n) {
      ok_group = true;
      break;
    }
    tol = tol * 0.7;
  }
  if (!ok_group || ntrans <= 1)
    return o + "\n The current cell is already a primitive cell (cannot be reduced within tolerance" + fmt_F(symprec, 8, 5) + " Angstrom).\n";
  if (tol < tol0 * 0.99)
    o += "\n Note: Tolerance was automatically refined to" + fmt_F(tol * b2a, 8, 5) + " Angstrom to ensure exact translational group closure.\n";
  const Mat3 Ptot = matmul(matmul(dbl(Ui), Pprim), dbl(Ufin));
  const Mat3 Mrow = transpose(Ptot);
  const Mat3 Ha = align_cell(Hprim);
  const int nold = n;
  const auto old = w.atoms;
  w.atoms.clear();
  for (size_t i = 0; i < fmerged.size(); ++i) {
    Atom x = old[static_cast<size_t>(src[i])];
    x.xyz_bohr = matvec(Ha, fmerged[i]);
    w.atoms.push_back(x);
  }
  update_cell(w, Ha, 1.0 / ntrans);
  const std::string lbl = (dims == 3 ? " Cell volume reduction factor:" : " Cell area reduction factor:  ") + I(ntrans, 4);
  return o + trans_summary(w, Mrow, false, nold, 1.0 / ntrans, lbl);
}

}  // namespace openmtf

// ---- 26 -> 2 -> 32: cleave a surface slab (PBC.f90:3466 mode_cleave_slab and the slab_* routines at 2675-3463)
namespace openmtf {
namespace {

/// slab_format_formula: element counts in descending Z ("C4 H8 N2"), truncated to the length of the Fortran string
std::string slab_formula(const std::vector<int>& el, size_t maxlen) {
  std::string s;
  for (int z = 150; z >= 0; --z) {
    const long c = std::count(el.begin(), el.end(), z);
    if (c <= 0) continue;
    if (!s.empty()) s += " ";
    s += std::string(element_symbol(z)) + std::to_string(c);
  }
  if (s.empty()) s = "(none)";
  if (s.size() > maxlen) s.resize(maxlen);
  while (!s.empty() && s.back() == ' ') s.pop_back();
  return s;
}
std::string a12(const std::string& s) { return s.size() >= 12 ? s.substr(0, 12) : s + std::string(12 - s.size(), ' '); }

/// slab_is_stoichiometric
bool slab_is_stoich(const std::vector<int>& e1, const std::vector<int>& e2) {
  long g1 = 0, g2 = 0;
  std::vector<long> r1(151), r2(151);
  for (int z = 0; z <= 150; ++z) {
    r1[static_cast<size_t>(z)] = std::count(e1.begin(), e1.end(), z);
    r2[static_cast<size_t>(z)] = std::count(e2.begin(), e2.end(), z);
    if (r1[static_cast<size_t>(z)] > 0) g1 = gcd2(g1, r1[static_cast<size_t>(z)]);
    if (r2[static_cast<size_t>(z)] > 0) g2 = gcd2(g2, r2[static_cast<size_t>(z)]);
  }
  if (g1 == 0 || g2 == 0) return false;
  for (int z = 0; z <= 150; ++z)
    if (r1[static_cast<size_t>(z)] / g1 != r2[static_cast<size_t>(z)] / g2) return false;
  return true;
}

/// ct_extgcd: g = gcd(|a|,|b|), a x + b y = g
void extgcd(long long a, long long b, long long& g, long long& x, long long& y) {
  long long r0 = std::llabs(a), r1 = std::llabs(b), s0 = 1, s1 = 0, t0 = 0, t1 = 1;
  while (r1 != 0) {
    const long long q = r0 / r1;
    long long t = r0 - q * r1; r0 = r1; r1 = t;
    t = s0 - q * s1; s0 = s1; s1 = t;
    t = t0 - q * t1; t0 = t1; t1 = t;
  }
  g = r0;
  x = a < 0 ? -s0 : s0;
  y = b < 0 ? -t0 : t0;
}

double frac_wrap(double f) {
  f = f - std::floor(f);
  if (std::abs(f) < 1e-10 || std::abs(f - 1.0) < 1e-10) f = 0;
  return f;
}

/// slab_detect_primcell (3D, positions of the current atoms)
struct PrimDetect {
  int ntrans = 1;
  IMat Q{};
  Mat3 Hprim{};
  std::vector<Vec3> f;
  std::vector<int> src;
};
PrimDetect slab_detect_primcell(const Wavefunction& w, const Mat3& Hold, double symprec) {
  const int n = w.natoms();
  PrimDetect r;
  r.Q[0][0] = r.Q[1][1] = r.Q[2][2] = 1;
  r.Hprim = Hold;
  auto plain = [&]() {
    r.ntrans = 1;
    r.Q = IMat{};
    r.Q[0][0] = r.Q[1][1] = r.Q[2][2] = 1;
    r.Hprim = Hold;
    const Mat3 Hi = invmat_3x3(Hold);
    r.f.clear();
    r.src.clear();
    for (int i = 0; i < n; ++i) {
      Vec3 f = matvec(Hi, w.atoms[static_cast<size_t>(i)].xyz_bohr);
      for (auto& x : f) x = frac_wrap(x);
      r.f.push_back(f);
      r.src.push_back(i);
    }
  };
  Mat3 Hr;
  IMat Ui;
  lll_3d(Hold, Hr, Ui);
  const Mat3 Hri = invmat_3x3(Hr);
  std::vector<Vec3> fr(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) {
    Vec3 f = matvec(Hri, w.atoms[static_cast<size_t>(i)].xyz_bohr);
    for (auto& x : f) x = frac_wrap(x);
    fr[static_cast<size_t>(i)] = f;
  }
  auto Z = [&](int i) { return w.atoms[static_cast<size_t>(i)].Z; };
  int cnt_min = n + 1, ele_min = Z(0), anchor = 0;
  for (int i = 0; i < n; ++i) {
    int c = 0;
    for (int j = 0; j < n; ++j) c += Z(j) == Z(i) ? 1 : 0;
    if (c < cnt_min) {
      cnt_min = c;
      ele_min = Z(i);
      anchor = i;
    }
  }
  if (cnt_min <= 1) {
    plain();
    return r;
  }
  double tol = symprec / b2a;
  bool ok_group = false;
  int ntrans = 1;
  IMat Hn{}, Ufin{};
  Mat3 Hprim{};
  std::vector<Vec3> fmerged;
  std::vector<int> src;
  for (int itry = 0; itry < 15; ++itry) {
    std::vector<Vec3> tl;
    for (int j = 0; j < n; ++j) {
      if (Z(j) != ele_min) continue;
      Vec3 t;
      for (int d = 0; d < 3; ++d) t[static_cast<size_t>(d)] = frac_wrap(fr[static_cast<size_t>(j)][static_cast<size_t>(d)] - fr[static_cast<size_t>(anchor)][static_cast<size_t>(d)]);
      bool okt = true;
      for (int k = 0; k < n && okt; ++k) {
        Vec3 fs{fr[static_cast<size_t>(k)][0] + t[0], fr[static_cast<size_t>(k)][1] + t[1], fr[static_cast<size_t>(k)][2] + t[2]};
        for (auto& x : fs) x = x - std::floor(x);
        bool okm = false;
        for (int m = 0; m < n; ++m) {
          if (Z(m) != Z(k)) continue;
          Vec3 df = sub(fs, fr[static_cast<size_t>(m)]);
          for (auto& x : df) x = x - std::round(x);
          const Vec3 dr = matvec(Hr, df);
          if (dr[0] * dr[0] + dr[1] * dr[1] + dr[2] * dr[2] <= tol * tol) {
            okm = true;
            break;
          }
        }
        if (!okm) okt = false;
      }
      if (okt) tl.push_back(t);
    }
    ntrans = static_cast<int>(tl.size());
    if (ntrans <= 1) {
      ok_group = true;
      break;
    }
    if (n % ntrans != 0) {
      tol = tol * 0.7;
      continue;
    }
    bool okq = true;
    for (int i = 0; i < ntrans && okq; ++i)
      for (int d = 0; d < 3; ++d) {
        const double x = static_cast<double>(ntrans) * tl[static_cast<size_t>(i)][static_cast<size_t>(d)];
        if (std::abs(x - static_cast<double>(std::lround(x))) > 0.15) {
          okq = false;
          break;
        }
      }
    if (!okq) {
      tol = tol * 0.7;
      continue;
    }
    std::vector<IVec> A(static_cast<size_t>(3 + ntrans), IVec{0, 0, 0});
    A[0][0] = A[1][1] = A[2][2] = ntrans;
    for (int i = 0; i < ntrans; ++i)
      for (int d = 0; d < 3; ++d)
        A[static_cast<size_t>(3 + i)][static_cast<size_t>(d)] = std::lround(static_cast<double>(ntrans) * tl[static_cast<size_t>(i)][static_cast<size_t>(d)]);
    Hn = hnf_3xn(A);
    const long long deth = Hn[0][0] * Hn[1][1] * Hn[2][2];
    const long long nt = ntrans;
    if (nt * nt * nt / deth != nt) {
      tol = tol * 0.7;
      continue;
    }
    Mat3 Pp{};
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) Pp[static_cast<size_t>(i)][static_cast<size_t>(j)] = static_cast<double>(Hn[static_cast<size_t>(i)][static_cast<size_t>(j)]) / static_cast<double>(ntrans);
    prim_reduce_basis(matmul(Hr, Pp), Hold, 3, Hprim, Ufin);
    const Mat3 Hpi = invmat_3x3(Hprim);
    std::vector<Vec3> fp(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
      Vec3 f = matvec(Hpi, w.atoms[static_cast<size_t>(i)].xyz_bohr);
      for (auto& x : f) x = x - std::floor(x);
      fp[static_cast<size_t>(i)] = f;
    }
    std::vector<char> asg(static_cast<size_t>(n), 0);
    fmerged.clear();
    src.clear();
    bool err = false;
    for (int i = 0; i < n; ++i) {
      if (asg[static_cast<size_t>(i)]) continue;
      asg[static_cast<size_t>(i)] = 1;
      int nmem = 1;
      Vec3 dsum{0, 0, 0};
      for (int j = i + 1; j < n; ++j) {
        if (asg[static_cast<size_t>(j)] || Z(j) != Z(i)) continue;
        Vec3 df = sub(fp[static_cast<size_t>(j)], fp[static_cast<size_t>(i)]);
        for (auto& x : df) x = x - std::round(x);
        const Vec3 dr = matvec(Hprim, df);
        if (dr[0] * dr[0] + dr[1] * dr[1] + dr[2] * dr[2] <= (1.5 * tol) * (1.5 * tol)) {
          asg[static_cast<size_t>(j)] = 1;
          ++nmem;
          for (int d = 0; d < 3; ++d) dsum[static_cast<size_t>(d)] = dsum[static_cast<size_t>(d)] + df[static_cast<size_t>(d)];
        }
      }
      if (nmem != ntrans) {
        err = true;
        break;
      }
      Vec3 fm;
      for (int d = 0; d < 3; ++d) fm[static_cast<size_t>(d)] = frac_wrap(fp[static_cast<size_t>(i)][static_cast<size_t>(d)] + dsum[static_cast<size_t>(d)] / static_cast<double>(ntrans));
      fmerged.push_back(fm);
      src.push_back(i);
    }
    if (!err && static_cast<int>(fmerged.size()) * ntrans == n) {
      ok_group = true;
      break;
    }
    tol = tol * 0.7;
  }
  if (ok_group && ntrans > 1) {
    r.ntrans = ntrans;
    r.Q = imatmul(imatmul(Ui, Hn), Ufin);
    r.Hprim = Hprim;
    r.f = fmerged;
    r.src = src;
  } else {
    plain();
  }
  return r;
}

/// slab_miller_basis: oriented basis [u1, u2, v3] of the (hkl) plane (columns of Ho), P = integer basis
void slab_miller_basis(long long h, long long k, long long l, const Mat3& Hb, IMat& P, Mat3& Ho, double& d_hkl, Vec3& n_hat) {
  const Mat3 Hi = invmat_3x3(Hb);
  const Vec3 g = matvec(transpose(Hi), Vec3{static_cast<double>(h), static_cast<double>(k), static_cast<double>(l)});
  const double gn = std::sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
  d_hkl = 1.0 / gn;
  n_hat = {g[0] / gn, g[1] / gn, g[2] / gn};
  const long long ig12 = gcd2(h, k);
  P = IMat{};
  if (ig12 == 0) {
    setcoli(P, 0, {1, 0, 0});
    setcoli(P, 1, {0, l, 0});
    setcoli(P, 2, {0, 0, l});
  } else {
    long long g12, x1, y1, ig123, q, z3;
    extgcd(h, k, g12, x1, y1);
    extgcd(ig12, l, ig123, q, z3);
    setcoli(P, 0, {-k / ig12, h / ig12, 0});
    setcoli(P, 1, {-l * x1, -l * y1, ig12});
    setcoli(P, 2, {q * x1, q * y1, z3});
  }
  auto cv = [&](int c) { return matvec(Hb, Vec3{static_cast<double>(P[0][static_cast<size_t>(c)]), static_cast<double>(P[1][static_cast<size_t>(c)]), static_cast<double>(P[2][static_cast<size_t>(c)])}); };
  Vec3 u1 = cv(0), u2 = cv(1), u1r, u2r;
  long long U[2][2];
  gauss_2d(u1, u2, u1r, u2r, U);
  {
    IMat Pn = P;
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 2; ++j) Pn[static_cast<size_t>(i)][static_cast<size_t>(j)] = P[static_cast<size_t>(i)][0] * U[0][j] + P[static_cast<size_t>(i)][1] * U[1][j];
    P = Pn;
  }
  u1 = cv(0);
  u2 = cv(1);
  if (dot(vecprod(u1, u2), n_hat) < 0) {
    const IVec t = coli(P, 0);
    setcoli(P, 0, coli(P, 1));
    setcoli(P, 1, t);
    u1 = cv(0);
    u2 = cv(1);
  }
  const double len1 = norm(u1), len2 = norm(u2), gam = vecang(u1, u2);
  if (std::abs(len1 - len2) < 1e-3 * std::max(len1, 1.0) && std::abs(gam - 60.0) < 0.1) {
    for (int r = 0; r < 3; ++r) P[static_cast<size_t>(r)][1] -= P[static_cast<size_t>(r)][0];
    u2 = cv(1);
  }
  Vec3 v3 = cv(2);
  const double G11 = dot(u1, u1), G12 = dot(u1, u2), G22 = dot(u2, u2), detG = G11 * G22 - G12 * G12;
  if (std::abs(detG) > 1e-16) {
    const double r1 = dot(u1, v3), r2 = dot(u2, v3);
    const long long m1 = std::lround((G22 * r1 - G12 * r2) / detG), m2 = std::lround((-G12 * r1 + G11 * r2) / detG);
    for (int r = 0; r < 3; ++r) P[static_cast<size_t>(r)][2] = P[static_cast<size_t>(r)][2] - m1 * P[static_cast<size_t>(r)][0] - m2 * P[static_cast<size_t>(r)][1];
    v3 = cv(2);
    double best = dot(v3, v3);
    int bm1 = 0, bm2 = 0;
    for (int d1 = -1; d1 <= 1; ++d1)
      for (int d2 = -1; d2 <= 1; ++d2) {
        if (d1 == 0 && d2 == 0) continue;
        Vec3 vt;
        for (int r = 0; r < 3; ++r) vt[static_cast<size_t>(r)] = v3[static_cast<size_t>(r)] - d1 * u1[static_cast<size_t>(r)] - d2 * u2[static_cast<size_t>(r)];
        const double tn = dot(vt, vt);
        if (tn < best - 1e-12 * std::max(best, 1.0)) {
          best = tn;
          bm1 = d1;
          bm2 = d2;
        }
      }
    if (bm1 != 0 || bm2 != 0) {
      for (int r = 0; r < 3; ++r) P[static_cast<size_t>(r)][2] = P[static_cast<size_t>(r)][2] - bm1 * P[static_cast<size_t>(r)][0] - bm2 * P[static_cast<size_t>(r)][1];
      v3 = cv(2);
    }
  }
  setcolv(Ho, 0, u1);
  setcolv(Ho, 1, u2);
  setcolv(Ho, 2, v3);
}

/// slab_find_ortho_2d: smallest exact orthogonal surface supercell (|gamma-90| <= 0.05 deg, det <= 12)
bool slab_find_ortho_2d(const Vec3& u1, const Vec3& u2, long long P2[2][2], int& N) {
  P2[0][0] = 1; P2[1][0] = 0; P2[0][1] = 0; P2[1][1] = 1;
  N = 1;
  if (std::abs(vecang(u1, u2) - 90.0) <= 0.05) return true;
  std::vector<std::array<long long, 2>> idx;
  std::vector<Vec3> xyz;
  std::vector<double> len;
  for (long long m1 = -6; m1 <= 6; ++m1)
    for (long long m2 = -6; m2 <= 6; ++m2) {
      if (m1 == 0 && m2 == 0) continue;
      if (gcd2(m1, m2) != 1) continue;
      if (m1 < 0 || (m1 == 0 && m2 < 0)) continue;
      if (idx.size() >= 200) break;
      idx.push_back({m1, m2});
      Vec3 v;
      for (int r = 0; r < 3; ++r) v[static_cast<size_t>(r)] = static_cast<double>(m1) * u1[static_cast<size_t>(r)] + static_cast<double>(m2) * u2[static_cast<size_t>(r)];
      xyz.push_back(v);
      len.push_back(norm(v));
    }
  bool found = false;
  long long best_det = 13;
  double best_l = 1e30;
  for (size_t i = 0; i < idx.size(); ++i)
    for (size_t j = i + 1; j < idx.size(); ++j) {
      long long dv = idx[i][0] * idx[j][1] - idx[i][1] * idx[j][0];
      if (dv == 0 || std::llabs(dv) > 12) continue;
      if (std::abs(vecang(xyz[i], xyz[j]) - 90.0) > 0.05) continue;
      const double ls = len[i] + len[j];
      if (std::llabs(dv) < best_det || (std::llabs(dv) == best_det && ls < best_l - 1e-8)) {
        auto c1 = idx[i], c2 = idx[j];
        if (dv < 0) {
          c2 = {-c2[0], -c2[1]};
          dv = -dv;
        }
        if (len[i] > len[j] + 1e-8) {
          const auto t = c1;
          c1 = c2;
          c2 = {-t[0], -t[1]};
        }
        P2[0][0] = c1[0]; P2[1][0] = c1[1]; P2[0][1] = c2[0]; P2[1][1] = c2[1];
        best_det = dv;
        best_l = ls;
        N = static_cast<int>(dv);
        found = true;
      }
    }
  return found;
}

/// slab_analyze_sublayers: candidate cleavage planes, sorted by shift; returns the default plane (0-based)
struct CutPlane {
  double w, gap;
  std::string bot, top;
  bool sym;
};
std::vector<CutPlane> slab_analyze_sublayers(const std::vector<double>& wb, const std::vector<int>& eb, double d_hkl, double ztol, int& idef) {
  const int n = static_cast<int>(wb.size());
  std::vector<int> ord(static_cast<size_t>(n));
  std::vector<double> zs(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) {
    ord[static_cast<size_t>(i)] = i;
    zs[static_cast<size_t>(i)] = (wb[static_cast<size_t>(i)] - std::floor(wb[static_cast<size_t>(i)])) * d_hkl;
  }
  for (int i = 0; i < n - 1; ++i)
    for (int j = i + 1; j < n; ++j)
      if (zs[static_cast<size_t>(ord[static_cast<size_t>(j)])] < zs[static_cast<size_t>(ord[static_cast<size_t>(i)])]) std::swap(ord[static_cast<size_t>(i)], ord[static_cast<size_t>(j)]);
  auto Zs = [&](int i) { return zs[static_cast<size_t>(ord[static_cast<size_t>(i)])]; };
  double gmax = -1;
  int kmax = n - 1;
  for (int i = 0; i < n; ++i) {
    const double g = i < n - 1 ? Zs(i + 1) - Zs(i) : (Zs(0) + d_hkl) - Zs(n - 1);
    if (g > gmax) {
      gmax = g;
      kmax = i;
    }
  }
  std::vector<int> cyc(static_cast<size_t>(n)), sid(static_cast<size_t>(n));
  std::vector<double> zu(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) {
    cyc[static_cast<size_t>(i)] = ord[static_cast<size_t>((kmax + 1 + i) % n)];
    double z = zs[static_cast<size_t>(cyc[static_cast<size_t>(i)])];
    if (i > 0 && z < zu[static_cast<size_t>(i - 1)] - 1e-10) z = z + d_hkl;
    zu[static_cast<size_t>(i)] = z;
  }
  int nsub = 1;
  sid[0] = 1;
  if (gmax > ztol) {
    for (int i = 1; i < n; ++i) {
      if (zu[static_cast<size_t>(i)] - zu[static_cast<size_t>(i - 1)] > ztol) ++nsub;
      sid[static_cast<size_t>(i)] = nsub;
    }
  } else {
    std::fill(sid.begin(), sid.end(), 1);
  }
  std::vector<double> zlo(static_cast<size_t>(nsub), 1e30), zhi(static_cast<size_t>(nsub), -1e30);
  std::vector<std::string> comp(static_cast<size_t>(nsub));
  for (int m = 1; m <= nsub; ++m) {
    std::vector<int> el;
    for (int i = 0; i < n; ++i)
      if (sid[static_cast<size_t>(i)] == m) {
        zlo[static_cast<size_t>(m - 1)] = std::min(zlo[static_cast<size_t>(m - 1)], zu[static_cast<size_t>(i)]);
        if (zu[static_cast<size_t>(i)] > zhi[static_cast<size_t>(m - 1)]) zhi[static_cast<size_t>(m - 1)] = zu[static_cast<size_t>(i)];
        el.push_back(eb[static_cast<size_t>(cyc[static_cast<size_t>(i)])]);
      }
    comp[static_cast<size_t>(m - 1)] = slab_formula(el, 32);
  }
  std::vector<CutPlane> cuts(static_cast<size_t>(nsub));
  for (int m = 1; m <= nsub; ++m) {
    const int inext = m % nsub + 1;
    const double zg = m < nsub ? zlo[static_cast<size_t>(inext - 1)] - zhi[static_cast<size_t>(m - 1)] : (zlo[0] + d_hkl) - zhi[static_cast<size_t>(nsub - 1)];
    CutPlane& c = cuts[static_cast<size_t>(m - 1)];
    c.gap = std::max(0.0, zg * b2a);
    c.w = frac_wrap((zhi[static_cast<size_t>(m - 1)] + 0.5 * zg) / d_hkl);
    c.bot = comp[static_cast<size_t>(inext - 1)];
    c.top = comp[static_cast<size_t>(m - 1)];
    c.sym = true;
    for (int j = 1; j <= (nsub + 1) / 2; ++j) {
      const int ib = (m + j - 1) % nsub + 1, it = (m + nsub - j) % nsub + 1;
      if (comp[static_cast<size_t>(ib - 1)] != comp[static_cast<size_t>(it - 1)]) {
        c.sym = false;
        break;
      }
    }
  }
  for (int i = 0; i < nsub - 1; ++i)
    for (int j = i + 1; j < nsub; ++j)
      if (cuts[static_cast<size_t>(j)].w < cuts[static_cast<size_t>(i)].w - 1e-10) std::swap(cuts[static_cast<size_t>(i)], cuts[static_cast<size_t>(j)]);
  double best_all = -1, best_pal = -1;
  int igap = 0, ipal = -1;
  for (int m = 0; m < nsub; ++m) {
    if (cuts[static_cast<size_t>(m)].gap > best_all + 1e-8) {
      best_all = cuts[static_cast<size_t>(m)].gap;
      igap = m;
    }
    if (cuts[static_cast<size_t>(m)].sym && cuts[static_cast<size_t>(m)].gap > best_pal + 1e-8) {
      best_pal = cuts[static_cast<size_t>(m)].gap;
      ipal = m;
    }
  }
  if (best_all >= 2.2) idef = (ipal >= 0 && best_all - best_pal <= 0.05) ? ipal : igap;
  else idef = ipal >= 0 ? ipal : igap;
  return cuts;
}

/// slab_classify_for_cut
struct CutClass {
  std::vector<long long> s_wrap;
  std::vector<int> msub;  // 1-based sublayer of each atom
  int nsub = 1;
  std::vector<std::string> comp;
  std::vector<double> zlo, zhi;
};
CutClass slab_classify_for_cut(const std::vector<double>& wb, const std::vector<int>& eb, double d_hkl, double w_cut, double ztol) {
  const int n = static_cast<int>(wb.size());
  CutClass c;
  c.s_wrap.resize(static_cast<size_t>(n));
  c.msub.resize(static_cast<size_t>(n));
  std::vector<double> wsh(static_cast<size_t>(n));
  std::vector<int> ord(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) {
    const double wd = wb[static_cast<size_t>(i)] - w_cut;
    c.s_wrap[static_cast<size_t>(i)] = static_cast<long long>(std::floor(wd + 1e-7));
    wsh[static_cast<size_t>(i)] = wd - static_cast<double>(c.s_wrap[static_cast<size_t>(i)]);
    if (wsh[static_cast<size_t>(i)] < 0) wsh[static_cast<size_t>(i)] = 0;
    ord[static_cast<size_t>(i)] = i;
  }
  for (int i = 0; i < n - 1; ++i)
    for (int j = i + 1; j < n; ++j)
      if (wsh[static_cast<size_t>(ord[static_cast<size_t>(j)])] < wsh[static_cast<size_t>(ord[static_cast<size_t>(i)])]) std::swap(ord[static_cast<size_t>(i)], ord[static_cast<size_t>(j)]);
  c.nsub = 1;
  c.msub[static_cast<size_t>(ord[0])] = 1;
  for (int i = 1; i < n; ++i) {
    if ((wsh[static_cast<size_t>(ord[static_cast<size_t>(i)])] - wsh[static_cast<size_t>(ord[static_cast<size_t>(i - 1)])]) * d_hkl > ztol) ++c.nsub;
    c.msub[static_cast<size_t>(ord[static_cast<size_t>(i)])] = c.nsub;
  }
  c.comp.resize(static_cast<size_t>(c.nsub));
  c.zlo.assign(static_cast<size_t>(c.nsub), 1e30);
  c.zhi.assign(static_cast<size_t>(c.nsub), -1e30);
  for (int m = 1; m <= c.nsub; ++m) {
    std::vector<int> el;
    for (int i = 0; i < n; ++i)
      if (c.msub[static_cast<size_t>(i)] == m) {
        const double z = wsh[static_cast<size_t>(i)] * d_hkl;
        if (z < c.zlo[static_cast<size_t>(m - 1)]) c.zlo[static_cast<size_t>(m - 1)] = z;
        if (z > c.zhi[static_cast<size_t>(m - 1)]) c.zhi[static_cast<size_t>(m - 1)] = z;
        el.push_back(eb[static_cast<size_t>(i)]);
      }
    c.comp[static_cast<size_t>(m - 1)] = slab_formula(el, 32);
  }
  return c;
}

/// guessnelec (as in io_struct.cpp)
void slab_guessnelec(Wavefunction& w) {
  double ne = 0;
  for (const auto& a : w.atoms) ne += a.nuclear_charge;
  const long n = std::lround(ne);
  const double nb = static_cast<double>(n % 2 == 0 ? n / 2 : (n - 1) / 2);
  w.declared_electrons = std::array<double, 2>{n % 2 == 0 ? nb : nb + 1, nb};
}

std::string i0(long long v) { return std::to_string(v); }

}  // namespace

std::string geom_cleave_slab(Wavefunction& w, const SlabOptions& opt) {
  if (w.cell.dims == 0)
    throw std::invalid_argument("To use this function, cell information must be provided by your input file! See Section 2.9.3 of Multiwfn manual for detail");
  if (w.cell.dims != 3) throw std::invalid_argument("Surface slab cleaving requires a 3D periodic crystal structure!");
  Mat3 Horig;
  std::string o = init_and_check(w, Horig);
  const int ncen = w.natoms();
  std::vector<int> elem_orig;
  for (const auto& a : w.atoms) elem_orig.push_back(a.Z);
  const std::string bulk_formula = slab_formula(elem_orig, 64);
  o += "   Atoms:" + I(ncen, 6) + "   Formula: " + bulk_formula + "\n";

  // slab_parse_miller
  const auto& mi = opt.miller;
  long long h, k, l;
  if (mi.size() == 3) {
    h = mi[0]; k = mi[1]; l = mi[2];
  } else if (mi.size() == 4) {
    if (mi[0] + mi[1] + mi[2] != 0) throw std::invalid_argument("For 4-index Bravais-Miller (h, k, i, l), h + k + i must equal 0!");
    h = mi[0]; k = mi[1]; l = mi[3];
  } else {
    throw std::invalid_argument("Invalid Miller index format, please input 3 (or 4) integers!");
  }
  if (h == 0 && k == 0 && l == 0) throw std::invalid_argument("Miller index (0, 0, 0) is invalid!");
  const long long gin = gcd3(h, k, l);
  if (gin > 1) {
    h /= gin; k /= gin; l /= gin;
    o += " Note: Reduced Miller index to coprime integers: (" + i0(h) + ", " + i0(k) + ", " + i0(l) + ")\n";
  }

  // settings (the original's menu options, applied in the order 7, 8, 9, 2-6)
  if (opt.thickness_mode == 1 && opt.thickness_count < 1) throw std::invalid_argument("Must be an integer >= 1!");
  if (opt.thickness_mode == 2 && opt.thickness_count < 1) throw std::invalid_argument("Must be an integer >= 1!");
  if (opt.thickness_mode == 3 && !(opt.min_thickness >= 0)) throw std::invalid_argument("Must be a non-negative real number!");
  if (!(opt.vacuum >= 0)) throw std::invalid_argument("Vacuum thickness must be >= 0!");
  if (opt.size_na < 1 || opt.size_nb < 1) throw std::invalid_argument("Please input 1 or 2 positive integers!");
  if (opt.target_a != 0 || opt.target_b != 0)
    if (!(opt.target_a > 0 && opt.target_b > 0)) throw std::invalid_argument("Please input 1 or 2 positive real numbers!");
  if (opt.bottom_z && !(*opt.bottom_z >= 0)) throw std::invalid_argument("Z coordinate must be >= 0!");
  if (!(opt.layer_tolerance > 0)) throw std::invalid_argument("Tolerance must be > 0!");

  const PrimDetect pd = slab_detect_primcell(w, Horig, 0.01);
  const int ntrans = pd.ntrans;
  const bool use_prim = ntrans > 1 && opt.use_primitive;
  const double ztol_A = opt.layer_tolerance, vac_A = opt.vacuum;

  // base cell
  Mat3 Hb;
  std::vector<Vec3> fb;
  std::vector<int> srcb;
  long long hu = h, ku = k, lu = l;
  if (use_prim) {
    Hb = pd.Hprim;
    fb = pd.f;
    srcb = pd.src;
    IVec hp;
    for (int i = 0; i < 3; ++i) hp[static_cast<size_t>(i)] = pd.Q[0][static_cast<size_t>(i)] * h + pd.Q[1][static_cast<size_t>(i)] * k + pd.Q[2][static_cast<size_t>(i)] * l;
    const long long gp = gcd3(hp[0], hp[1], hp[2]);
    hu = hp[0] / gp; ku = hp[1] / gp; lu = hp[2] / gp;
  } else {
    Hb = Horig;
    const Mat3 Hi = invmat_3x3(Horig);
    for (int i = 0; i < ncen; ++i) {
      Vec3 f = matvec(Hi, w.atoms[static_cast<size_t>(i)].xyz_bohr);
      for (auto& x : f) x = frac_wrap(x);
      fb.push_back(f);
      srcb.push_back(i);
    }
  }
  const int nb = static_cast<int>(fb.size());
  std::vector<int> eb;
  for (int i : srcb) eb.push_back(w.atoms[static_cast<size_t>(i)].Z);
  IMat Phkl;
  Mat3 Ho{};
  double d_hkl;
  Vec3 n_hat;
  slab_miller_basis(hu, ku, lu, Hb, Phkl, Ho, d_hkl, n_hat);
  long long P2o[2][2];
  int Northo;
  const bool found_orth = slab_find_ortho_2d(col(Ho, 0), col(Ho, 1), P2o, Northo);
  const bool use_ortho = opt.orthogonal && found_orth && Northo > 1;
  const Mat3 Hoi = invmat_3x3(Ho);
  std::vector<Vec3> fo(static_cast<size_t>(nb));
  std::vector<double> wb(static_cast<size_t>(nb));
  for (int i = 0; i < nb; ++i) {
    Vec3 f = matvec(Hoi, matvec(Hb, fb[static_cast<size_t>(i)]));
    for (auto& x : f) x = frac_wrap(x);
    fo[static_cast<size_t>(i)] = f;
    wb[static_cast<size_t>(i)] = f[2];
  }
  int ithick = opt.thickness_mode == 0 ? 1 : opt.thickness_mode;
  long long n_rep = opt.thickness_mode == 1 ? opt.thickness_count : std::max(1L, std::lround(8.0 / (d_hkl * b2a)));
  long long n_sub_keep = opt.thickness_mode == 2 ? opt.thickness_count : 4;
  const double min_thick = opt.min_thickness;

  int idef;
  const auto cuts = slab_analyze_sublayers(wb, eb, d_hkl, ztol_A / b2a, idef);
  const int nsub = static_cast<int>(cuts.size());
  int icut = idef + 1;
  double w_cut = cuts[static_cast<size_t>(idef)].w;
  if (opt.cut > 0) {
    if (opt.cut > nsub) throw std::invalid_argument("Index out of range! (" + std::to_string(nsub) + " cleavage planes detected)");
    icut = opt.cut;
    w_cut = cuts[static_cast<size_t>(icut - 1)].w;
  } else if (opt.cut == -1) {
    icut = -1;
    w_cut = opt.shift - std::floor(opt.shift);
  }
  const CutClass cc = slab_classify_for_cut(wb, eb, d_hkl, w_cut, ztol_A / b2a);
  const int nsc = cc.nsub;
  long long n_rep_act;
  if (ithick == 1) {
    n_rep_act = n_rep;
    n_sub_keep = n_rep_act * nsc;
  } else if (ithick == 2) {
    n_rep_act = (n_sub_keep + nsc - 1) / nsc;
  } else {
    n_rep_act = 1;
    while ((static_cast<double>(n_rep_act - 1) * d_hkl + (cc.zhi[static_cast<size_t>(nsc - 1)] - cc.zlo[0])) * b2a < min_thick - 1e-6) {
      ++n_rep_act;
      if (n_rep_act > 500) break;
    }
    n_rep = n_rep_act;
    n_sub_keep = n_rep_act * nsc;
  }
  const int m_bot = 1;
  const int m_top = static_cast<int>((n_sub_keep - 1) % nsc) + 1;
  const long long krep_top = (n_sub_keep - 1) / nsc;
  const double slab_thick = (static_cast<double>(krep_top) * d_hkl + cc.zhi[static_cast<size_t>(m_top - 1)] - cc.zlo[0]) * b2a;
  long long P2u[2][2] = {{1, 0}, {0, 1}};
  if (use_ortho)
    for (int i = 0; i < 2; ++i)
      for (int j = 0; j < 2; ++j) P2u[i][j] = P2o[i][j];
  Vec3 u1u, u2u;
  for (int r = 0; r < 3; ++r) {
    u1u[static_cast<size_t>(r)] = static_cast<double>(P2u[0][0]) * Ho[static_cast<size_t>(r)][0] + static_cast<double>(P2u[1][0]) * Ho[static_cast<size_t>(r)][1];
    u2u[static_cast<size_t>(r)] = static_cast<double>(P2u[0][1]) * Ho[static_cast<size_t>(r)][0] + static_cast<double>(P2u[1][1]) * Ho[static_cast<size_t>(r)][1];
  }
  const double unit_a = norm(u1u) * b2a, unit_b = norm(u2u) * b2a;
  const bool len_mode = opt.target_a > 0;
  long long na = opt.size_na, nbr = opt.size_nb;
  if (len_mode) {
    na = std::max(1L, std::lround(opt.target_a / unit_a));
    nbr = std::max(1L, std::lround(opt.target_b / unit_b));
  }
  const long long N2d = use_ortho ? Northo * na * nbr : na * nbr;
  Mat3 Hs2{};
  setcolv(Hs2, 0, scale(static_cast<double>(na), u1u));
  setcolv(Hs2, 1, scale(static_cast<double>(nbr), u2u));
  setcolv(Hs2, 2, col(Ho, 2));
  const double surf_a = norm(col(Hs2, 0)) * b2a, surf_b = norm(col(Hs2, 1)) * b2a, surf_gam = vecang(col(Hs2, 0), col(Hs2, 1));
  double area;
  {  // calc_vecarea
    const Vec3 v1 = scale(b2a, col(Hs2, 0)), v2 = scale(b2a, col(Hs2, 1));
    const double v2n = norm(v2);
    const double t = v1[0] * (v2[0] / v2n) + v1[1] * (v2[1] / v2n) + v1[2] * (v2[2] / v2n);
    area = std::sqrt((v1[0] * v1[0] + v1[1] * v1[1] + v1[2] * v1[2]) - t * t) * v2n;
  }
  long long nkeep_unit = 0;
  for (int i = 0; i < nb; ++i)
    if (cc.msub[static_cast<size_t>(i)] <= m_top) ++nkeep_unit;
  const long long n_new_est = N2d * (krep_top * nb + nkeep_unit);

  // final state of the original's menu
  o += " \n ================ Cleave surface slab: (" + i0(h) + ", " + i0(k) + ", " + i0(l) + ") ================\n";
  if (use_prim) o += " Primitive cell used (vol factor 1/" + i0(ntrans) + ", prim. Miller: (" + i0(hu) + ", " + i0(ku) + ", " + i0(lu) + "))\n";
  o += " Surface cell: a'=" + fmt_F(surf_a, 9, 4) + " A,  b'=" + fmt_F(surf_b, 9, 4) + " A,  gamma'=" + fmt_F(surf_gam, 8, 3) + " deg,  Area=" +
       fmt_F(area, 9, 3) + " A^2\n";
  o += " d_hkl =" + fmt_F(d_hkl * b2a, 8, 4) + " A   (" + i0(nsc) + " sublayer(s) & " + i0(nb) + " atom(s) per repeat unit)   Est. slab atoms:" +
       I(n_new_est, 6) + "\n";
  o += " Preview: thickness =" + fmt_F(slab_thick, 8, 3) + " A,  Bottom: " + cc.comp[static_cast<size_t>(m_bot - 1)] + ",  Top: " +
       cc.comp[static_cast<size_t>(m_top - 1)] + "\n";
  o += " \n Detected cleavage planes (terminations within 1 repeat unit):\n";
  for (int m = 0; m < nsub; ++m) {
    const auto& c = cuts[static_cast<size_t>(m)];
    o += "  " + I(m + 1, 3) + ") Shift=" + fmt_F(c.w, 7, 4) + "  Gap=" + fmt_F(c.gap, 7, 3) + " A   Bottom: " + a12(c.bot) + "  Top: " + a12(c.top) +
         (c.sym ? " [Symmetric]" : "") + "\n";
  }
  o += " \n";
  o += "  1 Set Miller index (h k l)                    Current: (" + i0(h) + ", " + i0(k) + ", " + i0(l) + ")\n";
  if (ithick == 1)
    o += "  2 Set slab thickness / number of layers       Current:" + I(n_rep_act, 4) + " repeat unit(s) (" + i0(n_sub_keep) + " sublayers, " +
         fmt_F(slab_thick, 6, 2) + " A)\n";
  else if (ithick == 2)
    o += "  2 Set slab thickness / number of layers       Current:" + I(n_sub_keep, 4) + " atomic sublayer(s) (" + fmt_F(slab_thick, 6, 2) + " A)\n";
  else
    o += "  2 Set slab thickness / number of layers       Current: >=" + fmt_F(min_thick, 6, 2) + " A (" + i0(n_rep_act) + " repeat units, " +
         fmt_F(slab_thick, 6, 2) + " A)\n";
  if (vac_A > 1e-6) o += "  3 Set vacuum thickness                        Current:" + fmt_F(vac_A, 8, 3) + " Angstrom\n";
  else o += "  3 Set vacuum thickness                        Current:  0.000 Angstrom (oriented bulk cell)\n";
  if (icut > 0) o += "  4 Set cleavage plane (termination / shift)    Current: #" + i0(icut) + " (shift=" + fmt_F(w_cut, 7, 4) + ")\n";
  else o += "  4 Set cleavage plane (termination / shift)    Current: Custom (shift=" + fmt_F(w_cut, 7, 4) + ")\n";
  if (!len_mode)
    o += "  5 Set in-plane supercell / surface size       Current: " + i0(na) + " x " + i0(nbr) + " (" + fmt_F(surf_a, 6, 2) + " x " + fmt_F(surf_b, 6, 2) + " A)\n";
  else
    o += "  5 Set in-plane supercell / surface size       Current: ~" + fmt_F(opt.target_a, 5, 1) + " x " + fmt_F(opt.target_b, 5, 1) + " A -> " + i0(na) +
         " x " + i0(nbr) + " (" + fmt_F(surf_a, 6, 2) + " x " + fmt_F(surf_b, 6, 2) + " A)\n";
  double zbot = opt.bottom_z ? *opt.bottom_z : 2.0;
  if (!opt.bottom_z) o += "  6 Set slab Z positioning                      Current: Centered in c\n";
  else o += "  6 Set slab Z positioning                      Current: Bottom atom at Z =" + fmt_F(zbot, 7, 3) + " A\n";
  if (ntrans > 1) {
    if (use_prim) o += "  7 Use minimal surface periodicity             Current: Yes (1/" + i0(ntrans) + " bulk vol, minimal surface cell)\n";
    else o += "  7 Use minimal surface periodicity             Current: No (use loaded conventional cell)\n";
  } else {
    o += "  7 Use minimal surface periodicity             Current: N/A (input cell is already primitive)\n";
  }
  if (use_ortho) o += "  8 Toggle orthogonalizing surface cell (a'b')  Current: Yes (exact 90 deg, area x" + i0(Northo) + ")\n";
  else if (found_orth && Northo > 1) o += "  8 Toggle orthogonalizing surface cell (a'b')  Current: No (exact 90 deg exists, area x" + i0(Northo) + ")\n";
  else if (found_orth && Northo == 1) o += "  8 Toggle orthogonalizing surface cell (a'b')  Current: Already orthogonal (90 deg)\n";
  else o += "  8 Toggle orthogonalizing surface cell (a'b')  Current: No (no small exact 90 deg cell)\n";
  o += "  9 Set layer grouping tolerance                Current:" + fmt_F(ztol_A, 7, 4) + " Angstrom\n";

  // option 0: build
  if (vac_A <= 1e-6 && n_sub_keep % nsc != 0)
    throw std::invalid_argument("Zero vacuum (oriented 3D bulk cell) requires a complete integer number of repeat units!");
  if (vac_A > 1e-6 && opt.bottom_z && zbot > vac_A) {
    o += "\n Warning: Bottom Z (" + fmt_F(zbot, 7, 3) + " A) exceeds vacuum thickness; clamping to vacuum/2.\n";
    zbot = 0.5 * vac_A;
  }
  IMat Pin{};
  Pin[0][0] = P2u[0][0] * na; Pin[1][0] = P2u[1][0] * na;
  Pin[0][1] = P2u[0][1] * nbr; Pin[1][1] = P2u[1][1] * nbr;
  Pin[2][2] = 1;
  const IMat Hnf2 = hnf_3xn({coli(Pin, 0), coli(Pin, 1), coli(Pin, 2)});
  // ct_align_rotmat
  Mat3 R{}, Ha;
  {
    Vec3 e1 = col(Hs2, 0);
    const double n1 = norm(e1);
    for (auto& x : e1) x = x / n1;
    Vec3 e3 = vecprod(col(Hs2, 0), col(Hs2, 1));
    const double n3 = norm(e3);
    for (auto& x : e3) x = x / n3;
    const Vec3 e2 = vecprod(e3, e1);
    R = Mat3{{{e1[0], e1[1], e1[2]}, {e2[0], e2[1], e2[2]}, {e3[0], e3[1], e3[2]}}};
    Ha = matmul(R, Hs2);
    for (auto& r : Ha)
      for (auto& x : r)
        if (std::abs(x) < 1e-10) x = 0;
  }
  const double A2[2][2] = {{Ha[0][0], Ha[0][1]}, {Ha[1][0], Ha[1][1]}};
  const double detA2 = A2[0][0] * A2[1][1] - A2[0][1] * A2[1][0];
  const double A2i[2][2] = {{A2[1][1] / detA2, -A2[0][1] / detA2}, {-A2[1][0] / detA2, A2[0][0] / detA2}};
  std::vector<Vec3> xyz;
  std::vector<int> src_new, elem_new;
  for (long long kr = 0; kr < n_rep_act; ++kr)
    for (int ia = 0; ia < nb; ++ia) {
      if (kr * nsc + cc.msub[static_cast<size_t>(ia)] > n_sub_keep) continue;
      for (long long t1 = 0; t1 < Hnf2[0][0]; ++t1)
        for (long long t2 = 0; t2 < Hnf2[1][1]; ++t2) {
          const Vec3& f = fo[static_cast<size_t>(ia)];
          const double c1 = f[0] + static_cast<double>(t1), c2 = f[1] + static_cast<double>(t2),
                       c3 = f[2] - static_cast<double>(cc.s_wrap[static_cast<size_t>(ia)]) + static_cast<double>(kr);
          Vec3 rr;
          for (int r = 0; r < 3; ++r) rr[static_cast<size_t>(r)] = c1 * Ho[static_cast<size_t>(r)][0] + c2 * Ho[static_cast<size_t>(r)][1] + c3 * Ho[static_cast<size_t>(r)][2];
          const Vec3 ral = matvec(R, rr);
          double uv[2] = {A2i[0][0] * ral[0] + A2i[0][1] * ral[1], A2i[1][0] * ral[0] + A2i[1][1] * ral[1]};
          uv[0] = frac_wrap(uv[0]);
          uv[1] = frac_wrap(uv[1]);
          xyz.push_back({A2[0][0] * uv[0] + A2[0][1] * uv[1], A2[1][0] * uv[0] + A2[1][1] * uv[1], ral[2]});
          src_new.push_back(srcb[static_cast<size_t>(ia)]);
          elem_new.push_back(eb[static_cast<size_t>(ia)]);
        }
    }
  const int n_new = static_cast<int>(xyz.size());
  double zmin = xyz[0][2], zmax = xyz[0][2];
  for (const auto& p : xyz) {
    zmin = std::min(zmin, p[2]);
    zmax = std::max(zmax, p[2]);
  }
  Mat3 Hf{};
  setcolv(Hf, 0, col(Ha, 0));
  setcolv(Hf, 1, col(Ha, 1));
  if (vac_A > 1e-6) {
    const double Lc = (zmax - zmin) + vac_A / b2a;
    const double zshift = opt.bottom_z ? (zbot / b2a) - zmin : 0.5 * (vac_A / b2a) - zmin;
    for (auto& p : xyz) p[2] = p[2] + zshift;
    setcolv(Hf, 2, {0, 0, Lc});
  } else {
    setcolv(Hf, 2, scale(static_cast<double>(n_rep_act), col(Ha, 2)));
    const Mat3 Hfi = invmat_3x3(Hf);
    for (auto& p : xyz) {
      Vec3 f3 = matvec(Hfi, p);
      for (auto& x : f3) x = frac_wrap(x);
      p = matvec(Hf, f3);
    }
  }
  std::vector<int> zord(static_cast<size_t>(n_new));
  for (int i = 0; i < n_new; ++i) zord[static_cast<size_t>(i)] = i;
  for (int i = 0; i < n_new - 1; ++i)
    for (int j = i + 1; j < n_new; ++j) {
      const Vec3 &pj = xyz[static_cast<size_t>(zord[static_cast<size_t>(j)])], &pi = xyz[static_cast<size_t>(zord[static_cast<size_t>(i)])];
      if (pj[2] < pi[2] - 1e-6 || (std::abs(pj[2] - pi[2]) <= 1e-6 && pj[1] < pi[1] - 1e-6) ||
          (std::abs(pj[2] - pi[2]) <= 1e-6 && std::abs(pj[1] - pi[1]) <= 1e-6 && pj[0] < pi[0] - 1e-6))
        std::swap(zord[static_cast<size_t>(i)], zord[static_cast<size_t>(j)]);
    }
  Mat3 Ptot = matmul(dbl(Phkl), dbl(Pin));
  if (use_prim) {
    Mat3 Qd = dbl(pd.Q);
    for (auto& r : Qd)
      for (auto& x : r) x = x / static_cast<double>(ntrans);
    Ptot = matmul(matmul(Qd, dbl(Phkl)), dbl(Pin));
  }
  const Mat3 Mrow = transpose(Ptot);
  double mdev = 0;
  for (const auto& r : Mrow)
    for (double x : r) mdev = std::max(mdev, std::abs(x - std::round(x)));
  const bool is_int = mdev < 1e-8;
  const std::string sformula = slab_formula(elem_new, 64);
  const bool is_stoich = slab_is_stoich(elem_orig, elem_new);
  bool is_sym = cc.comp[static_cast<size_t>(m_bot - 1)] == cc.comp[static_cast<size_t>(m_top - 1)];
  if (is_sym)
    for (long long j = 1; j <= (n_sub_keep + 1) / 2; ++j) {
      const long long i = (j - 1) % nsc + 1, m = (n_sub_keep - j) % nsc + 1;
      if (cc.comp[static_cast<size_t>(i - 1)] != cc.comp[static_cast<size_t>(m - 1)]) {
        is_sym = false;
        break;
      }
    }
  double dmin_A = -1;
  if (n_new >= 2 && n_new <= 3000) {
    double dmin2 = 1e30;
    const int dkmax = vac_A <= 1e-6 ? 1 : 0;
    for (int i = 0; i < n_new; ++i)
      for (int j = i; j < n_new; ++j)
        for (int di = -1; di <= 1; ++di)
          for (int dj = -1; dj <= 1; ++dj)
            for (int dk = -dkmax; dk <= dkmax; ++dk) {
              if (i == j && di == 0 && dj == 0 && dk == 0) continue;
              Vec3 dr;
              for (int r = 0; r < 3; ++r)
                dr[static_cast<size_t>(r)] = xyz[static_cast<size_t>(j)][static_cast<size_t>(r)] - xyz[static_cast<size_t>(i)][static_cast<size_t>(r)] +
                                             di * Hf[static_cast<size_t>(r)][0] + dj * Hf[static_cast<size_t>(r)][1] + dk * Hf[static_cast<size_t>(r)][2];
              const double s = dr[0] * dr[0] + dr[1] * dr[1] + dr[2] * dr[2];
              if (s < dmin2) dmin2 = s;
            }
    if (dmin2 < 1e29) dmin_A = std::sqrt(dmin2) * b2a;
  }
  const auto old = w.atoms;
  w.atoms.clear();
  for (int i = 0; i < n_new; ++i) {
    const int j = zord[static_cast<size_t>(i)];
    Atom x = old[static_cast<size_t>(src_new[static_cast<size_t>(j)])];
    x.xyz_bohr = xyz[static_cast<size_t>(j)];
    w.atoms.push_back(x);
  }
  update_cell(w, Hf, 1.0);
  slab_guessnelec(w);

  o += " \n Surface slab cleaving completed!\n";
  o += " Miller index: (" + i0(h) + ", " + i0(k) + ", " + i0(l) + ")   (Number of atoms:" + I(ncen, 7) + " ->" + I(n_new, 7) + ")\n";
  if (use_prim) o += " Reduced primitive cell used (1/" + i0(ntrans) + " bulk vol; prim. Miller: (" + i0(hu) + ", " + i0(ku) + ", " + i0(lu) + "))\n";
  o += " Orientation matrix M relative to original bulk cell (a', b' = surface vectors; c_bulk' = 1 repeat):\n";
  const char* lab[3] = {"   a'      =", "   b'      =", "   c_bulk' ="};
  for (int i = 0; i < 3; ++i) {
    const auto& r = Mrow[static_cast<size_t>(i)];
    if (is_int) o += std::string(lab[i]) + I(std::lround(r[0]), 4) + "*a" + Isp(std::lround(r[1]), 4) + "*b" + Isp(std::lround(r[2]), 4) + "*c\n";
    else o += std::string(lab[i]) + fmt_F(r[0], 9, 5) + "*a" + Fsp(r[1], 9, 5) + "*b" + Fsp(r[2], 9, 5) + "*c\n";
  }
  o += " Interplanar spacing d_hkl:" + fmt_F(d_hkl * b2a, 10, 5) + " A    Surface area:" + fmt_F(area, 11, 4) + " A^2\n";
  if (vac_A > 1e-6) o += " Slab thickness (z_max - z_min):" + fmt_F((zmax - zmin) * b2a, 9, 4) + " A    Vacuum thickness:" + fmt_F(vac_A, 9, 4) + " A\n";
  else o += " Oriented 3D bulk cell (vacuum = 0.000 A), repeat units:" + I(n_rep_act, 4) + "\n";
  o += " Atomic sublayers:" + I(n_sub_keep, 4) + "   Bottom layer: " + cc.comp[static_cast<size_t>(m_bot - 1)] + "   Top layer: " + cc.comp[static_cast<size_t>(m_top - 1)] + "\n";
  o += " Formula: " + sformula + (is_stoich ? "   Stoichiometric: Yes (bulk: " : "   Stoichiometric: No  (bulk: ") + bulk_formula + ")\n";
  o += std::string(" Compositional top/bottom symmetry: ") + (is_sym ? "Yes" : "No") + "\n";
  if (dmin_A > 0) {
    o += " Minimum nearest-neighbor atomic distance:" + fmt_F(dmin_A, 9, 4) + " Angstrom\n";
    if (dmin_A < 0.7) o += " Warning: Very short interatomic distance detected!\n";
  }
  o += " New cell vectors (in Angstrom):\n";
  for (int c = 0; c < 3; ++c) {
    const Vec3& v = w.cell.v[static_cast<size_t>(c)];
    o += "   Cell vector " + std::to_string(c + 1) + ":" + fmt_F(v[0] * b2a, 11, 5) + fmt_F(v[1] * b2a, 11, 5) + fmt_F(v[2] * b2a, 11, 5) + "   Norm:" + fmt_F(norm(v) * b2a, 11, 5) + "\n";
  }
  const CellParameters p = cell_parameters(w.cell);
  o += " New cell angles:  Alpha=" + fmt_F(p.alpha, 9, 4) + "  Beta=" + fmt_F(p.beta, 9, 4) + "  Gamma=" + fmt_F(p.gamma, 9, 4) + " degree\n";
  return o;
}

}  // namespace openmtf

// ---- 26 -> 2 -> 33: build a heterostructure from two periodic structures (PBC.f90:5107 mode_build_hetero and the
// ht_* routines at 4181-5104)
namespace openmtf {
namespace {

constexpr double kPi = 3.141592653589793;
using M2 = std::array<std::array<double, 2>, 2>;
using IM2 = std::array<std::array<long long, 2>, 2>;

M2 mm2(const M2& a, const M2& b) {
  M2 c{};
  for (int i = 0; i < 2; ++i)
    for (int j = 0; j < 2; ++j) c[static_cast<size_t>(i)][static_cast<size_t>(j)] = a[static_cast<size_t>(i)][0] * b[0][static_cast<size_t>(j)] + a[static_cast<size_t>(i)][1] * b[1][static_cast<size_t>(j)];
  return c;
}
IM2 imm2(const IM2& a, const IM2& b) {
  IM2 c{};
  for (int i = 0; i < 2; ++i)
    for (int j = 0; j < 2; ++j) c[static_cast<size_t>(i)][static_cast<size_t>(j)] = a[static_cast<size_t>(i)][0] * b[0][static_cast<size_t>(j)] + a[static_cast<size_t>(i)][1] * b[1][static_cast<size_t>(j)];
  return c;
}
M2 dbl2(const IM2& a) { return M2{{{static_cast<double>(a[0][0]), static_cast<double>(a[0][1])}, {static_cast<double>(a[1][0]), static_cast<double>(a[1][1])}}}; }
IM2 tr2(const IM2& a) { return IM2{{{a[0][0], a[1][0]}, {a[0][1], a[1][1]}}}; }
M2 inv2(const M2& a) {
  const double d = a[0][0] * a[1][1] - a[0][1] * a[1][0];
  return M2{{{a[1][1] / d, -a[0][1] / d}, {-a[1][0] / d, a[0][0] / d}}};
}
double clen(const M2& a, int c) { return std::sqrt(a[0][static_cast<size_t>(c)] * a[0][static_cast<size_t>(c)] + a[1][static_cast<size_t>(c)] * a[1][static_cast<size_t>(c)]); }

/// ht_vecang_2d (columns c1 of a and c2 of b)
double vecang2(double x1, double y1, double x2, double y2) {
  const double n1 = std::sqrt(x1 * x1 + y1 * y1), n2 = std::sqrt(x2 * x2 + y2 * y2);
  if (n1 < 1e-15 || n2 < 1e-15) return 0;
  double c = (x1 * x2 + y1 * y2) / (n1 * n2);
  c = std::max(-1.0, std::min(1.0, c));
  return std::acos(c) * 180.0 / kPi;
}
double gam2(const M2& a) { return vecang2(a[0][0], a[1][0], a[0][1], a[1][1]); }

/// ht_gauss_2d_mat
void gauss2m(const M2& L, M2& Lr, IM2& U) {
  double u1[2] = {L[0][0], L[1][0]}, u2[2] = {L[0][1], L[1][1]};
  U = IM2{{{1, 0}, {0, 1}}};
  for (int it = 0; it < 500; ++it) {
    double n1 = u1[0] * u1[0] + u1[1] * u1[1], n2 = u2[0] * u2[0] + u2[1] * u2[1];
    if (n2 < n1 - 1e-12 * std::max(n1, 1.0)) {
      std::swap(u1[0], u2[0]);
      std::swap(u1[1], u2[1]);
      std::swap(U[0][0], U[0][1]);
      std::swap(U[1][0], U[1][1]);
      n1 = u1[0] * u1[0] + u1[1] * u1[1];
      n2 = u2[0] * u2[0] + u2[1] * u2[1];
    }
    if (n1 < 1e-16) break;
    const long long mu = std::lround((u1[0] * u2[0] + u1[1] * u2[1]) / n1);
    if (mu == 0) break;
    const double w0 = u2[0] - static_cast<double>(mu) * u1[0], w1 = u2[1] - static_cast<double>(mu) * u1[1];
    if (w0 * w0 + w1 * w1 >= n2 - 1e-12 * n1) break;
    u2[0] = w0;
    u2[1] = w1;
    U[0][1] -= mu * U[0][0];
    U[1][1] -= mu * U[1][0];
  }
  if (U[0][0] * U[1][1] - U[0][1] * U[1][0] < 0) {
    u2[0] = -u2[0];
    u2[1] = -u2[1];
    U[0][1] = -U[0][1];
    U[1][1] = -U[1][1];
  }
  Lr = M2{{{u1[0], u2[0]}, {u1[1], u2[1]}}};
}

/// ht_lat_sym_order
int lat_sym_order(const M2& L) {
  M2 Lr;
  IM2 U;
  gauss2m(L, Lr, U);
  const double l1 = std::sqrt(Lr[0][0] * Lr[0][0] + Lr[1][0] * Lr[1][0]), l2 = std::sqrt(Lr[0][1] * Lr[0][1] + Lr[1][1] * Lr[1][1]);
  const double g = gam2(Lr);
  if (std::abs(l1 - l2) < 1e-3 * std::max(l1, 1.0)) {
    if (std::abs(g - 60) < 0.1 || std::abs(g - 120) < 0.1) return 6;
    if (std::abs(g - 90) < 0.1) return 4;
  }
  return 2;
}

/// ht_biot_strain
void biot(const M2& F, double& e1, double& e2, double& erms, double& emax) {
  const double A = F[0][0] + F[1][1], B = F[1][0] - F[0][1], D = std::sqrt(A * A + B * B);
  if (D < 1e-15) {
    e1 = e2 = erms = emax = 1;
    return;
  }
  const double c = A / D, s = B / D;
  const double U11 = F[0][0] * c - F[0][1] * s, U22 = F[1][0] * s + F[1][1] * c;
  const double U12 = 0.5 * ((F[0][0] * s + F[0][1] * c) + (F[1][0] * c - F[1][1] * s));
  const double e11 = U11 - 1, e22 = U22 - 1, e12 = U12;
  const double t = 0.5 * (e11 + e22), d = 0.5 * (e11 - e22), rad = std::sqrt(d * d + e12 * e12);
  e1 = t + rad;
  e2 = t - rad;
  emax = std::max(std::abs(e1), std::abs(e2));
  erms = std::sqrt(0.5 * (e1 * e1 + e2 * e2));
}

/// ht_polar_match
struct Polar {
  M2 Hcom{};
  double theta = 0, erms = 0, emax = 0, eArms = 0, eAmax = 0, eBrms = 0, eBmax = 0, eA1 = 0, eA2 = 0, eB1 = 0, eB2 = 0;
};
Polar polar_match(const M2& HA, const M2& HB, int mode) {
  Polar p;
  const M2 HBi = inv2(HB);
  const M2 F = mm2(HA, HBi);
  const double A = F[0][0] + F[1][1], B = F[1][0] - F[0][1], D = std::sqrt(A * A + B * B);
  const double c = A / D, s = B / D;
  p.theta = std::atan2(B, A) * 180.0 / kPi;
  const M2 R{{{c, -s}, {s, c}}};
  const M2 HBr = mm2(R, HB);
  if (mode == 1) {
    p.Hcom = HA;
    biot(F, p.eB1, p.eB2, p.eBrms, p.eBmax);
    p.erms = p.eBrms;
    p.emax = p.eBmax;
  } else if (mode == 2) {
    p.Hcom = HBr;
    biot(mm2(HBr, inv2(HA)), p.eA1, p.eA2, p.eArms, p.eAmax);
    p.erms = p.eArms;
    p.emax = p.eAmax;
  } else {
    for (int i = 0; i < 2; ++i)
      for (int j = 0; j < 2; ++j) p.Hcom[static_cast<size_t>(i)][static_cast<size_t>(j)] = 0.5 * (HA[static_cast<size_t>(i)][static_cast<size_t>(j)] + HBr[static_cast<size_t>(i)][static_cast<size_t>(j)]);
    biot(mm2(p.Hcom, inv2(HA)), p.eA1, p.eA2, p.eArms, p.eAmax);
    biot(mm2(p.Hcom, HBi), p.eB1, p.eB2, p.eBrms, p.eBmax);
    p.erms = std::sqrt(0.5 * (p.eArms * p.eArms + p.eBrms * p.eBrms));
    p.emax = std::max(p.eAmax, p.eBmax);
  }
  return p;
}

/// ht_enum_sublattices: per multiplier N a bucket sorted by a (the original's shellsort)
struct Sub {
  IM2 M;
  M2 L;
  double a, b;
};
std::vector<std::vector<Sub>> enum_sublattices(const M2& L, int Nmax, double max_aspect) {
  std::vector<std::vector<Sub>> bk(static_cast<size_t>(Nmax) + 1);
  for (int N = 1; N <= Nmax; ++N) {
    auto& v = bk[static_cast<size_t>(N)];
    for (int ii = 1; ii <= N; ++ii) {
      if (N % ii != 0) continue;
      const int kk = N / ii;
      for (int jj = 0; jj < ii; ++jj) {
        const IM2 H2{{{ii, jj}, {0, kk}}};
        M2 Lr;
        IM2 U2;
        gauss2m(mm2(L, dbl2(H2)), Lr, U2);
        const double la = std::sqrt(Lr[0][0] * Lr[0][0] + Lr[1][0] * Lr[1][0]), lb = std::sqrt(Lr[0][1] * Lr[0][1] + Lr[1][1] * Lr[1][1]);
        if (la < 1e-12 || lb / la > max_aspect) continue;
        v.push_back({tr2(imm2(H2, U2)), Lr, la, lb});
      }
    }
    const int n = static_cast<int>(v.size());
    if (n > 1) {
      int gap = 1;
      while (gap < n / 3) gap = 3 * gap + 1;
      while (gap >= 1) {
        for (int p = gap; p < n; ++p) {
          const Sub t = v[static_cast<size_t>(p)];
          int q = p;
          while (q >= gap) {
            if (v[static_cast<size_t>(q - gap)].a <= t.a) break;
            v[static_cast<size_t>(q)] = v[static_cast<size_t>(q - gap)];
            q -= gap;
          }
          v[static_cast<size_t>(q)] = t;
        }
        gap /= 3;
      }
    }
  }
  return bk;
}

struct Cand {
  int NA = 0, NB = 0;
  IM2 MA{}, MB{};
  double area = 0, a = 0, b = 0, gam = 0, twist = 0, erms = 0, emax = 0, eArms = 0, eAmax = 0, eBrms = 0, eBmax = 0, eA1 = 0, eA2 = 0, eB1 = 0, eB2 = 0;
  bool pareto = false;
};

/// ht_search_matches
std::vector<Cand> search_matches(const M2& LA, const M2& LB, int nA, int nB, double areaA, double areaB, double max_eps, int max_atoms,
                                 double max_area, int smode, int gmode, double glo, double ghi, int tmode, double ttgt, double ttol,
                                 bool& capped) {
  const size_t max_cand = 2000;
  std::vector<Cand> c;
  capped = false;
  static const IM2 U8[8] = {{{{1, 0}, {0, 1}}}, {{{0, -1}, {1, 0}}}, {{{1, -1}, {0, 1}}}, {{{1, 1}, {0, 1}}},
                            {{{-1, -1}, {1, 0}}}, {{{0, -1}, {1, 1}}}, {{{1, -1}, {1, 0}}}, {{{0, -1}, {1, -1}}}};
  if (nA + nB > max_atoms) return c;
  const double tol = smode == 3 ? std::min(0.45, 2.2 * max_eps + 0.005) : std::min(0.45, max_eps + 0.005);
  const double smin = (1 - tol) * (1 - tol), smax = (1 + tol) * (1 + tol), area_tol = smax - 1;
  int NAmax = static_cast<int>(std::floor(static_cast<double>(max_atoms) / (static_cast<double>(nA) + static_cast<double>(nB) * (areaA / areaB) * smin)));
  int NBmax = static_cast<int>(std::floor(static_cast<double>(max_atoms) / (static_cast<double>(nB) + static_cast<double>(nA) * (areaB / areaA) * smin)));
  NAmax = std::min(NAmax, (max_atoms - nB) / nA);
  NBmax = std::min(NBmax, (max_atoms - nA) / nB);
  if (max_area > 1e-6) {
    NAmax = std::min(NAmax, std::max(1, static_cast<int>(std::floor((max_area * smax) / areaA))));
    NBmax = std::min(NBmax, std::max(1, static_cast<int>(std::floor((max_area * smax) / areaB))));
  }
  if (NAmax > 200) {
    NAmax = 200;
    capped = true;
  }
  if (NBmax > 200) {
    NBmax = 200;
    capped = true;
  }
  if (NAmax < 1 || NBmax < 1) return c;
  const long long isym = gcd2(360 / lat_sym_order(LA), 360 / lat_sym_order(LB));
  const double dsym = static_cast<double>(isym);
  const auto SA = enum_sublattices(LA, NAmax, 10.0), SB = enum_sublattices(LB, NBmax, 10.0);
  auto natm = [&](const Cand& x) { return x.NA * nA + x.NB * nB; };
  bool par_init = false;
  for (int mA = 1; mA <= NAmax; ++mA) {
    const auto& bA = SA[static_cast<size_t>(mA)];
    if (bA.empty()) continue;
    for (int mB = 1; mB <= NBmax; ++mB) {
      const auto& bB = SB[static_cast<size_t>(mB)];
      if (bB.empty()) continue;
      const int natm_cur = mA * nA + mB * nB;
      if (natm_cur > max_atoms) continue;
      const double xa = static_cast<double>(mA) * areaA, xb = static_cast<double>(mB) * areaB;
      if (max_area > 1e-6 && std::min(xa, xb) > max_area * 1.001) continue;
      if (std::abs(xa - xb) / std::min(xa, xb) > area_tol) continue;
      for (const Sub& sa : bA) {
        const double a_lo = sa.a / (1 + tol) - 1e-6, a_hi = sa.a / (1 - tol) + 1e-6, b_lo = sa.b / (1 + tol) - 1e-6, b_hi = sa.b / (1 - tol) + 1e-6;
        const int nbk = static_cast<int>(bB.size());
        int lo = 0, hi = nbk;
        while (lo < hi) {
          const int mid = (lo + hi) / 2;  // bucket-local indices; the bounds found are those of the original
          if (bB[static_cast<size_t>(mid)].a < a_lo) lo = mid + 1;
          else hi = mid;
        }
        const int ib_lo = lo;
        if (ib_lo >= nbk) continue;
        lo = ib_lo;
        hi = nbk;
        while (lo < hi) {
          const int mid = (lo + hi) / 2;
          if (bB[static_cast<size_t>(mid)].a <= a_hi) lo = mid + 1;
          else hi = mid;
        }
        const int ib_hi = lo - 1;
        if (ib_hi < ib_lo) continue;
        for (int ib = ib_lo; ib <= ib_hi; ++ib) {
          const Sub& sb = bB[static_cast<size_t>(ib)];
          if (sb.b < b_lo || sb.b > b_hi) continue;
          for (int ku = 0; ku < 8; ++ku) {
            const M2 HA = sa.L;
            const M2 HB = mm2(sb.L, dbl2(U8[ku]));
            const double l1B = clen(HB, 0), l2B = clen(HB, 1);
            if (l1B < a_lo || l1B > a_hi || l2B < b_lo || l2B > b_hi) continue;
            Polar p = polar_match(HA, HB, smode);
            if (p.emax > max_eps + 1e-10) continue;
            IM2 MA = sa.M, MB = imm2(tr2(U8[ku]), sb.M);
            double a_c = clen(p.Hcom, 0) * b2a, b_c = clen(p.Hcom, 1) * b2a, gam_c = gam2(p.Hcom);
            if (std::abs(a_c - b_c) < 1e-2 * std::max(a_c, 1.0) && std::abs(gam_c - 60) < 0.5) {
              p.Hcom[0][1] = p.Hcom[0][1] - p.Hcom[0][0];
              p.Hcom[1][1] = p.Hcom[1][1] - p.Hcom[1][0];
              MA[1][0] -= MA[0][0];
              MA[1][1] -= MA[0][1];
              MB[1][0] -= MB[0][0];
              MB[1][1] -= MB[0][1];
              b_c = clen(p.Hcom, 1) * b2a;
              gam_c = gam2(p.Hcom);
            }
            const double area_c = std::abs(p.Hcom[0][0] * p.Hcom[1][1] - p.Hcom[0][1] * p.Hcom[1][0]) * b2a * b2a;
            if (max_area > 1e-6 && area_c > max_area + 1e-4) continue;
            bool ok = true;
            if (gmode == 2) ok = std::abs(gam_c - 90) <= 0.5;
            else if (gmode == 3) ok = std::abs(gam_c - 60) <= 0.5 || std::abs(gam_c - 120) <= 0.5;
            else if (gmode == 4) ok = gam_c >= glo - 1e-4 && gam_c <= ghi + 1e-4;
            if (!ok) continue;
            double th = p.theta - dsym * std::round(p.theta / dsym);
            if (std::abs(th + 0.5 * dsym) < 1e-5) th = 0.5 * dsym;
            if (std::abs(th) < 1e-5) th = 0;
            if (tmode == 2) {
              double dth = th - ttgt;
              dth = dth - dsym * std::round(dth / dsym);
              if (!(std::abs(dth) <= ttol + 1e-5)) continue;
            }
            const long long g1 = gcd2(gcd2(MA[0][0], MA[0][1]), gcd2(MB[0][0], MB[0][1]));
            const long long g2 = gcd2(gcd2(MA[1][0], MA[1][1]), gcd2(MB[1][0], MB[1][1]));
            if (g1 > 1 || g2 > 1) continue;
            const long long W[2][4] = {{MA[0][0], MA[0][1], MB[0][0], MB[0][1]}, {MA[1][0], MA[1][1], MB[1][0], MB[1][1]}};
            long long gm = 0;
            for (int ci = 0; ci < 3; ++ci)
              for (int cj = ci + 1; cj < 4; ++cj) gm = gcd2(gm, W[0][ci] * W[1][cj] - W[1][ci] * W[0][cj]);
            if (gm > 1 && !(std::abs(gam_c - 90) <= 0.5 && (gmode == 2 || gm == 2))) continue;
            Cand nc;
            nc.NA = mA; nc.NB = mB; nc.MA = MA; nc.MB = MB;
            nc.area = area_c; nc.a = a_c; nc.b = b_c; nc.gam = gam_c; nc.twist = th; nc.erms = p.erms; nc.emax = p.emax;
            nc.eArms = p.eArms; nc.eAmax = p.eAmax; nc.eBrms = p.eBrms; nc.eBmax = p.eBmax; nc.eA1 = p.eA1; nc.eA2 = p.eA2; nc.eB1 = p.eB1; nc.eB2 = p.eB2;
            bool dup = false;
            for (auto& x : c) {
              double dth = th - x.twist;
              dth = dth - dsym * std::round(dth / dsym);
              if (std::abs(dth) > 0.1) continue;
              if (std::abs(p.erms - x.erms) > 1e-4 || std::abs(p.emax - x.emax) > 1e-4) continue;
              const double g_ang = std::min(std::abs(gam_c - x.gam), std::abs(gam_c - (180 - x.gam)));
              if (mA == x.NA && mB == x.NB && std::abs(std::min(a_c, b_c) - std::min(x.a, x.b)) < 1e-2 &&
                  std::abs(std::max(a_c, b_c) - std::max(x.a, x.b)) < 1e-2 && g_ang < 0.2) {
                dup = true;
                if (std::abs(th) < std::abs(x.twist) - 1e-3 || (std::abs(std::abs(th) - std::abs(x.twist)) <= 1e-3 && gam_c > x.gam + 1e-2)) {
                  const bool keep_par = x.pareto;
                  x = nc;
                  x.pareto = keep_par;
                }
                break;
              }
              if (mA > x.NA && mB > x.NB && mA % x.NA == 0 && mB % x.NB == 0 && mA / x.NA == mB / x.NB && g_ang < 0.2 &&
                  std::abs((std::max(a_c, b_c) / std::min(a_c, b_c)) - (std::max(x.a, x.b) / std::min(x.a, x.b))) < 1e-2) {
                dup = true;
                break;
              }
            }
            if (dup) continue;
            size_t ic;
            if (c.size() < max_cand) {
              c.push_back(nc);
              ic = c.size() - 1;
              c[ic].pareto = false;
            } else {
              if (!par_init) {
                for (size_t j = 0; j < c.size(); ++j) {
                  c[j].pareto = true;
                  const int nj = natm(c[j]);
                  for (size_t k = 0; k < c.size(); ++k) {
                    if (k == j) continue;
                    if ((natm(c[k]) <= nj && c[k].erms < c[j].erms - 1e-5) || (natm(c[k]) < nj && c[k].erms <= c[j].erms + 1e-5)) {
                      c[j].pareto = false;
                      break;
                    }
                  }
                }
                par_init = true;
              }
              bool newpar = true;
              long iworst = -1;
              double worst = -1;
              for (size_t j = 0; j < c.size(); ++j) {
                const int nj = natm(c[j]);
                if ((nj <= natm_cur && c[j].erms < p.erms - 1e-5) || (nj < natm_cur && c[j].erms <= p.erms + 1e-5)) newpar = false;
                if (!c[j].pareto) {
                  if (iworst < 0 || c[j].erms > worst + 1e-8 || (std::abs(c[j].erms - worst) <= 1e-8 && nj > natm(c[static_cast<size_t>(iworst)]))) {
                    iworst = static_cast<long>(j);
                    worst = c[j].erms;
                  }
                }
              }
              if (iworst < 0) {
                iworst = 0;
                worst = c[0].erms;
                for (size_t j = 1; j < c.size(); ++j)
                  if (c[j].erms > worst + 1e-8) {
                    iworst = static_cast<long>(j);
                    worst = c[j].erms;
                  }
              }
              if (!newpar && (p.erms > worst + 1e-8 || (std::abs(p.erms - worst) <= 1e-8 && natm_cur >= natm(c[static_cast<size_t>(iworst)])))) continue;
              ic = static_cast<size_t>(iworst);
              if (newpar)
                for (size_t k = 0; k < c.size(); ++k) {
                  if (k == ic || !c[k].pareto) continue;
                  const int nk = natm(c[k]);
                  if ((natm_cur <= nk && p.erms < c[k].erms - 1e-5) || (natm_cur < nk && p.erms <= c[k].erms + 1e-5)) c[k].pareto = false;
                }
              c[ic] = nc;
              c[ic].pareto = newpar;
            }
          }
        }
      }
    }
  }
  for (size_t i = 0; i < c.size(); ++i) {
    c[i].pareto = true;
    const int ni = natm(c[i]);
    for (size_t j = 0; j < c.size(); ++j) {
      if (j == i) continue;
      if ((natm(c[j]) <= ni && c[j].erms < c[i].erms - 1e-5) || (natm(c[j]) < ni && c[j].erms <= c[i].erms + 1e-5)) {
        c[i].pareto = false;
        break;
      }
    }
  }
  return c;
}

/// ht_extract_layer_2d
struct Layer {
  M2 L{};
  std::vector<std::array<double, 2>> uv;
  std::vector<double> z;
  double thick = 0, area = 0;
  int hint = 0;  // 1-3, 0 none
};
Layer extract_layer(const std::vector<Atom>& at, int dims, const Vec3& cv1, const Vec3& cv2, const Vec3& cv3, int iaxis_in, bool flip) {
  Layer o;
  const int n = static_cast<int>(at.size());
  const int iaxis = dims == 2 ? 3 : iaxis_in;
  Vec3 v1, v2, v3;
  if (iaxis == 3) { v1 = cv1; v2 = cv2; v3 = cv3; }
  else if (iaxis == 1) { v1 = cv2; v2 = cv3; v3 = cv1; }
  else { v1 = cv3; v2 = cv1; v3 = cv2; }
  Vec3 nh = vecprod(v1, v2);
  o.area = std::sqrt(nh[0] * nh[0] + nh[1] * nh[1] + nh[2] * nh[2]);
  if (o.area < 1e-10) throw std::runtime_error("degenerate");
  for (auto& x : nh) x = x / o.area;
  if (dims == 2) {
    v3 = nh;
  } else {
    if (dot(v3, nh) < 0) {
      std::swap(v1, v2);
      for (auto& x : nh) x = -x;
    }
    if (std::abs(dot(v3, nh)) < 1e-10) throw std::runtime_error("degenerate");
  }
  Mat3 H3{};
  setcolv(H3, 0, v1);
  setcolv(H3, 1, v2);
  setcolv(H3, 2, v3);
  const Mat3 H3i = invmat_3x3(H3);
  auto circ_gap = [](std::vector<double> f, int& kmax) {
    const int m = static_cast<int>(f.size());
    for (int i = 0; i < m - 1; ++i)
      for (int j = i + 1; j < m; ++j)
        if (f[static_cast<size_t>(j)] < f[static_cast<size_t>(i)]) std::swap(f[static_cast<size_t>(i)], f[static_cast<size_t>(j)]);
    double gmax = -1;
    kmax = m - 1;
    for (int i = 0; i < m; ++i) {
      const double g = i < m - 1 ? f[static_cast<size_t>(i + 1)] - f[static_cast<size_t>(i)] : (f[0] + 1.0) - f[static_cast<size_t>(m - 1)];
      if (g > gmax) {
        gmax = g;
        kmax = i;
      }
    }
    return std::make_pair(gmax, f);
  };
  if (dims == 3) {
    Mat3 Hall{};
    setcolv(Hall, 0, cv1);
    setcolv(Hall, 1, cv2);
    setcolv(Hall, 2, cv3);
    const Mat3 Halli = invmat_3x3(Hall);
    double gap_ax[3];
    for (int d = 0; d < 3; ++d) {
      const Vec3 ct = d == 0 ? vecprod(cv2, cv3) : d == 1 ? vecprod(cv3, cv1) : vecprod(cv1, cv2);
      const double cn = std::sqrt(ct[0] * ct[0] + ct[1] * ct[1] + ct[2] * ct[2]);
      double h = 0;
      if (cn > 1e-10) h = std::abs(dot(col(Hall, d), Vec3{ct[0] / cn, ct[1] / cn, ct[2] / cn}));
      std::vector<double> fv(static_cast<size_t>(n));
      for (int i = 0; i < n; ++i) {
        const Vec3 f3 = matvec(Halli, at[static_cast<size_t>(i)].xyz_bohr);
        fv[static_cast<size_t>(i)] = f3[static_cast<size_t>(d)] - std::floor(f3[static_cast<size_t>(d)]);
      }
      int km;
      gap_ax[d] = circ_gap(fv, km).first * h * b2a;
    }
    if (gap_ax[iaxis - 1] < 3.0)
      for (int d = 1; d <= 3; ++d)
        if (d != iaxis && gap_ax[d - 1] > 5.0)
          if (o.hint == 0 || gap_ax[d - 1] > gap_ax[o.hint - 1]) o.hint = d;
  }
  double f_cut = 0;
  if (dims == 3) {
    std::vector<double> fd(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
      const Vec3 f3 = matvec(H3i, at[static_cast<size_t>(i)].xyz_bohr);
      fd[static_cast<size_t>(i)] = f3[2] - std::floor(f3[2]);
    }
    int km;
    const auto r = circ_gap(fd, km);
    f_cut = r.second[static_cast<size_t>(km)] + 0.5 * r.first;
    f_cut = f_cut - std::floor(f_cut);
  }
  Mat3 R{}, Hal;
  {
    Vec3 e1 = v1;
    const double n1 = norm(e1);
    for (auto& x : e1) x = x / n1;
    Vec3 e3 = vecprod(v1, v2);
    const double n3 = norm(e3);
    for (auto& x : e3) x = x / n3;
    const Vec3 e2 = vecprod(e3, e1);
    R = Mat3{{{e1[0], e1[1], e1[2]}, {e2[0], e2[1], e2[2]}, {e3[0], e3[1], e3[2]}}};
    Hal = matmul(R, H3);
    for (auto& r : Hal)
      for (auto& x : r)
        if (std::abs(x) < 1e-10) x = 0;
  }
  o.L = M2{{{Hal[0][0], Hal[0][1]}, {Hal[1][0], Hal[1][1]}}};
  if (flip) o.L[0][1] = -o.L[0][1];
  const M2 Li = inv2(o.L);
  double zmin = 1e30, zmax = -1e30;
  for (int i = 0; i < n; ++i) {
    const Vec3& r0 = at[static_cast<size_t>(i)].xyz_bohr;
    Vec3 ru = r0;
    if (dims == 3) {
      const Vec3 f3 = matvec(H3i, r0);
      const double f1 = f3[0] - std::floor(f3[0]), f2 = f3[1] - std::floor(f3[1]), f3w = f3[2] - std::floor(f3[2]);
      for (int d = 0; d < 3; ++d) ru[static_cast<size_t>(d)] = f1 * v1[static_cast<size_t>(d)] + f2 * v2[static_cast<size_t>(d)];
      const double sw = std::floor(f3w - f_cut + 1e-7);
      for (int d = 0; d < 3; ++d) ru[static_cast<size_t>(d)] = ru[static_cast<size_t>(d)] + (f3w - sw) * v3[static_cast<size_t>(d)];
    }
    Vec3 ra = matvec(R, ru);
    if (flip) {
      ra[1] = -ra[1];
      ra[2] = -ra[2];
    }
    std::array<double, 2> uv{Li[0][0] * ra[0] + Li[0][1] * ra[1], Li[1][0] * ra[0] + Li[1][1] * ra[1]};
    for (auto& x : uv) x = frac_wrap(x);
    o.uv.push_back(uv);
    o.z.push_back(ra[2]);
    if (ra[2] < zmin) zmin = ra[2];
    if (ra[2] > zmax) zmax = ra[2];
  }
  for (auto& z : o.z) z = z - zmin;
  o.thick = zmax - zmin;
  return o;
}

/// ht_populate_2d_layer
std::vector<Atom> populate_layer(const M2& Lo, const IM2& Mrow, const M2& Ht, const std::vector<Atom>& at, const Layer& ly, bool rot180, double du,
                                 double dv, double zbase) {
  const IM2 MT = tr2(Mrow);
  const IMat Hn = hnf_3xn({IVec{MT[0][0], MT[1][0], 0}, IVec{MT[0][1], MT[1][1], 0}, IVec{0, 0, 1}});
  const M2 Hs = mm2(Lo, dbl2(MT));
  const M2 Hsi = inv2(Hs);
  std::vector<Atom> tmp;
  for (long long t1 = 0; t1 < Hn[0][0]; ++t1)
    for (long long t2 = 0; t2 < Hn[1][1]; ++t2)
      for (size_t i = 0; i < at.size(); ++i) {
        const double c1 = ly.uv[i][0] + static_cast<double>(t1), c2 = ly.uv[i][1] + static_cast<double>(t2);
        const double r0 = c1 * Lo[0][0] + c2 * Lo[0][1], r1 = c1 * Lo[1][0] + c2 * Lo[1][1];
        double uv[2] = {Hsi[0][0] * r0 + Hsi[0][1] * r1, Hsi[1][0] * r0 + Hsi[1][1] * r1};
        if (rot180) {
          uv[0] = -uv[0];
          uv[1] = -uv[1];
        }
        uv[0] = frac_wrap(uv[0] + du);
        uv[1] = frac_wrap(uv[1] + dv);
        Atom x = at[i];
        x.xyz_bohr = {Ht[0][0] * uv[0] + Ht[0][1] * uv[1], Ht[1][0] * uv[0] + Ht[1][1] * uv[1], zbase + ly.z[i]};
        tmp.push_back(x);
      }
  const int n = static_cast<int>(tmp.size());
  std::vector<int> zo(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) zo[static_cast<size_t>(i)] = i;
  for (int i = 0; i < n - 1; ++i)
    for (int j = i + 1; j < n; ++j) {
      const Vec3 &pj = tmp[static_cast<size_t>(zo[static_cast<size_t>(j)])].xyz_bohr, &pi = tmp[static_cast<size_t>(zo[static_cast<size_t>(i)])].xyz_bohr;
      if (pj[2] < pi[2] - 1e-6 || (std::abs(pj[2] - pi[2]) <= 1e-6 && pj[1] < pi[1] - 1e-6) ||
          (std::abs(pj[2] - pi[2]) <= 1e-6 && std::abs(pj[1] - pi[1]) <= 1e-6 && pj[0] < pi[0] - 1e-6))
        std::swap(zo[static_cast<size_t>(i)], zo[static_cast<size_t>(j)]);
    }
  std::vector<Atom> out;
  for (int i : zo) out.push_back(tmp[static_cast<size_t>(i)]);
  return out;
}

std::string yn3(bool b) { return b ? "Yes" : "No "; }

}  // namespace

std::string geom_build_heterostructure(Wavefunction& w, const Wavefunction& part_b, const HeteroOptions& opt) {
  if (w.cell.dims == 0)
    throw std::invalid_argument("To use this function, cell information must be provided by your input file! See Section 2.9.3 of Multiwfn manual for detail");
  if (w.cell.dims < 2) throw std::invalid_argument("Heterostructure construction requires a 2D or 3D periodic structure to be loaded first!");
  if (part_b.natoms() < 1) throw std::invalid_argument("Could not read atomic coordinates from this file!");
  if (part_b.cell.dims < 2) throw std::invalid_argument("This file does not contain 2D/3D periodic cell information!");
  // settings: the original's menu options, applied in the order 8, 9, 7, 1-6, then 0 and the candidate menu
  if (!(opt.max_strain_pct > 0 && opt.max_strain_pct <= 40)) throw std::invalid_argument("Please input a value between 0 and 40 (%)!");
  if (opt.max_atoms < w.natoms() + part_b.natoms()) throw std::invalid_argument("Must be at least n_A + n_B!");
  if (opt.strain_mode < 1 || opt.strain_mode > 3) throw std::invalid_argument("strain_mode must be 1, 2 or 3");
  if (opt.gamma_mode < 1 || opt.gamma_mode > 4) throw std::invalid_argument("gamma_mode must be 1-4");
  if (opt.gamma_mode == 4 && !(opt.gamma_min > 0 && opt.gamma_max > opt.gamma_min && opt.gamma_max < 180)) throw std::invalid_argument("Invalid angle range!");
  if (opt.twist && !(opt.twist_tolerance >= 0)) throw std::invalid_argument("Please input two numbers (target_deg, tol_deg >= 0)!");
  if (!(opt.interlayer > 0 && opt.vacuum >= 0)) throw std::invalid_argument("Please input two numbers: interlayer (>0) and vacuum (>=0)!");
  if (opt.axis_a < 1 || opt.axis_a > 3 || opt.axis_b < 1 || opt.axis_b > 3) throw std::invalid_argument("Stacking axis must be 1, 2 or 3");
  if (opt.bottom_z && !(*opt.bottom_z >= 0)) throw std::invalid_argument("Bottom Z must be >= 0");
  if (!(opt.max_area >= 0)) throw std::invalid_argument("Maximum interface area must be >= 0");
  if (opt.sort_mode < 1 || opt.sort_mode > 4) throw std::invalid_argument("sort_mode must be 1-4");
  const char axn[3] = {'a', 'b', 'c'};

  Cell ca = w.cell;
  init_pbc_cell(ca);
  Cell cb = part_b.cell;
  init_pbc_cell(cb);
  std::vector<Atom> atA = w.atoms, atB = part_b.atoms;
  std::string o;
  auto elems = [](const std::vector<Atom>& v) {
    std::vector<int> e;
    for (const auto& a : v) e.push_back(a.Z);
    return e;
  };
  Layer lyA;
  try {
    lyA = extract_layer(atA, ca.dims, ca.v[0], ca.v[1], ca.v[2], 3, false);
  } catch (const std::runtime_error&) {
    throw std::invalid_argument("Current structure has degenerate in-plane cell vectors!");
  }
  o += "\n Part A (current system): " + i0(static_cast<long long>(atA.size())) + " atoms (" + slab_formula(elems(atA), 64) + "),  a=" + fmt_F(clen(lyA.L, 0) * b2a, 8, 4) +
       " A,  b=" + fmt_F(clen(lyA.L, 1) * b2a, 8, 4) + " A,  gamma=" + fmt_F(gam2(lyA.L), 7, 2) + " deg,  thick=" + fmt_F(lyA.thick * b2a, 6, 2) + " A\n";
  if (lyA.hint > 0) o += std::string(" Hint: Vacuum in Part A appears to lie along axis ") + axn[lyA.hint - 1] + " rather than c (adjustable in Option 9).\n";
  int axA = 3, axB = 3;
  if (opt.swap) {
    std::swap(atA, atB);
    std::swap(ca, cb);
  }
  if (ca.dims == 3) axA = opt.axis_a;
  if (cb.dims == 3) axB = opt.axis_b;
  const bool flipB = opt.flip_b, rotB = opt.rot180_b;
  const int nA = static_cast<int>(atA.size()), nB = static_cast<int>(atB.size());
  Layer lB;
  try {
    lyA = extract_layer(atA, ca.dims, ca.v[0], ca.v[1], ca.v[2], axA, false);
    lB = extract_layer(atB, cb.dims, cb.v[0], cb.v[1], cb.v[2], axB, flipB);
  } catch (const std::runtime_error&) {
    throw std::invalid_argument("The second structure has degenerate in-plane cell vectors!");
  }
  const double areaA = lyA.area * b2a * b2a, areaB = lB.area * b2a * b2a;
  const double vac = opt.vacuum, dint = opt.interlayer;
  o += " \n ================ Build heterostructure (A = bottom, B = top) ================\n";
  o += " Part A (bottom): " + I(nA, 5) + " atoms (" + slab_formula(elems(atA), 64) + "),  a=" + fmt_F(clen(lyA.L, 0) * b2a, 7, 3) + " A, b=" + fmt_F(clen(lyA.L, 1) * b2a, 7, 3) +
       " A, gamma=" + fmt_F(gam2(lyA.L), 6, 2) + " deg, thick=" + fmt_F(lyA.thick * b2a, 5, 2) + " A\n";
  o += " Part B (top):    " + I(nB, 5) + " atoms (" + slab_formula(elems(atB), 64) + "),  a=" + fmt_F(clen(lB.L, 0) * b2a, 7, 3) + " A, b=" + fmt_F(clen(lB.L, 1) * b2a, 7, 3) +
       " A, gamma=" + fmt_F(gam2(lB.L), 6, 2) + " deg, thick=" + fmt_F(lB.thick * b2a, 5, 2) + " A\n";
  if (lB.hint > 0) o += std::string(" Hint: Vacuum in Part B appears to lie along axis ") + axn[lB.hint - 1] + " rather than c (adjustable in Option 9).\n";
  o += " \n";
  o += "  1 Set maximum strain tolerance                Current:" + fmt_F(opt.max_strain_pct, 6, 2) + " % (max principal strain)\n";
  o += "  2 Set maximum total number of atoms           Current:" + I(opt.max_atoms, 6) + "\n";
  if (opt.strain_mode == 1) o += "  3 Set strain distribution mode                Current: Strain B to match A (fix A as substrate)\n";
  else if (opt.strain_mode == 2) o += "  3 Set strain distribution mode                Current: Strain A to match B (fix B as substrate)\n";
  else o += "  3 Set strain distribution mode                Current: Average lattice (share strain between A & B)\n";
  if (opt.gamma_mode == 1) o += "  4 Set cell angle gamma filter                 Current: Any reduced cell (60 to 120 deg)\n";
  else if (opt.gamma_mode == 2) o += "  4 Set cell angle gamma filter                 Current: Orthogonal cells only (gamma = 90 deg)\n";
  else if (opt.gamma_mode == 3) o += "  4 Set cell angle gamma filter                 Current: Hexagonal cells only (gamma = 60/120 deg)\n";
  else o += "  4 Set cell angle gamma filter                 Current:" + fmt_F(opt.gamma_min, 6, 1) + " to" + fmt_F(opt.gamma_max, 6, 1) + " deg\n";
  if (!opt.twist) o += "  5 Set relative twist angle constraint         Current: Any twist angle\n";
  else o += "  5 Set relative twist angle constraint         Current:" + fmt_F(opt.twist_target, 6, 2) + " +/-" + fmt_F(opt.twist_tolerance, 5, 2) + " deg\n";
  o += "  6 Set interlayer distance and vacuum          Current: Interlayer=" + fmt_F(dint, 6, 3) + " A,  Vacuum=" + fmt_F(vac, 6, 2) + " A\n";
  if (opt.shift_mode == 1)
    o += "  7 Set lateral shift & overlayer orientation   Current: Frac=(" + fmt_F(opt.shift1, 5, 3) + "," + fmt_F(opt.shift2, 5, 3) + "), FlipB=" + yn3(flipB) +
         ", Rot180=" + yn3(rotB) + "\n";
  else
    o += "  7 Set lateral shift & overlayer orientation   Current: Cart=(" + fmt_F(opt.shift1, 5, 2) + "," + fmt_F(opt.shift2, 5, 2) + ")A, FlipB=" + yn3(flipB) +
         ", Rot180=" + yn3(rotB) + "\n";
  o += "  8 Swap Part A (bottom) and Part B (top)\n";
  o += std::string("  9 Advanced settings (stacking axes: ") + axn[axA - 1] + "/" + axn[axB - 1] + ", Z pos, max area, reload B)\n";

  o += "\n Searching for matching heterostructure supercells...\n";
  bool capped;
  std::vector<Cand> c = search_matches(lyA.L, lB.L, nA, nB, areaA, areaB, opt.max_strain_pct / 100.0, opt.max_atoms, opt.max_area, opt.strain_mode,
                                       opt.gamma_mode, opt.gamma_min, opt.gamma_max, opt.twist ? 2 : 1, opt.twist_target, opt.twist_tolerance, capped);
  if (capped) o += " Note: Search multiplier was capped at 200 per component for efficiency.\n";
  if (c.empty()) {
    o += "\n No matching supercell found within the current strain / atom-count / angle criteria.\n";
    o += " Tip: Try increasing maximum strain tolerance (Option 1), increasing max atoms (Option 2),\n";
    o += "      using average lattice strain (Option 3 -> 3), or relaxing angle filters (Options 4/5).\n";
    return o;
  }
  const int ncand = static_cast<int>(c.size());
  int npareto = 0;
  for (const auto& x : c) npareto += x.pareto ? 1 : 0;
  auto natm = [&](const Cand& x) { return x.NA * nA + x.NB * nB; };
  const int sm = opt.sort_mode;
  std::vector<int> ord;
  for (int i = 0; i < ncand; ++i)
    if (!(sm == 4 && !c[static_cast<size_t>(i)].pareto)) ord.push_back(i);
  const int ndisp = static_cast<int>(ord.size());
  for (int i = 0; i < ndisp - 1; ++i)
    for (int j = i + 1; j < ndisp; ++j) {
      const Cand &ci = c[static_cast<size_t>(ord[static_cast<size_t>(i)])], &cj = c[static_cast<size_t>(ord[static_cast<size_t>(j)])];
      bool sw = false;
      const bool by_strain = cj.erms < ci.erms - 1e-6 || (std::abs(cj.erms - ci.erms) <= 1e-6 && natm(cj) < natm(ci));
      if (sm == 1) {
        if (cj.pareto && !ci.pareto) sw = true;
        else if (cj.pareto && ci.pareto) sw = natm(cj) < natm(ci);
        else if (!cj.pareto && !ci.pareto) sw = by_strain;
      } else if (sm == 2) {
        sw = by_strain;
      } else {
        sw = natm(cj) < natm(ci) || (natm(cj) == natm(ci) && cj.erms < ci.erms - 1e-6);
      }
      if (sw) std::swap(ord[static_cast<size_t>(i)], ord[static_cast<size_t>(j)]);
    }
  const int nshow = opt.show_all ? ndisp : 30;
  o += " \n";
  if (sm == 1) o += " Found " + i0(ncand) + " unique match(es) (" + i0(npareto) + " Pareto-optimal * shown first, then lowest strain):\n";
  else if (sm == 2) o += " Found " + i0(ncand) + " unique match(es) (" + i0(npareto) + " Pareto-optimal marked *), sorted by RMS strain:\n";
  else if (sm == 3) o += " Found " + i0(ncand) + " unique match(es) (" + i0(npareto) + " Pareto-optimal marked *), sorted by total atoms:\n";
  else o += " Showing " + i0(ndisp) + " Pareto-optimal trade-off match(es) (out of " + i0(ncand) + " total), sorted by atoms:\n";
  o += " Idx Atoms (   A+   B)  Mul(A,B)   Area  a(A)  b(A)  gamma  Twist   RMS%   Max%\n";
  for (int i = 0; i < std::min(ndisp, nshow); ++i) {
    const Cand& x = c[static_cast<size_t>(ord[static_cast<size_t>(i)])];
    o += I(i + 1, 4) + (x.pareto ? "*" : " ") + I(natm(x), 5) + " (" + I(x.NA * nA, 4) + "+" + I(x.NB * nB, 4) + ") (" + I(x.NA, 3) + "," + I(x.NB, 3) + ")" +
         fmt_F(x.area, 7, 1) + fmt_F(x.a, 6, 2) + fmt_F(x.b, 6, 2) + fmt_F(x.gam, 7, 2) + fmt_F(x.twist, 7, 2) + fmt_F(x.erms * 100, 7, 3) + fmt_F(x.emax * 100, 7, 3) + "\n";
  }
  if (ndisp > nshow) o += " ... showing top " + i0(nshow) + " of " + i0(ndisp) + " matches (input -5 to show all)\n";
  auto m2s = [](const IM2& M) { return "    " + I(M[0][0], 6) + I(M[0][1], 6) + "\n    " + I(M[1][0], 6) + I(M[1][1], 6) + "\n"; };
  if (opt.inspect != 0) {
    if (opt.inspect < 1 || opt.inspect > ndisp) throw std::invalid_argument("Candidate index out of range!");
    const Cand& x = c[static_cast<size_t>(ord[static_cast<size_t>(opt.inspect - 1)])];
    o += " \n --- Candidate #" + i0(opt.inspect) + " Details ---\n";
    o += " Total atoms:" + I(natm(x), 6) + "  (Part A:" + I(x.NA * nA, 5) + ", Part B:" + I(x.NB * nB, 5) + ")   Multipliers: N_A=" + i0(x.NA) + ", N_B=" + i0(x.NB) + "\n";
    o += " Cell: a=" + fmt_F(x.a, 9, 4) + " A,  b=" + fmt_F(x.b, 9, 4) + " A,  gamma=" + fmt_F(x.gam, 8, 3) + " deg,  Area=" + fmt_F(x.area, 10, 3) + " A^2\n";
    o += " Relative twist angle (B relative to A):" + fmt_F(x.twist, 9, 3) + " deg\n";
    o += " Part A strain: RMS=" + fmt_F(x.eArms * 100, 7, 3) + "%, Max=" + fmt_F(x.eAmax * 100, 7, 3) + "%, Principal=(" + Fsp(x.eA1 * 100, 7, 3) + "%, " + Fsp(x.eA2 * 100, 7, 3) + "%)\n";
    o += " Part B strain: RMS=" + fmt_F(x.eBrms * 100, 7, 3) + "%, Max=" + fmt_F(x.eBmax * 100, 7, 3) + "%, Principal=(" + Fsp(x.eB1 * 100, 7, 3) + "%, " + Fsp(x.eB2 * 100, 7, 3) + "%)\n";
    o += " Transformation matrix M_A (row-wise: a'=M11*a+M12*b, b'=M21*a+M22*b):\n" + m2s(x.MA);
    o += " Transformation matrix M_B (row-wise: a'=M11*a+M12*b, b'=M21*a+M22*b):\n" + m2s(x.MB);
  }
  if (opt.select == 0) return o;
  if (opt.select < 1 || opt.select > ndisp) throw std::invalid_argument("Candidate index out of range!");
  const Cand& x = c[static_cast<size_t>(ord[static_cast<size_t>(opt.select - 1)])];
  const M2 HsA = mm2(lyA.L, dbl2(tr2(x.MA))), HsB = mm2(lB.L, dbl2(tr2(x.MB)));
  const Polar p = polar_match(HsA, HsB, opt.strain_mode);
  M2 Hc;
  {
    Mat3 Ht{};
    Ht[0][0] = p.Hcom[0][0]; Ht[0][1] = p.Hcom[0][1]; Ht[1][0] = p.Hcom[1][0]; Ht[1][1] = p.Hcom[1][1]; Ht[2][2] = 1;
    const Mat3 Ha = align_cell(Ht);
    Hc = M2{{{Ha[0][0], Ha[0][1]}, {Ha[1][0], Ha[1][1]}}};
  }
  double du = opt.shift1, dv = opt.shift2;
  if (opt.shift_mode != 1) {
    const M2 Hi = inv2(Hc);
    const double xs = opt.shift1 / b2a, ys = opt.shift2 / b2a;
    du = Hi[0][0] * xs + Hi[0][1] * ys;
    dv = Hi[1][0] * xs + Hi[1][1] * ys;
  }
  const double Lc = lyA.thick + dint / b2a + lB.thick + vac / b2a;
  const double z0 = opt.bottom_z ? std::min(*opt.bottom_z, vac) / b2a : 0.5 * (vac / b2a);
  const auto supA = populate_layer(lyA.L, x.MA, Hc, atA, lyA, false, 0, 0, z0);
  const auto supB = populate_layer(lB.L, x.MB, Hc, atB, lB, rotB, du, dv, z0 + lyA.thick + dint / b2a);
  Mat3 Hf{};
  Hf[0][0] = Hc[0][0]; Hf[0][1] = Hc[0][1]; Hf[1][0] = Hc[1][0]; Hf[1][1] = Hc[1][1]; Hf[2][2] = Lc;
  w.atoms = supA;
  w.atoms.insert(w.atoms.end(), supB.begin(), supB.end());
  w.cell.dims = 3;
  update_cell(w, Hf, 1.0);
  slab_guessnelec(w);
  const int ntot = w.natoms(), nAs = static_cast<int>(supA.size()), nBs = static_cast<int>(supB.size());
  double dmin = -1, dminAB = -1;
  if (ntot >= 2 && ntot <= 3000) {
    double d2 = 1e30, dab2 = 1e30;
    for (int i = 0; i < ntot; ++i)
      for (int j = i; j < ntot; ++j)
        for (int di = -1; di <= 1; ++di)
          for (int dj = -1; dj <= 1; ++dj) {
            if (i == j && di == 0 && dj == 0) continue;
            const Vec3 &ri = w.atoms[static_cast<size_t>(i)].xyz_bohr, &rj = w.atoms[static_cast<size_t>(j)].xyz_bohr;
            const double d0 = rj[0] - ri[0] + di * Hf[0][0] + dj * Hf[0][1], d1 = rj[1] - ri[1] + di * Hf[1][0] + dj * Hf[1][1], dz = rj[2] - ri[2];
            const double r = d0 * d0 + d1 * d1 + dz * dz;
            if (r < d2) d2 = r;
            if (i < nAs && j >= nAs && r < dab2) dab2 = r;
          }
    if (d2 < 1e29) dmin = std::sqrt(d2) * b2a;
    if (dab2 < 1e29) dminAB = std::sqrt(dab2) * b2a;
  }
  o += " \n Heterostructure construction completed!\n";
  o += " Total atoms:" + I(ntot, 6) + "   Part A (bottom): atoms 1 - " + i0(nAs) + " (" + i0(nAs) + " atoms, x" + i0(x.NA) + ")\n";
  o += "                     Part B (top):    atoms " + i0(nAs + 1) + " - " + i0(ntot) + " (" + i0(nBs) + " atoms, x" + i0(x.NB) + ")\n";
  o += " Relative twist angle (B vs A):" + fmt_F(x.twist, 8, 3) + " deg   Surface area:" + fmt_F(x.area, 10, 3) + " A^2\n";
  o += " Part A strain: RMS=" + fmt_F(p.eArms * 100, 6, 3) + "%, Max=" + fmt_F(p.eAmax * 100, 6, 3) + "%, Principal=(" + Fsp(p.eA1 * 100, 6, 3) + "%, " + Fsp(p.eA2 * 100, 6, 3) + "%)\n";
  o += " Part B strain: RMS=" + fmt_F(p.eBrms * 100, 6, 3) + "%, Max=" + fmt_F(p.eBmax * 100, 6, 3) + "%, Principal=(" + Fsp(p.eB1 * 100, 6, 3) + "%, " + Fsp(p.eB2 * 100, 6, 3) + "%)\n";
  o += " Transformation matrix M_A (row-wise: a'=M11*a_A+M12*b_A, b'=M21*a_A+M22*b_A):\n" + m2s(x.MA);
  o += " Transformation matrix M_B (row-wise: a'=M11*a_B+M12*b_B, b'=M21*a_B+M22*b_B):\n" + m2s(x.MB);
  o += " Slab thicknesses: Part A=" + fmt_F(lyA.thick * b2a, 7, 3) + " A, Part B=" + fmt_F(lB.thick * b2a, 7, 3) + " A, Interlayer=" + fmt_F(dint, 6, 3) + " A, Vacuum=" + fmt_F(vac, 6, 2) + " A\n";
  if (dmin > 0) {
    o += " Min nearest-neighbor distance:" + fmt_F(dmin, 8, 4) + " A   (Min A-B interfacial distance:" + fmt_F(dminAB, 8, 4) + " A)\n";
    if (dmin < 0.7) o += " Warning: Very short interatomic distance detected!\n";
  }
  o += " New cell vectors (in Angstrom):\n";
  for (int k = 0; k < 3; ++k) {
    const Vec3& v = w.cell.v[static_cast<size_t>(k)];
    o += "   Cell vector " + std::to_string(k + 1) + ":" + fmt_F(v[0] * b2a, 11, 5) + fmt_F(v[1] * b2a, 11, 5) + fmt_F(v[2] * b2a, 11, 5) + "   Norm:" + fmt_F(norm(v) * b2a, 11, 5) + "\n";
  }
  const CellParameters cp = cell_parameters(w.cell);
  o += " New cell angles:  Alpha=" + fmt_F(cp.alpha, 9, 4) + "  Beta=" + fmt_F(cp.beta, 9, 4) + "  Gamma=" + fmt_F(cp.gamma, 9, 4) + " degree\n";
  return o;
}

}  // namespace openmtf

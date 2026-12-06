// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Port of ext/frj.f90 (contributed to Multiwfn by frj): MBIS_frj for isolated systems (imode=0) with
// calc_multipole_frj, condensempl, makehfunc, makempole, dblint and outatommpl.
//
// Precision note: condensempl, makehfunc, outatommpl have no IMPLICIT REAL*8 statement and Multiwfn is not compiled
// with -r8, so their undeclared scalars (electmp, tsum*, tchg, trace*, rax.., trc*) are default REAL (single
// precision). This is reproduced with float below.
#include "openmtf/cmbis.hpp"
#include "openmtf/grids.hpp"
#include "fuzzy_evengrid.hpp"
#include "pbc.hpp"

#include <algorithm>
#include <cmath>

#include "openmtf/errors.hpp"
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>

#include "fortran_fmt.hpp"
#include "linalg3.hpp"
#include "openmtf/gtf.hpp"
#include "openmtf/intgrid.hpp"
#include "openmtf/realspace.hpp"
#include "openmtf/tables.hpp"

extern "C" int LAPACKE_dgesvd(int matrix_layout, char jobu, char jobvt, int m, int n, double* a, int lda,
                              double* s, double* u, int ldu, double* vt, int ldvt, double* superb);
extern "C" int LAPACKE_dsyev(int matrix_layout, char jobz, char uplo, int n, double* a, int lda, double* w);

namespace openmtf {

namespace {

constexpr double kPi = 3.141592653589793;  // define.f90:27
constexpr int kMaxShell = 6;
constexpr int kNk = 34;  // kappa dimension

using Shell9 = std::vector<std::array<std::array<double, 9>, kMaxShell>>;  // row-major 3x3 per shell
using Shell3 = std::vector<std::array<std::array<double, 3>, kMaxShell>>;
// Text of the .mbis_mpl/.cmbis_mpl (outatommpl, alpha == nullptr) or .embis_mpl/.cembis_mpl/.aembis_mpl
// (eoutatommpl) file. Defined after the AEMBIS helpers.
std::string mpl_file_text(const Wavefunction& w, const std::vector<int>& mshell,
                          const std::vector<std::array<double, kMaxShell>>& pop,
                          const std::vector<std::array<double, kMaxShell>>* sig, const Shell9* alpha,
                          const Shell3* beta, const Shell3* beta_rot, const MbisMultipoles& m,
                          const MolecularMultipoles& ex, double dsinfo);

using detail::fmt_E;
using detail::fmt_F;

// Fortran Fw.d with overflow -> asterisks.
std::string F(double x, int w, int d) {
  std::string s = fmt_F(x, w, d);
  if (static_cast<int>(s.size()) > w) return std::string(static_cast<size_t>(w), '*');
  return s;
}
std::string D(double x, int w, int d) {
  std::string s = fmt_E(x, w, d);
  for (auto& c : s)
    if (c == 'E') c = 'D';
  if (static_cast<int>(s.size()) > w) return std::string(static_cast<size_t>(w), '*');
  return s;
}
std::string I(long v, int w) {
  return detail::fmt_I(v, w);
}
std::string A2(const std::string& s) { return s.size() >= 2 ? s.substr(0, 2) : s + std::string(2 - s.size(), ' '); }

// ---------------------------------------------------------------- multipole integrals (calc_multipole_frj)

// int t^k exp(-p t^2) dt over R
double gauss_moment(int k, double p) {
  if (k % 2) return 0.0;
  double v = std::sqrt(kPi / p);
  for (int i = 1; i < k; i += 2) v *= static_cast<double>(i) / (2.0 * p);
  return v;
}

// int (x-A)^ia (x-B)^ib x^m exp(-p (x-P)^2) dx
double one_d(int ia, int ib, int m, double A, double B, double P, double p) {
  // polynomial in t = x - P
  double poly[32] = {0};
  poly[0] = 1.0;
  int deg = 0;
  auto mul = [&](int n, double c) {  // multiply by (t + c)^n
    for (int r = 0; r < n; ++r) {
      for (int d = deg + 1; d >= 1; --d) poly[d] = poly[d] * c + poly[d - 1];
      poly[0] *= c;
      ++deg;
    }
  };
  mul(ia, P - A);
  mul(ib, P - B);
  mul(m, P);
  double s = 0.0;
  for (int d = 0; d <= deg; d += 2) s += poly[d] * gauss_moment(d, p);
  return s;
}

}  // namespace

MolecularMultipoles molecular_multipoles_frj(const Wavefunction& w) {
  // Electronic part: -sum_ij P_ij <g_i| x^a y^b z^c |g_j> over GTFs (genPprim / genMultipoleprim; for files with a
  // basis-function layer the original uses the contracted integrals, identical analytically).
  static const int pw[34][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1},                                   // x y z
                                {2, 0, 0}, {1, 1, 0}, {1, 0, 1}, {0, 2, 0}, {0, 1, 1}, {0, 0, 2},  // quad
                                {3, 0, 0}, {2, 1, 0}, {2, 0, 1}, {1, 2, 0}, {1, 1, 1}, {1, 0, 2}, {0, 3, 0},
                                {0, 2, 1}, {0, 1, 2}, {0, 0, 3},  // oct: xxx xxy xxz xyy xyz xzz yyy yyz yzz zzz
                                {4, 0, 0}, {3, 1, 0}, {3, 0, 1}, {2, 2, 0}, {2, 1, 1}, {2, 0, 2}, {1, 3, 0},
                                {1, 2, 1}, {1, 1, 2}, {1, 0, 3}, {0, 4, 0}, {0, 3, 1}, {0, 2, 2}, {0, 1, 3},
                                {0, 0, 4}};  // hex: xxxx xxxy xxxz xxyy xxyz xxzz xyyy xyyz xyzz xzzz yyyy yyyz yyzz yzzz zzzz
  const int np = w.nprims();
  const Eigen::MatrixXd& C = w.gtf.coef;
  Eigen::VectorXd occ(w.nmo());
  for (int i = 0; i < w.nmo(); ++i) occ[i] = w.occ[static_cast<size_t>(i)];
  const Eigen::MatrixXd P = C.transpose() * occ.asDiagonal() * C;
  std::array<double, 34> e{};
  for (int i = 0; i < np; ++i) {
    const Primitive& gi = w.gtf.prims[static_cast<size_t>(i)];
    const GtfPowers pi_ = gtf_powers(gi.type);
    const Vec3& A = w.atoms[static_cast<size_t>(gi.center)].xyz_bohr;
    for (int j = i; j < np; ++j) {
      const double pij = P(i, j);
      if (pij == 0.0) continue;
      const Primitive& gj = w.gtf.prims[static_cast<size_t>(j)];
      const GtfPowers pj = gtf_powers(gj.type);
      const Vec3& B = w.atoms[static_cast<size_t>(gj.center)].xyz_bohr;
      const double p = gi.exp + gj.exp;
      const double mu = gi.exp * gj.exp / p;
      double ab2 = 0.0;
      Vec3 Pc{};
      for (int k = 0; k < 3; ++k) {
        ab2 += (A[static_cast<size_t>(k)] - B[static_cast<size_t>(k)]) * (A[static_cast<size_t>(k)] - B[static_cast<size_t>(k)]);
        Pc[static_cast<size_t>(k)] = (gi.exp * A[static_cast<size_t>(k)] + gj.exp * B[static_cast<size_t>(k)]) / p;
      }
      const double pre = std::exp(-mu * ab2) * (i == j ? 1.0 : 2.0) * pij;
      const int ia[3] = {pi_.ix, pi_.iy, pi_.iz}, ib[3] = {pj.ix, pj.iy, pj.iz};
      double cache[3][5];
      for (int k = 0; k < 3; ++k)
        for (int m = 0; m <= 4; ++m)
          cache[k][m] = one_d(ia[k], ib[k], m, A[static_cast<size_t>(k)], B[static_cast<size_t>(k)], Pc[static_cast<size_t>(k)], p);
      for (int c = 0; c < 34; ++c) e[static_cast<size_t>(c)] -= pre * cache[0][pw[c][0]] * cache[1][pw[c][1]] * cache[2][pw[c][2]];
    }
  }
  // Nuclear contributions (calc_multipole_frj lines 133-171)
  // factor order exactly as written in calc_multipole_frj (e.g. yyyx = y*y*y*x)
  static const char* ord[34] = {"x",    "y",    "z",    "xx",   "xy",   "xz",   "yy",   "yz",   "zz",
                                "xxx",  "xxy",  "xxz",  "xyy",  "xyz",  "xzz",  "yyy",  "yyz",  "yzz",  "zzz",
                                "xxxx", "xxxy", "xxxz", "xxyy", "xxyz", "xxzz", "yyyx", "yyxz", "zzxy", "zzzx",
                                "yyyy", "yyyz", "yyzz", "zzzy", "zzzz"};
  for (const auto& a : w.atoms) {
    const double q = a.nuclear_charge;
    for (int c = 0; c < 34; ++c) {
      const char* o = ord[c];
      double t = a.xyz_bohr[static_cast<size_t>(o[0] - 'x')];
      for (int k = 1; o[k]; ++k) t = t * a.xyz_bohr[static_cast<size_t>(o[k] - 'x')];
      e[static_cast<size_t>(c)] += t * q;
    }
  }
  MolecularMultipoles m;
  for (int k = 0; k < 3; ++k) m.dip[static_cast<size_t>(k)] = e[static_cast<size_t>(k)];
  for (int k = 0; k < 6; ++k) m.quad[static_cast<size_t>(k)] = e[static_cast<size_t>(3 + k)];
  for (int k = 0; k < 10; ++k) m.oct[static_cast<size_t>(k)] = e[static_cast<size_t>(9 + k)];
  for (int k = 0; k < 15; ++k) m.hex[static_cast<size_t>(k)] = e[static_cast<size_t>(19 + k)];
  // traceless forms (MBIS_frj lines 878-924, real*8 there)
  {
    auto& q = m.quad;
    auto& t = m.quadt;
    for (int k = 0; k < 6; ++k) t[static_cast<size_t>(k)] = 3.0 * q[static_cast<size_t>(k)];
    const double tr = q[0] + q[3] + q[5];
    t[0] -= tr;
    t[3] -= tr;
    t[5] -= tr;
    for (auto& v : t) v /= 2.0;
  }
  {
    auto& o = m.oct;
    auto& t = m.octt;
    for (int k = 0; k < 10; ++k) t[static_cast<size_t>(k)] = 5.0 * o[static_cast<size_t>(k)];
    const double tx = o[0] + o[3] + o[5], ty = o[1] + o[6] + o[8], tz = o[2] + o[7] + o[9];
    t[0] -= 3.0 * tx; t[1] -= ty; t[2] -= tz; t[3] -= tx; t[5] -= tx;
    t[6] -= 3.0 * ty; t[7] -= tz; t[8] -= ty; t[9] -= 3.0 * tz;
    for (auto& v : t) v /= 2.0;
  }
  {
    auto& h = m.hex;
    auto& t = m.hext;
    for (int k = 0; k < 15; ++k) t[static_cast<size_t>(k)] = 35.0 * h[static_cast<size_t>(k)];
    double tr = h[0] + h[10] + h[14];
    tr = tr + 2.0 * (h[3] + h[5] + h[12]);
    const double xx = h[0] + h[3] + h[5], xy = h[1] + h[6] + h[8], xz = h[2] + h[7] + h[9];
    const double yy = h[3] + h[10] + h[12], yz = h[4] + h[11] + h[13], zz = h[5] + h[12] + h[14];
    t[0] = t[0] - 30.0 * xx + 3.0 * tr;
    t[1] = t[1] - 15.0 * xy;
    t[2] = t[2] - 15.0 * xz;
    t[3] = t[3] - 5.0 * (xx + yy) + tr;
    t[4] = t[4] - 5.0 * yz;
    t[5] = t[5] - 5.0 * (xx + zz) + tr;
    t[6] = t[6] - 15.0 * xy;
    t[7] = t[7] - 5.0 * xz;
    t[8] = t[8] - 5.0 * xy;
    t[9] = t[9] - 15.0 * xz;
    t[10] = t[10] - 30.0 * yy + 3.0 * tr;
    t[11] = t[11] - 15.0 * yz;
    t[12] = t[12] - 5.0 * (yy + zz) + tr;
    t[13] = t[13] - 15.0 * yz;
    t[14] = t[14] - 30.0 * zz + 3.0 * tr;
    for (auto& v : t) v /= 8.0;
  }
  return m;
}

namespace {

struct Flags {
  bool cdip = false, cquad = false, dquad = false, coct = false, doct = false, qoct = false, chex = false,
       dhex = false, qhex = false, ohex = false;
};

using HFunc = double[4][4][15];  // hfunc(a,b,c) -> h[a-1][b-1][c-1]

// makehfunc (frj.f90:5442); trc* are default REAL.
void makehfunc(double rx, double ry, double rz, double dgx, double dgy, double dgz, const Flags& f, HFunc& h) {
  // trc* are default REAL: rounded to single precision on assignment, arithmetic in double.
  auto R = [](double v) { return static_cast<double>(static_cast<float>(v)); };
  for (auto& a : h)
    for (auto& b : a)
      for (auto& c : b) c = 0.0;
  if (f.cdip) {
    h[0][0][0] = rx;
    h[0][0][1] = ry;
    h[0][0][2] = rz;
  }
  double trc1 = 0, trc2 = 0;
  if (f.cquad || f.dquad) {
    trc1 = R(rx * rx + ry * ry + rz * rz);
    trc2 = R(rx * dgx + ry * dgy + rz * dgz);
    trc2 = R(2.0 * trc2);
  }
  if (f.cquad) {
    h[0][1][0] = 0.50 * (3.0 * rx * rx - trc1);
    h[0][1][1] = 0.50 * (3.0 * rx * ry);
    h[0][1][2] = 0.50 * (3.0 * rx * rz);
    h[0][1][3] = 0.50 * (3.0 * ry * ry - trc1);
    h[0][1][4] = 0.50 * (3.0 * ry * rz);
    h[0][1][5] = 0.50 * (3.0 * rz * rz - trc1);
  }
  if (f.dquad) {
    h[1][1][0] = 0.50 * (3.0 * (rx * dgx + rx * dgx) - trc2);
    h[1][1][1] = 0.50 * (3.0 * (rx * dgy + ry * dgx));
    h[1][1][2] = 0.50 * (3.0 * (rx * dgz + rz * dgx));
    h[1][1][3] = 0.50 * (3.0 * (ry * dgy + ry * dgy) - trc2);
    h[1][1][4] = 0.50 * (3.0 * (ry * dgz + rz * dgy));
    h[1][1][5] = 0.50 * (3.0 * (rz * dgz + rz * dgz) - trc2);
  }
  double trc1x = 0, trc1y = 0, trc1z = 0, trc2x = 0, trc2y = 0, trc2z = 0, trc3 = 0, trc3x = 0, trc3y = 0, trc3z = 0;
  if (f.coct || f.doct || f.qoct) {
    trc1 = R(rx * rx + ry * ry + rz * rz);
    trc1x = R(rx * trc1);
    trc1y = R(ry * trc1);
    trc1z = R(rz * trc1);
    trc2 = R(rx * dgx + ry * dgy + rz * dgz);
    trc2x = R(dgx * trc1 + 2.0 * rx * trc2);
    trc2y = R(dgy * trc1 + 2.0 * ry * trc2);
    trc2z = R(dgz * trc1 + 2.0 * rz * trc2);
    trc3 = R(dgx * dgx + dgy * dgy + dgz * dgz);
    trc3x = R(rx * trc3 + 2.0 * dgx * trc2);
    trc3y = R(ry * trc3 + 2.0 * dgy * trc2);
    trc3z = R(rz * trc3 + 2.0 * dgz * trc2);
  }
  if (f.coct) {
    h[0][2][0] = 0.50 * (5.0 * rx * rx * rx - 3.0 * trc1x);
    h[0][2][1] = 0.50 * (5.0 * rx * rx * ry - trc1y);
    h[0][2][2] = 0.50 * (5.0 * rx * rx * rz - trc1z);
    h[0][2][3] = 0.50 * (5.0 * rx * ry * ry - trc1x);
    h[0][2][4] = 0.50 * (5.0 * rx * ry * rz);
    h[0][2][5] = 0.50 * (5.0 * rx * rz * rz - trc1x);
    h[0][2][6] = 0.50 * (5.0 * ry * ry * ry - 3.0 * trc1y);
    h[0][2][7] = 0.50 * (5.0 * ry * ry * rz - trc1z);
    h[0][2][8] = 0.50 * (5.0 * ry * rz * rz - trc1y);
    h[0][2][9] = 0.50 * (5.0 * rz * rz * rz - 3.0 * trc1z);
  }
  if (f.doct) {
    h[1][2][0] = 0.50 * (5.0 * (rx * rx * dgx + rx * rx * dgx + rx * rx * dgx) - 3.0 * trc2x);
    h[1][2][1] = 0.50 * (5.0 * (rx * rx * dgy + rx * ry * dgx + ry * rx * dgx) - trc2y);
    h[1][2][2] = 0.50 * (5.0 * (rx * rx * dgz + rx * rz * dgx + rz * rx * dgx) - trc2z);
    h[1][2][3] = 0.50 * (5.0 * (rx * ry * dgy + ry * rx * dgy + ry * ry * dgx) - trc2x);
    h[1][2][4] = 0.50 * (5.0 * (rx * ry * dgz + ry * rz * dgx + rz * rx * dgy));
    h[1][2][5] = 0.50 * (5.0 * (rx * rz * dgz + rz * rx * dgz + rz * rz * dgx) - trc2x);
    h[1][2][6] = 0.50 * (5.0 * (ry * ry * dgy + ry * ry * dgy + ry * ry * dgy) - 3.0 * trc2y);
    h[1][2][7] = 0.50 * (5.0 * (ry * ry * dgz + ry * rz * dgy + rz * ry * dgy) - trc2z);
    h[1][2][8] = 0.50 * (5.0 * (ry * rz * dgz + rz * ry * dgz + rz * rz * dgy) - trc2y);
    h[1][2][9] = 0.50 * (5.0 * (rz * rz * dgz + rz * rz * dgz + rz * rz * dgz) - 3.0 * trc2z);
  }
  if (f.qoct) {
    h[2][2][0] = 0.50 * (5.0 * (rx * dgx * dgx + rx * dgx * dgx + rx * dgx * dgx) - 3.0 * trc3x);
    h[2][2][1] = 0.50 * (5.0 * (rx * dgx * dgy + rx * dgy * dgx + ry * dgx * dgx) - trc3y);
    h[2][2][2] = 0.50 * (5.0 * (rx * dgx * dgz + rx * dgz * dgx + rz * dgx * dgx) - trc3z);
    h[2][2][3] = 0.50 * (5.0 * (rx * dgy * dgy + ry * dgx * dgy + ry * dgy * dgx) - trc3x);
    h[2][2][4] = 0.50 * (5.0 * (rx * dgy * dgz + ry * dgz * dgx + rz * dgx * dgy));
    h[2][2][5] = 0.50 * (5.0 * (rx * dgz * dgz + rz * dgx * dgz + rz * dgz * dgx) - trc3x);
    h[2][2][6] = 0.50 * (5.0 * (ry * dgy * dgy + ry * dgy * dgy + ry * dgy * dgy) - 3.0 * trc3y);
    h[2][2][7] = 0.50 * (5.0 * (ry * dgy * dgz + ry * dgz * dgy + rz * dgy * dgy) - trc3z);
    h[2][2][8] = 0.50 * (5.0 * (ry * dgz * dgz + rz * dgy * dgz + rz * dgz * dgy) - trc3y);
    h[2][2][9] = 0.50 * (5.0 * (rz * dgz * dgz + rz * dgz * dgz + rz * dgz * dgz) - 3.0 * trc3z);
  }
  if (f.chex || f.dhex || f.qhex || f.ohex) {
    trc1 = R(rx * rx + ry * ry + rz * rz);
    const double trc12 = R(static_cast<double>(trc1) * trc1);
    const double trc1xx = R(rx * rx * trc1), trc1xy = R(rx * ry * trc1),
                trc1xz = R(rx * rz * trc1), trc1yy = R(ry * ry * trc1),
                trc1yz = R(ry * rz * trc1), trc1zz = R(rz * rz * trc1);
    trc2 = R(rx * dgx + ry * dgy + rz * dgz);
    const double trc22 = R(4.0 * trc1 * trc2);
    const double trc2xx = R(rx * dgx * trc1 + rx * dgx * trc1 + 2.0 * rx * rx * trc2);
    const double trc2xy = R(rx * dgy * trc1 + ry * dgx * trc1 + 2.0 * rx * ry * trc2);
    const double trc2xz = R(rx * dgz * trc1 + rz * dgx * trc1 + 2.0 * rx * rz * trc2);
    const double trc2yy = R(ry * dgy * trc1 + ry * dgy * trc1 + 2.0 * ry * ry * trc2);
    const double trc2yz = R(ry * dgz * trc1 + rz * dgy * trc1 + 2.0 * ry * rz * trc2);
    const double trc2zz = R(rz * dgz * trc1 + rz * dgz * trc1 + 2.0 * rz * rz * trc2);
    trc3 = R(dgx * dgx + dgy * dgy + dgz * dgz);
    const double trc32 = R(2.0 * (static_cast<double>(trc1) * trc3 + 2.0 * trc2 * trc2));
    const double trc3xx = R(dgx * dgx * trc1 + rx * rx * trc3 + 2.0 * rx * dgx * trc2 + 2.0 * rx * dgx * trc2);
    const double trc3xy = R(dgx * dgy * trc1 + rx * ry * trc3 + 2.0 * rx * dgy * trc2 + 2.0 * ry * dgx * trc2);
    const double trc3xz = R(dgx * dgz * trc1 + rx * rz * trc3 + 2.0 * rx * dgz * trc2 + 2.0 * rz * dgx * trc2);
    const double trc3yy = R(dgy * dgy * trc1 + ry * ry * trc3 + 2.0 * ry * dgy * trc2 + 2.0 * ry * dgy * trc2);
    const double trc3yz = R(dgy * dgz * trc1 + ry * rz * trc3 + 2.0 * ry * dgz * trc2 + 2.0 * rz * dgy * trc2);
    const double trc3zz = R(dgz * dgz * trc1 + rz * rz * trc3 + 2.0 * rz * dgz * trc2 + 2.0 * rz * dgz * trc2);
    const double trc42 = R(4.0 * trc2 * trc3);
    const double trc4xx = R(rx * dgx * trc3 + rx * dgx * trc3 + 2.0 * dgx * dgx * trc2);
    const double trc4xy = R(rx * dgy * trc3 + ry * dgx * trc3 + 2.0 * dgx * dgy * trc2);
    const double trc4xz = R(rx * dgz * trc3 + rz * dgx * trc3 + 2.0 * dgx * dgz * trc2);
    const double trc4yy = R(ry * dgy * trc3 + ry * dgy * trc3 + 2.0 * dgy * dgy * trc2);
    const double trc4yz = R(ry * dgz * trc3 + rz * dgy * trc3 + 2.0 * dgy * dgz * trc2);
    const double trc4zz = R(rz * dgz * trc3 + rz * dgz * trc3 + 2.0 * dgz * dgz * trc2);
    if (f.chex) {
      double* o = h[0][3];
      o[0] = 0.125 * (35.0 * rx * rx * rx * rx - 30.0 * trc1xx + 3.0 * trc12);
      o[1] = 0.125 * (35.0 * rx * rx * rx * ry - 15.0 * trc1xy);
      o[2] = 0.125 * (35.0 * rx * rx * rx * rz - 15.0 * trc1xz);
      o[3] = 0.125 * (35.0 * rx * rx * ry * ry - 5.0 * (static_cast<double>(trc1xx) + trc1yy) + trc12);
      o[4] = 0.125 * (35.0 * rx * rx * ry * rz - 5.0 * trc1yz);
      o[5] = 0.125 * (35.0 * rx * rx * rz * rz - 5.0 * (static_cast<double>(trc1xx) + trc1zz) + trc12);
      o[6] = 0.125 * (35.0 * rx * ry * ry * ry - 15.0 * trc1xy);
      o[7] = 0.125 * (35.0 * rx * ry * ry * rz - 5.0 * trc1xz);
      o[8] = 0.125 * (35.0 * rx * ry * rz * rz - 5.0 * trc1xy);
      o[9] = 0.125 * (35.0 * rx * rz * rz * rz - 15.0 * trc1xz);
      o[10] = 0.125 * (35.0 * ry * ry * ry * ry - 30.0 * trc1yy + 3.0 * trc12);
      o[11] = 0.125 * (35.0 * ry * ry * ry * rz - 15.0 * trc1yz);
      o[12] = 0.125 * (35.0 * ry * ry * rz * rz - 5.0 * (static_cast<double>(trc1yy) + trc1zz) + trc12);
      o[13] = 0.125 * (35.0 * ry * rz * rz * rz - 15.0 * trc1yz);
      o[14] = 0.125 * (35.0 * rz * rz * rz * rz - 30.0 * trc1zz + 3.0 * trc12);
    }
    if (f.dhex) {
      double* o = h[1][3];
      o[0] = 0.125 * (35.0 * (rx * rx * rx * dgx + rx * rx * rx * dgx + rx * rx * rx * dgx + rx * rx * rx * dgx) - 30.0 * trc2xx + 3.0 * trc22);
      o[1] = 0.125 * (35.0 * (rx * rx * rx * dgy + rx * rx * ry * dgx + rx * ry * rx * dgx + ry * rx * rx * dgx) - 15.0 * trc2xy);
      o[2] = 0.125 * (35.0 * (rx * rx * rx * dgz + rx * rx * rz * dgx + rx * rz * rx * dgx + rz * rx * rx * dgx) - 15.0 * trc2xz);
      o[3] = 0.125 * (35.0 * (rx * rx * ry * dgy + rx * rx * ry * dgy + ry * ry * rx * dgx + ry * ry * rx * dgx) - 5.0 * (static_cast<double>(trc2xx) + trc2yy) + trc22);
      o[4] = 0.125 * (35.0 * (rx * rx * ry * dgz + rx * rx * rz * dgy + rx * ry * rz * dgx + rx * ry * rz * dgx) - 5.0 * trc2yz);
      o[5] = 0.125 * (35.0 * (rx * rx * rz * dgz + rx * rx * rz * dgz + rz * rz * rx * dgx + rz * rz * rx * dgx) - 5.0 * (static_cast<double>(trc2xx) + trc2zz) + trc22);
      o[6] = 0.125 * (35.0 * (rx * ry * ry * dgy + ry * rx * ry * dgy + ry * ry * rx * dgy + ry * ry * ry * dgx) - 15.0 * trc2xy);
      o[7] = 0.125 * (35.0 * (rx * ry * ry * dgz + rx * ry * rz * dgy + rx * ry * rz * dgy + ry * ry * rz * dgx) - 5.0 * trc2xz);
      o[8] = 0.125 * (35.0 * (rx * ry * rz * dgz + rx * ry * rz * dgz + rx * rz * rz * dgy + ry * rz * rz * dgx) - 5.0 * trc2xy);
      o[9] = 0.125 * (35.0 * (rx * rz * rz * dgz + rz * rx * rz * dgz + rz * rz * rx * dgz + rz * rz * rz * dgx) - 15.0 * trc2xz);
      o[10] = 0.125 * (35.0 * (ry * ry * ry * dgy + ry * ry * ry * dgy + ry * ry * ry * dgy + ry * ry * ry * dgy) - 30.0 * trc2yy + 3.0 * trc22);
      o[11] = 0.125 * (35.0 * (ry * ry * ry * dgz + ry * ry * rz * dgy + ry * rz * ry * dgy + rz * ry * ry * dgy) - 15.0 * trc2yz);
      o[12] = 0.125 * (35.0 * (ry * ry * rz * dgz + ry * ry * rz * dgz + rz * rz * ry * dgy + rz * rz * ry * dgy) - 5.0 * (static_cast<double>(trc2yy) + trc2zz) + trc22);
      o[13] = 0.125 * (35.0 * (ry * rz * rz * dgz + rz * ry * rz * dgz + rz * rz * ry * dgz + rz * rz * rz * dgy) - 15.0 * trc2yz);
      o[14] = 0.125 * (35.0 * (rz * rz * rz * dgz + rz * rz * rz * dgz + rz * rz * rz * dgz + rz * rz * rz * dgz) - 30.0 * trc2zz + 3.0 * trc22);
    }
    if (f.qhex) {
      double* o = h[2][3];
      o[0] = 0.125 * (35.0 * (rx * rx * dgx * dgx + rx * rx * dgx * dgx + rx * rx * dgx * dgx + rx * rx * dgx * dgx + rx * rx * dgx * dgx + rx * rx * dgx * dgx) - 30.0 * trc3xx + 3.0 * trc32);
      o[1] = 0.125 * (35.0 * (rx * rx * dgx * dgy + rx * rx * dgx * dgy + rx * rx * dgx * dgy + ry * rx * dgx * dgx + ry * rx * dgx * dgx + ry * rx * dgx * dgx) - 15.0 * trc3xy);
      o[2] = 0.125 * (35.0 * (rx * rx * dgx * dgz + rx * rx * dgx * dgz + rx * rx * dgx * dgz + rz * rx * dgx * dgx + rz * rx * dgx * dgx + rz * rx * dgx * dgx) - 15.0 * trc3xz);
      o[3] = 0.125 * (35.0 * (rx * rx * dgy * dgy + rx * ry * dgx * dgy + rx * ry * dgx * dgy + rx * ry * dgx * dgy + rx * ry * dgx * dgy + ry * ry * dgx * dgx) - 5.0 * (static_cast<double>(trc3xx) + trc3yy) + trc32);
      o[4] = 0.125 * (35.0 * (rx * rx * dgy * dgz + rx * ry * dgx * dgz + rx * ry * dgx * dgz + rx * rz * dgx * dgy + rx * rz * dgx * dgy + ry * rz * dgx * dgx) - 5.0 * trc3yz);
      o[5] = 0.125 * (35.0 * (rx * rx * dgz * dgz + rx * rz * dgx * dgz + rx * rz * dgx * dgz + rx * rz * dgx * dgz + rx * rz * dgx * dgz + rz * rz * dgx * dgx) - 5.0 * (static_cast<double>(trc3xx) + trc3zz) + trc32);
      o[6] = 0.125 * (35.0 * (rx * ry * dgy * dgy + rx * ry * dgy * dgy + rx * ry * dgy * dgy + ry * ry * dgy * dgx + ry * ry * dgy * dgx + ry * ry * dgy * dgx) - 15.0 * trc3xy);
      o[7] = 0.125 * (35.0 * (ry * ry * dgx * dgz + ry * rz * dgx * dgy + ry * rz * dgx * dgy + rx * ry * dgy * dgz + rx * ry * dgy * dgz + rx * rz * dgy * dgy) - 5.0 * trc3xz);
      o[8] = 0.125 * (35.0 * (rx * ry * dgz * dgz + rx * rz * dgy * dgz + rx * rz * dgy * dgz + ry * rz * dgx * dgz + ry * rz * dgx * dgz + rz * rz * dgx * dgy) - 5.0 * trc3xy);
      o[9] = 0.125 * (35.0 * (rz * rz * dgz * dgx + rz * rz * dgz * dgx + rz * rz * dgz * dgx + rx * rz * dgz * dgz + rx * rz * dgz * dgz + rx * rz * dgz * dgz) - 15.0 * trc3xz);
      o[10] = 0.125 * (35.0 * (ry * ry * dgy * dgy + ry * ry * dgy * dgy + ry * ry * dgy * dgy + ry * ry * dgy * dgy + ry * ry * dgy * dgy + ry * ry * dgy * dgy) - 30.0 * trc3yy + 3.0 * trc32);
      o[11] = 0.125 * (35.0 * (ry * ry * dgy * dgz + ry * ry * dgy * dgz + ry * ry * dgy * dgz + rz * ry * dgy * dgy + rz * ry * dgy * dgy + rz * ry * dgy * dgy) - 15.0 * trc3yz);
      o[12] = 0.125 * (35.0 * (ry * ry * dgz * dgz + ry * rz * dgy * dgz + ry * rz * dgy * dgz + ry * rz * dgy * dgz + ry * rz * dgy * dgz + rz * rz * dgy * dgy) - 5.0 * (static_cast<double>(trc3yy) + trc3zz) + trc32);
      o[13] = 0.125 * (35.0 * (rz * rz * dgz * dgy + rz * rz * dgz * dgy + rz * rz * dgz * dgy + ry * rz * dgz * dgz + ry * rz * dgz * dgz + ry * rz * dgz * dgz) - 15.0 * trc3yz);
      o[14] = 0.125 * (35.0 * (rz * rz * dgz * dgz + rz * rz * dgz * dgz + rz * rz * dgz * dgz + rz * rz * dgz * dgz + rz * rz * dgz * dgz + rz * rz * dgz * dgz) - 30.0 * trc3zz + 3.0 * trc32);
    }
    if (f.ohex) {
      double* o = h[3][3];
      o[0] = 0.125 * (35.0 * (rx * dgx * dgx * dgx + rx * dgx * dgx * dgx + rx * dgx * dgx * dgx + rx * dgx * dgx * dgx) - 30.0 * trc4xx + 3.0 * trc42);
      o[1] = 0.125 * (35.0 * (rx * dgx * dgx * dgy + rx * dgx * dgy * dgx + rx * dgy * dgx * dgx + ry * dgx * dgx * dgx) - 15.0 * trc4xy);
      o[2] = 0.125 * (35.0 * (rx * dgx * dgx * dgz + rx * dgx * dgz * dgx + rx * dgz * dgx * dgx + rz * dgx * dgx * dgx) - 15.0 * trc4xz);
      o[3] = 0.125 * (35.0 * (rx * dgx * dgy * dgy + rx * dgx * dgy * dgy + ry * dgy * dgx * dgx + ry * dgy * dgx * dgx) - 5.0 * (static_cast<double>(trc4xx) + trc4yy) + trc42);
      o[4] = 0.125 * (35.0 * (rx * dgx * dgy * dgz + rx * dgx * dgy * dgz + ry * dgx * dgx * dgz + rz * dgx * dgx * dgy) - 5.0 * trc4yz);
      o[5] = 0.125 * (35.0 * (rx * dgx * dgz * dgz + rx * dgx * dgz * dgz + rz * dgz * dgx * dgx + rz * dgz * dgx * dgx) - 5.0 * (static_cast<double>(trc4xx) + trc4zz) + trc42);
      o[6] = 0.125 * (35.0 * (rx * dgy * dgy * dgy + ry * dgx * dgy * dgy + ry * dgy * dgx * dgy + ry * dgy * dgy * dgx) - 15.0 * trc4xy);
      o[7] = 0.125 * (35.0 * (rx * dgy * dgy * dgz + ry * dgx * dgy * dgz + ry * dgx * dgy * dgz + rz * dgx * dgy * dgy) - 5.0 * trc4xz);
      o[8] = 0.125 * (35.0 * (rx * dgy * dgz * dgz + ry * dgx * dgz * dgz + rz * dgx * dgy * dgz + rz * dgx * dgy * dgz) - 5.0 * trc4xy);
      o[9] = 0.125 * (35.0 * (rx * dgz * dgz * dgz + rz * dgx * dgz * dgz + rz * dgz * dgx * dgz + rz * dgz * dgz * dgx) - 15.0 * trc4xz);
      o[10] = 0.125 * (35.0 * (ry * dgy * dgy * dgy + ry * dgy * dgy * dgy + ry * dgy * dgy * dgy + ry * dgy * dgy * dgy) - 30.0 * trc4yy + 3.0 * trc42);
      o[11] = 0.125 * (35.0 * (ry * dgy * dgy * dgz + ry * dgy * dgz * dgy + ry * dgz * dgy * dgy + rz * dgy * dgy * dgy) - 15.0 * trc4yz);
      o[12] = 0.125 * (35.0 * (ry * dgy * dgz * dgz + ry * dgy * dgz * dgz + rz * dgz * dgy * dgy + rz * dgz * dgy * dgy) - 5.0 * (static_cast<double>(trc4yy) + trc4zz) + trc42);
      o[13] = 0.125 * (35.0 * (ry * dgz * dgz * dgz + rz * dgy * dgz * dgz + rz * dgz * dgy * dgz + rz * dgz * dgz * dgy) - 15.0 * trc4yz);
      o[14] = 0.125 * (35.0 * (rz * dgz * dgz * dgz + rz * dgz * dgz * dgz + rz * dgz * dgz * dgz + rz * dgz * dgz * dgz) - 30.0 * trc4zz + 3.0 * trc42);
    }
  }
}

struct ShellMpl {
  // [atom][shell][component]
  std::vector<std::array<double, kMaxShell>> chg;
  std::vector<std::array<std::array<double, 3>, kMaxShell>> dip;
  std::vector<std::array<std::array<double, 6>, kMaxShell>> quad;
  std::vector<std::array<std::array<double, 10>, kMaxShell>> oct;
  std::vector<std::array<std::array<double, 15>, kMaxShell>> hex;
  void reset(int n) {
    chg.assign(static_cast<size_t>(n), {});
    dip.assign(static_cast<size_t>(n), {});
    quad.assign(static_cast<size_t>(n), {});
    oct.assign(static_cast<size_t>(n), {});
    hex.assign(static_cast<size_t>(n), {});
  }
};

// makempole (frj.f90:5636)
void makempole(ShellMpl& s, int sh, int j, double dx, double dy, double dz, double wtmp, bool lmult, const Flags& f) {
  const auto J = static_cast<size_t>(j);
  const auto S = static_cast<size_t>(sh);
  if (lmult || f.cdip) {
    auto& d = s.dip[J][S];
    d[0] += wtmp * dx;
    d[1] += wtmp * dy;
    d[2] += wtmp * dz;
  }
  if (lmult || f.cquad || f.dquad) {
    auto& q = s.quad[J][S];
    q[0] += wtmp * dx * dx;
    q[1] += wtmp * dx * dy;
    q[2] += wtmp * dx * dz;
    q[3] += wtmp * dy * dy;
    q[4] += wtmp * dy * dz;
    q[5] += wtmp * dz * dz;
  }
  if (lmult || f.coct || f.doct || f.qoct) {
    auto& o = s.oct[J][S];
    o[0] += wtmp * dx * dx * dx;
    o[1] += wtmp * dx * dx * dy;
    o[2] += wtmp * dx * dx * dz;
    o[3] += wtmp * dx * dy * dy;
    o[4] += wtmp * dx * dy * dz;
    o[5] += wtmp * dx * dz * dz;
    o[6] += wtmp * dy * dy * dy;
    o[7] += wtmp * dy * dy * dz;
    o[8] += wtmp * dy * dz * dz;
    o[9] += wtmp * dz * dz * dz;
  }
  if (lmult || f.chex || f.dhex || f.qhex || f.ohex) {
    auto& h = s.hex[J][S];
    h[0] += wtmp * dx * dx * dx * dx;
    h[1] += wtmp * dx * dx * dx * dy;
    h[2] += wtmp * dx * dx * dx * dz;
    h[3] += wtmp * dx * dx * dy * dy;
    h[4] += wtmp * dx * dx * dy * dz;
    h[5] += wtmp * dx * dx * dz * dz;
    h[6] += wtmp * dx * dy * dy * dy;
    h[7] += wtmp * dx * dy * dy * dz;
    h[8] += wtmp * dx * dy * dz * dz;
    h[9] += wtmp * dx * dz * dz * dz;
    h[10] += wtmp * dy * dy * dy * dy;
    h[11] += wtmp * dy * dy * dy * dz;
    h[12] += wtmp * dy * dy * dz * dz;
    h[13] += wtmp * dy * dz * dz * dz;
    h[14] += wtmp * dz * dz * dz * dz;
  }
}

// condensempl (frj.f90:4964); default-REAL locals emulated with float.
MbisMultipoles condensempl(const Wavefunction& w, const std::vector<int>& mshell, const ShellMpl& s) {
  const int n = w.natoms();
  const int inorm = 2;
  MbisMultipoles m;
  m.achg = Eigen::MatrixXd::Zero(2, n);
  m.adip = Eigen::MatrixXd::Zero(3, n);
  m.aquad = Eigen::MatrixXd::Zero(6, n);
  m.aoct = Eigen::MatrixXd::Zero(10, n);
  m.ahex = Eigen::MatrixXd::Zero(15, n);
  for (int i = 0; i < n; ++i) {
    float electmp = 0.0f;
    for (int sh = 0; sh < mshell[static_cast<size_t>(i)]; ++sh) {
      const auto I_ = static_cast<size_t>(i), S = static_cast<size_t>(sh);
      electmp = static_cast<float>(electmp + s.chg[I_][S]);
      for (int k = 0; k < 3; ++k) m.adip(k, i) = m.adip(k, i) - s.dip[I_][S][static_cast<size_t>(k)];
      for (int k = 0; k < 6; ++k) m.aquad(k, i) = m.aquad(k, i) - s.quad[I_][S][static_cast<size_t>(k)];
      for (int k = 0; k < 10; ++k) m.aoct(k, i) = m.aoct(k, i) - s.oct[I_][S][static_cast<size_t>(k)];
      for (int k = 0; k < 15; ++k) m.ahex(k, i) = m.ahex(k, i) - s.hex[I_][S][static_cast<size_t>(k)];
    }
    m.achg(0, i) = w.atoms[static_cast<size_t>(i)].nuclear_charge - electmp;
  }
  double s1 = 0.0;
  for (int i = 0; i < n; ++i) s1 += m.achg(0, i);
  const float tsum1 = static_cast<float>(s1);
  const int nsum = static_cast<int>(std::lround(tsum1));
  float tchg = static_cast<float>(static_cast<double>(nsum));
  float tsum = tsum1 - tchg;
  tsum = static_cast<float>(tsum / static_cast<double>(n));
  for (int i = 0; i < n; ++i) m.achg(1, i) = m.achg(0, i) - tsum;
  double s2 = 0.0;
  for (int i = 0; i < n; ++i) s2 += m.achg(1, i);
  const float tsum2 = static_cast<float>(s2);
  m.tsum1 = tsum1;
  m.tsum2 = tsum2;

  m.aquadt = 3.0 * m.aquad;
  for (int i = 0; i < n; ++i) {
    const float trace = static_cast<float>(m.aquad(0, i) + m.aquad(3, i) + m.aquad(5, i));
    m.aquadt(0, i) -= trace;
    m.aquadt(3, i) -= trace;
    m.aquadt(5, i) -= trace;
  }
  m.aquadt /= 2.0;
  m.aoctt = 5.0 * m.aoct;
  for (int i = 0; i < n; ++i) {
    const auto& o = m.aoct;
    const float tx = static_cast<float>(o(0, i) + o(3, i) + o(5, i));
    const float ty = static_cast<float>(o(1, i) + o(6, i) + o(8, i));
    const float tz = static_cast<float>(o(2, i) + o(7, i) + o(9, i));
    auto t = m.aoctt.col(i);
    t(0) = t(0) - 3.0 * tx;
    t(1) = t(1) - ty;
    t(2) = t(2) - tz;
    t(3) = t(3) - tx;
    t(5) = t(5) - tx;
    t(6) = t(6) - 3.0 * ty;
    t(7) = t(7) - tz;
    t(8) = t(8) - ty;
    t(9) = t(9) - 3.0 * tz;
  }
  m.aoctt /= 2.0;
  auto hext = [](const Eigen::MatrixXd& hx, Eigen::MatrixXd& t) {
    t = 35.0 * hx;
    for (int j = 0; j < hx.cols(); ++j) {
      auto h = hx.col(j);
      // REAL(4) variables: rounded on assignment, arithmetic evaluated in double (see tchg note below)
      auto R = [](double v) { return static_cast<double>(static_cast<float>(v)); };
      double trace = R(h(0) + h(10) + h(14));
      trace = R(trace + 2.0 * (h(3) + h(5) + h(12)));
      const double xx = R(h(0) + h(3) + h(5)), xy = R(h(1) + h(6) + h(8)), xz = R(h(2) + h(7) + h(9)),
                   yy = R(h(3) + h(10) + h(12)), yz = R(h(4) + h(11) + h(13)), zz = R(h(5) + h(12) + h(14));
      auto c = t.col(j);
      c(0) = c(0) - 30.0 * xx + 3.0 * trace;
      c(1) = c(1) - 15.0 * xy;
      c(2) = c(2) - 15.0 * xz;
      c(3) = c(3) - 5.0 * (xx + yy) + trace;
      c(4) = c(4) - 5.0 * yz;
      c(5) = c(5) - 5.0 * (xx + zz) + trace;
      c(6) = c(6) - 15.0 * xy;
      c(7) = c(7) - 5.0 * xz;
      c(8) = c(8) - 5.0 * xy;
      c(9) = c(9) - 15.0 * xz;
      c(10) = c(10) - 30.0 * yy + 3.0 * trace;
      c(11) = c(11) - 15.0 * yz;
      c(12) = c(12) - 5.0 * (yy + zz) + trace;
      c(13) = c(13) - 15.0 * yz;
      c(14) = c(14) - 30.0 * zz + 3.0 * trace;
    }
    t /= 8.0;
  };
  hext(m.ahex, m.ahext);

  m.mdip = Eigen::MatrixXd::Zero(3, 3);
  m.mquad = Eigen::MatrixXd::Zero(6, 4);
  m.moct = Eigen::MatrixXd::Zero(10, 5);
  m.mhex = Eigen::MatrixXd::Zero(15, 6);
  m.mchg = 0.0;
  for (int i = 0; i < n; ++i) {
    const float rax = static_cast<float>(w.atoms[static_cast<size_t>(i)].xyz_bohr[0]);
    const float ray = static_cast<float>(w.atoms[static_cast<size_t>(i)].xyz_bohr[1]);
    const float raz = static_cast<float>(w.atoms[static_cast<size_t>(i)].xyz_bohr[2]);
    const float raxx = rax * rax, raxy = rax * ray, raxz = rax * raz, rayy = ray * ray, rayz = ray * raz,
                razz = raz * raz;
    const float raxxx = raxx * rax, raxxy = raxx * ray, raxxz = raxx * raz, raxyy = raxy * ray, raxyz = raxy * raz,
                raxzz = raxz * raz, rayyy = rayy * ray, rayyz = rayy * raz, rayzz = rayz * raz, razzz = razz * raz;
    const float raxxxx = raxxx * rax, raxxxy = raxxx * ray, raxxxz = raxxx * raz, raxxyy = raxxy * ray,
                raxxyz = raxxy * raz, raxxzz = raxxz * raz, raxyyy = raxyy * ray, raxyyz = raxyy * raz,
                raxyzz = raxyz * raz, raxzzz = raxzz * raz, rayyyy = rayyy * ray, rayyyz = rayyy * raz,
                rayyzz = rayyz * raz, rayzzz = rayzz * raz, razzzz = razzz * raz;
    // tchg is default REAL; ifort evaluates tchg*raxx (both REAL) in double before adding to the REAL*8 sums
    // (verified against benzene cMBIS output: float products are off by ~3e-7, double products match).
    const double tchg_ = static_cast<float>(m.achg(inorm - 1, i));
    m.mchg = m.mchg + m.achg(inorm - 1, i);
    const double d1 = m.adip(0, i), d2 = m.adip(1, i), d3 = m.adip(2, i);
    auto& md = m.mdip;
    // ...but the rank-0 dipole products tchg*rax are rounded to REAL (verified 2026-12-04 on H2O cMBIS and EMBIS: the
    // single-precision product reproduces mdip(3,1) to the last digit, the double product is off by 3e-8).
    const float tf = static_cast<float>(tchg_);
    md(0, 0) += static_cast<double>(tf * rax);
    md(1, 0) += static_cast<double>(tf * ray);
    md(2, 0) += static_cast<double>(tf * raz);
    md(0, 1) += d1;
    md(1, 1) += d2;
    md(2, 1) += d3;
    auto& mq = m.mquad;
    mq(0, 0) += tchg_ * raxx;
    mq(1, 0) += tchg_ * raxy;
    mq(2, 0) += tchg_ * raxz;
    mq(3, 0) += tchg_ * rayy;
    mq(4, 0) += tchg_ * rayz;
    mq(5, 0) += tchg_ * razz;
    mq(0, 1) = mq(0, 1) + d1 * rax + d1 * rax;
    mq(1, 1) = mq(1, 1) + d1 * ray + d2 * rax;
    mq(2, 1) = mq(2, 1) + d1 * raz + d3 * rax;
    mq(3, 1) = mq(3, 1) + d2 * ray + d2 * ray;
    mq(4, 1) = mq(4, 1) + d2 * raz + d3 * ray;
    mq(5, 1) = mq(5, 1) + d3 * raz + d3 * raz;
    for (int k = 0; k < 6; ++k) mq(k, 2) += m.aquad(k, i);
    const auto q = [&](int k) { return m.aquad(k - 1, i); };
    auto& mo = m.moct;
    mo(0, 0) += tchg_ * raxxx;
    mo(1, 0) += tchg_ * raxxy;
    mo(2, 0) += tchg_ * raxxz;
    mo(3, 0) += tchg_ * raxyy;
    mo(4, 0) += tchg_ * raxyz;
    mo(5, 0) += tchg_ * raxzz;
    mo(6, 0) += tchg_ * rayyy;
    mo(7, 0) += tchg_ * rayyz;
    mo(8, 0) += tchg_ * rayzz;
    mo(9, 0) += tchg_ * razzz;
    mo(0, 1) = mo(0, 1) + d1 * raxx + d1 * raxx + d1 * raxx;
    mo(1, 1) = mo(1, 1) + d1 * raxy + d1 * raxy + d2 * raxx;
    mo(2, 1) = mo(2, 1) + d1 * raxz + d1 * raxz + d3 * raxx;
    mo(3, 1) = mo(3, 1) + d1 * rayy + d2 * raxy + d2 * raxy;
    mo(4, 1) = mo(4, 1) + d1 * rayz + d2 * raxz + d3 * raxy;
    mo(5, 1) = mo(5, 1) + d1 * razz + d3 * raxz + d3 * raxz;
    mo(6, 1) = mo(6, 1) + d2 * rayy + d2 * rayy + d2 * rayy;
    mo(7, 1) = mo(7, 1) + d2 * rayz + d2 * rayz + d3 * rayy;
    mo(8, 1) = mo(8, 1) + d2 * razz + d3 * rayz + d3 * rayz;
    mo(9, 1) = mo(9, 1) + d3 * razz + d3 * razz + d3 * razz;
    mo(0, 2) = mo(0, 2) + q(1) * rax + q(1) * rax + q(1) * rax;
    mo(1, 2) = mo(1, 2) + q(1) * ray + q(2) * rax + q(2) * rax;
    mo(2, 2) = mo(2, 2) + q(1) * raz + q(3) * rax + q(3) * rax;
    mo(3, 2) = mo(3, 2) + q(2) * ray + q(2) * ray + q(4) * rax;
    mo(4, 2) = mo(4, 2) + q(2) * raz + q(3) * ray + q(5) * rax;
    mo(5, 2) = mo(5, 2) + q(3) * raz + q(3) * raz + q(6) * rax;
    mo(6, 2) = mo(6, 2) + q(4) * ray + q(4) * ray + q(4) * ray;
    mo(7, 2) = mo(7, 2) + q(4) * raz + q(5) * ray + q(5) * ray;
    mo(8, 2) = mo(8, 2) + q(5) * raz + q(5) * raz + q(6) * ray;
    mo(9, 2) = mo(9, 2) + q(6) * raz + q(6) * raz + q(6) * raz;
    for (int k = 0; k < 10; ++k) mo(k, 3) += m.aoct(k, i);
    const auto o = [&](int k) { return m.aoct(k - 1, i); };
    auto& mh = m.mhex;
    const float r4[15] = {raxxxx, raxxxy, raxxxz, raxxyy, raxxyz, raxxzz, raxyyy, raxyyz,
                          raxyzz, raxzzz, rayyyy, rayyyz, rayyzz, rayzzz, razzzz};
    for (int k = 0; k < 15; ++k) mh(k, 0) += tchg_ * static_cast<double>(r4[k]);
    mh(0, 1) = mh(0, 1) + d1 * raxxx + d1 * raxxx + d1 * raxxx + d1 * raxxx;
    mh(1, 1) = mh(1, 1) + d1 * raxxy + d1 * raxxy + d1 * raxxy + d2 * raxxx;
    mh(2, 1) = mh(2, 1) + d1 * raxxz + d1 * raxxz + d1 * raxxz + d3 * raxxx;
    mh(3, 1) = mh(3, 1) + d1 * raxyy + d1 * raxyy + d2 * raxxy + d2 * raxxy;
    mh(4, 1) = mh(4, 1) + d1 * raxyz + d1 * raxyz + d2 * raxxz + d3 * raxxy;
    mh(5, 1) = mh(5, 1) + d1 * raxzz + d1 * raxzz + d3 * raxxz + d3 * raxxz;
    mh(6, 1) = mh(6, 1) + d1 * rayyy + d2 * raxyy + d2 * raxyy + d2 * raxyy;
    mh(7, 1) = mh(7, 1) + d1 * rayyz + d2 * raxyz + d2 * raxyz + d3 * raxyy;
    mh(8, 1) = mh(8, 1) + d1 * rayzz + d2 * raxzz + d3 * raxyz + d3 * raxyz;
    mh(9, 1) = mh(9, 1) + d1 * razzz + d3 * raxzz + d3 * raxzz + d3 * raxzz;
    mh(10, 1) = mh(10, 1) + d2 * rayyy + d2 * rayyy + d2 * rayyy + d2 * rayyy;
    mh(11, 1) = mh(11, 1) + d2 * rayyz + d2 * rayyz + d2 * rayyz + d3 * rayyy;
    mh(12, 1) = mh(12, 1) + d2 * rayzz + d2 * rayzz + d3 * rayyz + d3 * rayyz;
    mh(13, 1) = mh(13, 1) + d2 * razzz + d3 * rayzz + d3 * rayzz + d3 * rayzz;
    mh(14, 1) = mh(14, 1) + d3 * razzz + d3 * razzz + d3 * razzz + d3 * razzz;
    mh(0, 2) = mh(0, 2) + q(1) * raxx + q(1) * raxx + q(1) * raxx + q(1) * raxx + q(1) * raxx + q(1) * raxx;
    mh(1, 2) = mh(1, 2) + q(1) * raxy + q(1) * raxy + q(1) * raxy + q(2) * raxx + q(2) * raxx + q(2) * raxx;
    mh(2, 2) = mh(2, 2) + q(1) * raxz + q(1) * raxz + q(1) * raxz + q(3) * raxx + q(3) * raxx + q(3) * raxx;
    mh(3, 2) = mh(3, 2) + q(1) * rayy + q(2) * raxy + q(2) * raxy + q(2) * raxy + q(2) * raxy + q(4) * raxx;
    mh(4, 2) = mh(4, 2) + q(1) * rayz + q(2) * raxz + q(2) * raxz + q(3) * raxy + q(3) * raxy + q(5) * raxx;
    mh(5, 2) = mh(5, 2) + q(1) * razz + q(3) * raxz + q(3) * raxz + q(3) * raxz + q(3) * raxz + q(6) * raxx;
    mh(6, 2) = mh(6, 2) + q(2) * rayy + q(2) * rayy + q(2) * rayy + q(4) * raxy + q(4) * raxy + q(4) * raxy;
    mh(7, 2) = mh(7, 2) + q(2) * rayz + q(2) * rayz + q(3) * rayy + q(4) * raxz + q(5) * raxy + q(5) * raxy;
    mh(8, 2) = mh(8, 2) + q(2) * razz + q(3) * rayz + q(3) * rayz + q(5) * raxz + q(5) * raxz + q(6) * raxy;
    mh(9, 2) = mh(9, 2) + q(3) * razz + q(3) * razz + q(3) * razz + q(6) * raxz + q(6) * raxz + q(6) * raxz;
    mh(10, 2) = mh(10, 2) + q(4) * rayy + q(4) * rayy + q(4) * rayy + q(4) * rayy + q(4) * rayy + q(4) * rayy;
    mh(11, 2) = mh(11, 2) + q(4) * rayz + q(4) * rayz + q(4) * rayz + q(5) * rayy + q(5) * rayy + q(5) * rayy;
    mh(12, 2) = mh(12, 2) + q(4) * razz + q(5) * rayz + q(5) * rayz + q(5) * rayz + q(5) * rayz + q(6) * rayy;
    mh(13, 2) = mh(13, 2) + q(5) * razz + q(5) * razz + q(5) * razz + q(6) * rayz + q(6) * rayz + q(6) * rayz;
    mh(14, 2) = mh(14, 2) + q(6) * razz + q(6) * razz + q(6) * razz + q(6) * razz + q(6) * razz + q(6) * razz;
    mh(0, 3) = mh(0, 3) + o(1) * rax + o(1) * rax + o(1) * rax + o(1) * rax;
    mh(1, 3) = mh(1, 3) + o(1) * ray + o(2) * rax + o(2) * rax + o(2) * rax;
    mh(2, 3) = mh(2, 3) + o(1) * raz + o(3) * rax + o(3) * rax + o(3) * rax;
    mh(3, 3) = mh(3, 3) + o(2) * ray + o(2) * ray + o(4) * rax + o(4) * rax;
    mh(4, 3) = mh(4, 3) + o(2) * raz + o(3) * ray + o(5) * rax + o(5) * rax;
    mh(5, 3) = mh(5, 3) + o(3) * raz + o(3) * raz + o(6) * rax + o(6) * rax;
    mh(6, 3) = mh(6, 3) + o(4) * ray + o(4) * ray + o(4) * ray + o(7) * rax;
    mh(7, 3) = mh(7, 3) + o(4) * raz + o(5) * ray + o(5) * ray + o(8) * rax;
    mh(8, 3) = mh(8, 3) + o(5) * raz + o(5) * raz + o(6) * ray + o(9) * rax;
    mh(9, 3) = mh(9, 3) + o(6) * raz + o(6) * raz + o(6) * raz + o(10) * rax;
    mh(10, 3) = mh(10, 3) + o(7) * ray + o(7) * ray + o(7) * ray + o(7) * ray;
    mh(11, 3) = mh(11, 3) + o(7) * raz + o(8) * ray + o(8) * ray + o(8) * ray;
    mh(12, 3) = mh(12, 3) + o(8) * raz + o(8) * raz + o(9) * ray + o(9) * ray;
    mh(13, 3) = mh(13, 3) + o(9) * raz + o(9) * raz + o(9) * raz + o(10) * ray;
    mh(14, 3) = mh(14, 3) + o(10) * raz + o(10) * raz + o(10) * raz + o(10) * raz;
    for (int k = 0; k < 15; ++k) mh(k, 4) += m.ahex(k, i);
  }
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 2; ++j) m.mdip(i, 2) += m.mdip(i, j);
  for (int i = 0; i < 6; ++i)
    for (int j = 0; j < 3; ++j) m.mquad(i, 3) += m.mquad(i, j);
  for (int i = 0; i < 10; ++i)
    for (int j = 0; j < 4; ++j) m.moct(i, 4) += m.moct(i, j);
  for (int i = 0; i < 15; ++i)
    for (int j = 0; j < 5; ++j) m.mhex(i, 5) += m.mhex(i, j);
  m.mquadt = 3.0 * m.mquad;
  for (int j = 0; j < 4; ++j) {
    const float trace = static_cast<float>(m.mquad(0, j) + m.mquad(3, j) + m.mquad(5, j));
    m.mquadt(0, j) -= trace;
    m.mquadt(3, j) -= trace;
    m.mquadt(5, j) -= trace;
  }
  m.mquadt /= 2.0;
  m.moctt = 5.0 * m.moct;
  for (int j = 0; j < 5; ++j) {
    const auto& o = m.moct;
    const float tx = static_cast<float>(o(0, j) + o(3, j) + o(5, j));
    const float ty = static_cast<float>(o(1, j) + o(6, j) + o(8, j));
    const float tz = static_cast<float>(o(2, j) + o(7, j) + o(9, j));
    auto t = m.moctt.col(j);
    t(0) = t(0) - 3.0 * tx;
    t(1) = t(1) - ty;
    t(2) = t(2) - tz;
    t(3) = t(3) - tx;
    t(5) = t(5) - tx;
    t(6) = t(6) - 3.0 * ty;
    t(7) = t(7) - tz;
    t(8) = t(8) - ty;
    t(9) = t(9) - 3.0 * tz;
  }
  m.moctt /= 2.0;
  hext(m.mhex, m.mhext);
  return m;
}

std::string mpl_print(const Wavefunction& w, const MbisMultipoles& m, const MolecularMultipoles& ex) {
  // condensempl(lprint=.true.)
  std::ostringstream o;
  const int n = w.natoms();
  o << "  Using    normalized charges in the reconstruction of molecular multipole moments\n";
  o << "  \n";
  o << "  Atomic charges, un-normalized, normalized, Ss being the sum\n";
  for (int i = 0; i < n; ++i) o << A2(w.atoms[static_cast<size_t>(i)].symbol) << F(m.achg(0, i), 15, 8) << F(m.achg(1, i), 15, 8) << "\n";
  o << "Ss" << F(m.tsum1, 15, 8) << F(m.tsum2, 15, 8) << "\n";
  auto block = [&](const char* title, const Eigen::MatrixXd& x, int w_, int d) {
    o << title << "\n";
    for (int i = 0; i < n; ++i) {
      o << A2(w.atoms[static_cast<size_t>(i)].symbol);
      for (int k = 0; k < x.rows(); ++k) o << F(x(k, i), w_, d);
      o << "\n";
    }
  };
  block("  Atomic dipoles, in order x, y, z", m.adip, 15, 8);
  block("  Atomic quadrupoles, Cartesian form, in order xx, xy, xz, yy, yz, zz", m.aquad, 15, 8);
  block("  Atomic quadrupoles, Traceless form", m.aquadt, 15, 8);
  block(" Atomic octupoles, Cartesian form, in order: xxx, xxy, xxz, xyy, xyz, xzz, yyy, yyz, yzz, zzz", m.aoct, 10, 4);
  block("  Atomic octupoles, Traceless form", m.aoctt, 10, 4);
  block(" Atomic hexadecapoles, Cartesian form, in order: xxxx, xxxy, xxxz, xxyy, xxyz, xxzz, xyyy, xyyz, xyzz, xzzz, yyyy, yyyz, yyzz, yzzz, zzzz",
        m.ahex, 10, 4);
  block("  Atomic hexadecapoles, Traceless form", m.ahext, 10, 4);
  o << "  \n";
  o << "  Atomic to molecular condensed quantities:\n";
  o << "  Molecular monopole " << F(m.mchg, 15, 8) << "\n";
  auto rows = [&](const char* title, const Eigen::MatrixXd& x, const double* exact, int w_, int d) {
    o << title << "\n";
    for (int i = 0; i < x.cols(); ++i) {
      o << I(i, 5);
      for (int k = 0; k < x.rows(); ++k) o << F(x(k, i), w_, d);
      o << "\n";
    }
    o << I(9, 5);
    for (int k = 0; k < x.rows(); ++k) o << F(exact[k], w_, d);
    o << "\n";
  };
  rows("  Dipole contributions: Atomic rank 0, 1, sum, exact", m.mdip, ex.dip.data(), 15, 8);
  rows("  Cartesian Quadrupole contributions: Atomic rank 0, 1, 2, sum, exact", m.mquad, ex.quad.data(), 15, 8);
  rows("  Traceless Quadrupole contributions: Atomic rank 0, 1, 2, sum, exact", m.mquadt, ex.quadt.data(), 15, 8);
  rows("  Cartesian Octupole contributions: Atomic rank 0, 1, 2, 3, sum, exact", m.moct, ex.oct.data(), 10, 3);
  rows("  Traceless Octupole contributions: Atomic rank 0, 1, 2, 3, sum, exact", m.moctt, ex.octt.data(), 10, 3);
  rows(" Cartesian Hexdecapole contributions: Atomic rank 0, 1, 2, 3, 4, sum, exact", m.mhex, ex.hex.data(), 10, 2);
  rows(" Traceless Hexdecapole contributions: Atomic rank 0, 1, 2, 3, 4, sum, exact", m.mhext, ex.hext.data(), 10, 2);
  return o.str();
}

struct Model {
  bool aniso = false;  // EMBIS: anisotropic shells with 3x3 alpha (row-major)
  std::vector<int> mshell;
  std::vector<std::array<double, kMaxShell>> pop, sig;
  std::vector<std::array<std::array<double, 9>, kMaxShell>> alpha;
};

// rho_0 of one shell at displacement d (Eq. 7 of the MBIS paper / its EMBIS form). For EMBIS also returns g.
inline double shell_density(const Model& m, int j, int sh, double dx, double dy, double dz, double dis, double* gout) {
  const double pop = m.pop[static_cast<size_t>(j)][static_cast<size_t>(sh)];
  if (!m.aniso) {
    const double sv = m.sig[static_cast<size_t>(j)][static_cast<size_t>(sh)];
    return pop / (sv * sv * sv) / 8 / kPi * std::exp(-dis / sv);
  }
  const auto& a = m.alpha[static_cast<size_t>(j)][static_cast<size_t>(sh)];
  const double a11 = a[0], a22 = a[4], a33 = a[8], a13 = a[2], a12 = a[1], a23 = a[5];
  const double det = a11 * a22 * a33 - a11 * a23 * a23 - a22 * a13 * a13 - a33 * a12 * a12 + 2 * a12 * a13 * a23;
  const double g = a11 * dx * dx + a22 * dy * dy + a33 * dz * dz + 2 * a12 * dx * dy + 2 * a13 * dx * dz + 2 * a23 * dy * dz;
  if (gout) *gout = g;
  return pop * std::sqrt(det) / 8 / kPi * std::exp(-std::sqrt(g));
}
inline double shell_g(const Model& m, int j, int sh, double dx, double dy, double dz) {
  const auto& a = m.alpha[static_cast<size_t>(j)][static_cast<size_t>(sh)];
  return a[0] * dx * dx + a[4] * dy * dy + a[8] * dz * dz + 2 * a[1] * dx * dy + 2 * a[2] * dx * dz + 2 * a[5] * dy * dz;
}
// EMBIS width accumulation: shsignew(..) += tmpden*rho0sh/rho0*(d_i d_j)/sqrt(g), symmetric copies afterwards.
inline void add_aniso_sigma(std::array<double, 9>& s, double f, double dx, double dy, double dz, double g) {
  const double sg = std::sqrt(g);
  s[0] = s[0] + f * (dx * dx) / sg;
  s[4] = s[4] + f * (dy * dy) / sg;
  s[8] = s[8] + f * (dz * dz) / sg;
  s[1] = s[1] + f * (dx * dy) / sg;
  s[2] = s[2] + f * (dx * dz) / sg;
  s[5] = s[5] + f * (dy * dz) / sg;
  s[3] = s[1];
  s[6] = s[2];
  s[7] = s[5];
}
// EMBIS update of alpha from the accumulated second moments (frj.f90:2659-2696; det threshold 1e-14, or 1e-10 in
// the constrained loop). Note the original sets (3,2) from the already scaled (2,3).
inline void aniso_update(const std::array<double, 9>& S, double pop, double thr, std::array<double, 9>& A) {
  const double s11 = S[0], s22 = S[4], s33 = S[8], s13 = S[2], s12 = S[1], s23 = S[5], s21 = S[3];
  const double det = s11 * s22 * s33 - s11 * s23 * s23 - s22 * s13 * s13 - s33 * s12 * s12 + 2 * s12 * s13 * s23;
  if (std::abs(det) < thr) return;
  A[0] = 1.0 / det * (s22 * s33 - s23 * s23);
  A[4] = 1.0 / det * (s11 * s33 - s13 * s13);
  A[8] = 1.0 / det * (s11 * s22 - s21 * s21);
  A[1] = 1.0 / det * (s13 * s23 - s21 * s33);
  A[2] = 1.0 / det * (s12 * s23 - s13 * s22);
  A[5] = 1.0 / det * (s13 * s12 - s11 * s23);
  A[6] = A[2];
  A[7] = A[5];
  A[3] = A[1];
  if (pop > 0) {
    A[0] = A[0] * pop;
    A[4] = A[4] * pop;
    A[8] = A[8] * pop;
    A[1] = A[1] * pop;
    A[2] = A[2] * pop;
    A[5] = A[5] * pop;
    A[3] = A[3] * pop;
    A[6] = A[6] * pop;
    A[7] = A[5] * pop;
  }
}

}  // namespace

CmbisResult mbis_frj_driver(const Wavefunction& w, const CmbisOptions& opts, bool aniso) {
  const int n = w.natoms();
  for (const auto& a : w.atoms)
    if (a.Z > 86) throw std::invalid_argument("Error: MBIS for atoms beyond Rn is not supported");
  static const std::vector<double> rhocutsqr = [] {
    std::vector<double> v;
    for (const auto& row : data_table("element_atmrhocut")) v.push_back(row.at(1) * row.at(1));
    return v;
  }();
  // MBIS_wrapper (population.f90:4778), iroute>=0, iautointgrid=1
  int radpot = 30, sphpot = 302;
  switch (opts.grid_quality) {
    case -3: radpot = 5; sphpot = 6; break;
    case -2: radpot = 25; sphpot = 170; break;
    case -1: radpot = 20; sphpot = 110; break;
    case 1: radpot = 60; sphpot = 434; break;
    case 2: radpot = 90; sphpot = 974; break;
    case 3: radpot = 25; sphpot = 170; break;
    default: break;
  }
  int zmax = 0;
  for (const auto& a : w.atoms) zmax = std::max(zmax, a.Z);
  std::ostringstream rep;
  if (zmax > 54) {
    radpot += 30;
    rep << " Note: Radial grid is automatically augmented by 30 because there are atom(s) beyond the fifth row of the periodic table\n";
  } else if (zmax > 36) {
    radpot += 20;
    rep << " Note: Radial grid is automatically augmented by 20 because there are atom(s) beyond the fourth row of the periodic table\n";
  } else if (zmax > 18) {
    radpot += 10;
    rep << " Note: Radial grid is automatically augmented by 10 because there are atom(s) beyond the third row of the periodic table\n";
  }

  bool ignorefar = opts.ignore_far;
  const double crit = opts.crit, eps = 1e-14, dencut = 1e-10;
  const int maxcyc = opts.max_cycles > 0 ? opts.max_cycles : (aniso ? 200 : 100);
  const bool shellconv = opts.shell_convergence > 0;

  // Periodic systems (MBIS_frj imode=1, frj.f90:446): electron density on the uniform grid along the cell
  // (setgrid_for_PBC(0.2,1), EDF disabled, quick path); images around cell 0 in the iterations
  const bool pbc = w.cell.dims > 0;
  if (pbc && aniso) throw std::invalid_argument("EMBIS of periodic systems is not available (the original's uniform-grid branch is broken, see the P6R ledger)");
  if (pbc && (opts.double_integration || opts.constraint != 0 || !opts.plot_input.empty()))
    throw std::invalid_argument("cMBIS of periodic systems: double integration, multipole constraints and density plots need the atomic-centre grids, "
                                "which the original does not build for periodic systems (see the P6R ledger)");
  MolecularGrid g;
  std::vector<double> tmpdens;
  std::vector<Vec3> epts;    // periodic: kept grid points (rho >= 1e-10)
  std::vector<double> eden;  // periodic: cubmat*dvol at those points
  if (!pbc) {
    g = becke_grid(w, radpot, sphpot, 10.0, opts.nthreads);
    rep << " Radial grids:" << I(radpot, 4) << "  Angular grids:" << I(sphpot, 5) << "  Total:" << I(radpot * sphpot, 7)
        << "  After pruning:" << I(radpot * sphpot - g.iradcut * sphpot, 7) << "\n";
    const Eigen::VectorXd rho = evaluate(w, Func::Rho, g.pts, {}, EvalOptions{.nthreads = opts.nthreads});
    tmpdens.resize(g.pts.size());
    for (size_t k = 0; k < g.pts.size(); ++k) tmpdens[k] = rho(static_cast<Eigen::Index>(k)) * g.w_grid[k] * g.w_becke[k];
  } else {
    Wavefunction we = w;
    we.edf.clear();
    const GridSpec gs = grid_pbc(we, 4, opts.pbc_spacing);
    rep << " Calculating electron density grid data...\n";
    const Eigen::VectorXd rho = evaluate_grid(we, Func::Rho, gs, {}, EvalOptions{.nthreads = opts.nthreads});
    w.pbc_neigh = true;
    const double dvol = detail::evengrid_dvol(gs);
    for (int k = 0; k < gs.nz; ++k)
      for (int j = 0; j < gs.ny; ++j)
        for (int i = 0; i < gs.nx; ++i) {
          const double v = rho(i + static_cast<Eigen::Index>(gs.nx) * (j + static_cast<Eigen::Index>(gs.ny) * k));
          if (v < 1e-10) continue;
          epts.push_back(gs.point(i, j, k));
          eden.push_back(v * dvol);
        }
  }
  const size_t np = g.pts.size();
  // point ranges per atom
  std::vector<size_t> pbeg(static_cast<size_t>(n) + 1, 0);
  for (size_t k = 0; k < np; ++k) pbeg[static_cast<size_t>(g.atom[k]) + 1] = k + 1;
  for (int i = 1; i <= n; ++i) pbeg[static_cast<size_t>(i)] = std::max(pbeg[static_cast<size_t>(i)], pbeg[static_cast<size_t>(i) - 1]);

  // Initial shells (frj.f90:478-554)
  Model md;
  md.aniso = aniso;
  md.mshell.assign(static_cast<size_t>(n), 0);
  md.pop.assign(static_cast<size_t>(n), {});
  md.sig.assign(static_cast<size_t>(n), {});
  md.alpha.assign(static_cast<size_t>(n), {});
  for (int i = 0; i < n; ++i) {
    const int z = w.atoms[static_cast<size_t>(i)].Z;
    auto& ms = md.mshell[static_cast<size_t>(i)];
    auto& s = md.sig[static_cast<size_t>(i)];
    auto& p = md.pop[static_cast<size_t>(i)];
    const double dz = static_cast<double>(z);
    if (z == 0) {
      if (!(aniso && !opts.embis_init_mpl.empty())) ignorefar = false;  // EMBIS .mpl init keeps ignorefar
      ms = 1;
      s[0] = 1.0;
      p[0] = 1e-3;
    } else if (z <= 2) {
      ms = 1;
      s[0] = 1.0 / (2 * z);
      p[0] = z;
    } else if (z <= 10) {
      ms = 2;
      s[0] = 1.0 / (2 * z);
      s[1] = 1.0 / 2;
      p[0] = 2;
      p[1] = z - 2;
    } else if (z <= 18) {
      ms = 3;
      s[0] = 1.0 / (2 * z);
      s[1] = 1.0 / (2 * std::sqrt(dz));
      s[2] = 1.0 / 2;
      p[0] = 2;
      p[1] = 8;
      p[2] = z - 10;
    } else {
      ms = z <= 36 ? 4 : (z <= 54 ? 5 : 6);
      s[0] = 1.0 / (2 * z);
      // 1D0/(2*iele**(1-dfloat(ishell-1)/(mshell-1))): integer ** real -> real*8 pow
      for (int sh = 2; sh <= ms - 1; ++sh)
        s[static_cast<size_t>(sh - 1)] = 1.0 / (2 * std::pow(dz, 1 - static_cast<double>(sh - 1) / (ms - 1)));
      s[static_cast<size_t>(ms - 1)] = 1.0 / 2;
      const double core[5] = {2, 8, 8, 18, 18};
      for (int sh = 0; sh < ms - 1; ++sh) p[static_cast<size_t>(sh)] = core[sh];
      p[static_cast<size_t>(ms - 1)] = z - (ms == 4 ? 18 : (ms == 5 ? 36 : 54));
    }
  }
  if (aniso && opts.embis_init_mpl.empty()) {
    // EMBIS default initial parameters (frj.f90:2186-2353): alpha = diag(1/sigma^2) of the MBIS guess. For Z > 54 the
    // original assigns (2,2) twice and never (3,3) for shells 2..5, so those (3,3) stay 0; reproduced.
    for (int i = 0; i < n; ++i) {
      const int z = w.atoms[static_cast<size_t>(i)].Z;
      auto& A = md.alpha[static_cast<size_t>(i)];
      auto diag = [&](int sh, double v, bool set33 = true) {
        A[static_cast<size_t>(sh)][0] = v;
        A[static_cast<size_t>(sh)][4] = v;
        if (set33) A[static_cast<size_t>(sh)][8] = v;
      };
      const double z2 = (2.0 * z) * (2.0 * z);
      const int ms = md.mshell[static_cast<size_t>(i)];
      if (z == 0) {
        diag(0, 1.0);
        md.pop[static_cast<size_t>(i)][0] = 1e-2;
      } else if (z <= 2) {
        diag(0, z2);
      } else if (z <= 10) {
        diag(0, z2);
        diag(1, (2.0) * (2.0));
      } else if (z <= 18) {
        diag(0, z2);
        const double t = 2.0 * std::sqrt(static_cast<double>(z));
        diag(1, t * t);
        diag(2, (2.0) * (2.0));
      } else {
        diag(0, z2);
        for (int sh = 2; sh <= ms - 1; ++sh) {
          const double t = 2.0 * std::pow(static_cast<double>(z), 1 - static_cast<double>(sh - 1) / (ms - 1));
          diag(sh - 1, t * t, z <= 54);
        }
        diag(ms - 1, (2.0) * (2.0));
      }
    }
  } else if (aniso) {
    // menu -3: read "MBIS parameters" of an .mpl file (frj.f90:2352-2385)
    std::ifstream in(opts.embis_init_mpl);
    if (!in) throw std::runtime_error("cannot open " + opts.embis_init_mpl);
    std::string line;
    bool found = false;
    while (std::getline(in, line))
      if (line.find("Atom  Number Shell   Npop           Sigma          1/Sigma") != std::string::npos) {
        found = true;
        break;
      }
    if (!found) throw std::runtime_error("reached the end");
    for (auto& p : md.pop) p.fill(0.0);
    for (auto& a : md.alpha)
      for (auto& x : a) x.fill(0.0);
    std::string navn;
    int nummer = 0, skal = 0;
    double N = 0, xs = 0, xa = 0;
    while (in >> navn >> nummer >> skal >> N >> xs >> xa) {
      md.pop[static_cast<size_t>(nummer - 1)][static_cast<size_t>(skal - 1)] = N;
      md.mshell[static_cast<size_t>(nummer - 1)] = skal;
      auto& A = md.alpha[static_cast<size_t>(nummer - 1)][static_cast<size_t>(skal - 1)];
      A.fill(0.0);
      A[0] = A[4] = A[8] = xa * xa;
    }
  }
  auto far = [&](int j, double dis2) {
    return ignorefar && dis2 > rhocutsqr[static_cast<size_t>(w.atoms[static_cast<size_t>(j)].Z)];
  };
  auto nucz = [&](int i) {
    return w.atoms[static_cast<size_t>(i)].nuclear_charge +
           (w.edf_core_electrons.empty() ? 0.0 : static_cast<double>(w.edf_core_electrons[static_cast<size_t>(i)]));
  };

  rep << (aniso ? " \n Performing EMBIS iterations to refine atomic spaces...\n" : " \n Performing MBIS iterations to refine atomic spaces...\n");
  CmbisResult res;
  Eigen::VectorXd charge = Eigen::VectorXd::Zero(n), lastcharge = Eigen::VectorXd::Zero(n);
  bool lmult = false;
  ShellMpl sm;
  Eigen::VectorXd atomvolume(n);
  Eigen::MatrixXd bondorder(n, n);
  double dsinfo = 0.0, varmax = 0.0, varsig = 0.0;
  const Flags allf{true, true, true, true, true, true, true, true, true, true};
  const Flags nof{};
  std::vector<std::array<double, kMaxShell>> rho0sh(static_cast<size_t>(n));
  std::vector<std::array<double, kMaxShell>> newpop, newsig;
  std::vector<std::array<std::array<double, 9>, kMaxShell>> newsigA, newalpha;
  for (int icyc = 1; icyc <= maxcyc; ++icyc) {
    if (opts.print_intermediate) rep << " \n";
    if (icyc == 1)
      rep << " Cycle" << I(icyc, 5) << "\n";
    else
      rep << " Cycle" << I(icyc, 5) << "   Maximum change:" << F(shellconv ? varsig : varmax, 12, 8) << "\n";
    newpop.assign(static_cast<size_t>(n), {});
    newsig.assign(static_cast<size_t>(n), {});
    newsigA.assign(static_cast<size_t>(n), {});
    newalpha.assign(static_cast<size_t>(n), {});
    sm.reset(n);
    dsinfo = 0.0;
    atomvolume.setZero();
    bondorder.setZero();
    if (pbc) {  // frj.f90:667 (evenly distributed grids): images -PBCn..PBCn around cell 0, atmrhocut always applied
      const PbcFlags pf = pbc_flags(w.cell);
      const int cx = pf.x ? w.pbc_n[0] : 0, cy = pf.y ? w.pbc_n[1] : 0, cz = pf.z ? w.pbc_n[2] : 0;
      std::vector<double> dmin(static_cast<size_t>(n));
      for (size_t q = 0; q < epts.size(); ++q) {
        const Vec3& pt = epts[q];
        for (auto& r : rho0sh) r.fill(0.0);
        double rho0 = 0.0;
        std::fill(dmin.begin(), dmin.end(), 1e10);
        for (int ic = -cx; ic <= cx; ++ic)
          for (int jc = -cy; jc <= cy; ++jc)
            for (int kc = -cz; kc <= cz; ++kc) {
              const Vec3 t = tvec_pbc(w.cell, ic, jc, kc);
              for (int j = 0; j < n; ++j) {
                const Vec3& c = w.atoms[static_cast<size_t>(j)].xyz_bohr;
                const double dx = c[0] + t[0] - pt[0], dy = c[1] + t[1] - pt[1], dz = c[2] + t[2] - pt[2];
                const double dis2 = dx * dx + dy * dy + dz * dz;
                if (dis2 < dmin[static_cast<size_t>(j)]) dmin[static_cast<size_t>(j)] = dis2;
                if (dis2 > rhocutsqr[static_cast<size_t>(w.atoms[static_cast<size_t>(j)].Z)]) continue;
                const double dis = std::sqrt(dis2);
                for (int sh = 0; sh < md.mshell[static_cast<size_t>(j)]; ++sh) {
                  const double sigval = md.sig[static_cast<size_t>(j)][static_cast<size_t>(sh)];
                  if (sigval == 0) continue;
                  const double tmp = md.pop[static_cast<size_t>(j)][static_cast<size_t>(sh)] / (sigval * sigval * sigval) / 8 / kPi * std::exp(-dis / sigval);
                  rho0sh[static_cast<size_t>(j)][static_cast<size_t>(sh)] += tmp;
                  rho0 = rho0 + tmp;
                }
              }
            }
        const double tmpden = eden[q];
        if (!(rho0 > 0 && tmpden > eps)) continue;
        for (int j = 0; j < n; ++j) {
          const double tmp2 = tmpden / rho0, tmp3 = tmp2 * std::sqrt(dmin[static_cast<size_t>(j)]);
          for (int sh = 0; sh < md.mshell[static_cast<size_t>(j)]; ++sh) {
            newpop[static_cast<size_t>(j)][static_cast<size_t>(sh)] += tmp2 * rho0sh[static_cast<size_t>(j)][static_cast<size_t>(sh)];
            newsig[static_cast<size_t>(j)][static_cast<size_t>(sh)] += tmp3 * rho0sh[static_cast<size_t>(j)][static_cast<size_t>(sh)];
          }
        }
      }
    }
    for (int ia = 0; ia < n && !pbc; ++ia)
      for (size_t k = pbeg[static_cast<size_t>(ia)]; k < pbeg[static_cast<size_t>(ia) + 1]; ++k) {
        const Vec3& pt = g.pts[k];
        for (auto& r : rho0sh) r.fill(0.0);
        double rho0 = 0.0;
        for (int j = 0; j < n; ++j) {
          const Vec3& c = w.atoms[static_cast<size_t>(j)].xyz_bohr;
          const double dx = pt[0] - c[0], dy = pt[1] - c[1], dz = pt[2] - c[2];
          const double dis2 = dx * dx + dy * dy + dz * dz;
          if (far(j, dis2)) continue;
          const double dis = std::sqrt(dis2);
          for (int sh = 0; sh < md.mshell[static_cast<size_t>(j)]; ++sh) {
            double tmp = shell_density(md, j, sh, dx, dy, dz, dis, nullptr);
            if (tmp < dencut) tmp = 0;
            rho0sh[static_cast<size_t>(j)][static_cast<size_t>(sh)] = tmp;
            rho0 = rho0 + tmp;
          }
        }
        const double tmpden = tmpdens[k];
        if (!(rho0 > 0 && tmpden > eps)) continue;
        for (int j = 0; j < n; ++j) {
          const Vec3& c = w.atoms[static_cast<size_t>(j)].xyz_bohr;
          const double dx = pt[0] - c[0], dy = pt[1] - c[1], dz = pt[2] - c[2];
          const double dis2 = dx * dx + dy * dy + dz * dz;
          if (far(j, dis2)) continue;
          const double dis = std::sqrt(dis2);
          const double dis3 = dis2 * dis;
          double dstmp = 0.0;
          for (int sh = 0; sh < md.mshell[static_cast<size_t>(j)]; ++sh) {
            const double r0 = rho0sh[static_cast<size_t>(j)][static_cast<size_t>(sh)];
            newpop[static_cast<size_t>(j)][static_cast<size_t>(sh)] += tmpden * r0 / rho0;
            if (aniso)
              add_aniso_sigma(newsigA[static_cast<size_t>(j)][static_cast<size_t>(sh)], tmpden * r0 / rho0, dx, dy, dz,
                              shell_g(md, j, sh, dx, dy, dz));
            else
              newsig[static_cast<size_t>(j)][static_cast<size_t>(sh)] += tmpden * r0 / rho0 * dis;
            dstmp = dstmp + r0;
            const double wtmp = tmpden * r0 / rho0;
            atomvolume[j] += dis3 * wtmp;
            sm.chg[static_cast<size_t>(j)][static_cast<size_t>(sh)] += wtmp;
            if (lmult) makempole(sm, sh, j, dx, dy, dz, wtmp, lmult, allf);
            for (int ka = 0; ka < n; ++ka)
              for (int ks = 0; ks < md.mshell[static_cast<size_t>(ka)]; ++ks) {
                const double wj = r0 / rho0;
                const double wk = rho0sh[static_cast<size_t>(ka)][static_cast<size_t>(ks)] / rho0;
                bondorder(j, ka) += wj * wk * tmpden;
              }
          }
          if (dstmp > 1.0e-10) {
            const double rho1 = tmpden * dstmp / rho0;
            const double rho2 = dstmp * g.w_grid[k] * g.w_becke[k];
            dsinfo = dsinfo + rho1 * std::log(rho1 / rho2);
          }
        }
      }
    for (int i = 0; i < n; ++i)
      for (int sh = 0; sh < md.mshell[static_cast<size_t>(i)]; ++sh) {
        const double pp = newpop[static_cast<size_t>(i)][static_cast<size_t>(sh)];
        if (aniso)
          aniso_update(newsigA[static_cast<size_t>(i)][static_cast<size_t>(sh)], pp, 1.0e-14,
                       newalpha[static_cast<size_t>(i)][static_cast<size_t>(sh)]);
        else if (pp > 0)
          newsig[static_cast<size_t>(i)][static_cast<size_t>(sh)] /= (3 * pp);
      }
    for (int i = 0; i < n; ++i) {
      double tmppop = 0.0;
      for (int sh = 0; sh < md.mshell[static_cast<size_t>(i)]; ++sh) tmppop += newpop[static_cast<size_t>(i)][static_cast<size_t>(sh)];
      charge[i] = (pbc ? w.atoms[static_cast<size_t>(i)].nuclear_charge : nucz(i)) - tmppop;  // EDF not on the uniform grid
      if (opts.print_intermediate)
        rep << I(i + 1, 5) << "(" << A2(w.atoms[static_cast<size_t>(i)].symbol) << ")   charge:" << F(charge[i], 12, 6) << "\n";
    }
    varmax = (charge - lastcharge).cwiseAbs().maxCoeff();
    varsig = 0.0;
    for (int i = 0; i < n; ++i)
      for (int sh = 0; sh < kMaxShell; ++sh) {
        if (aniso) {
          for (int c = 0; c < 9; ++c)
            varsig = std::max(varsig, std::abs(newalpha[static_cast<size_t>(i)][static_cast<size_t>(sh)][static_cast<size_t>(c)] -
                                               md.alpha[static_cast<size_t>(i)][static_cast<size_t>(sh)][static_cast<size_t>(c)]));
        } else {
          varsig = std::max(varsig, std::abs(newsig[static_cast<size_t>(i)][static_cast<size_t>(sh)] - md.sig[static_cast<size_t>(i)][static_cast<size_t>(sh)]));
        }
      }
    if (varmax < 10.0 * crit && !shellconv) lmult = true;
    if (varsig < 10.0 * crit && shellconv) lmult = true;
    if (varmax < 1.0e-4 && !shellconv) lmult = true;
    if (varsig < 1.0e-4 && shellconv) lmult = true;
    res.cycles = icyc;
    if (icyc == maxcyc) {
      rep << " \n Convergence failed within" << I(maxcyc, 4) << " cycles!\n";
      break;
    }
    if (varmax < crit && !shellconv) {
      rep << " \n All atomic charges have converged to criterion of" << F(crit, 10, 6) << "\n";
      res.converged = true;
      break;
    }
    if (varsig < crit && shellconv) {
      rep << (aniso ? " \n All atomic shell alphas have converged to criterion of" : " \n All atomic shell sigmas have converged to criterion of")
          << F(crit, 10, 6) << "\n";
      res.converged = true;
      break;
    }
    lastcharge = charge;
    md.pop = newpop;
    md.sig = newsig;
    md.alpha = newalpha;
  }
  rep << " Sum of all raw charges:" << F(charge.sum(), 14, 8) << "\n";
  if (pbc) {  // normalize_atmchg (imode=1)
    rep << " \n Normalize sum of atomic populations to actual number of electrons...\n";
    double tot = 0;
    for (int i = 0; i < n; ++i) tot += w.atoms[static_cast<size_t>(i)].nuclear_charge - charge[i];
    const double fac = w.n_electrons() / tot;
    for (int i = 0; i < n; ++i) {
      const double z = w.atoms[static_cast<size_t>(i)].nuclear_charge;
      charge[i] = z - fac * (z - charge[i]);
    }
  }
  rep << " \n Final atomic charges:\n";
  for (int i = 0; i < n; ++i)
    rep << " Atom" << I(i + 1, 5) << "(" << A2(w.atoms[static_cast<size_t>(i)].symbol) << "): " << F(charge[i], 14, 8) << "\n";
  rep << "  \n  Atomic volumes, defined as Int(r^3*rho), in au\n";
  for (int i = 0; i < n; ++i) rep << I(i + 1, 5) << F(atomvolume[i], 12, 6) << "\n";
  rep << "  \n  Bond order matrix, only values larger than 0.05 are printed\n";
  for (int i = 0; i < n - 1; ++i)
    for (int j = i + 1; j < n; ++j)
      if (bondorder(i, j) > 0.05) rep << I(i + 1, 5) << I(j + 1, 5) << F(bondorder(i, j), 12, 4) << "\n";
  auto shells_block = [&](const Model& m) {
    rep << " \n Population of each shell\n";
    for (int i = 0; i < n; ++i) {
      rep << I(i + 1, 5) << "(" << A2(w.atoms[static_cast<size_t>(i)].symbol) << "):";
      for (int sh = 0; sh < m.mshell[static_cast<size_t>(i)]; ++sh) rep << F(m.pop[static_cast<size_t>(i)][static_cast<size_t>(sh)], 12, 6);
      rep << "\n";
    }
    rep << " \n Width (sigma) of each shell in Bohr\n";
    for (int i = 0; i < n; ++i) {
      rep << I(i + 1, 5) << "(" << A2(w.atoms[static_cast<size_t>(i)].symbol) << "):";
      for (int sh = 0; sh < m.mshell[static_cast<size_t>(i)]; ++sh) rep << F(m.sig[static_cast<size_t>(i)][static_cast<size_t>(sh)], 12, 6);
      rep << "\n";
    }
    rep << " Alpha of each shell in Bohr-1\n";
    for (int i = 0; i < n; ++i) {
      rep << I(i + 1, 5) << "(" << A2(w.atoms[static_cast<size_t>(i)].symbol) << "):";
      for (int sh = 0; sh < m.mshell[static_cast<size_t>(i)]; ++sh) rep << F(1.0 / m.sig[static_cast<size_t>(i)][static_cast<size_t>(sh)], 12, 6);
      rep << "\n";
    }
  };
  if (opts.print_shells && !aniso) shells_block(md);
  if (opts.print_shells && aniso) {
    // EMBIS prints shsig(ish,iatm,1,1), an array it never assigns; only the populations are meaningful.
    rep << " \n Population of each shell\n";
    for (int i = 0; i < n; ++i) {
      rep << I(i + 1, 5) << "(" << A2(w.atoms[static_cast<size_t>(i)].symbol) << "):";
      for (int sh = 0; sh < md.mshell[static_cast<size_t>(i)]; ++sh) rep << F(md.pop[static_cast<size_t>(i)][static_cast<size_t>(sh)], 12, 6);
      rep << "\n";
    }
  }

  res.charge = charge;
  res.atomic_volume = atomvolume;
  res.bond_order = bondorder;
  res.dsinfo = dsinfo;
  auto to_vec = [&](const std::vector<std::array<double, kMaxShell>>& v) {
    std::vector<std::vector<double>> o(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i)
      o[static_cast<size_t>(i)].assign(v[static_cast<size_t>(i)].begin(), v[static_cast<size_t>(i)].begin() + md.mshell[static_cast<size_t>(i)]);
    return o;
  };
  res.shell_pop = to_vec(md.pop);
  if (aniso) {
    res.shell_alpha.resize(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i)
      res.shell_alpha[static_cast<size_t>(i)].assign(md.alpha[static_cast<size_t>(i)].begin(),
                                                     md.alpha[static_cast<size_t>(i)].begin() + md.mshell[static_cast<size_t>(i)]);
  } else {
    res.shell_sigma = to_vec(md.sig);
  }

  const MolecularMultipoles ex = molecular_multipoles_frj(w);
  res.exact = ex;
  rep << " \n MBIS dS-Info = " << F(dsinfo, 15, 8) << "\n";
  rep << "  \n  MBIS multipole moments up to rank 4\n  \n";
  MbisMultipoles mp = condensempl(w, md.mshell, sm);
  res.mpl = mp;
  rep << mpl_print(w, mp, ex);
  res.mpl_file = aniso ? mpl_file_text(w, md.mshell, md.pop, nullptr, &md.alpha, nullptr, nullptr, mp, ex, dsinfo)
                       : mpl_file_text(w, md.mshell, md.pop, &md.sig, nullptr, nullptr, nullptr, mp, ex, dsinfo);

  // ---------------------------------------------------------------- dblint (optional)
  if (opts.double_integration && aniso) throw std::invalid_argument("EMBIS offers no double numerical integration");
  if (!opts.plot_input.empty() && aniso) throw std::invalid_argument("EMBIS offers no density plot");
  if (opts.double_integration) {
    res.has_dblint = true;
    rep << " \n Population and Alpha of each shell\n";
    for (int i = 0; i < n; ++i) {
      rep << I(i + 1, 5) << "(" << A2(w.atoms[static_cast<size_t>(i)].symbol) << "):";
      for (int sh = 0; sh < md.mshell[static_cast<size_t>(i)]; ++sh) rep << F(md.pop[static_cast<size_t>(i)][static_cast<size_t>(sh)], 12, 6);
      for (int sh = 0; sh < md.mshell[static_cast<size_t>(i)]; ++sh) rep << F(1.0 / md.sig[static_cast<size_t>(i)][static_cast<size_t>(sh)], 12, 6);
      rep << "\n";
    }
    // dblint (frj.f90:5690) has its own ignorefar=1 and regenerates the same grid
    rep << " Radial grids:" << I(radpot, 4) << "  Angular grids:" << I(sphpot, 5) << "  Total:" << I(radpot * sphpot, 7)
        << "  After pruning:" << I(radpot * sphpot - g.iradcut * sphpot, 7) << "\n";
    rep << " Calculating atomic contribution to electron density of present system on grid points...\n";
    // per point: rho0sh with ignorefar=1 (all points), rhok0sh without cutoff
    std::vector<std::vector<std::array<double, kMaxShell>>> sh_all(np, std::vector<std::array<double, kMaxShell>>(static_cast<size_t>(n)));
    std::vector<std::vector<std::array<double, kMaxShell>>> shk_all(np, std::vector<std::array<double, kMaxShell>>(static_cast<size_t>(n)));
    std::vector<double> r0_all(np, 0.0), rk0_all(np, 0.0);
    for (size_t k = 0; k < np; ++k) {
      const Vec3& pt = g.pts[k];
      for (int j = 0; j < n; ++j) {
        const Vec3& c = w.atoms[static_cast<size_t>(j)].xyz_bohr;
        const double dx = pt[0] - c[0], dy = pt[1] - c[1], dz = pt[2] - c[2];
        const double dis2 = dx * dx + dy * dy + dz * dz;
        const double dis = std::sqrt(dis2);
        for (int sh = 0; sh < md.mshell[static_cast<size_t>(j)]; ++sh) {
          const double sv = md.sig[static_cast<size_t>(j)][static_cast<size_t>(sh)];
          const double tmp = md.pop[static_cast<size_t>(j)][static_cast<size_t>(sh)] / (sv * sv * sv) / 8 / kPi * std::exp(-dis / sv);
          shk_all[k][static_cast<size_t>(j)][static_cast<size_t>(sh)] = tmp;
          rk0_all[k] = rk0_all[k] + tmp;
          if (!(dis2 > rhocutsqr[static_cast<size_t>(w.atoms[static_cast<size_t>(j)].Z)])) {
            sh_all[k][static_cast<size_t>(j)][static_cast<size_t>(sh)] = tmp;
            r0_all[k] = r0_all[k] + tmp;
          }
        }
      }
    }
    double totnele = 0.0;
    std::vector<double> vne(static_cast<size_t>(n * n * kMaxShell), 0.0), vee(static_cast<size_t>(n * n * kMaxShell * kMaxShell), 0.0);
    auto VNE = [&](int ka, int ja, int js) -> double& { return vne[static_cast<size_t>((ka * n + ja) * kMaxShell + js)]; };
    auto VEE = [&](int ja, int la, int js, int ls) -> double& {
      return vee[static_cast<size_t>(((ja * n + la) * kMaxShell + js) * kMaxShell + ls)];
    };
    for (size_t k = 0; k < np; ++k) {
      const double rho0 = r0_all[k], tmpden = tmpdens[k];
      if (!(rho0 > 0 && tmpden > eps)) continue;
      const Vec3& pt = g.pts[k];
      for (int j = 0; j < n; ++j)
        for (int js = 0; js < md.mshell[static_cast<size_t>(j)]; ++js) {
          const double wtmp = tmpden * sh_all[k][static_cast<size_t>(j)][static_cast<size_t>(js)] / rho0;
          totnele = totnele + wtmp;
          for (int ka = 0; ka < n; ++ka) {
            const Vec3& c = w.atoms[static_cast<size_t>(ka)].xyz_bohr;
            const double rx = pt[0] - c[0], ry = pt[1] - c[1], rz = pt[2] - c[2];
            const double rr1 = std::sqrt(rx * rx + ry * ry + rz * rz);
            VNE(ka, j, js) = VNE(ka, j, js) - w.atoms[static_cast<size_t>(ka)].nuclear_charge * wtmp / rr1;
          }
          for (size_t kk = 0; kk < np; ++kk) {
            const Vec3& q = g.pts[kk];
            const double rgx = q[0] - pt[0], rgy = q[1] - pt[1], rgz = q[2] - pt[2];
            const double rg1 = std::sqrt(rgx * rgx + rgy * rgy + rgz * rgz);
            const double rhok0 = rk0_all[kk], tmpkden = tmpdens[kk];
            if (!(rhok0 > 0 && tmpkden > eps)) continue;
            for (int la = 0; la < n; ++la)
              for (int ls = 0; ls < md.mshell[static_cast<size_t>(la)]; ++ls) {
                const double wktmp = tmpkden * shk_all[kk][static_cast<size_t>(la)][static_cast<size_t>(ls)] / rhok0;
                if (rg1 > eps) VEE(j, la, js, ls) = VEE(j, la, js, ls) + wtmp * wktmp / rg1;
              }
          }
        }
    }
    rep << " Integrated number of electrons       = " << F(totnele, 15, 8) << "\n";
    Eigen::MatrixXd vnn = Eigen::MatrixXd::Zero(n, n);
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < i; ++j) {
        const Vec3& a = w.atoms[static_cast<size_t>(i)].xyz_bohr;
        const Vec3& b = w.atoms[static_cast<size_t>(j)].xyz_bohr;
        const double rx = a[0] - b[0], ry = a[1] - b[1], rz = a[2] - b[2];
        const double rr1 = std::sqrt(rx * rx + ry * ry + rz * rz);
        const double v = w.atoms[static_cast<size_t>(i)].nuclear_charge * w.atoms[static_cast<size_t>(j)].nuclear_charge / rr1;
        vnn(i, j) = v;
        vnn(j, i) = v;
      }
    // Fortran sum() over column-major arrays
    double totvnn = 0.0;
    for (int j = 0; j < n; ++j)
      for (int i = 0; i < n; ++i) totvnn += vnn(i, j);
    totvnn = 0.5 * totvnn;
    rep << "  \n Vnn interactions, total              = " << F(totvnn, 15, 8) << "\n";
    double totvne = 0.0;
    for (int js = 0; js < kMaxShell; ++js)
      for (int ja = 0; ja < n; ++ja)
        for (int ka = 0; ka < n; ++ka) totvne += VNE(ka, ja, js);
    rep << "  \n Vne interactions, total              = " << F(totvne, 15, 8) << "\n";
    for (auto& v : vee) v = 0.5 * v;
    double totvee = 0.0;
    for (int ls = 0; ls < kMaxShell; ++ls)
      for (int js = 0; js < kMaxShell; ++js)
        for (int la = 0; la < n; ++la)
          for (int ja = 0; ja < n; ++ja) totvee += VEE(ja, la, js, ls);
    rep << "  \n Jee interactions, total              = " << F(totvee, 15, 8) << "\n";
    Eigen::MatrixXd vaa = vnn;
    for (int ka = 0; ka < n; ++ka)
      for (int ja = 0; ja < n; ++ja)
        if (ja != ka)
          for (int js = 0; js < md.mshell[static_cast<size_t>(ja)]; ++js) {
            vaa(ka, ja) += VNE(ka, ja, js);
            vaa(ja, ka) += VNE(ka, ja, js);
          }
    for (int ka = 0; ka < n; ++ka)
      for (int ks = 0; ks < md.mshell[static_cast<size_t>(ka)]; ++ks)
        for (int ja = 0; ja < n; ++ja)
          if (ja != ka)
            for (int js = 0; js < md.mshell[static_cast<size_t>(ja)]; ++js) {
              vaa(ka, ja) += VEE(ka, ja, ks, js);
              vaa(ja, ka) += VEE(ka, ja, ks, js);
            }
    vaa *= 2625.5;
    double totvaa = 0.0;
    for (int j = 0; j < n; ++j)
      for (int i = 0; i < n; ++i) totvaa += vaa(i, j);
    totvaa = 0.5 * totvaa;
    rep << "  \n Atom-atom interactions, total kJ/mol = " << F(totvaa, 12, 3) << "\n";
    rep << "     Center-1  Center-2                        Vaa\n";
    for (int ka = 0; ka < n; ++ka)
      for (int ja = 0; ja < ka; ++ja) rep << I(ja + 1, 10) << I(ka + 1, 10) << std::string(20, ' ') << F(vaa(ja, ka), 12, 3) << "\n";
    res.dbl_nelec = totnele;
    res.dbl_vnn = totvnn;
    res.dbl_vne = totvne;
    res.dbl_jee = totvee;
    res.dbl_vaa_total = totvaa;
    res.dbl_vaa = vaa;
  }

  // ---------------------------------------------------------------- constrained decomposition
  const int itmp = opts.constraint;
  Flags f;
  const bool valid = itmp == 10 || itmp == 20 || itmp == 21 || itmp == 30 || itmp == 31 || itmp == 32 || itmp == 40 ||
                     itmp == 41 || itmp == 42 || itmp == 43;
  Model cm = md;  // shpop/shsig as left by the unconstrained loop
  if (valid) {
    res.has_constrained = true;
    if (itmp == 10 || itmp == 20 || itmp == 30 || itmp == 40) f.cdip = true;
    if (itmp == 20 || itmp == 30 || itmp == 40) f.cquad = true;
    if (itmp == 30 || itmp == 40) f.coct = true;
    if (itmp == 40) f.chex = true;
    if (itmp == 21 || itmp == 31 || itmp == 41) f.cdip = f.cquad = f.dquad = true;
    if (itmp == 31 || itmp == 41) f.coct = f.doct = true;
    if (itmp == 41) f.chex = f.dhex = true;
    if (itmp == 32 || itmp == 42) f.cdip = f.cquad = f.coct = f.dquad = f.doct = f.qoct = true;
    if (itmp == 42) f.chex = f.dhex = f.qhex = true;
    if (itmp == 43) f.cdip = f.cquad = f.coct = f.chex = f.dquad = f.doct = f.dhex = f.qoct = f.qhex = f.ohex = true;
    int ndimcon = 0;
    if (f.cdip) ndimcon += 3;
    if (f.cquad || f.dquad) ndimcon += 6;
    if (f.coct || f.doct || f.qoct) ndimcon += 10;
    if (f.chex || f.dhex || f.qhex || f.ohex) ndimcon += 15;
    rep << "Reference molecular dipole      ";
    for (double v : ex.dip) rep << F(v, 9, 4);
    rep << "\nReference traceless quadrupole  ";
    for (double v : ex.quadt) rep << F(v, 9, 4);
    rep << "\nReference traceless octupole    ";
    for (double v : ex.octt) rep << F(v, 9, 3);
    rep << "\nReference traceless hexadecapole";
    for (double v : ex.hext) rep << F(v, 9, 2);
    rep << "\n  \n";
    int nconstr = 1;
    if (f.cdip) nconstr += 3;
    if (f.cquad || f.dquad) nconstr += 5;
    if (f.coct || f.doct || f.qoct) nconstr += 7;
    if (f.chex || f.dhex || f.qhex || f.ohex) nconstr += 9;
    int nparam = n;
    if (f.dquad || f.doct || f.dhex) nparam += 3 * n;
    if (f.qoct || f.qhex) nparam += 5 * n;
    if (f.ohex) nparam += 7 * n;
    rep << " Number of constraints       = " << I(nconstr, 5) << "\n";
    rep << " Number of atomic parameters = " << I(nparam, 5) << "\n";
    if (nconstr > nparam) rep << " WARNING! More constraints than free atomic parameters!\n";

    const int kappamax = 10;
    const double qconv = crit, gconv = 0.5 * crit, smax = 1.0e-1;
    std::vector<double> kappa(kNk, 0.0);
    Eigen::VectorXd achgold = mp.achg.row(0).transpose();
    MbisMultipoles cmp = mp;
    double qhist[10] = {0}, ghist[10] = {0};
    bool lcm = false, lpmult = false;
    bool lgconv = false, lgmon = true, lgstuck = false;
    double g1norm = 0, g2norm = 0, g3norm = 0, g4norm = 0;
    std::vector<double> gkappa(kNk, 0.0);
    double cdsinfo = 0.0;
    std::vector<double> jkappa(kNk * kNk);  // column-major (i,j) -> i + 34*j
    auto JK = [&](int i, int j) -> double& { return jkappa[static_cast<size_t>(i + kNk * j)]; };
    std::vector<std::array<std::array<double, kNk>, kMaxShell>> jtatm(static_cast<size_t>(n));
    std::vector<std::array<double, kMaxShell>> wtatm(static_cast<size_t>(n));
    std::vector<std::array<double, 4 * 4 * 15>> hstore(static_cast<size_t>(n));
    for (int kpar = 1; kpar <= maxcyc; ++kpar) {
      lpmult = lcm;
      for (double& v : ghist) v = 0.0;
      for (int ikappa = 1; ikappa <= kappamax; ++ikappa) {
        std::fill(jkappa.begin(), jkappa.end(), 0.0);
        sm.reset(n);
        cdsinfo = 0.0;
        newpop.assign(static_cast<size_t>(n), {});
        newsig.assign(static_cast<size_t>(n), {});
        newsigA.assign(static_cast<size_t>(n), {});
        newalpha.assign(static_cast<size_t>(n), {});
        for (int ia = 0; ia < n; ++ia)
          for (size_t k = pbeg[static_cast<size_t>(ia)]; k < pbeg[static_cast<size_t>(ia) + 1]; ++k) {
            const Vec3& pt = g.pts[k];
            const double gx = pt[0], gy = pt[1], gz = pt[2];
            for (auto& r : rho0sh) r.fill(0.0);
            double rho0 = 0.0;
            for (int j = 0; j < n; ++j) {
              const Vec3& c = w.atoms[static_cast<size_t>(j)].xyz_bohr;
              const double dx = pt[0] - c[0], dy = pt[1] - c[1], dz = pt[2] - c[2];
              const double dis2 = dx * dx + dy * dy + dz * dz;
              if (far(j, dis2)) continue;
              const double dis = std::sqrt(dis2);
              for (int sh = 0; sh < cm.mshell[static_cast<size_t>(j)]; ++sh) {
                double gg = 0.0;
                const double tmp = shell_density(cm, j, sh, dx, dy, dz, dis, &gg);
                if (aniso && std::abs(gg) > 100000) continue;  // EMBIS constrained loop only
                rho0sh[static_cast<size_t>(j)][static_cast<size_t>(sh)] = tmp;
                rho0 = rho0 + tmp;
              }
            }
            // geometry functions of every atom at this point
            for (int a = 0; a < n; ++a) {
              const Vec3& c = w.atoms[static_cast<size_t>(a)].xyz_bohr;
              HFunc h;
              makehfunc(c[0], c[1], c[2], gx - c[0], gy - c[1], gz - c[2], f, h);
              std::copy(&h[0][0][0], &h[0][0][0] + 240, hstore[static_cast<size_t>(a)].begin());
            }
            auto H = [&](int a, int x, int y, int z) { return hstore[static_cast<size_t>(a)][static_cast<size_t>(((x - 1) * 4 + (y - 1)) * 15 + (z - 1))]; };
            for (auto& v : jtatm)
              for (auto& s : v) s.fill(0.0);
            for (auto& v : wtatm) v.fill(0.0);
            for (int ka = 0; ka < n; ++ka)
              for (int ks = 0; ks < cm.mshell[static_cast<size_t>(ka)]; ++ks) {
                double wtmp = 0.0;
                auto& jt = jtatm[static_cast<size_t>(ka)][static_cast<size_t>(ks)];
                for (int ja = 0; ja < n; ++ja) {
                  double dtmp = 0.0, qtmp = 0.0, otmp = 0.0, htmp = 0.0;
                  if (f.cdip)
                    for (int i = 1; i <= 3; ++i) dtmp = dtmp + kappa[static_cast<size_t>(i - 1)] * (H(ka, 1, 1, i) - H(ja, 1, 1, i));
                  if (f.cquad)
                    for (int i = 1; i <= 6; ++i) qtmp = qtmp + kappa[static_cast<size_t>(3 + i - 1)] * (H(ka, 1, 2, i) - H(ja, 1, 2, i));
                  if (f.dquad)
                    for (int i = 1; i <= 6; ++i) qtmp = qtmp + kappa[static_cast<size_t>(3 + i - 1)] * (H(ka, 2, 2, i) - H(ja, 2, 2, i));
                  if (f.coct)
                    for (int i = 1; i <= 10; ++i) otmp = otmp + kappa[static_cast<size_t>(9 + i - 1)] * (H(ka, 1, 3, i) - H(ja, 1, 3, i));
                  if (f.doct)
                    for (int i = 1; i <= 10; ++i) otmp = otmp + kappa[static_cast<size_t>(9 + i - 1)] * (H(ka, 2, 3, i) - H(ja, 2, 3, i));
                  if (f.qoct)
                    for (int i = 1; i <= 10; ++i) otmp = otmp + kappa[static_cast<size_t>(9 + i - 1)] * (H(ka, 3, 3, i) - H(ja, 3, 3, i));
                  if (f.chex)
                    for (int i = 1; i <= 15; ++i) htmp = htmp + kappa[static_cast<size_t>(19 + i - 1)] * (H(ka, 1, 4, i) - H(ja, 1, 4, i));
                  if (f.dhex)
                    for (int i = 1; i <= 15; ++i) htmp = htmp + kappa[static_cast<size_t>(19 + i - 1)] * (H(ka, 2, 4, i) - H(ja, 2, 4, i));
                  if (f.qhex)
                    for (int i = 1; i <= 15; ++i) htmp = htmp + kappa[static_cast<size_t>(19 + i - 1)] * (H(ka, 3, 4, i) - H(ja, 3, 4, i));
                  if (f.ohex)
                    for (int i = 1; i <= 15; ++i) htmp = htmp + kappa[static_cast<size_t>(19 + i - 1)] * (H(ka, 4, 4, i) - H(ja, 4, 4, i));
                  const double xtmp = std::exp(dtmp + qtmp + otmp + htmp);
                  for (int is = 0; is < cm.mshell[static_cast<size_t>(ja)]; ++is) {
                    const double tmp = rho0sh[static_cast<size_t>(ja)][static_cast<size_t>(is)];
                    wtmp = wtmp + xtmp * tmp;
                    if (ja != ka) {
                      auto add = [&](int off, int x, int y, int cnt) {
                        for (int i = 1; i <= cnt; ++i)
                          jt[static_cast<size_t>(off + i - 1)] = jt[static_cast<size_t>(off + i - 1)] + xtmp * tmp * (H(ka, x, y, i) - H(ja, x, y, i));
                      };
                      if (f.cdip) add(0, 1, 1, 3);
                      if (f.cquad) add(3, 1, 2, 6);
                      if (f.dquad) add(3, 2, 2, 6);
                      if (f.coct) add(9, 1, 3, 10);
                      if (f.doct) add(9, 2, 3, 10);
                      if (f.qoct) add(9, 3, 3, 10);
                      if (f.chex) add(19, 1, 4, 15);
                      if (f.dhex) add(19, 2, 4, 15);
                      if (f.qhex) add(19, 3, 4, 15);
                      if (f.ohex) add(19, 4, 4, 15);
                    }
                  }
                }
                wtatm[static_cast<size_t>(ka)][static_cast<size_t>(ks)] = wtmp;
                const double rtmp = rho0sh[static_cast<size_t>(ka)][static_cast<size_t>(ks)];
                if (wtmp > eps)
                  for (int i = 0; i < ndimcon; ++i) jt[static_cast<size_t>(i)] = -jt[static_cast<size_t>(i)] * rtmp / (wtmp * wtmp);
              }
            const double tmpden = tmpdens[k];
            if (!(rho0 > 0 && tmpden > eps)) continue;
            for (int j = 0; j < n; ++j) {
              const Vec3& c = w.atoms[static_cast<size_t>(j)].xyz_bohr;
              const double dx = gx - c[0], dy = gy - c[1], dz = gz - c[2];
              const double dis2 = dx * dx + dy * dy + dz * dz;
              if (far(j, dis2)) continue;
              const double dis = std::sqrt(dis2);
              double dstmp = 0.0;
              for (int is = 0; is < cm.mshell[static_cast<size_t>(j)]; ++is) {
                const double r0 = rho0sh[static_cast<size_t>(j)][static_cast<size_t>(is)];
                const double wt = wtatm[static_cast<size_t>(j)][static_cast<size_t>(is)];
                newpop[static_cast<size_t>(j)][static_cast<size_t>(is)] += tmpden * r0 / wt;
                if (aniso) {
                  // EMBIS: width moments use rho0 (not wtatm) and the whole remainder is skipped when sqrt(g) < 1e-8
                  const double gg = shell_g(cm, j, is, dx, dy, dz);
                  if (std::abs(std::sqrt(gg)) < 1.0e-8) continue;
                  add_aniso_sigma(newsigA[static_cast<size_t>(j)][static_cast<size_t>(is)], tmpden * r0 / rho0, dx, dy, dz, gg);
                } else {
                  newsig[static_cast<size_t>(j)][static_cast<size_t>(is)] += tmpden * r0 / wt * dis;
                }
                dstmp = dstmp + r0;
                const double wtmp = tmpden * r0 / wt;
                sm.chg[static_cast<size_t>(j)][static_cast<size_t>(is)] += wtmp;
                makempole(sm, is, j, dx, dy, dz, wtmp, lcm, f);
                const auto& jt = jtatm[static_cast<size_t>(j)][static_cast<size_t>(is)];
                for (int i = 1; i <= ndimcon; ++i) {
                  double rr = 0.0;
                  if (f.cdip && i >= 1 && i <= 3) rr = rr + H(j, 1, 1, i);
                  if (f.cquad && i >= 4 && i <= 9) rr = rr + H(j, 1, 2, i - 3);
                  if (f.dquad && i >= 4 && i <= 9) rr = rr + H(j, 2, 2, i - 3);
                  if (f.coct && i >= 10 && i <= 19) rr = rr + H(j, 1, 3, i - 9);
                  if (f.doct && i >= 10 && i <= 19) rr = rr + H(j, 2, 3, i - 9);
                  if (f.qoct && i >= 10 && i <= 19) rr = rr + H(j, 3, 3, i - 9);
                  if (f.chex && i >= 20 && i <= 34) rr = rr + H(j, 1, 4, i - 19);
                  if (f.dhex && i >= 20 && i <= 34) rr = rr + H(j, 2, 4, i - 19);
                  if (f.qhex && i >= 20 && i <= 34) rr = rr + H(j, 3, 4, i - 19);
                  if (f.ohex && i >= 20 && i <= 34) rr = rr + H(j, 4, 4, i - 19);
                  for (int jj = 1; jj <= ndimcon; ++jj) JK(i - 1, jj - 1) = JK(i - 1, jj - 1) + rr * jt[static_cast<size_t>(jj - 1)] * tmpden;
                }
              }
              if (dstmp > 1.0e-10) {
                const double rho1 = tmpden * dstmp / rho0;
                const double rho2 = dstmp * g.w_grid[k] * g.w_becke[k];
                cdsinfo = cdsinfo + rho1 * std::log(rho1 / rho2);
              }
            }
          }
        cmp = condensempl(w, cm.mshell, sm);
        if (kpar == 1 && ikappa == 1) {
          rep << " Atomic charge        convergence = " << F(qconv, 12, 6) << "\n";
          rep << " Multipole constraint convergence = " << F(gconv, 12, 6) << "\n";
          rep << " Kappa step max                   = " << F(smax, 12, 6) << "\n  \n";
          rep << "  MBIS kappa   gnorm       dCmax\n";
        }
        lgconv = true;
        g1norm = g2norm = g3norm = g4norm = 0.0;
        std::fill(gkappa.begin(), gkappa.end(), 0.0);
        if (f.cdip)
          for (int i = 0; i < 3; ++i) {
            const double t = ex.dip[static_cast<size_t>(i)] - cmp.mdip(i, 0);
            gkappa[static_cast<size_t>(i)] = t;
            g1norm += std::abs(t);
            if (std::abs(t) > gconv) lgconv = false;
          }
        if (f.cquad || f.dquad)
          for (int i = 0; i < 6; ++i) {
            const double t = f.dquad ? ex.quadt[static_cast<size_t>(i)] - (cmp.mquadt(i, 0) + cmp.mquadt(i, 1))
                                     : ex.quadt[static_cast<size_t>(i)] - cmp.mquadt(i, 0);
            gkappa[static_cast<size_t>(i + 3)] = t;
            g2norm += std::abs(t);
            if (std::abs(t) > gconv) lgconv = false;
          }
        if (f.coct || f.doct || f.qoct)
          for (int i = 0; i < 10; ++i) {
            double t;
            if (f.qoct) t = ex.octt[static_cast<size_t>(i)] - (cmp.moctt(i, 0) + cmp.moctt(i, 1) + cmp.moctt(i, 2));
            else if (f.doct) t = ex.octt[static_cast<size_t>(i)] - (cmp.moctt(i, 0) + cmp.moctt(i, 1));
            else t = ex.octt[static_cast<size_t>(i)] - cmp.moctt(i, 0);
            gkappa[static_cast<size_t>(i + 9)] = t;
            g3norm += std::abs(t);
            if (std::abs(t) > gconv) lgconv = false;
          }
        if (f.chex || f.dhex || f.qhex || f.ohex)
          for (int i = 0; i < 15; ++i) {
            double t;
            if (f.ohex) t = ex.hext[static_cast<size_t>(i)] - (cmp.mhext(i, 0) + cmp.mhext(i, 1) + cmp.mhext(i, 2) + cmp.mhext(i, 3));
            else if (f.qhex) t = ex.hext[static_cast<size_t>(i)] - (cmp.mhext(i, 0) + cmp.mhext(i, 1) + cmp.mhext(i, 2));
            else if (f.dhex) t = ex.hext[static_cast<size_t>(i)] - (cmp.mhext(i, 0) + cmp.mhext(i, 1));
            else t = ex.hext[static_cast<size_t>(i)] - cmp.mhext(i, 0);
            gkappa[static_cast<size_t>(i + 19)] = t;
            g4norm += std::abs(t);
            if (std::abs(t) > gconv) lgconv = false;
          }
        g1norm /= 3.0;
        g2norm /= 6.0;
        g3norm /= 10.0;
        g4norm /= 15.0;
        double dCmax = (cmp.achg.row(0).transpose() - achgold).cwiseAbs().maxCoeff();
        if (f.cdip) {
          rep << I(kpar, 5) << I(ikappa, 5) << F(g1norm, 12, 6) << F(dCmax, 12, 6) << "     kappa dip :";
          for (int i = 0; i < 3; ++i) rep << F(kappa[static_cast<size_t>(i)], 12, 6);
          rep << "\n";
        }
        if (f.cquad || f.dquad) {
          rep << I(kpar, 5) << I(ikappa, 5) << F(g2norm, 12, 6) << std::string(17, ' ') << "kappa quad:";
          for (int i = 3; i < 9; ++i) rep << F(kappa[static_cast<size_t>(i)], 12, 6);
          rep << "\n";
        }
        if (f.coct || f.doct || f.qoct) {
          rep << I(kpar, 5) << I(ikappa, 5) << F(g3norm, 12, 6) << std::string(17, ' ') << "kappa oct :";
          for (int i = 9; i < 15; ++i) rep << F(kappa[static_cast<size_t>(i)], 12, 6);
          rep << "\n" << std::string(74, ' ');
          for (int i = 15; i < 19; ++i) rep << F(kappa[static_cast<size_t>(i)], 12, 6);
          rep << "\n";
        }
        if (f.chex || f.dhex || f.qhex || f.ohex) {
          rep << I(kpar, 5) << I(ikappa, 5) << F(g4norm, 12, 6) << std::string(17, ' ') << "kappa hex :";
          for (int i = 19; i < 27; ++i) rep << F(kappa[static_cast<size_t>(i)], 12, 6);
          rep << "\n" << std::string(62, ' ');
          for (int i = 27; i < 34; ++i) rep << F(kappa[static_cast<size_t>(i)], 12, 6);
          rep << "\n";
        }
        if (lgconv) break;
        // SVDmat(1,jkappa,...): dgesvd on the full 34x34 array
        std::vector<double> a = jkappa, u(kNk * kNk), vt(kNk * kNk), sig(kNk), superb(kNk);
        const int info = LAPACKE_dgesvd(102, 'A', 'A', kNk, kNk, a.data(), kNk, sig.data(), u.data(), kNk, vt.data(), kNk,
                                        superb.data());
        if (info != 0) rep << " WARNING! SVD of Jacobian failed\n";
        const double svdcut = 1.0e-3;
        int ntmp = 0;
        for (int i = 0; i < ndimcon; ++i)
          if (std::abs(sig[static_cast<size_t>(i)]) > svdcut) ++ntmp;
        if (ntmp < ndimcon) {
          const double t1 = ntmp >= 1 ? sig[static_cast<size_t>(ntmp - 1)] : 0.0;
          const double t2 = sig[static_cast<size_t>(ntmp)];
          double t3 = 1.0e9;
          if (std::abs(t2) > 1.0e-12) t3 = std::abs(t1 / t2);
          auto svals = [&]() {
            rep << "SVD non-zero eigenvalues";
            for (int j = 0; j < ntmp; ++j) rep << D(sig[static_cast<size_t>(j)], 12, 4);
            rep << "\nSVD     zero eigenvalues";
            for (int j = ntmp; j < ndimcon; ++j) rep << D(sig[static_cast<size_t>(j)], 12, 4);
            rep << "\n";
          };
          if (t3 < 1.0e2) {
            rep << " WARNING! Jacobian pseudoinverse: no clear eigenvalue gap\n";
            rep << " either the system has (near) symmetry or grid accuracy is questionable\n";
            svals();
          }
          if (ntmp > nconstr - 1) {
            rep << " WARNING! Jacobian pseudoinverse: more non-zero than constraints\n";
            rep << " the grid accuracy is questionable\n";
            svals();
          }
          for (int j = ntmp; j < ndimcon; ++j) sig[static_cast<size_t>(j)] = 0.0;
        }
        // jinv = V * X * U^T ; V = transpose(VT)
        Eigen::Map<Eigen::MatrixXd> U(u.data(), kNk, kNk), VT(vt.data(), kNk, kNk);
        Eigen::MatrixXd X = Eigen::MatrixXd::Zero(kNk, kNk);
        for (int i = 0; i < ndimcon; ++i)
          if (std::abs(sig[static_cast<size_t>(i)]) > svdcut) X(i, i) = 1.0 / sig[static_cast<size_t>(i)];
        const Eigen::MatrixXd jinv = (VT.transpose() * X) * U.transpose();
        std::vector<double> step(kNk, 0.0);
        double sums = 0.0;
        for (int i = 0; i < ndimcon; ++i) {
          double t = 0.0;
          for (int j = 0; j < ndimcon; ++j) t = t + jinv(i, j) * gkappa[static_cast<size_t>(j)];
          step[static_cast<size_t>(i)] = -t;
          sums = sums + t * t;
        }
        sums = std::sqrt(sums);
        if (sums > smax) {
          rep << " step" << F(sums, 12, 6) << " scaled down to" << F(smax, 12, 6) << "\n";
          sums = smax / sums;
          for (double& s : step) s = sums * s;
        }
        double tg1 = g1norm, tg2 = g2norm, tg3 = g3norm, tg4 = g4norm;
        if (!f.cdip) tg1 = 0.0;
        if (!f.cquad && !f.dquad) tg2 = 0.0;
        if (!f.coct && !f.doct && !f.qoct) tg3 = 0.0;
        if (!f.chex && !f.dhex && !f.qhex && !f.ohex) tg4 = 0.0;
        const double tmpg = tg1 + tg2 + tg3 + tg4;
        ghist[ikappa - 1] = tmpg;
        lgmon = true;
        lgstuck = false;
        if (ikappa >= 3) {
          int igmon = 0;
          for (int i = 0; i < ikappa - 1; ++i)
            if (ghist[i] / ghist[i + 1] < 1.0) ++igmon;
          if (igmon >= 1) lgmon = false;
          double ghmax = 0.0, gsum = 0.0;
          for (int i = ikappa - 3; i < ikappa; ++i) {
            if (ghist[i] > ghmax) ghmax = ghist[i];
            gsum = gsum + ghist[i];
          }
          const double aveg = gsum / 3.0;
          if (!lcm && ghmax < 2.0 * aveg) lgstuck = true;
          if (lcm && ghmax < 1.5 * aveg) lgstuck = true;
        }
        if (lgstuck && !lgmon) {
          rep << " little g-improvements last 3 steps, proceeding to update MBIS parameters\n";
          break;
        }
        if (tmpg < 2.0 * gconv && !lgmon) {
          rep << " g-norm is less than " << F(2.0 * gconv, 12, 6) << " and little improvements, proceeding to update MBIS parameters\n";
          break;
        }
        if (ikappa == kappamax) {
          rep << " Failure to converge multipole constraints in iterations" << I(kappamax, 5) << "   proceeding to update MBIS parameters\n";
          break;
        }
        for (int i = 0; i < kNk; ++i) kappa[static_cast<size_t>(i)] += step[static_cast<size_t>(i)];
      }
      // 900
      for (int i = 0; i < n; ++i)
        for (int sh = 0; sh < cm.mshell[static_cast<size_t>(i)]; ++sh) {
          const double pp = newpop[static_cast<size_t>(i)][static_cast<size_t>(sh)];
          if (aniso)
            aniso_update(newsigA[static_cast<size_t>(i)][static_cast<size_t>(sh)], pp, 1.0e-10,
                         newalpha[static_cast<size_t>(i)][static_cast<size_t>(sh)]);
          else if (pp > 0)
            newsig[static_cast<size_t>(i)][static_cast<size_t>(sh)] /= (3 * pp);
        }
      cm.pop = newpop;
      cm.sig = newsig;
      cm.alpha = newalpha;
      const double dCmax = (cmp.achg.row(0).transpose() - achgold).cwiseAbs().maxCoeff();
      bool lqconv = dCmax < qconv;
      if (dCmax < 10.0 * qconv) lcm = true;
      if (dCmax < 1.0e-4) lcm = true;
      if (lqconv && !lcm) {
        lqconv = false;
        lcm = true;
      }
      if (lqconv && lcm && !lpmult) {
        lqconv = false;
        lcm = true;
      }
      bool lqmon = true, lqstuck = false, lquit = false;
      if (kpar <= 10) {
        qhist[kpar - 1] = dCmax;
      } else {
        for (int i = 0; i < 9; ++i) qhist[i] = qhist[i + 1];
        qhist[9] = dCmax;
        double qhmax = qhist[0], qs = 0.0;
        for (double v : qhist) {
          qhmax = std::max(qhmax, v);
          qs += v;
        }
        const double aveq = qs / 10;
        if (qhmax < 3.0 * aveq) lqstuck = true;
        int iqmon = 0;
        for (int i = 0; i < 9; ++i)
          if (qhist[i] / qhist[i + 1] < 1.0) ++iqmon;
        if (iqmon >= 3) lqmon = false;
      }
      double g1max = 0, g2max = 0, g3max = 0, g4max = 0;
      for (int i = 0; i < 3; ++i) g1max = std::max(g1max, std::abs(gkappa[static_cast<size_t>(i)]));
      for (int i = 3; i < 9; ++i) g2max = std::max(g2max, std::abs(gkappa[static_cast<size_t>(i)]));
      for (int i = 9; i < 19; ++i) g3max = std::max(g3max, std::abs(gkappa[static_cast<size_t>(i)]));
      for (int i = 19; i < 34; ++i) g4max = std::max(g4max, std::abs(gkappa[static_cast<size_t>(i)]));
      bool lgaconv = !(g1norm > gconv || g2norm > gconv || g3norm > gconv || g4norm > gconv);
      auto maxline = [&](const char* s) {
        rep << s << F(gconv, 12, 6) << F(g1max, 12, 6) << F(g2max, 12, 6) << F(g3max, 12, 6) << F(g4max, 12, 6) << "\n";
      };
      auto aveline = [&](const char* s) {
        rep << s << F(gconv, 12, 6) << F(g1norm, 12, 6) << F(g2norm, 12, 6) << F(g3norm, 12, 6) << F(g4norm, 12, 6) << "\n";
      };
      bool done = false;
      if (lqconv && lgconv) {
        rep << " All atomic charges  are converged to within" << F(qconv, 12, 6) << F(dCmax, 12, 6) << "\n";
        maxline(" All constraints max are converged to within");
        if (lgaconv) aveline(" All constraints ave are converged to within");
        done = true;
      }
      if (!done) {
        if (lqconv && !lgconv && lgstuck && !lgmon) {
          rep << " All atomic charges  are converged to within" << F(qconv, 12, 6) << F(dCmax, 12, 6) << "\n";
          maxline(" All constraints max not converged to within");
          aveline(lgaconv ? " All constraints ave are converged to within" : " All constraints ave not converged to within");
          lquit = true;
        }
        if (lqstuck && !lgmon && lgconv) {
          rep << " All atomic charges  not converged to within" << F(qconv, 12, 6) << F(dCmax, 12, 6) << "\n";
          maxline(" All constraints max are converged to within");
          if (lgaconv) aveline(" All constraints ave are converged to within");
          lquit = true;
        }
        if (lqstuck && !lqmon && lgstuck && !lgmon) {
          rep << " All atomic charges  not converged to within" << F(qconv, 12, 6) << F(dCmax, 12, 6) << "\n";
          maxline(" All constraints max not converged to within");
          aveline(lgaconv ? " All constraints ave are converged to within" : " All constraints ave not converged to within");
          lquit = true;
        }
        if (lquit) {
          rep << " Decomposition appears stuck, deciding to quit ...\n";
          rep << " Likely reason(s): insufficient grid accuracy or more constraints than atomic parameters\n  \n";
          done = true;
        }
      }
      if (!done && kpar == maxcyc) {
        rep << " Failure to converge atomic charges and constraints in iterations" << I(maxcyc, 5) << "\n";
        done = true;
      }
      if (done) break;
      achgold = cmp.achg.row(0).transpose();
    }
    // 901
    for (int i = 0; i < n; ++i) {
      double t = 0.0;
      for (int sh = 0; sh < cm.mshell[static_cast<size_t>(i)]; ++sh) t += cm.pop[static_cast<size_t>(i)][static_cast<size_t>(sh)];
      const double electmp = w.atoms[static_cast<size_t>(i)].nuclear_charge - cmp.achg(0, i);
      if (std::abs(t - electmp) > crit) rep << "normalization problem?" << I(i + 1, 5) << F(t, 12, 6) << F(electmp, 12, 6) << "\n";
    }
    rep << "  \n MBIS dS-Info = " << F(cdsinfo, 15, 8) << "\n";
    res.constrained_mpl = cmp;
    res.constrained_mpl_file = aniso ? mpl_file_text(w, cm.mshell, cm.pop, nullptr, &cm.alpha, nullptr, nullptr, cmp, ex, cdsinfo)
                                     : mpl_file_text(w, cm.mshell, cm.pop, &cm.sig, nullptr, nullptr, nullptr, cmp, ex, cdsinfo);
    res.constrained_dsinfo = cdsinfo;
    res.kappa = kappa;
    std::vector<std::vector<double>> cp(static_cast<size_t>(n)), cs(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
      cp[static_cast<size_t>(i)].assign(cm.pop[static_cast<size_t>(i)].begin(), cm.pop[static_cast<size_t>(i)].begin() + cm.mshell[static_cast<size_t>(i)]);
      cs[static_cast<size_t>(i)].assign(cm.sig[static_cast<size_t>(i)].begin(), cm.sig[static_cast<size_t>(i)].begin() + cm.mshell[static_cast<size_t>(i)]);
    }
    res.constrained_shell_pop = cp;
    res.constrained_shell_sigma = cs;
  }

  // ---------------------------------------------------------------- density plot (label 788, cMBIS only)
  if (!aniso && (valid || itmp == -10) && !opts.plot_input.empty()) {
    std::istringstream in(opts.plot_input);
    int nplot = 0, nstride = 0;
    double stride = 0.0;
    in >> nplot >> nstride >> stride;
    if (nplot > n) throw std::invalid_argument("too many plot points, max = ncenter");
    std::vector<int> centers(static_cast<size_t>(nplot));
    std::vector<std::array<std::array<double, 3>, 3>> vec(static_cast<size_t>(nplot));
    for (int i = 0; i < nplot; ++i) {
      in >> centers[static_cast<size_t>(i)];
      for (int k = 0; k < 3; ++k)
        for (int j = 0; j < 3; ++j) in >> vec[static_cast<size_t>(i)][static_cast<size_t>(k)][static_cast<size_t>(j)];
    }
    const Model& pm = valid ? cm : md;
    std::ostringstream o;
    for (int i = 0; i < nplot; ++i) {
      const int ia = centers[static_cast<size_t>(i)] - 1;
      o << " plotcenter =" << I(ia + 1, 12) << "\n";
      for (int k = 0; k < 3; ++k) {
        const auto& v = vec[static_cast<size_t>(i)][static_cast<size_t>(k)];
        o << " direction =" << I(k + 1, 5) << F(v[0], 15, 8) << F(v[1], 15, 8) << F(v[2], 15, 8) << "\n";
        for (int p = 0; p <= nstride; ++p) {
          const Vec3& c = w.atoms[static_cast<size_t>(ia)].xyz_bohr;
          const Vec3 xp{c[0] + static_cast<double>(p) * stride * v[0], c[1] + static_cast<double>(p) * stride * v[1],
                        c[2] + static_cast<double>(p) * stride * v[2]};
          const std::vector<Vec3> one{xp};
          const double dtmp = evaluate(w, Func::Rho, one)(0);
          double rho0 = 0.0, rhoa = 0.0;
          for (int j = 0; j < n; ++j) {
            const Vec3& a = w.atoms[static_cast<size_t>(j)].xyz_bohr;
            const double dis = std::sqrt((xp[0] - a[0]) * (xp[0] - a[0]) + (xp[1] - a[1]) * (xp[1] - a[1]) + (xp[2] - a[2]) * (xp[2] - a[2]));
            for (int sh = 0; sh < pm.mshell[static_cast<size_t>(j)]; ++sh) {
              const double sv = pm.sig[static_cast<size_t>(j)][static_cast<size_t>(sh)];
              const double tmp = pm.pop[static_cast<size_t>(j)][static_cast<size_t>(sh)] / (sv * sv * sv) / 8 / kPi * std::exp(-dis / sv);
              rho0 = rho0 + tmp;
              if (j == ia) rhoa = rhoa + tmp;
            }
          }
          const double wt = rhoa / rho0;
          o << I(p, 5) << F(xp[0], 15, 8) << F(xp[1], 15, 8) << F(xp[2], 15, 8) << "     " << D(wt, 15, 6) << D(dtmp, 15, 6)
            << D(wt * dtmp, 15, 6) << "\n";
        }
      }
    }
    res.plot_output = o.str();
  }
  res.report = rep.str();
  return res;
}

CmbisResult cmbis(const Wavefunction& w, const CmbisOptions& opts) {
  return mbis_frj_driver(w, opts, false);
}

CmbisResult embis(const Wavefunction& w, const CmbisOptions& opts) {
  if (opts.constraint == -10) throw std::invalid_argument("EMBIS constraint menu has no -10");
  return mbis_frj_driver(w, opts, true);
}

// ======================================================================================== AEMBIS (frj.f90:3900)
namespace {

using M3 = std::array<std::array<double, 3>, 3>;  // M[i][j] = Fortran mat(i+1,j+1)
using V3 = std::array<double, 3>;

// matmul(A,x): v(i) = sum_j A(i,j)*x(j), j ascending
inline V3 matvec(const M3& A, const V3& x) {
  V3 v{};
  for (int i = 0; i < 3; ++i) {
    double s = 0.0;
    for (int j = 0; j < 3; ++j) s = s + A[i][j] * x[j];
    v[i] = s;
  }
  return v;
}
inline V3 matTvec(const M3& A, const V3& x) {  // matmul(transpose(A),x)
  V3 v{};
  for (int i = 0; i < 3; ++i) {
    double s = 0.0;
    for (int j = 0; j < 3; ++j) s = s + A[j][i] * x[j];
    v[i] = s;
  }
  return v;
}
inline double dot3(const V3& a, const V3& b) {
  double s = 0.0;
  for (int i = 0; i < 3; ++i) s = s + a[i] * b[i];
  return s;
}

using detail::detmat3;  // linalg3.hpp (util.f90:1384 detmat)

// util.f90:1615 invmat -> KROUT(MO=0, N=3, M=0). On a zero pivot KROUT returns early and invmat returns the partially
// processed matrix; reproduced.
M3 invmat3(const M3& in) {
  constexpr int N = 3;
  double A[N + 1][N + 1];  // 1-based
  for (int i = 1; i <= N; ++i)
    for (int j = 1; j <= N; ++j) A[i][j] = in[static_cast<size_t>(i - 1)][static_cast<size_t>(j - 1)];
  auto out = [&] {
    M3 r{};
    for (int i = 1; i <= N; ++i)
      for (int j = 1; j <= N; ++j) r[static_cast<size_t>(i - 1)][static_cast<size_t>(j - 1)] = A[i][j];
    return r;
  };
  int INDX[N] = {0, 0, 0};
  double TEMP[N + 1] = {0, 0, 0, 0};
  const int NM1 = N - 1;
  int KM1 = 0;
  for (int K = 1; K <= NM1; ++K) {
    const int KP1 = K + 1;
    double P = std::abs(A[K][K]);
    int L = K;
    for (int I = KP1; I <= N; ++I) {
      const double T = std::abs(A[I][K]);
      if (P >= T) continue;
      P = T;
      L = I;
    }
    if (P == 0.0) return out();
    P = A[L][K];
    INDX[K] = L;
    if (K != L)
      for (int J = 1; J <= N; ++J) std::swap(A[K][J], A[L][J]);
    if (K <= 1) {
      for (int J = KP1; J <= N; ++J) A[K][J] = A[K][J] / P;
    } else {
      for (int J = KP1; J <= N; ++J) {
        double dp = 0.0;
        for (int q = 1; q <= KM1; ++q) dp = dp + A[K][q] * A[q][J];
        A[K][J] = (A[K][J] - dp) / P;
      }
    }
    for (int I = KP1; I <= N; ++I) {
      double dp = 0.0;
      for (int q = 1; q <= K; ++q) dp = dp + A[I][q] * A[q][KP1];
      A[I][KP1] = A[I][KP1] - dp;
    }
    KM1 = K;
  }
  if (A[N][N] == 0.0) return out();
  for (int J = 1; J <= NM1; ++J) {
    A[J][J] = 1.0 / A[J][J];
    for (int I = J + 1; I <= N; ++I) {
      double dp = 0.0;
      for (int q = J; q <= I - 1; ++q) dp = dp + A[I][q] * A[q][J];
      A[I][J] = -dp / A[I][I];
    }
  }
  A[N][N] = 1.0 / A[N][N];
  for (int NMK = 1; NMK <= NM1; ++NMK) {
    const int K = N - NMK, KP1 = K + 1;
    for (int J = KP1; J <= N; ++J) {
      TEMP[J] = A[K][J];
      A[K][J] = 0.0;
    }
    for (int J = 1; J <= N; ++J) {
      double dp = 0.0;
      for (int q = KP1; q <= N; ++q) dp = dp + TEMP[q] * A[q][J];
      A[K][J] = A[K][J] - dp;
    }
  }
  for (int NMJ = 1; NMJ <= NM1; ++NMJ) {
    const int J = N - NMJ, K = INDX[J];
    if (J == K) continue;
    for (int I = 1; I <= N; ++I) std::swap(A[I][J], A[I][K]);
  }
  return out();
}

// util.f90:1489 diagsymat: DSYEV('V','U'); mat becomes diag(eigenvalues), eigvec columns are eigenvectors.
void diagsymat3(M3& mat, M3& eigvec) {
  double a[9], wv[3];
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) a[i + 3 * j] = mat[i][j];
  LAPACKE_dsyev(102, 'V', 'U', 3, a, 3, wv);
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) {
      eigvec[i][j] = a[i + 3 * j];
      mat[i][j] = i == j ? wv[i] : 0.0;
    }
}

std::string mpl_file_text(const Wavefunction& w, const std::vector<int>& mshell,
                          const std::vector<std::array<double, kMaxShell>>& pop,
                          const std::vector<std::array<double, kMaxShell>>* sig, const Shell9* alpha,
                          const Shell3* beta, const Shell3* beta_rot, const MbisMultipoles& m,
                          const MolecularMultipoles& ex, double dsinfo) {
  // outatommpl (frj.f90:6182) / eoutatommpl (frj.f90:5987); tsum1/tsum2 are default REAL there as in condensempl.
  const bool e = alpha != nullptr;
  const int n = w.natoms();
  auto nm = [&](int i) { return A2(w.atoms[static_cast<size_t>(i)].symbol); };
  std::ostringstream o;
  o << "  All multipoles in atomic units\n  \n  Atomic coordinates, Bohr\n";
  for (int i = 0; i < n; ++i) {
    const Vec3& c = w.atoms[static_cast<size_t>(i)].xyz_bohr;
    o << nm(i) << F(c[0], 15, 8) << F(c[1], 15, 8) << F(c[2], 15, 8) << "\n";
  }
  o << "  \n  Atomic charges, un-normalized, normalized, Ss being the sum\n";
  for (int i = 0; i < n; ++i) o << nm(i) << F(m.achg(0, i), 15, 8) << F(m.achg(1, i), 15, 8) << "\n";
  o << "Ss" << F(m.tsum1, 15, 8) << F(m.tsum2, 15, 8) << "\n";
  auto block = [&](const char* title, const Eigen::MatrixXd& x, int w_, int d) {
    o << title << "\n";
    for (int i = 0; i < n; ++i) {
      o << nm(i);
      for (int k = 0; k < x.rows(); ++k) o << F(x(k, i), w_, d);
      o << "\n";
    }
  };
  block("  Atomic dipoles, in order x, y, z", m.adip, 15, 8);
  block("  Atomic quadrupoles, Cartesian form, in order xx, xy, xz, yy, yz, zz", m.aquad, 15, 8);
  block("  Atomic quadrupoles, Traceless form", m.aquadt, 15, 8);
  block(" Atomic octupoles, Cartesian form, in order: xxx, xxy, xxz, xyy, xyz, xzz, yyy, yyz, yzz, zzz", m.aoct, 10, 4);
  block("  Atomic octupoles, Traceless form", m.aoctt, 10, 4);
  block(" Atomic hexadecapoles, Cartesian form, in order: xxxx, xxxy, xxxz, xxyy, xxyz, xxzz, xyyy, xyyz, xyzz, xzzz, yyyy, yyyz, yyzz, yzzz, zzzz",
        m.ahex, 10, 4);
  block("  Atomic hexadecapoles, Traceless form", m.ahext, 10, 4);
  o << "  \n  Atomic to molecular condensed quantities\n";
  o << "  Molecular charge" << F(m.mchg, 15, 8) << "\n";
  auto norm = [](const double* v, int k) {
    double t = 0.0;
    for (int i = 0; i < k; ++i) t = t + v[i] * v[i];
    return std::sqrt(t);
  };
  // rows with a norm column: (i5,kf15.8,5x,f15.8); the outatommpl exact traceless-quadrupole row is (i5,7f15.8)
  auto nrows = [&](const Eigen::MatrixXd& x, const double* exact, bool gap_exact) {
    for (int i = 0; i < x.cols(); ++i) {
      double col[6];
      o << I(i, 5);
      for (int k = 0; k < x.rows(); ++k) {
        col[k] = x(k, i);
        o << F(x(k, i), 15, 8);
      }
      o << "     " << F(norm(col, static_cast<int>(x.rows())), 15, 8) << "\n";
    }
    o << I(9, 5);
    for (int k = 0; k < x.rows(); ++k) o << F(exact[k], 15, 8);
    o << (gap_exact ? "     " : "") << F(norm(exact, static_cast<int>(x.rows())), 15, 8) << "\n";
  };
  auto prows = [&](const Eigen::MatrixXd& x, const double* exact, int d) {
    for (int i = 0; i < x.cols(); ++i) {
      o << I(i, 5);
      for (int k = 0; k < x.rows(); ++k) o << F(x(k, i), 10, d);
      o << "\n";
    }
    o << I(9, 5);
    for (int k = 0; k < x.rows(); ++k) o << F(exact[k], 10, d);
    o << "\n";
  };
  o << "  Dipole contributions: Atomic rank 0, 1, molecular, exact\n  Order: x, y, z, norm\n";
  nrows(m.mdip, ex.dip.data(), true);
  o << "  Cartesian Quadrupole contributions: Atomic rank 0, 1, 2, molecular, exact\n  Order: xx, xy, xz, yy, yz, zz, norm\n";
  nrows(m.mquad, ex.quad.data(), true);
  o << "  Traceless Quadrupole contributions: Atomic rank 0, 1, 2, molecular, exact\n";
  nrows(m.mquadt, ex.quadt.data(), e);
  o << "  Cartesian Octupole contributions: Atomic rank 0, 1, 2, 3, molecular, exact\n";
  o << " Order: xxx, xxy, xxz, xyy, xyz, xzz, yyy, yyz, yzz, zzz\n";
  prows(m.moct, ex.oct.data(), 3);
  o << "  Traceless Octupole contributions: Atomic rank 0, 1, 2, 3, molecular, exact\n";
  prows(m.moctt, ex.octt.data(), 3);
  o << " Cartesian Hexdecapole contributions: Atomic rank 0, 1, 2, 3, 4, molecular, exact\n";
  o << " Order: xxxx, xxxy, xxxz, xxyy, xxyz, xxzz, xyyy, xyyz, xyzz, xzzz, yyyy, yyyz, yyzz, yzzz, zzzz\n";
  prows(m.mhex, ex.hex.data(), 2);
  o << " Traceless Hexdecapole contributions: Atomic rank 0, 1, 2, 3, 4, molecular, exact\n";
  prows(m.mhext, ex.hext.data(), 2);
  if (!e) {
    o << "  \n  MBIS parameters\n";
    o << "  Atom  Number Shell   Npop           Sigma          1/Sigma\n";
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < mshell[static_cast<size_t>(i)]; ++j) {
        const double sv = (*sig)[static_cast<size_t>(i)][static_cast<size_t>(j)];
        o << "     " << nm(i) << I(i + 1, 5) << I(j + 1, 5) << F(pop[static_cast<size_t>(i)][static_cast<size_t>(j)], 15, 8)
          << F(sv, 15, 8) << F(1.0 / sv, 15, 8) << "\n";
      }
    return o.str();
  }
  o << "  \n MBIS dS-Info = " << F(dsinfo, 15, 8) << "\n";
  o << "  \n EMBIS parameters:\n";
  o << "  Atom  Number Shell   Npop           Alpha: xx xy xz yy yz zz                                                 Isotropic    Anisotropy sqrt(Isotropic) \n";
  auto eig = [&](int i, int j, double ev[3], M3& vec) {
    const auto& A = (*alpha)[static_cast<size_t>(i)][static_cast<size_t>(j)];
    M3 l{};
    for (int r = 0; r < 3; ++r)
      for (int c = 0; c < 3; ++c) l[r][c] = A[static_cast<size_t>(3 * r + c)];
    diagsymat3(l, vec);
    for (int k = 0; k < 3; ++k) ev[k] = l[k][k];
  };
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < mshell[static_cast<size_t>(i)]; ++j) {
      double ev[3];
      M3 vec{};
      eig(i, j, ev, vec);
      const auto& A = (*alpha)[static_cast<size_t>(i)][static_cast<size_t>(j)];
      const double sum = ev[0] + ev[1] + ev[2];
      const double mx = std::max({ev[0], ev[1], ev[2]}), mn = std::min({ev[0], ev[1], ev[2]});
      o << "     " << nm(i) << I(i + 1, 5) << I(j + 1, 5) << F(pop[static_cast<size_t>(i)][static_cast<size_t>(j)], 15, 8)
        << F(A[0], 12, 6) << F(A[1], 12, 6) << F(A[2], 12, 6) << F(A[4], 12, 6) << F(A[5], 12, 6) << F(A[8], 12, 6) << "     "
        << F(sum / 3, 12, 6) << F((mx - mn) / (sum / 3), 12, 6) << F(std::sqrt(sum / 3), 12, 6) << "\n";
    }
  o << "  \n Alpha eigen-values and -vectors\n";
  o << "  Atom  Number Shell  lamda-1     x-vec-1   y-vec-1   z-vec-1        lamda-2     x-vec-2   y-vec-2   z-vec-2        lamda-3     x-vec-3   y-vec-3   z-vec-3\n";
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < mshell[static_cast<size_t>(i)]; ++j) {
      double ev[3];
      M3 vec{};
      eig(i, j, ev, vec);
      o << "     " << nm(i) << I(i + 1, 5) << I(j + 1, 5);
      for (int k = 0; k < 3; ++k)
        o << F(ev[k], 12, 5) << "  " << F(vec[0][k], 10, 5) << F(vec[1][k], 10, 5) << F(vec[2][k], 10, 5) << "   ";
      o << "\n";
    }
  bool anybeta = false;
  if (beta)
    for (const auto& a : *beta)
      for (const auto& v : a)
        for (double x : v) anybeta = anybeta || x != 0.0;
  if (anybeta) {
    auto lab = [&](int i, int j) { return I(i + 1, 5) + "(" + nm(i) + ") Shell" + I(j + 1, 2) + ":"; };
    o << " \n AEMBIS parameters:\n Beta vector of each shell (Bohr^-1)\n";
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < mshell[static_cast<size_t>(i)]; ++j) {
        const auto& b = (*beta_rot)[static_cast<size_t>(i)][static_cast<size_t>(j)];
        o << lab(i, j) << F(b[0], 12, 6) << F(b[1], 12, 6) << F(b[2], 12, 6) << "\n";
      }
    o << " \n Beta vector of each shell in xyz coordinate system (Bohr^-1)\n";
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < mshell[static_cast<size_t>(i)]; ++j) {
        const auto& b = (*beta)[static_cast<size_t>(i)][static_cast<size_t>(j)];
        o << lab(i, j) << F(b[0], 12, 6) << F(b[1], 12, 6) << F(b[2], 12, 6) << "\n";
      }
    o << " \n (betaT alpha-1 beta) of each shell\n";
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < mshell[static_cast<size_t>(i)]; ++j) {
        const auto& A = (*alpha)[static_cast<size_t>(i)][static_cast<size_t>(j)];
        M3 l{};
        for (int r = 0; r < 3; ++r)
          for (int c = 0; c < 3; ++c) l[r][c] = A[static_cast<size_t>(3 * r + c)];
        const M3 inv = invmat3(l);
        const auto& b = (*beta)[static_cast<size_t>(i)][static_cast<size_t>(j)];
        const V3 bv{b[0], b[1], b[2]};
        o << lab(i, j) << F(dot3(bv, matvec(inv, bv)), 12, 6) << "\n";
      }
  }
  return o.str();
}

}  // namespace

CmbisResult aembis(const Wavefunction& w, const CmbisOptions& opts) {
  if (w.cell.dims > 0)  // ext/frj.f90:4536: the uniform-grid branch does not accumulate (assignment) and uses stale offsets
    throw std::invalid_argument("AEMBIS of periodic systems is not available (the original's uniform-grid branch is broken, see the P6R ledger)");
  if (opts.constraint != 0) throw std::invalid_argument("AEMBIS offers no multipole constraint");
  if (opts.double_integration) throw std::invalid_argument("AEMBIS offers no double numerical integration");
  if (!opts.plot_input.empty()) throw std::invalid_argument("AEMBIS offers no density plot");
  const int n = w.natoms();
  for (const auto& a : w.atoms)
    if (a.Z > 86) throw std::invalid_argument("Error: MBIS for atoms beyond Rn is not supported");
  static const std::vector<double> rhocutsqr = [] {
    std::vector<double> v;
    for (const auto& row : data_table("element_atmrhocut")) v.push_back(row.at(1) * row.at(1));
    return v;
  }();
  // MBIS_wrapper (population.f90:4778), iroute=2, iautointgrid=1
  int radpot = 30, sphpot = 302;
  switch (opts.grid_quality) {
    case -3: radpot = 5; sphpot = 6; break;
    case -2: radpot = 25; sphpot = 170; break;
    case -1: radpot = 20; sphpot = 110; break;
    case 1: radpot = 60; sphpot = 434; break;
    case 2: radpot = 90; sphpot = 974; break;
    case 3: radpot = 25; sphpot = 170; break;
    default: break;
  }
  int zmax = 0;
  for (const auto& a : w.atoms) zmax = std::max(zmax, a.Z);
  std::ostringstream rep;
  if (zmax > 54) {
    radpot += 30;
    rep << " Note: Radial grid is automatically augmented by 30 because there are atom(s) beyond the fifth row of the periodic table\n";
  } else if (zmax > 36) {
    radpot += 20;
    rep << " Note: Radial grid is automatically augmented by 20 because there are atom(s) beyond the fourth row of the periodic table\n";
  } else if (zmax > 18) {
    radpot += 10;
    rep << " Note: Radial grid is automatically augmented by 10 because there are atom(s) beyond the third row of the periodic table\n";
  }
  bool ignorefar = opts.ignore_far;
  const double crit = opts.crit, eps = 1e-14, dencut = 1e-10;
  const int maxcyc = opts.max_cycles > 0 ? opts.max_cycles : 600;
  const bool shellconv = opts.shell_convergence != 0;  // AEMBIS default ishellconv=1

  const MolecularGrid g = becke_grid(w, radpot, sphpot, 10.0, opts.nthreads);
  const size_t np = g.pts.size();
  rep << " Radial grids:" << I(radpot, 4) << "  Angular grids:" << I(sphpot, 5) << "  Total:" << I(radpot * sphpot, 7)
      << "  After pruning:" << I(radpot * sphpot - g.iradcut * sphpot, 7) << "\n";
  const Eigen::VectorXd rho = evaluate(w, Func::Rho, g.pts, {}, EvalOptions{.nthreads = opts.nthreads});
  std::vector<double> tmpdens(np);
  for (size_t k = 0; k < np; ++k) tmpdens[k] = rho(static_cast<Eigen::Index>(k)) * g.w_grid[k] * g.w_becke[k];
  std::vector<size_t> pbeg(static_cast<size_t>(n) + 1, 0);
  for (size_t k = 0; k < np; ++k) pbeg[static_cast<size_t>(g.atom[k]) + 1] = k + 1;
  for (int i = 1; i <= n; ++i) pbeg[static_cast<size_t>(i)] = std::max(pbeg[static_cast<size_t>(i)], pbeg[static_cast<size_t>(i) - 1]);

  using ShellM = std::vector<std::array<M3, kMaxShell>>;
  using ShellV = std::vector<std::array<V3, kMaxShell>>;
  using ShellS = std::vector<std::array<double, kMaxShell>>;
  const size_t un = static_cast<size_t>(n);
  std::vector<int> mshell(un, 0);
  ShellS shpop(un);
  ShellM shalpha(un);
  ShellV shbeta(un), shbeta_rot(un);
  for (auto& p : shpop) p.fill(0.0);
  for (auto& a : shalpha)
    for (auto& m : a) m = M3{};
  for (auto& b : shbeta) b.fill(V3{});
  for (auto& b : shbeta_rot) b.fill(V3{});

  if (opts.embis_init_mpl.empty()) {
    // frj.f90:4089-4290
    for (int i = 0; i < n; ++i) {
      const size_t ui = static_cast<size_t>(i);
      const int z = w.atoms[ui].Z;
      auto diag = [&](int sh, double v, bool set33 = true) {
        shalpha[ui][static_cast<size_t>(sh)][0][0] = v;
        shalpha[ui][static_cast<size_t>(sh)][1][1] = v;
        if (set33) shalpha[ui][static_cast<size_t>(sh)][2][2] = v;
      };
      const double z2 = (2.0 * z) * (2.0 * z);
      auto& p = shpop[ui];
      if (z == 0) {
        ignorefar = false;
        mshell[ui] = 1;
        diag(0, 1.0);
        p[0] = 1e-2;
      } else if (z <= 2) {
        mshell[ui] = 1;
        diag(0, z2);
        p[0] = z;
      } else if (z <= 10) {
        mshell[ui] = 2;
        diag(0, z2);
        diag(1, (2.0) * (2.0));
        p[0] = 2;
        p[1] = z - 2;
      } else if (z <= 18) {
        mshell[ui] = 3;
        diag(0, z2);
        const double t = 2.0 * std::sqrt(static_cast<double>(z));
        diag(1, t * t);
        diag(2, (2.0) * (2.0));
        p[0] = 2;
        p[1] = 8;
        p[2] = z - 10;
      } else {
        const int ms = z <= 36 ? 4 : (z <= 54 ? 5 : 6);
        mshell[ui] = ms;
        diag(0, z2);
        // Z > 54: the original assigns (2,2) twice and never (3,3) for shells 2..ms-1 (frj.f90:4263-4265)
        for (int sh = 2; sh <= ms - 1; ++sh) {
          const double t = 2.0 * std::pow(static_cast<double>(z), 1 - static_cast<double>(sh - 1) / (ms - 1));
          diag(sh - 1, t * t, z <= 54);
        }
        diag(ms - 1, (2.0) * (2.0));
        const double core[5] = {2, 8, 8, 18, 18};
        for (int sh = 0; sh < ms - 1; ++sh) p[static_cast<size_t>(sh)] = core[sh];
        p[static_cast<size_t>(ms - 1)] = z - (ms == 4 ? 18 : (ms == 5 ? 36 : 54));
      }
    }
  } else {
    // menu -3: read the alpha table of an .embis_mpl file (frj.f90:4292-4324)
    std::ifstream in(opts.embis_init_mpl);
    if (!in) throw std::runtime_error("cannot open " + opts.embis_init_mpl);
    std::string line;
    bool found = false;
    while (std::getline(in, line))
      if (line.find("Atom  Number Shell   Npop           Alpha: xx xy xz yy yz zz") != std::string::npos) {
        found = true;
        break;
      }
    if (!found) throw std::runtime_error("reached the end");
    std::string navn;
    int nummer = 0, skal = 0;
    double N = 0, xx = 0, xy = 0, xz = 0, yy = 0, yz = 0, zz = 0, iso = 0, an = 0, siso = 0;
    while (in >> navn >> nummer >> skal >> N >> xx >> xy >> xz >> yy >> yz >> zz >> iso >> an >> siso) {
      const size_t ua = static_cast<size_t>(nummer - 1), us = static_cast<size_t>(skal - 1);
      shpop[ua][us] = N;
      mshell[ua] = skal;
      M3& A = shalpha[ua][us];
      A[0][0] = xx;
      A[1][1] = yy;
      A[2][2] = zz;
      A[0][1] = A[1][0] = xy;
      A[0][2] = A[2][0] = xz;
      A[1][2] = A[2][1] = yz;
    }
  }
  auto far = [&](int j, double dis2) { return ignorefar && dis2 > rhocutsqr[static_cast<size_t>(w.atoms[static_cast<size_t>(j)].Z)]; };
  auto nucz = [&](int i) {
    return w.atoms[static_cast<size_t>(i)].nuclear_charge +
           (w.edf_core_electrons.empty() ? 0.0 : static_cast<double>(w.edf_core_electrons[static_cast<size_t>(i)]));
  };

  rep << " \n Performing AEMBIS iterations to refine atomic spaces...\n";
  CmbisResult res;
  Eigen::VectorXd charge = Eigen::VectorXd::Zero(n), lastcharge = Eigen::VectorXd::Zero(n);
  bool lmult = false, h_above_1 = false;
  ShellMpl sm;
  Eigen::VectorXd atomvolume(n);
  Eigen::MatrixXd bondorder(n, n);
  double dsinfo = 0.0, varmax = 0.0, varsig = 0.0;
  const Flags allf{true, true, true, true, true, true, true, true, true, true};
  ShellS rho0sh(un), shpopnew(un), pref(un);
  ShellM shsignew(un), shalphanew(un);
  ShellV K1(un), shbetanew(un), shbetanew_xyz(un);
  for (int icyc = 1; icyc <= maxcyc; ++icyc) {
    if (opts.print_intermediate) rep << " \n";
    if (icyc == 1)
      rep << " Cycle" << I(icyc, 5) << "\n";
    else
      rep << " Cycle" << I(icyc, 5) << "   Maximum change:" << F(shellconv ? varsig : varmax, 12, 8) << "\n";
    for (int i = 0; i < n; ++i) {
      const size_t ui = static_cast<size_t>(i);
      shpopnew[ui].fill(0.0);
      for (auto& m : shsignew[ui]) m = M3{};
      for (auto& m : shalphanew[ui]) m = M3{};
      shbetanew[ui].fill(V3{});
      K1[ui].fill(V3{});
      // Point-independent factor of Eq. 7: shpop*sqrt(det)/8/pi*(1-h)**2 (evaluated left to right as in the original)
      for (int sh = 0; sh < mshell[ui]; ++sh) {
        const size_t us = static_cast<size_t>(sh);
        const M3& A = shalpha[ui][us];
        const double det = detmat3(A);
        const M3 inv = invmat3(A);
        const V3& b = shbeta[ui][us];
        const double h = dot3(b, matvec(inv, b));
        const double q = (1 - h) * (1 - h);
        pref[ui][us] = shpop[ui][us] * std::sqrt(det) / 8 / kPi * q;
      }
    }
    sm.reset(n);
    dsinfo = 0.0;
    atomvolume.setZero();
    bondorder.setZero();
    for (int ia = 0; ia < n; ++ia)
      for (size_t k = pbeg[static_cast<size_t>(ia)]; k < pbeg[static_cast<size_t>(ia) + 1]; ++k) {
        const Vec3& pt = g.pts[k];
        for (auto& r : rho0sh) r.fill(0.0);
        double rho0 = 0.0;
        for (int j = 0; j < n; ++j) {
          const size_t uj = static_cast<size_t>(j);
          const Vec3& c = w.atoms[uj].xyz_bohr;
          const double dx = pt[0] - c[0], dy = pt[1] - c[1], dz = pt[2] - c[2];
          const double dis2 = dx * dx + dy * dy + dz * dz;
          if (far(j, dis2)) continue;
          const V3 xyz{dx, dy, dz};
          for (int sh = 0; sh < mshell[uj]; ++sh) {
            const size_t us = static_cast<size_t>(sh);
            const double gg = dot3(xyz, matvec(shalpha[uj][us], xyz));
            const double rbeta = dot3(xyz, shbeta[uj][us]);
            double tmp = pref[uj][us] * std::exp(-std::sqrt(gg) + rbeta);
            if (tmp < dencut) tmp = 0;
            rho0sh[uj][us] = tmp;
            rho0 = rho0 + tmp;
          }
        }
        const double tmpden = tmpdens[k];
        if (!(rho0 > 0 && tmpden > eps)) continue;
        for (int j = 0; j < n; ++j) {
          const size_t uj = static_cast<size_t>(j);
          const Vec3& c = w.atoms[uj].xyz_bohr;
          const double dx = pt[0] - c[0], dy = pt[1] - c[1], dz = pt[2] - c[2];
          const double dis2 = dx * dx + dy * dy + dz * dz;
          if (far(j, dis2)) continue;
          const double dis = std::sqrt(dis2);
          const double dis3 = dis * dis2;
          const V3 xyz{dx, dy, dz};
          double dstmp = 0.0;
          for (int sh = 0; sh < mshell[uj]; ++sh) {
            const size_t us = static_cast<size_t>(sh);
            const double gg = dot3(xyz, matvec(shalpha[uj][us], xyz));
            const double r0 = rho0sh[uj][us];
            shpopnew[uj][us] = shpopnew[uj][us] + tmpden * r0 / rho0;
            const double sg = std::sqrt(gg);
            M3& S = shsignew[uj][us];
            S[0][0] = S[0][0] + tmpden * r0 / rho0 * (dx * dx) / sg;
            S[1][1] = S[1][1] + tmpden * r0 / rho0 * (dy * dy) / sg;
            S[2][2] = S[2][2] + tmpden * r0 / rho0 * (dz * dz) / sg;
            S[0][1] = S[0][1] + tmpden * r0 / rho0 * (dx * dy) / sg;
            S[0][2] = S[0][2] + tmpden * r0 / rho0 * (dx * dz) / sg;
            S[1][2] = S[1][2] + tmpden * r0 / rho0 * (dy * dz) / sg;
            S[1][0] = S[0][1];
            S[2][0] = S[0][2];
            S[2][1] = S[1][2];
            V3& kk = K1[uj][us];
            kk[0] = kk[0] + tmpden * r0 / rho0 * (dx);
            kk[1] = kk[1] + tmpden * r0 / rho0 * (dy);
            kk[2] = kk[2] + tmpden * r0 / rho0 * (dz);
            dstmp = dstmp + r0;
            const double wtmp = tmpden * r0 / rho0;
            atomvolume[j] += dis3 * wtmp;
            sm.chg[uj][us] += wtmp;
            if (lmult) makempole(sm, sh, j, dx, dy, dz, wtmp, lmult, allf);
            for (int ka = 0; ka < n; ++ka)
              for (int ks = 0; ks < mshell[static_cast<size_t>(ka)]; ++ks) {
                const double wj = r0 / rho0;
                const double wk = rho0sh[static_cast<size_t>(ka)][static_cast<size_t>(ks)] / rho0;
                bondorder(j, ka) += wj * wk * tmpden;
              }
          }
          if (dstmp > 1.0e-10) {
            const double rho1 = tmpden * dstmp / rho0;
            const double rho2 = dstmp * g.w_grid[k] * g.w_becke[k];
            dsinfo = dsinfo + rho1 * std::log(rho1 / rho2);
          }
        }
      }
    // New alphas and betas (Eq. 72 of the AEMBIS paper, frj.f90:4652-4721)
    for (int i = 0; i < n; ++i)
      for (int sh = 0; sh < mshell[static_cast<size_t>(i)]; ++sh) {
        const size_t ui = static_cast<size_t>(i), us = static_cast<size_t>(sh);
        const M3 inv = invmat3(shalpha[ui][us]);
        const V3& b = shbeta[ui][us];
        const double h = dot3(b, matvec(inv, b));
        h_above_1 = (h > 1 || h < 0);
        const double pp = shpopnew[ui][us];
        const V3& kk = K1[ui][us];
        M3& An = shalphanew[ui][us];
        const M3& S = shsignew[ui][us];
        if (pp > 0)
          for (int r = 0; r < 3; ++r)
            for (int c = 0; c < 3; ++c) An[r][c] = S[r][c] - (1 - h) / 4 / pp * kk[r] * kk[c];
        for (int r = 0; r < 3; ++r)
          for (int c = 0; c < 3; ++c) An[r][c] = An[r][c] / pp;
        An = invmat3(An);
        M3 ev = An, vec{};
        diagsymat3(ev, vec);
        V3 cb;
        for (int r = 0; r < 3; ++r) cb[r] = (1 - h) / 4 / pp * kk[r];
        V3 rot = matTvec(vec, cb);
        rot = matvec(ev, rot);
        shbetanew[ui][us] = rot;
        shbetanew_xyz[ui][us] = matvec(vec, rot);
      }
    for (int i = 0; i < n; ++i) {
      double tmppop = 0.0;
      for (int sh = 0; sh < mshell[static_cast<size_t>(i)]; ++sh) tmppop += shpopnew[static_cast<size_t>(i)][static_cast<size_t>(sh)];
      charge[i] = nucz(i) - tmppop;
      if (opts.print_intermediate)
        rep << I(i + 1, 5) << "(" << A2(w.atoms[static_cast<size_t>(i)].symbol) << ")   charge:" << F(charge[i], 12, 6) << "\n";
    }
    varmax = (charge - lastcharge).cwiseAbs().maxCoeff();
    varsig = 0.0;
    for (int i = 0; i < n; ++i)
      for (int sh = 0; sh < kMaxShell; ++sh)
        for (int r = 0; r < 3; ++r)
          for (int c = 0; c < 3; ++c)
            varsig = std::max(varsig, std::abs(shalphanew[static_cast<size_t>(i)][static_cast<size_t>(sh)][r][c] -
                                               shalpha[static_cast<size_t>(i)][static_cast<size_t>(sh)][r][c]));
    if (varmax < 10.0 * crit && !shellconv) lmult = true;
    if (varsig < 10.0 * crit && shellconv) lmult = true;
    if (varmax < 1.0e-4 && !shellconv) lmult = true;
    if (varsig < 1.0e-4 && shellconv) lmult = true;
    res.cycles = icyc;
    if (icyc == maxcyc) {
      rep << " \n Convergence failed within" << I(maxcyc, 4) << " cycles!\n";
      break;
    }
    if (varmax < crit && !shellconv) {
      rep << " \n All atomic charges have converged to criterion of" << F(crit, 10, 6) << "\n";
      res.converged = true;
      break;
    }
    if (varsig < crit && shellconv) {
      rep << " \n All atomic shell alphas have converged to criterion of" << F(crit, 10, 6) << "\n";
      res.converged = true;
      break;
    }
    if (h_above_1) {
      rep << " Program stopped due to beta^t alpha^-1 beta > 1\n";
      break;
    }
    lastcharge = charge;
    shpop = shpopnew;
    shalpha = shalphanew;
    shbeta = shbetanew_xyz;
    shbeta_rot = shbetanew;
  }

  auto lab = [&](int i) { return I(i + 1, 5) + "(" + A2(w.atoms[static_cast<size_t>(i)].symbol) + ")"; };
  rep << " Sum of all raw charges:" << F(charge.sum(), 14, 8) << "\n";
  rep << " \n Final atomic charges:\n";
  for (int i = 0; i < n; ++i)
    rep << " Atom" << I(i + 1, 5) << "(" << A2(w.atoms[static_cast<size_t>(i)].symbol) << "): " << F(charge[i], 14, 8) << "\n";
  rep << "  \n  Atomic volumes, defined as Int(r^3*rho), in au\n";
  for (int i = 0; i < n; ++i) rep << I(i + 1, 5) << F(atomvolume[i], 12, 6) << "\n";
  rep << "  \n  Bond order matrix, only values larger than 0.05 are printed\n";
  for (int i = 0; i < n - 1; ++i)
    for (int j = i + 1; j < n; ++j)
      if (bondorder(i, j) > 0.05) rep << I(i + 1, 5) << I(j + 1, 5) << F(bondorder(i, j), 12, 4) << "\n";
  if (opts.print_shells) {
    // AEMBIS also prints shsig(ish,iatm,1,1) and its inverse, an array it never assigns; only populations are printed.
    rep << " \n Population of each shell\n";
    for (int i = 0; i < n; ++i) {
      rep << lab(i) << ":";
      for (int sh = 0; sh < mshell[static_cast<size_t>(i)]; ++sh) rep << F(shpop[static_cast<size_t>(i)][static_cast<size_t>(sh)], 12, 6);
      rep << "\n";
    }
  }
  rep << " \n Alpha matrix of each shell (Bohr^-2)\n";
  for (int i = 0; i < n; ++i)
    for (int sh = 0; sh < mshell[static_cast<size_t>(i)]; ++sh) {
      rep << lab(i) << " Shell" << I(sh + 1, 2) << ":\n";
      const M3& A = shalpha[static_cast<size_t>(i)][static_cast<size_t>(sh)];
      for (int r = 0; r < 3; ++r) rep << "            " << F(A[r][0], 12, 6) << F(A[r][1], 12, 6) << F(A[r][2], 12, 6) << "\n";
    }
  rep << " \n Beta vector of each shell (Bohr^-1)\n";
  for (int i = 0; i < n; ++i)
    for (int sh = 0; sh < mshell[static_cast<size_t>(i)]; ++sh) {
      const V3& b = shbeta_rot[static_cast<size_t>(i)][static_cast<size_t>(sh)];
      rep << lab(i) << " Shell" << I(sh + 1, 2) << ":" << F(b[0], 12, 6) << F(b[1], 12, 6) << F(b[2], 12, 6) << "\n";
    }
  rep << " \n (betaT alpha-1 beta) of each shell\n";
  for (int i = 0; i < n; ++i)
    for (int sh = 0; sh < mshell[static_cast<size_t>(i)]; ++sh) {
      const size_t ui = static_cast<size_t>(i), us = static_cast<size_t>(sh);
      const M3 inv = invmat3(shalpha[ui][us]);
      rep << lab(i) << " Shell" << I(sh + 1, 2) << ":" << F(dot3(shbeta[ui][us], matvec(inv, shbeta[ui][us])), 12, 6) << "\n";
    }

  res.charge = charge;
  res.atomic_volume = atomvolume;
  res.bond_order = bondorder;
  res.dsinfo = dsinfo;
  res.shell_pop.resize(un);
  res.shell_alpha.resize(un);
  res.shell_beta.resize(un);
  res.shell_beta_rot.resize(un);
  for (size_t i = 0; i < un; ++i)
    for (int sh = 0; sh < mshell[i]; ++sh) {
      const size_t us = static_cast<size_t>(sh);
      res.shell_pop[i].push_back(shpop[i][us]);
      std::array<double, 9> a9{};
      for (int r = 0; r < 3; ++r)
        for (int c = 0; c < 3; ++c) a9[static_cast<size_t>(3 * r + c)] = shalpha[i][us][r][c];
      res.shell_alpha[i].push_back(a9);
      res.shell_beta[i].push_back(shbeta[i][us]);
      res.shell_beta_rot[i].push_back(shbeta_rot[i][us]);
    }
  const MolecularMultipoles ex = molecular_multipoles_frj(w);
  res.exact = ex;
  rep << " \n MBIS dS-Info = " << F(dsinfo, 15, 8) << "\n";
  rep << "  \n  MBIS multipole moments up to rank 4\n  \n";
  const MbisMultipoles mp = condensempl(w, mshell, sm);
  res.mpl = mp;
  rep << mpl_print(w, mp, ex);
  {
    Shell9 a9(un);
    Shell3 b(un), br(un);
    for (size_t i = 0; i < un; ++i)
      for (int sh = 0; sh < kMaxShell; ++sh) {
        const size_t us = static_cast<size_t>(sh);
        for (int r = 0; r < 3; ++r)
          for (int c = 0; c < 3; ++c) a9[i][us][static_cast<size_t>(3 * r + c)] = shalpha[i][us][r][c];
        b[i][us] = shbeta[i][us];
        br[i][us] = shbeta_rot[i][us];
      }
    res.mpl_file = mpl_file_text(w, mshell, shpop, nullptr, &a9, &b, &br, mp, ex, dsinfo);
  }
  res.report = rep.str();
  return res;
}

}  // namespace openmtf

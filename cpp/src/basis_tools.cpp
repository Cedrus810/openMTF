// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
// Transcription of Multiwfn sub.f90 `normgau` and `gensphcartab`; indices below are Multiwfn's 1-based (row, col).
#include "basis_tools.hpp"

#include <cmath>
#include <stdexcept>

#include "openmtf/gtf.hpp"

namespace openmtf::detail {

namespace {
constexpr double kPi = 3.141592653589793;  // Multiwfn define.f90 pi
long ft(int i) {                           // Multiwfn util.f90 ft (integer factorial)
  long f = 1;
  for (int j = 2; j <= i; ++j) f *= j;
  return f;
}
double ipow(double x, int n) {
  double r = 1.0;
  for (int i = 0; i < n; ++i) r *= x;
  return r;
}
}  // namespace

double normgau(int type, double exp) {
  const GtfPowers p = gtf_powers(type);
  const double num = ipow(8 * exp, p.l()) * static_cast<double>(ft(p.ix) * ft(p.iy) * ft(p.iz));
  const double den = static_cast<double>(ft(2 * p.ix) * ft(2 * p.iy) * ft(2 * p.iz));
  return std::pow(2 * exp / kPi, 0.75) * std::sqrt(num / den);
}

const std::vector<int>& fch_cartesian_types(int l) {
  static const std::vector<int> t[6] = {
      {1},
      {2, 3, 4},
      {5, 6, 7, 8, 9, 10},
      {11, 12, 13, 17, 14, 15, 18, 19, 16, 20},
      {21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35},
      {36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48, 49, 50, 51, 52, 53, 54, 55, 56}};
  if (l < 0 || l > 5) throw std::out_of_range("shell l must be 0..5");
  return t[l];
}

const std::vector<int>& molden_cartesian_types(int l) {
  static const std::vector<int> g = {35, 25, 21, 34, 33, 29, 24, 26, 22, 32, 30, 23, 31, 28, 27};
  if (l == 4) return g;
  return fch_cartesian_types(l);  // s p d f h identical to the .fch table
}

namespace {
void genn1n2nf(int L, int& n1, int& n2, int& nf) {  // Multiwfn sub.f90 genn1n2nf
  static const int t[6][3] = {{3, 3, 1}, {7, 5, 1}, {11, 7, 9}, {15, 9, 225}, {19, 11, 11025}, {23, 13, 893025}};
  if (L < 0 || L > 5) throw std::out_of_range("genn1n2nf: L must be 0..5");
  n1 = t[L][0];
  n2 = t[L][1];
  nf = t[L][2];
}
}  // namespace

double renormgau_orca(double exp, int L) {
  int n1, n2, nf;
  genn1n2nf(L, n1, n2, nf);
  const double pi = std::acos(-1.0);
  return std::sqrt(std::sqrt(static_cast<double>(1L << n1) * std::pow(exp, n2) / (pi * pi * pi * nf)));
}

void renorm_molden_shell(int L, const std::vector<double>& exps, std::vector<double>& coefs) {
  int n1, n2, nf;
  genn1n2nf(L, n1, n2, nf);
  const double pi = std::acos(-1.0);
  const double fc = std::pow(2.0, n1) / (std::pow(pi, 3) * nf);
  const size_t n = exps.size();
  std::vector<double> c(n);
  for (size_t i = 0; i < n; ++i) c[i] = coefs[i] * std::sqrt(std::sqrt(fc * std::pow(exps[i], n2)));
  double facnorm = 0.0;
  for (size_t i = 0; i < n; ++i)
    for (size_t j = 0; j <= i; ++j) {
      const double expavg = (exps[i] + exps[j]) / 2.0;
      double add = c[i] * c[j] / std::sqrt(fc * std::pow(expavg, n2));
      if (i != j) add *= 2;
      facnorm += add;
    }
  if (facnorm > 1e-10) facnorm = 1.0 / std::sqrt(facnorm);
  for (double& x : coefs) x *= facnorm;
}

Eigen::MatrixXd sph_to_cart(int l, int prog) {
  auto S = [](double x) { return std::sqrt(x); };
  if (l == 2) {
    Eigen::MatrixXd m = Eigen::MatrixXd::Zero(6, 5);
    auto set = [&](int r, int c, double v) { m(r - 1, c - 1) = v; };
    set(1, 1, -0.5), set(2, 1, -0.5), set(3, 1, 1.0);
    set(5, 2, 1.0);
    set(6, 3, 1.0);
    set(1, 4, S(3.0) / 2.0), set(2, 4, -S(3.0) / 2.0);
    set(4, 5, 1.0);
    return m;
  }
  if (l == 3) {
    Eigen::MatrixXd m = Eigen::MatrixXd::Zero(10, 7);
    auto set = [&](int r, int c, double v) { m(r - 1, c - 1) = v; };
    set(3, 1, 1.0), set(6, 1, -1.5 / S(5.0)), set(9, 1, -1.5 / S(5.0));
    set(1, 2, -S(3.0 / 8.0)), set(4, 2, -S(3.0 / 40.0)), set(7, 2, S(6.0 / 5.0));
    set(2, 3, -S(3.0 / 8.0)), set(5, 3, -S(3.0 / 40.0)), set(8, 3, S(6.0 / 5.0));
    set(6, 4, S(3.0) / 2.0), set(9, 4, -S(3.0) / 2.0);
    set(10, 5, 1.0);
    set(1, 6, S(5.0 / 8.0)), set(4, 6, -3.0 / S(8.0));
    set(2, 7, -S(5.0 / 8.0)), set(5, 7, 3.0 / S(8.0));
    return m;
  }
  if (l == 4) {
    Eigen::MatrixXd m = Eigen::MatrixXd::Zero(15, 9);
    auto set = [&](int r, int c, double v) { m(r - 1, c - 1) = v; };
    if (prog == 1) {
      set(1, 1, 1.0), set(3, 1, -3.0 * S(3.0 / 35.0)), set(5, 1, 3.0 / 8.0), set(10, 1, -3.0 * S(3.0 / 35.0)),
          set(12, 1, 3.0 / 4.0 * S(3.0 / 35.0)), set(15, 1, 3.0 / 8.0);
      set(6, 2, 2.0 * S(5.0 / 14.0)), set(8, 2, -1.5 / S(14.0)), set(13, 2, -1.5 * S(5.0 / 14.0));
      set(2, 3, 2.0 * S(5.0 / 14.0)), set(4, 3, -1.5 * S(5.0 / 14.0)), set(11, 3, -1.5 / S(14.0));
      set(3, 4, -3.0 * S(3.0 / 28.0)), set(5, 4, S(5.0) / 4.0), set(10, 4, 3.0 * S(3.0 / 28.0)),
          set(15, 4, -S(5.0) / 4.0);
      set(7, 5, 3.0 / S(7.0)), set(9, 5, -S(5.0 / 28.0)), set(14, 5, -S(5.0 / 28.0));
      set(8, 6, -3.0 / S(8.0)), set(13, 6, S(5.0 / 8.0));
      set(4, 7, -S(5.0 / 8.0)), set(11, 7, 3.0 / S(8.0));
      set(5, 8, S(35.0) / 8.0), set(12, 8, -3.0 / 4.0 * S(3.0)), set(15, 8, S(35.0) / 8.0);
      set(9, 9, -S(5.0) / 2.0), set(14, 9, S(5.0) / 2.0);
    } else {
      set(3, 1, 1.0), set(1, 1, 3.0 / 8.0), set(2, 1, 3.0 / 8.0), set(11, 1, -3.0 * S(3.0 / 35.0)),
          set(12, 1, -3.0 * S(3.0 / 35.0)), set(10, 1, 3.0 / 4.0 * S(3.0 / 35.0));
      set(8, 2, 2.0 * S(5.0 / 14.0)), set(5, 2, -1.5 * S(5.0 / 14.0)), set(14, 2, -1.5 / S(14.0));
      set(9, 3, 2.0 * S(5.0 / 14.0)), set(7, 3, -1.5 * S(5.0 / 14.0)), set(13, 3, -1.5 / S(14.0));
      set(11, 4, 3.0 * S(3.0 / 28.0)), set(12, 4, -3.0 * S(3.0 / 28.0)), set(1, 4, -S(5.0) / 4.0),
          set(2, 4, S(5.0) / 4.0);
      set(15, 5, 3.0 / S(7.0)), set(4, 5, -S(5.0 / 28.0)), set(6, 5, -S(5.0 / 28.0));
      set(5, 6, S(5.0 / 8.0)), set(14, 6, -3.0 / S(8.0));
      set(7, 7, -S(5.0 / 8.0)), set(13, 7, 3.0 / S(8.0));
      set(1, 8, S(35.0) / 8.0), set(2, 8, S(35.0) / 8.0), set(10, 8, -3.0 / 4.0 * S(3.0));
      set(4, 9, S(5.0) / 2.0), set(6, 9, -S(5.0) / 2.0);
    }
    return m;
  }
  if (l == 5) {
    Eigen::MatrixXd m = Eigen::MatrixXd::Zero(21, 11);
    auto set = [&](int r, int c, double v) { m(r - 1, c - 1) = v; };
    set(1, 1, 1.0), set(12, 1, -5.0 / S(21.0)), set(3, 1, -5.0 / S(21.0)), set(19, 1, 5.0 / 8.0), set(5, 1, 5.0 / 8.0),
        set(14, 1, S(15.0 / 7.0) / 4.0);
    set(7, 2, S(5.0 / 3.0)), set(16, 2, -3.0 * S(5.0 / 28.0)), set(9, 2, -3.0 / S(28.0)), set(21, 2, S(15.0) / 8.0),
        set(11, 2, S(5.0 / 3.0) / 8.0), set(18, 2, S(5.0 / 7.0) / 4.0);
    set(2, 3, S(5.0 / 3.0)), set(4, 3, -3.0 * S(5.0 / 28.0)), set(13, 3, -3.0 / S(28.0)), set(6, 3, S(15.0) / 8.0),
        set(20, 3, S(5.0 / 3.0) / 8.0), set(15, 3, S(5.0 / 7.0) / 4.0);
    set(12, 4, S(5.0) / 2.0), set(3, 4, -S(5.0) / 2.0), set(19, 4, -S(35.0 / 3.0) / 4.0), set(5, 4, S(35.0 / 3.0) / 4.0);
    set(8, 5, S(5.0 / 3.0)), set(17, 5, -S(5.0 / 12.0)), set(10, 5, -S(5.0 / 12.0));
    set(16, 6, S(5.0 / 6.0)), set(9, 6, -S(1.5)), set(21, 6, -S(17.5) / 8.0), set(11, 6, S(17.5) / 8.0),
        set(18, 6, S(5.0 / 6.0) / 4.0);
    set(4, 7, -S(5.0 / 6.0)), set(13, 7, S(1.5)), set(20, 7, -S(17.5) / 8.0), set(6, 7, S(17.5) / 8.0),
        set(15, 7, -S(5.0 / 6.0) / 4.0);
    set(19, 8, S(35.0) / 8.0), set(5, 8, S(35.0) / 8.0), set(14, 8, -0.75 * S(3.0));
    set(17, 9, S(5.0) / 2.0), set(10, 9, -S(5.0) / 2.0);
    set(21, 10, 3.0 / 8.0 * S(3.5)), set(11, 10, 5.0 / 8.0 * S(3.5)), set(18, 10, -1.25 * S(1.5));
    set(6, 11, 3.0 / 8.0 * S(3.5)), set(20, 11, 5.0 / 8.0 * S(3.5)), set(15, 11, -1.25 * S(1.5));
    return m;
  }
  throw std::out_of_range("sph_to_cart: l must be 2..5");
}

}  // namespace openmtf::detail

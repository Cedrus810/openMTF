// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161,
// 082503 (2024).
//
// Main menu 24 -> 2: hyper_polar.f90 SOS. The nested sums over states of the original (n^3 for gamma, n^4 for delta)
// are evaluated as products of matrices and vectors, n^2. Corrected bug of the original: in the table of option 20 the
// "Tot" of the dipole variation was |dx+dy+dz| instead of the norm.
#include <algorithm>
#include <cmath>
#include <fstream>
#include <numeric>
#include <stdexcept>

#include "fortran_fmt.hpp"
#include "fortran_io.hpp"
#include "openmtf/errors.hpp"
#include "openmtf/polar.hpp"

namespace openmtf {
namespace {

using detail::fmt_1PE;
using detail::fmt_F;
using detail::fmt_I;
using Eigen::ArrayXd;

constexpr double kAu2Ev = 27.2113838, kAu2Debye = 2.5417462, kEvNm = 1239.842;
constexpr char kAxis[] = "XYZ";
size_t U(int i) {
  return static_cast<size_t>(i);
}
std::string E14(double x) {
  return fmt_1PE(x, 14, 5, 2);
}

/// The arrays of the sums for the first n states.
struct Sums {
  int n;
  ArrayXd e;
  std::array<Eigen::MatrixXd, 3> m;  ///< <i|r|j> - delta_ij <0|r|0>
  std::array<ArrayXd, 3> g;          ///< <0|r|i>
  Sums(const SosData& d, int nstates, bool pairs) : n(nstates) {
    if (n < 1 || n > d.nstates())
      throw std::invalid_argument("SOS: the number of states must be 1-" + std::to_string(d.nstates()));
    if (pairs && d.only_alpha)
      throw std::invalid_argument(
          "SOS: the file has no transition dipole moments between excited states, only alpha is available");
    e = Eigen::Map<const ArrayXd>(d.energy.data() + 1, n);
    for (size_t k = 0; k < 3; ++k) {
      g[k] = d.dipole[k].row(0).segment(1, n).transpose().array();
      if (!pairs)
        continue;
      m[k] = d.dipole[k].block(1, 1, n, n);
      m[k].diagonal().array() -= d.dipole[k](0, 0);
    }
  }
};

/// Calls f(perm) for all permutations of 0..N-1.
template <size_t N, class F>
void permutations(F f) {
  std::array<size_t, N> p;
  std::iota(p.begin(), p.end(), 0u);
  do
    f(p);
  while (std::next_permutation(p.begin(), p.end()));
}

std::array<double, 3> ground_dipole(const SosData& d) {
  return {d.dipole[0](0, 0), d.dipole[1](0, 0), d.dipole[2](0, 0)};
}

std::vector<double> flat(const Tensor3& t) {
  std::vector<double> v;
  for (const auto& a : t.c)
    for (const auto& b : a.c)
      v.insert(v.end(), b.c.begin(), b.c.end());
  return v;
}
std::vector<double> flat(const Tensor4& t) {
  std::vector<double> v;
  for (const auto& a : t.c) {
    const auto b = flat(a);
    v.insert(v.end(), b.begin(), b.end());
  }
  return v;
}

std::string component_header(int rank, const std::string& first) {
  std::string o = first;
  const int n = rank == 3 ? 27 : 81;
  for (int i = 0; i < n; ++i) {
    std::string l;
    for (int k = 0, x = i; k < rank; ++k, x /= 3)
      l.insert(l.begin(), kAxis[x % 3]);
    o += std::string(5, ' ') + l + std::string(rank == 3 ? 6 : 5, ' ');
  }
  return o + "\n";
}

std::string components(const std::string& lead, const std::vector<double>& v) {
  std::string o = lead;
  for (double x : v)
    o += E14(x);
  return o + "\n";
}

void append(SosScan& s, std::vector<double> row) {
  const Eigen::Index r = s.table.rows();
  s.table.conservativeResize(r + 1, static_cast<Eigen::Index>(row.size()));
  s.table.row(r) = Eigen::Map<const Eigen::RowVectorXd>(row.data(), static_cast<Eigen::Index>(row.size()));
}

std::vector<double> alpha_row(double first, const Tensor2& a) {
  const AlphaSummary s = summarize(a);
  return {first, s.isotropic, s.anisotropy1, s.anisotropy2, a[0][0], a[1][1], a[2][2], a[0][1], a[0][2], a[1][2]};
}

void beta_row(SosScan& s, const SosData& d, const std::string& lead_table, const std::string& lead,
              std::vector<double> first, double w1, double w2, int n) {
  const Tensor3 b = sos_beta(d, w1, w2, n);
  const BetaSummary m = summarize(b, ground_dipole(d));
  const double v[] = {m.x, m.y, m.z, m.magnitude, m.projection, m.parallel, m.parallel_z, m.perpendicular_z};
  s.text += lead_table;
  for (double x : v)
    s.text += E14(x);
  s.text += "\n";
  s.components += components(lead, flat(b));
  first.insert(first.end(), std::begin(v), std::end(v));
  append(s, first);
}

void gamma_row(SosScan& s, const SosData& d, const std::string& lead_table, const std::string& lead,
               std::vector<double> first, const std::array<double, 3>& w, int n) {
  const SosGamma g = sos_gamma(d, w, n);
  const GammaSummary m = summarize(g.total);
  const double v[] = {m.x, m.y, m.z, m.magnitude, m.average1, m.average2};
  s.text += lead_table;
  for (double x : v)
    s.text += E14(x);
  s.text += "\n";
  s.components += components(lead, flat(g.total));
  s.components1 += components(lead, flat(g.part1));
  s.components2 += components(lead, flat(g.part2));
  first.insert(first.end(), std::begin(v), std::end(v));
  append(s, first);
}

std::string vec_line(const std::array<double, 3>& v, int w, int d, const char* total) {
  return " X=" + fmt_F(v[0], w, d) + "  Y=" + fmt_F(v[1], w, d) + "  Z=" + fmt_F(v[2], w, d) + total;
}
double norm(const std::array<double, 3>& v) {
  return std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
}

}  // namespace

SosData read_sos(const std::string& path) {
  std::ifstream f(path);
  if (!f)
    throw ParseError(path, 0, "cannot open file");
  std::vector<std::string> l;
  for (std::string s; std::getline(f, s);)
    l.push_back(s);
  auto find = [&](const std::string& label, size_t from) {
    while (from < l.size() && l[from].find(label) == std::string::npos)
      ++from;
    return from;
  };
  auto fail = [&](size_t i, const std::string& what) { throw ParseError(path, static_cast<long>(i) + 1, what); };
  auto numbers = [&](size_t i, size_t n) {
    std::vector<double> v;
    if (i < l.size())
      for (auto t : detail::tokens(l[i])) {
        double x;
        if (v.size() == n || !detail::parse_fortran_real(t, x))
          break;
        v.push_back(x);
      }
    if (v.size() != n)
      fail(i, "expected " + std::to_string(n) + " numbers");
    return v;
  };
  SosData d;
  auto resize = [&](int n) {
    d.energy.assign(U(n + 1), 0.0);
    for (auto& m : d.dipole)
      m = Eigen::MatrixXd::Zero(n + 1, n + 1);
  };
  if (const size_t g = find("Gaussian, Inc", 0); g < l.size() && g < 100) {
    d.only_alpha = true;
    const size_t start = find("Excitation energies and oscillator strengths:", 0);
    std::vector<size_t> at;
    for (size_t i = find("Excited State", start); i < l.size(); i = find("Excited State", i + 1))
      at.push_back(i);
    const int n = static_cast<int>(at.size());
    if (n == 0)
      fail(l.size(), "cannot find excited states");
    resize(n);
    const size_t t = find("Ground to excited state transition electric dipole moments", 0);
    for (int i = 1; i <= n; ++i) {
      const auto v = numbers(t + 1 + U(i), 4);
      for (size_t k = 0; k < 3; ++k)
        d.dipole[k](0, i) = d.dipole[k](i, 0) = v[k + 1];
    }
    // The energies of the last iteration (#P) have more digits than the final list
    const std::string label = "Excitation Energies [eV] at current iteration:";
    size_t it = find(label, 0);
    for (size_t next = it; next < l.size(); next = find(label, next + 1))
      it = next;
    for (int i = 1; i <= n; ++i) {
      double e = 0;
      if (it < l.size()) {
        const size_t k = it + U(i);
        const auto v = k < l.size() && l[k].size() > 14 ? detail::tokens(std::string_view(l[k]).substr(14))
                                                        : std::vector<std::string_view>{};
        if (v.empty() || !detail::parse_fortran_real(v[0], e))
          fail(k, "cannot read an excitation energy");
      } else {
        const std::string& s = l[at[U(i - 1)]];
        const size_t p = s.find("eV");
        const auto v =
            p != std::string::npos ? detail::tokens(std::string_view(s).substr(0, p)) : std::vector<std::string_view>{};
        if (v.empty() || !detail::parse_fortran_real(v.back(), e))
          fail(at[U(i - 1)], "cannot read an excitation energy");
      }
      d.energy[U(i)] = e / kAu2Ev;
    }
    const size_t m = find("Dipole moment (field-independent basis, Debye)", 0) + 1;
    const auto v = m < l.size() ? detail::tokens(l[m]) : std::vector<std::string_view>{};
    for (size_t k = 0; k < 3; ++k) {
      double x;
      if (v.size() < 6 || !detail::parse_fortran_real(v[2 * k + 1], x))
        fail(m, "cannot read the dipole moment");
      else
        d.dipole[k](0, 0) = x / kAu2Debye;
    }
    return d;
  }
  const int n0 = static_cast<int>(numbers(0, 1)[0]), n = std::abs(n0);
  if (n == 0)
    fail(0, "expected the number of states");
  d.only_alpha = n0 < 0;
  resize(n);
  size_t i = 1;
  for (int s = 1; s <= n; ++s)
    d.energy[U(s)] = numbers(i++, 2)[1] / kAu2Ev;
  for (int a = 0; a <= (d.only_alpha ? 0 : n); ++a)
    for (int b = a; b <= n; ++b) {
      const auto v = numbers(i++, 5);
      for (size_t k = 0; k < 3; ++k)
        d.dipole[k](a, b) = d.dipole[k](b, a) = v[k + 2];
    }
  return d;
}

Tensor2 sos_alpha(const SosData& d, double w, int nstates) {
  const Sums s(d, nstates, false);
  Tensor2 a;
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      a[i][j] = (s.g[U(i)] * s.g[U(j)] * (1 / (s.e - w) + 1 / (s.e + w))).sum();
  return a;
}

Tensor3 sos_beta(const SosData& d, double w1, double w2, int nstates) {
  const Sums s(d, nstates, true);
  const std::array<double, 3> w{-(w1 + w2), w1, w2};
  Tensor3 b;
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      for (int k = 0; k < 3; ++k) {
        const std::array<size_t, 3> dir{U(i), U(j), U(k)};
        double t = 0;
        permutations<3>([&](const auto& p) {
          const Eigen::VectorXd l = s.g[dir[p[0]]] / (s.e + w[p[0]]), r = s.g[dir[p[2]]] / (s.e - w[p[2]]);
          t = t + l.dot(s.m[dir[p[1]]] * r);
        });
        b[i][j][k] = t;
      }
  return b;
}

SosGamma sos_gamma(const SosData& d, const std::array<double, 3>& f, int nstates) {
  const Sums s(d, nstates, true);
  const std::array<double, 4> w{-(f[0] + f[1] + f[2]), f[0], f[1], f[2]};
  SosGamma g;
  for (int c = 0; c < 81; ++c) {
    const std::array<size_t, 4> dir{U(c / 27), U(c / 9 % 3), U(c / 3 % 3), U(c % 3)};
    double g1 = 0, g2 = 0;
    permutations<4>([&](const auto& p) {
      const ArrayXd &m1 = s.g[dir[p[0]]], &m2 = s.g[dir[p[1]]], &m3 = s.g[dir[p[2]]], &m4 = s.g[dir[p[3]]];
      const double w0 = w[p[0]], w1 = w[p[1]], w2 = w[p[2]], w3 = w[p[3]];
      const Eigen::VectorXd l = m1 / (s.e + w0), r = m4 / (s.e - w3);
      const ArrayXd left = (s.m[dir[p[1]]] * l).array(), right = (s.m[dir[p[2]]] * r).array();
      g1 = g1 + (left * right / (s.e - w2 - w3)).sum();
      g2 = g2 + (m1 * m2 / ((s.e + w0) * (s.e - w1))).sum() * (m3 * m4 / (s.e - w3)).sum();
    });
    const auto [i, j, k, l] = std::array<int, 4>{c / 27, c / 9 % 3, c / 3 % 3, c % 3};
    g.total[i][j][k][l] = g1 - g2;
    g.part1[i][j][k][l] = g1;
    g.part2[i][j][k][l] = -g2;
  }
  return g;
}

Tensor5 sos_delta(const SosData& d, const std::array<double, 4>& f, int nstates) {
  const Sums s(d, nstates, true);
  const std::array<double, 5> w{-(f[0] + f[1] + f[2] + f[3]), f[0], f[1], f[2], f[3]};
  Tensor5 out;
  for (int c = 0; c < 243; ++c) {
    const std::array<int, 5> q{c / 81, c / 27 % 3, c / 9 % 3, c / 3 % 3, c % 3};
    double d1 = 0, d2 = 0, d3 = 0;
    permutations<5>([&](const auto& p) {
      std::array<size_t, 5> dir;
      std::array<double, 5> v;
      for (size_t k = 0; k < 5; ++k)
        dir[k] = U(q[p[k]]), v[k] = w[p[k]];
      const ArrayXd &e = s.e, &a = s.g[dir[0]], &b = s.g[dir[1]], &x = s.g[dir[2]], &y = s.g[dir[4]];
      const Eigen::MatrixXd& m = s.m[dir[3]];
      auto form = [&](const ArrayXd& l, const ArrayXd& r) { return l.matrix().dot(m * r.matrix()); };
      const ArrayXd l1 = (s.m[dir[1]] * (a / (e + v[0])).matrix()).array() / (e + v[0] + v[1]);
      const ArrayXd l2 = (s.m[dir[2]] * l1.matrix()).array() / (e - v[3] - v[4]);
      const ArrayXd r = y / (e - v[4]), xj = x / (e + v[2]);
      d1 = d1 + form(l2, r);
      d2 = d2 + (a * b * (1 / (e + v[0]) + 1 / (e - v[1]))).sum() *
                    (form(xj / (e - v[3] - v[4]), r) + form(xj, r / (e + v[2] + v[3])));
      d3 = d3 + (a * b / ((e + v[0]) * (e - v[1]))).sum() *
                    (form(x / (e - v[3] - v[4]), r) + form(xj, y / (e + v[2] + v[3])));
    });
    out[q[0]][q[1]][q[2]][q[3]][q[4]] = d1 - d2 / 2 - d3 / 2;
  }
  return out;
}

std::string sos_state_list(const SosData& d) {
  std::string o;
  for (int i = 1; i <= d.nstates(); ++i)
    o += " State" + fmt_I(i, 6) + "   Excitation energy:" + fmt_F(d.energy[U(i)], 12, 5) + " a.u." +
         fmt_F(d.energy[U(i)] * kAu2Ev, 14, 6) + " eV\n";
  const auto g = ground_dipole(d);
  o += " There are" + fmt_I(d.nstates(), 6) +
       " excited states\n Dipole moment of ground state contributed by electrons:\n   X=" + fmt_F(g[0], 12, 5) +
       "   Y=" + fmt_F(g[1], 12, 5) + "   Z=" + fmt_F(g[2], 12, 5) + " a.u.\n \n";
  return o + " NOTE: Unless otherwise specified, all units used in this function are a.u.\n";
}

std::string sos_frequency_text(const std::vector<double>& w) {
  std::string o;
  for (size_t i = 0; i < w.size(); ++i) {
    const std::string n = w.size() == 1 ? "w" : "w" + std::to_string(i + 1);
    o += w[i] != 0 ? " Wavelength of " + n + ":" + fmt_F(w[i], 12, 6) + " a.u." +
                         fmt_F(kEvNm / (w[i] * kAu2Ev), 12, 3) + " nm\n"
                   : (w.size() == 1 ? " External field is static\n" : " " + n + " is static\n");
  }
  return o + "\n";
}

std::string sos_alpha_report(const Tensor2& a) {
  const AlphaSummary s = summarize(a);
  std::string o = " Polarizability tensor:\n              1              2              3\n";
  for (int i = 0; i < 3; ++i)
    o += fmt_I(i + 1, 3) + fmt_F(a[i][0], 15, 6) + fmt_F(a[i][1], 15, 6) + fmt_F(a[i][2], 15, 6) + "\n";
  o += " Isotropic average polarizability:" + fmt_F(s.isotropic, 15, 6) +
       "\n Isotropic average polarizability volume:" + fmt_F(s.isotropic * 0.14818470, 15, 6) +
       " Angstrom^3\n Polarizability anisotropy (definition 1):" + fmt_F(s.anisotropy1, 15, 6) + "\n Eigenvalues:";
  for (double e : s.eigenvalues)
    o += fmt_F(e, 15, 6);
  return o + "\n Polarizability anisotropy (definition 2):" + fmt_F(s.anisotropy2, 15, 6) + "\n";
}

std::string sos_beta_report(const Tensor3& b, const std::array<double, 3>& dipole) {
  std::string o = " First hyperpolarizability tensor:\n";
  for (int j = 0; j < 3; ++j)
    for (int k = 0; k < 3; ++k) {
      for (int i = 0; i < 3; ++i)
        o += std::string("  ") + kAxis[i] + kAxis[j] + kAxis[k] + "=" + fmt_F(b[i][j][k], 17, 5) + "  ";
      o += "\n";
    }
  const BetaSummary s = summarize(b, dipole);
  auto v = [](double x) { return fmt_F(x, 17, 5); };
  o += "\n Beta_X:" + v(s.x) + "  Beta_Y:" + v(s.y) + "  Beta_Z:" + v(s.z) + "\n Magnitude of beta:" + v(s.magnitude) +
       "\n";
  return o + " Projection of beta on dipole moment:" + v(s.projection) + "\n Beta ||     :" + v(s.parallel) +
         "\n Beta ||(z)  :" + v(s.parallel_z) + "\n Beta _|_(z) :" + v(s.perpendicular_z) + "\n";
}

std::string sos_gamma_report(const Tensor4& g) {
  std::string o = " Second hyperpolarizability tensor:\n";
  for (int j = 0; j < 3; ++j)
    for (int k = 0; k < 3; ++k)
      for (int l = 0; l < 3; ++l) {
        for (int i = 0; i < 3; ++i)
          o += std::string("  ") + kAxis[i] + kAxis[j] + kAxis[k] + kAxis[l] + "=" + E14(g[i][j][k][l]) + "  ";
        o += "\n";
      }
  const GammaSummary s = summarize(g);
  return o + "\n Gamma_X:" + E14(s.x) + "  Gamma_Y:" + E14(s.y) + "  Gamma_Z:" + E14(s.z) +
         "\n Magnitude of gamma:" + E14(s.magnitude) +
         "\n Average of gamma (definition 1), gamma ||:" + E14(s.average1) +
         "\n Average of gamma (definition 2):" + E14(s.average2) + "\n gamma _|_:" + E14(s.perpendicular) + "\n";
}

std::string sos_delta_report(const Tensor5& t) {
  std::string o = " Third hyperpolarizability tensor:\n";
  for (int c = 0; c < 81; ++c) {
    const std::array<int, 4> q{c / 27, c / 9 % 3, c / 3 % 3, c % 3};
    for (int i = 0; i < 3; ++i)
      o += std::string("  ") + kAxis[i] + kAxis[q[0]] + kAxis[q[1]] + kAxis[q[2]] + kAxis[q[3]] + "=" +
           E14(t[i][q[0]][q[1]][q[2]][q[3]]) + "  ";
    o += "\n";
  }
  return o;
}

SosScan sos_scan_alpha_states(const SosData& d, double w) {
  SosScan s;
  for (int n = 1; n <= d.nstates(); ++n) {
    const auto r = alpha_row(n, sos_alpha(d, w, n));
    s.text += fmt_I(n, 6);
    for (size_t k = 1; k < r.size(); ++k)
      s.text += fmt_F(r[k], 15, 6);
    s.text += "\n";
    append(s, r);
  }
  return s;
}

SosScan sos_scan_alpha_frequency(const SosData& d, double from, double to, double step) {
  if (!(step > 0) || to < from)
    throw std::invalid_argument("SOS: the frequency range needs from <= to and a positive step");
  SosScan s;
  for (double w = from;;) {
    const auto r = alpha_row(w, sos_alpha(d, w, d.nstates()));
    s.text += fmt_F(w, 12, 6);
    for (size_t k = 1; k < r.size(); ++k)
      s.text += E14(r[k]);
    s.text += "\n";
    append(s, r);
    w = w + step;
    if (w > to)
      break;
  }
  return s;
}

SosScan sos_scan_beta_states(const SosData& d, double w1, double w2) {
  SosScan s;
  s.components = component_header(3, "  N_states ");
  for (int n = 1; n <= d.nstates(); ++n)
    beta_row(s, d, fmt_I(n, 6), fmt_I(n, 10), {static_cast<double>(n)}, w1, w2, n);
  return s;
}

SosScan sos_scan_beta_frequency(const SosData& d, const std::vector<std::vector<double>>& w) {
  SosScan s;
  s.components = component_header(3, "    Freq. 1     Freq. 2  ");
  for (const auto& f : w) {
    if (f.size() != 2)
      throw std::invalid_argument("SOS: beta needs two frequencies per line");
    const std::string lead = fmt_F(f[0], 12, 6) + fmt_F(f[1], 12, 6);
    beta_row(s, d, lead, lead, f, f[0], f[1], d.nstates());
  }
  return s;
}

SosScan sos_scan_gamma_states(const SosData& d, const std::array<double, 3>& w, int max_states, int step) {
  if (step < 1)
    throw std::invalid_argument("SOS: the step of the number of states must be positive");
  SosScan s;
  s.components = s.components1 = s.components2 = component_header(4, "  N_states ");
  for (int n = 1; n <= std::min(max_states, d.nstates()); n += step)
    gamma_row(s, d, fmt_I(n, 6), fmt_I(n, 10), {static_cast<double>(n)}, w, n);
  return s;
}

SosScan sos_scan_gamma_frequency(const SosData& d, const std::vector<std::vector<double>>& w, int nstates) {
  SosScan s;
  s.components = s.components1 = s.components2 = component_header(4, "     Freq. 1     Freq. 2     Freq. 3 ");
  for (const auto& f : w) {
    if (f.size() != 3)
      throw std::invalid_argument("SOS: gamma needs three frequencies per line");
    const std::string lead = fmt_F(f[0], 12, 6) + fmt_F(f[1], 12, 6) + fmt_F(f[2], 12, 6);
    gamma_row(s, d, lead, lead, f, {f[0], f[1], f[2]}, nstates);
  }
  return s;
}

namespace {
struct Level {
  std::array<double, 3> transition{}, variation{}, beta{};
};
Level level_of(const SosData& d, int s) {
  if (s < 1 || s > d.nstates())
    throw std::invalid_argument("SOS: state index out of range: " + std::to_string(s));
  Level l;
  const double e = d.energy[U(s)];
  for (size_t k = 0; k < 3; ++k) {
    l.transition[k] = d.dipole[k](0, s);
    l.variation[k] = d.dipole[k](s, s) - d.dipole[k](0, 0);
    l.beta[k] = 6 * l.variation[k] * (l.transition[k] * l.transition[k]) / (e * e);
  }
  return l;
}
std::string beta_line(const std::array<double, 3>& b, int d) {
  const int w = d == 4 ? 14 : 13;
  return " XXX=" + fmt_F(b[0], w, d) + "  YYY=" + fmt_F(b[1], w, d) + "  ZZZ=" + fmt_F(b[2], w, d) +
         "  Norm=" + fmt_F(norm(b), w, d) + "\n";
}
}  // namespace

std::string sos_level_table(const SosData& d) {
  if (d.only_alpha)
    throw std::invalid_argument("SOS: the two- and three-level models need the dipole moments of the excited states");
  std::string o =
      " Excitation energy (E), transition electric dipole moment between ground state and excited state, and variation "
      "of dipole moment of "
      "excited states w.r.t. ground state\n                  Trans. dipole moment (a.u.)        Var. dipole moment "
      "(a.u.)\n"
      " State   E(eV)     X       Y       Z      Tot        X       Y       Z      Tot\n";
  for (int i = 1; i <= d.nstates(); ++i) {
    const Level l = level_of(d, i);
    o += fmt_I(i, 5) + fmt_F(d.energy[U(i)] * kAu2Ev, 9, 4);
    for (double x : l.transition)
      o += fmt_F(x, 8, 3);
    o += fmt_F(norm(l.transition), 8, 3) + "  ";
    for (double x : l.variation)
      o += fmt_F(x, 8, 3);
    o += fmt_F(norm(l.variation), 8, 3) + "\n";
  }
  return o + " \n";
}

std::string sos_level_model(const SosData& d, const std::vector<int>& states, bool each) {
  if (d.only_alpha)
    throw std::invalid_argument("SOS: the two- and three-level models need the dipole moments of the excited states");
  if (states.empty() || (!each && states.size() > 2))
    throw std::invalid_argument("SOS: one state, two states or a range is needed");
  std::string o;
  if (each) {
    o = "\n beta evaluated by two-level model: (a.u.)\n";
    for (int s : states)
      o += " #" + fmt_I(s, 5) + ":" + beta_line(level_of(d, s).beta, 2);
    return o;
  }
  o = states.size() == 1 ? " Basic information of selected state:\n" : " Basic information of selected states:\n";
  auto line = [](const std::array<double, 3>& v, double total) {
    return vec_line(v, 12, 6, "  Total=") + fmt_F(total, 12, 6) + "\n";
  };
  for (int s : states) {
    const Level l = level_of(d, s);
    const double e = d.energy[U(s)];
    std::array<double, 3> f{};
    for (size_t k = 0; k < 3; ++k)
      f[k] = 2.0 / 3.0 * e * (l.transition[k] * l.transition[k]);
    const double sq =
        l.transition[0] * l.transition[0] + l.transition[1] * l.transition[1] + l.transition[2] * l.transition[2];
    o += " \n Excited state" + fmt_I(s, 6) + "\n Excitation energy" + fmt_F(e, 12, 6) + " a.u." +
         fmt_F(e * kAu2Ev, 10, 4) + " eV\n";
    o += " Transition dipole moment (a.u.)\n" + line(l.transition, norm(l.transition)) + " Oscillator strength\n" +
         line(f, 2.0 / 3.0 * e * sq) + " Variation of dipole moment (a.u.)\n" + line(l.variation, norm(l.variation));
  }
  if (states.size() == 1)
    return o + "\n beta evaluated by two-level model: (a.u.)\n" + beta_line(level_of(d, states[0]).beta, 4);
  const int a = states[0], b = states[1];
  const Level la = level_of(d, a), lb = level_of(d, b);
  std::array<double, 3> between{}, coupling{}, total{};
  for (size_t k = 0; k < 3; ++k) {
    between[k] = d.dipole[k](a, b);
    coupling[k] = 12 * between[k] * la.transition[k] * lb.transition[k] / (d.energy[U(a)] * d.energy[U(b)]);
    total[k] = la.beta[k] + lb.beta[k] + coupling[k];
  }
  o += "\n Transition dipole moment between states" + fmt_I(a, 6) + " to" + fmt_I(b, 6) + ": (a.u.)\n" +
       line(between, norm(between));
  o += " Individual contribution of excited state" + fmt_I(a, 6) + " to beta: (a.u.)\n" + beta_line(la.beta, 4);
  o += " Individual contribution of excited state" + fmt_I(b, 6) + " to beta: (a.u.)\n" + beta_line(lb.beta, 4);
  o += " Coupling contribution of the two excited states to beta: (a.u.)\n" + beta_line(coupling, 4);
  return o + "\n beta evaluated by three-level model: (a.u.)\n" + beta_line(total, 4);
}

}  // namespace openmtf

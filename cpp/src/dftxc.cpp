// openMTF — independent C++20 implementation; Multiwfn is a compatibility reference.
#include "dftxc.hpp"

#include <cmath>
#include <stdexcept>
#include <string>

namespace openmtf::detail {
namespace {

constexpr double kPi = 3.141592653589793;
constexpr double kTol = 1e-20;  // densities below this count as zero

/// Value, gradient and Hessian with respect to the five inputs.
struct Jet {
  double v = 0;
  std::array<double, 5> g{};
  std::array<std::array<double, 5>, 5> h{};
  Jet() = default;
  Jet(double x) : v(x) {}  // NOLINT: constants mix freely with jets
};

double value(double x) {
  return x;
}
double value(const Jet& x) {
  return x.v;
}

/// f(u) from f, f' and f'' at u
double chain(double, double f, double, double) {
  return f;
}
Jet chain(const Jet& u, double f, double f1, double f2) {
  Jet r(f);
  for (size_t i = 0; i < 5; ++i) {
    r.g[i] = f1 * u.g[i];
    for (size_t j = 0; j < 5; ++j)
      r.h[i][j] = f1 * u.h[i][j] + f2 * u.g[i] * u.g[j];
  }
  return r;
}

Jet operator+(const Jet& a, const Jet& b) {
  Jet r(a.v + b.v);
  for (size_t i = 0; i < 5; ++i) {
    r.g[i] = a.g[i] + b.g[i];
    for (size_t j = 0; j < 5; ++j)
      r.h[i][j] = a.h[i][j] + b.h[i][j];
  }
  return r;
}
Jet operator*(const Jet& a, const Jet& b) {
  Jet r(a.v * b.v);
  for (size_t i = 0; i < 5; ++i) {
    r.g[i] = a.g[i] * b.v + a.v * b.g[i];
    for (size_t j = 0; j < 5; ++j)
      r.h[i][j] = a.h[i][j] * b.v + a.g[i] * b.g[j] + a.g[j] * b.g[i] + a.v * b.h[i][j];
  }
  return r;
}
Jet operator-(const Jet& a) {
  return a * Jet(-1.0);
}
Jet operator-(const Jet& a, const Jet& b) {
  return a + (-b);
}
Jet operator/(const Jet& a, const Jet& b) {
  const double i = 1 / b.v;
  return a * chain(b, i, -i * i, 2 * i * i * i);
}

template <class T>
T exp_(const T& x) {
  const double e = std::exp(value(x));
  return chain(x, e, e, e);
}
template <class T>
T log_(const T& x) {
  const double v = value(x);
  return chain(x, std::log(v), 1 / v, -1 / (v * v));
}
template <class T>
T atan_(const T& x) {
  const double v = value(x), d = 1 / (1 + v * v);
  return chain(x, std::atan(v), d, -2 * v * d * d);
}
/// x^p; an absent spin (exactly zero) contributes neither value nor derivatives
template <class T>
T pow_(const T& x, double p) {
  const double v = value(x);
  if (v <= 0)
    return T(0.0);
  const double f = std::pow(v, p);
  return chain(x, f, p * f / v, p * (p - 1) * f / (v * v));
}
template <class T>
T sqrt_(const T& x) {
  const double v = std::max(value(x), 1e-60), f = std::sqrt(v);
  return chain(x, f, 0.5 / f, -0.25 / (f * v));
}
template <class T>
T sq(const T& x) {
  return x * x;
}
/// sqrt(u) asinh(b sqrt(u)), smooth at u = 0
template <class T>
T x_asinh(const T& u, double b) {
  const double v = value(u);
  if (v * b * b < 1e-7)
    return chain(u, b * v * (1 - b * b * v / 6), b * (1 - b * b * v / 3), -b * b * b / 3);
  const double x = std::sqrt(v), a = std::asinh(b * x), s = std::sqrt(1 + b * b * v);
  const double f1 = a / (2 * x) + b / (2 * s);
  const double f2 = (b / (2 * s * x) - a / (2 * v)) / (2 * x) - b * b * b / (4 * s * s * s);
  return chain(u, x * a, f1, f2);
}

template <class T>
struct Spins {
  T ra, rb, saa, sbb, sab;
  T rho() const {
    return ra + rb;
  }
  T sigma() const {
    return saa + sbb + 2.0 * sab;
  }
  T up() const {
    return 2.0 * ra / rho();
  }  // 1 + zeta
  T down() const {
    return 2.0 * rb / rho();
  }  // 1 - zeta
};

// ---- exchange, spin scaled: E[ra, rb] = sum_s E_s -------------------------------------------------------------------

const double kSlater = 1.5 * std::cbrt(3 / (4 * kPi));  // per spin channel

template <class T, class F>
T exchange(const Spins<T>& s, F&& enhancement) {
  T e(0.0);
  auto add = [&](const T& r, const T& sig) {
    if (value(r) < kTol / 2)
      return;
    const T r43 = pow_(r, 4.0 / 3.0);
    e = e - kSlater * r43 * enhancement(sig / sq(r43));  // argument: x_s^2 = |grad rho_s|^2 / rho_s^(8/3)
  };
  add(s.ra, s.saa);
  add(s.rb, s.sbb);
  return e;
}

// reduced gradient of PBE and PW91: s^2 = x^2 / (4 (6 pi^2)^(2/3))
const double kS2 = 1 / (4 * std::pow(6 * kPi * kPi, 2.0 / 3.0));

template <class T>
T x_lda(const Spins<T>& s) {
  return exchange(s, [](const T&) { return T(1.0); });
}
template <class T>
T x_b88(const Spins<T>& s) {
  return exchange(s, [](const T& x2) { return 1.0 + 0.0042 / kSlater * x2 / (1.0 + 6 * 0.0042 * x_asinh(x2, 1.0)); });
}
template <class T>
T x_pbe(const Spins<T>& s) {
  constexpr double kappa = 0.804, mu = 0.2195149727645171;
  return exchange(s, [=](const T& x2) { return 1.0 + kappa - kappa / (1.0 + mu / kappa * kS2 * x2); });
}
template <class T>
T x_pw91(const Spins<T>& s) {
  return exchange(s, [](const T& x2) {
    const T s2 = kS2 * x2;
    const T a = 1.0 + 0.19645 * x_asinh(s2, 7.7956);
    return (a + (0.2743 - 0.1508 * exp_(-100.0 * s2)) * s2) / (a + 0.004 * s2 * s2);
  });
}

// ---- correlation ---------------------------------------------------------------------------------------------------

template <class T>
T wigner_seitz(const T& rho) {
  return std::cbrt(3 / (4 * kPi)) * pow_(rho, -1.0 / 3.0);
}

const double kFz = 1 / (2 * std::cbrt(2.0) - 2);  // normalization of the interpolation function f(zeta)

template <class T>
T fzeta(const Spins<T>& s) {
  return kFz * (pow_(s.up(), 4.0 / 3.0) + pow_(s.down(), 4.0 / 3.0) - 2.0);
}

struct Pw92 {
  double a, alpha, b1, b2, b3, b4;
};
template <class T>
T pw92_g(const Pw92& c, const T& rs) {
  const T x = sqrt_(rs);
  return -2 * c.a * (1.0 + c.alpha * rs) *
         log_(1.0 + 1.0 / (2 * c.a * (c.b1 * x + c.b2 * rs + c.b3 * rs * x + c.b4 * rs * rs)));
}

/// PW92 correlation energy per electron. PW91 and B97 use the rounded parameters of the paper, PBE the precise ones.
template <class T>
T pw92(const Spins<T>& s, bool precise) {
  const double a0 = precise ? 0.0310907 : 0.031091, a1 = precise ? 0.01554535 : 0.015545,
               aa = precise ? 0.0168869 : 0.016887;
  const double fzz = precise ? 1.709920934161365617563962776245 : 1.709921;
  const T rs = wigner_seitz(s.rho());
  const T e0 = pw92_g(Pw92{a0, 0.21370, 7.5957, 3.5876, 1.6382, 0.49294}, rs);
  const T e1 = pw92_g(Pw92{a1, 0.20548, 14.1189, 6.1977, 3.3662, 0.62517}, rs);
  const T ac = -pw92_g(Pw92{aa, 0.11125, 10.357, 3.6231, 0.88026, 0.49671}, rs);
  const T f = fzeta(s), z = (s.ra - s.rb) / s.rho(), z4 = sq(sq(z));
  return e0 + ac * f / fzz * (1.0 - z4) + (e1 - e0) * f * z4;
}

template <class T>
T vwn_part(double a, double x0, double b, double c, const T& x) {
  const T X = x * x + b * x + c;
  const double X0 = x0 * x0 + b * x0 + c, q = std::sqrt(4 * c - b * b);
  const T at = atan_(q / (2.0 * x + b));
  return a * (log_(x * x / X) + 2 * b / q * at - b * x0 / X0 * (log_(sq(x - x0) / X) + 2 * (b + 2 * x0) / q * at));
}

template <class T>
T c_vwn5(const Spins<T>& s) {
  const T x = sqrt_(wigner_seitz(s.rho()));
  const T p = vwn_part(0.0310907, -0.10498, 3.72744, 12.9352, x);
  const T fe = vwn_part(0.01554535, -0.32500, 7.06042, 18.0578, x);
  const T al = vwn_part(-1 / (6 * kPi * kPi), -0.0047584, 1.13107, 13.0045, x);
  const double fzz = 8 * kFz / 9;
  const T f = fzeta(s), z = (s.ra - s.rb) / s.rho(), z4 = sq(sq(z));
  return s.rho() * (p + al * f / fzz * (1.0 - z4) + (fe - p) * f * z4);
}

/// Gradient coefficient of Rasolt and Geldart, C(rs) - 0.001667
template <class T>
T rasolt_geldart(const T& rs) {
  return 0.001 * (2.568 + 23.266 * rs + 7.389e-3 * rs * rs) /
         (1.0 + 8.723 * rs + 0.472 * rs * rs + 7.389e-2 * rs * rs * rs);
}

template <class T>
T c_p86(const Spins<T>& s) {
  const T rho = s.rho(), rs = wigner_seitz(rho);
  auto pz81 = [&](double g, double b1, double b2, double a, double b, double c, double d) {
    if (value(rs) >= 1)
      return g / (1.0 + b1 * sqrt_(rs) + b2 * rs);
    return a * log_(rs) + b + c * rs * log_(rs) + d * rs;
  };
  const T ep = pz81(-0.1423, 1.0529, 0.3334, 0.0311, -0.048, 0.0020, -0.0116);
  const T ef = pz81(-0.0843, 1.3981, 0.2611, 0.01555, -0.0269, 0.0007, -0.0048);
  const T crs = 0.001667 + rasolt_geldart(rs);
  const T d = std::cbrt(2.0) * sqrt_(pow_(0.5 * s.up(), 5.0 / 3.0) + pow_(0.5 * s.down(), 5.0 / 3.0));
  const T phi = 1.745 * 0.11 * 0.004235 * sqrt_(s.sigma()) / (crs * pow_(rho, 7.0 / 6.0));
  return rho * (ep + fzeta(s) * (ef - ep)) + exp_(-phi) * crs * s.sigma() / (d * pow_(rho, 4.0 / 3.0));
}

template <class T>
T c_lyp(const Spins<T>& s) {
  constexpr double a = 0.04918, b = 0.132, c = 0.2533, d = 0.349;
  const double cf = 0.3 * std::pow(3 * kPi * kPi, 2.0 / 3.0);
  const T rho = s.rho(), r13 = pow_(rho, -1.0 / 3.0), den = 1.0 / (1.0 + d * r13), sigma = s.sigma();
  const T w = exp_(-c * r13) * den * pow_(rho, -11.0 / 3.0), del = c * r13 + d * r13 * den;
  const T rr = s.ra * s.rb;
  const T t1 = std::pow(2.0, 11.0 / 3.0) * cf * (pow_(s.ra, 8.0 / 3.0) + pow_(s.rb, 8.0 / 3.0)) +
               (47.0 / 18 - 7.0 / 18 * del) * sigma - (2.5 - del / 18.0) * (s.saa + s.sbb) -
               (del - 11.0) / 9.0 * (s.ra / rho * s.saa + s.rb / rho * s.sbb);
  const T r2 = 2.0 / 3 * rho * rho;
  return -4 * a * den * rr / rho -
         a * b * w * (rr * t1 - r2 * sigma + (r2 - s.ra * s.ra) * s.sbb + (r2 - s.rb * s.rb) * s.saa);
}

template <class T>
T spin_scaling(const Spins<T>& s) {
  return 0.5 * (pow_(s.up(), 2.0 / 3.0) + pow_(s.down(), 2.0 / 3.0));
}
// t^2 = sigma / (4 phi^2 ks^2 rho^2) = kT2 sigma / (phi^2 rho^(7/3))
const double kT2 = kPi / (16 * std::cbrt(3 * kPi * kPi));

template <class T>
T c_pbe(const Spins<T>& s) {
  constexpr double beta = 0.06672455060314922;
  const double gamma = (1 - std::log(2.0)) / (kPi * kPi);
  const T rho = s.rho(), ec = pw92(s, true), phi = spin_scaling(s), g3 = gamma * phi * phi * phi;
  const T t2 = kT2 * s.sigma() / (phi * phi * pow_(rho, 7.0 / 3.0));
  const T A = beta / gamma / (exp_(-ec / g3) - 1.0), at = A * t2;
  return rho * (ec + g3 * log_(1.0 + beta / gamma * t2 * (1.0 + at) / (1.0 + at + at * at)));
}

template <class T>
T c_pw91(const Spins<T>& s) {
  constexpr double alpha = 0.09, cc0 = 0.004235, cx = -0.001667;
  const double nu = 16 / kPi * std::cbrt(3 * kPi * kPi), beta = nu * cc0;
  const T rho = s.rho(), ec = pw92(s, false), phi = spin_scaling(s), p3 = phi * phi * phi;
  const T t2 = kT2 * s.sigma() / (phi * phi * pow_(rho, 7.0 / 3.0));
  const T A = 2 * alpha / beta / (exp_(-2 * alpha / (beta * beta) * ec / p3) - 1.0), at = A * t2;
  const T h0 = beta * beta / (2 * alpha) * p3 * log_(1.0 + 2 * alpha / beta * t2 * (1.0 + at) / (1.0 + at + at * at));
  const T cc = rasolt_geldart(wigner_seitz(rho)) - cx;
  // 100 (ks/kF)^2 phi^4 t^2
  const T arg = 25 / std::pow(3 * kPi * kPi, 2.0 / 3.0) * phi * phi * s.sigma() / pow_(rho, 8.0 / 3.0);
  const T h1 = nu * (cc - cc0 - 3 * cx / 7) * p3 * t2 * exp_(-arg);
  return rho * (ec + h0 + h1);
}

/// B97 form: power series in u = gamma x^2 / (1 + gamma x^2) for exchange, same-spin and opposite-spin correlation
template <class T, size_t N>
T b97_form(const Spins<T>& s, const std::array<double, N>& cx, const std::array<double, N>& css,
           const std::array<double, N>& cab) {
  auto series = [](const std::array<double, N>& c, double gamma, const T& x2) {
    const T u = gamma * x2 / (1.0 + gamma * x2);
    T sum(c[N - 1]);
    for (size_t i = N - 1; i-- > 0;)
      sum = sum * u + c[i];
    return sum;
  };
  T e = exchange(s, [&](const T& x2) { return series(cx, 0.004, x2); });
  T ec = s.rho() * pw92(s, false), x2avg(0.0);
  auto same = [&](const T& r, const T& sig) {
    if (value(r) < kTol / 2)
      return;
    const T x2 = sig * pow_(r, -8.0 / 3.0);
    const T es = r * pw92(Spins<T>{r, T(0.0), sig, T(0.0), T(0.0)}, false);
    e = e + es * series(css, 0.2, x2);
    ec = ec - es;
    x2avg = x2avg + 0.5 * x2;
  };
  same(s.ra, s.saa);
  same(s.rb, s.sbb);
  if (value(s.ra) < kTol || value(s.rb) < kTol)
    return e;
  return e + ec * series(cab, 0.006, x2avg);
}
template <class T>
T xc_b97(const Spins<T>& s) {
  return b97_form<T, 3>(s, {0.8094, 0.5073, 0.7481}, {0.1737, 2.3487, -2.4868}, {0.9454, 0.7471, -4.5961});
}
template <class T>
T xc_hcth407(const Spins<T>& s) {
  return b97_form<T, 5>(s, {1.08184, -0.518339, 3.42562, -2.62901, 2.28855},
                        {1.18777, -2.40292, 5.61741, -9.17923, 6.24798},
                        {0.589076, 4.42374, -19.2218, 42.5721, -42.0052});
}

template <class T>
T energy(int sel, const Spins<T>& s) {
  switch (sel) {
    case 0:
      return x_lda(s);
    case 1:
      return x_b88(s);
    case 2:
      return x_pbe(s);
    case 3:
      return x_pw91(s);
    case 30:
      return c_vwn5(s);
    case 31:
      return c_p86(s);
    case 32:
      return c_lyp(s);
    case 33:
      return c_pw91(s);
    case 34:
      return c_pbe(s);
    case 70:
      return xc_b97(s);
    case 71:
      return xc_hcth407(s);
    case 80:
      return x_lda(s) + c_vwn5(s);
    case 81:
      return x_b88(s) + c_p86(s);
    case 82:
      return x_b88(s) + c_lyp(s);
    case 83:
      return x_b88(s) + c_pw91(s);
    case 84:
      return x_pbe(s) + c_pbe(s);
    case 85:
      return x_pw91(s) + c_pw91(s);
    default:
      throw std::invalid_argument("unknown exchange-correlation functional " + std::to_string(sel));
  }
}

template <class T, class Make>
Spins<T> spins(const XcInput& in, Make&& make) {
  const bool a = in[0] >= kTol / 2, b = in[1] >= kTol / 2;  // a total above kTol leaves at least one spin
  Spins<T> s;
  s.ra = a ? make(0, in[0]) : T(0.0);
  s.rb = b ? make(1, in[1]) : T(0.0);
  s.saa = a ? make(2, std::max(in[2], 0.0)) : T(0.0);
  s.sbb = b ? make(3, std::max(in[3], 0.0)) : T(0.0);
  s.sab = a && b ? make(4, in[4]) : T(0.0);
  return s;
}

}  // namespace

double own_xc_energy_density(int sel, const XcInput& in) {
  if (in[0] + in[1] <= kTol)
    return 0;
  return energy(sel, spins<double>(in, [](size_t, double v) { return v; }));
}

XcDerivatives own_xc_derivatives(int sel, const XcInput& in) {
  if (in[0] + in[1] <= kTol)
    return {};
  const Jet e = energy(sel, spins<Jet>(in, [](size_t i, double v) {
                         Jet j(v);
                         j.g[i] = 1;
                         return j;
                       }));
  return {e.v, e.g, e.h};
}

}  // namespace openmtf::detail

// The functionals of libxc, which the program uses, against openMTF's own implementations (doc/functionals.md).
#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <random>
#include <stdexcept>

#include "dftxc.hpp"

using namespace openmtf::detail;

namespace {

/// Closed-shell (every fourth) and spin-polarized inputs, densities 1e-6..1e2, |grad rho_s| up to 6 rho_s^(4/3)
XcInput sample(std::mt19937& gen, int n) {
  std::uniform_real_distribution<double> u(0, 1);
  const bool closed = n % 4 == 0;
  const double rho = std::pow(10, -6 + 8 * u(gen)), z = closed ? 0 : 1.8 * u(gen) - 0.9;
  XcInput in{rho * (1 + z) / 2, rho * (1 - z) / 2, 0, 0, 0};
  auto sigma = [&](double r) { return std::pow(6 * u(gen) * std::pow(r, 4.0 / 3.0), 2); };
  in[2] = sigma(in[0]);
  in[3] = closed ? in[2] : sigma(in[1]);
  in[4] = closed ? in[2] : std::sqrt(in[2] * in[3]) * (2 * u(gen) - 1);
  return in;
}

}  // namespace

TEST_CASE("own functionals agree with libxc", "[dftxc]") {
  for (int sel : {0, 1, 2, 3, 30, 31, 32, 34, 70, 71, 80, 81, 82, 84}) {
    const XcFunctional f(sel);
    std::mt19937 gen(1);
    double worst = 0;  // of the value and of the derivatives times the variables, relative to the largest of each kind
    for (int n = 0; n < 1000; ++n) {
      const XcInput in = sample(gen, n);
      const XcDerivatives a = own_xc_derivatives(sel, in), b = f.derivatives(in);
      const double scale[5] = {in[0], in[1], in[2], in[3], std::sqrt(in[2] * in[3])}, e = std::abs(b.value);
      double d1 = 0, m1 = e, d2 = 0, m2 = e;
      for (size_t i = 0; i < 5; ++i) {
        d1 = std::max(d1, std::abs(a.d[i] - b.d[i]) * scale[i]);
        m1 = std::max(m1, std::abs(b.d[i]) * scale[i]);
        for (size_t j = 0; j < 5; ++j) {
          d2 = std::max(d2, std::abs(a.dd[i][j] - b.dd[i][j]) * scale[i] * scale[j]);
          m2 = std::max(m2, std::abs(b.dd[i][j]) * scale[i] * scale[j]);
        }
      }
      worst = std::max(
          {worst, std::abs(a.value - b.value) / e, std::abs(a.value - f.energy_density(in)) / e, d1 / m1, d2 / m2});
    }
    CAPTURE(sel, worst);
    CHECK(worst < 1e-11);  // measured: at most 1.6e-13
  }
}

TEST_CASE("PW91 correlation of libxc lacks the cubic term of the Rasolt-Geldart denominator", "[dftxc]") {
  const double pi = std::acos(-1.0);
  for (int sel : {33, 83, 85}) {
    const XcFunctional f(sel);
    for (double rho : {0.01, 0.1, 1.0, 10.0}) {
      const double g = 2 * std::pow(rho, 4.0 / 3.0), s = g * g / 4;
      const XcInput in{rho / 2, rho / 2, s, s, s};
      const double rs = std::cbrt(3 / (4 * pi * rho)), kf = std::cbrt(3 * pi * pi * rho), ks2 = 4 * kf / pi;
      const double t2 = g * g / (4 * ks2 * rho * rho), nu = 16 / pi * std::cbrt(3 * pi * pi);
      const double num = 1e-3 * (2.568 + 23.266 * rs + 7.389e-3 * rs * rs), den = 1 + 8.723 * rs + 0.472 * rs * rs;
      const double term =
          rho * nu * (num / (den + 7.389e-2 * rs * rs * rs) - num / den) * t2 * std::exp(-100 * ks2 / (kf * kf) * t2);
      const double own = own_xc_energy_density(sel, in);
      CAPTURE(sel, rho);
      CHECK(std::abs(own - f.energy_density(in) - term) < 1e-13 * std::abs(own));
    }
  }
}

TEST_CASE("functionals at the density threshold and unknown functionals", "[dftxc]") {
  for (int sel : {0, 1, 2, 3, 30, 31, 32, 33, 34, 70, 71}) {
    const XcFunctional f(sel);
    CAPTURE(sel);
    CHECK(f.energy_density({4e-21, 4e-21, 0, 0, 0}) == 0);
    for (const XcInput& in :
         {XcInput{9e-21, 9e-21, 1e-39, 1e-39, 1e-39}, XcInput{1e-3, 0, 1e-6, 0, 0}, XcInput{0.3, 0.3, 0, 0, 0}}) {
      CHECK(std::isfinite(f.energy_density(in)));
      const XcDerivatives d = f.derivatives(in);
      CHECK(std::isfinite(d.value));
      for (double x : d.d)
        CHECK(std::isfinite(x));
    }
  }
  CHECK_FALSE(is_xc_functional(4));
  CHECK_THROWS_AS(XcFunctional(4), std::invalid_argument);
}

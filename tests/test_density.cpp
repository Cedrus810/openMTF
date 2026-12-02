// T5 (unit-level only, not parity evidence): analytic gradient/Hessian vs central finite differences,
// plus closed-form checks and the expcutoff screening rule.
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <string>

#include "openmtf/density.hpp"
#include "openmtf/io.hpp"
#include "wfn_writer.hpp"

using namespace openmtf;
static const std::string kTmp = OPENMTF_TEST_TMPDIR;

TEST_CASE("single s GTF: closed form", "[density]") {
  const std::string f = kTmp + "/s.wfn";
  write_wfn(f, {{"H", 0.1, -0.2, 0.3, 1.0}}, {{1, 1, 0.75}}, {{2.0, -0.5, {0.8}}});
  auto w = read_wavefunction(f);
  Vec3 p{0.6, 0.4, -0.5};
  const double dx = 0.5, dy = 0.6, dz = -0.8, rr = dx * dx + dy * dy + dz * dz;
  auto D = density(w, std::span<const Vec3>(&p, 1), 2);
  const double phi = 0.8 * std::exp(-0.75 * rr);
  CHECK(std::abs(D.rho(0) - 2 * phi * phi) <= 1e-15 * 2 * phi * phi);
  CHECK(std::abs(D.grad(0, 0) - 2 * 2 * phi * phi * (-2 * 0.75 * dx)) <= 1e-14);
}

TEST_CASE("analytic derivatives agree with finite differences up to h-type GTFs", "[density]") {
  // two centres, one GTF of every l (wfn types: S=1, P=2..4, D=5..10, F=11..20, G=21..35 wfn order, H=36..56)
  std::vector<TPrim> pr;
  const int types[] = {1, 3, 8, 14, 20, 24, 31, 40, 50, 56};
  for (int c = 1; c <= 2; ++c)
    for (int t : types) pr.push_back({c, t, 0.35 + 0.1 * t / 10.0});
  std::vector<double> c1, c2;
  for (size_t j = 0; j < pr.size(); ++j) {
    c1.push_back(std::sin(1.0 + j));
    c2.push_back(std::cos(2.0 + 0.5 * j));
  }
  const std::string f = kTmp + "/allang.wfn";
  write_wfn(f, {{"C", 0, 0, 0, 6.0}, {"O", 0.3, 0.2, 2.1, 8.0}}, pr, {{2.0, -1.0, c1}, {1.5, -0.5, c2}});
  auto w = read_wavefunction(f);
  EvalOptions opt;
  opt.expcutoff = 1.0;  // no screening, so rho is smooth for FD
  const Vec3 p0{0.37, -0.41, 0.83};
  const double h = 1e-4;
  auto at = [&](Vec3 p) { return density(w, std::span<const Vec3>(&p, 1), 2, opt); };
  auto D = at(p0);
  // central differences: truncation error ~ h^2 * |f'''| ~ 1e-8 relative here; tolerance 1e-6 relative to scale
  for (int a = 0; a < 3; ++a) {
    Vec3 pp = p0, pm = p0;
    pp[static_cast<size_t>(a)] += h;
    pm[static_cast<size_t>(a)] -= h;
    auto Dp = at(pp), Dm = at(pm);
    const double fd_g = (Dp.rho(0) - Dm.rho(0)) / (2 * h);
    CHECK(std::abs(fd_g - D.grad(0, a)) <= 1e-6 * (std::abs(D.grad(0, a)) + std::abs(D.rho(0))));
    for (int b = 0; b < 3; ++b) {
      const double fd_h = (Dp.grad(0, b) - Dm.grad(0, b)) / (2 * h);
      CHECK(std::abs(fd_h - D.hess[0](a, b)) <= 1e-6 * (D.hess[0].norm() + std::abs(D.rho(0))));
    }
  }
  CHECK(std::abs(D.hess[0](0, 1) - D.hess[0](1, 0)) == 0.0);
  // alpha + beta = total
  CHECK(std::abs(D.rho_alpha(0) + D.rho_beta(0) - D.rho(0)) <= 1e-15 * D.rho(0));
}

TEST_CASE("expcutoff skips a GTF when -a r^2 <= cutoff", "[density]") {
  const std::string f = kTmp + "/cut.wfn";
  // orbital 1 = tight GTF only (a = 10), orbital 2 = diffuse GTF only (a = 0.01)
  write_wfn(f, {{"H", 0, 0, 0, 1.0}}, {{1, 1, 10.0}, {1, 1, 0.01}}, {{2.0, -0.5, {1.0, 0.0}}, {0.0, 0.5, {0.0, 1.0}}});
  auto w = read_wavefunction(f);
  const Vec3 pts[2] = {{2.0, 0, 0}, {1.99, 0, 0}};  // -10*4 = -40 -> skipped;  -10*3.9601 > -40 -> kept
  const int orbs[2] = {0, 1};
  auto V = orbital_values(w, pts, orbs);
  CHECK(V(0, 0) == 0.0);
  CHECK(V(1, 0) == std::exp(-10.0 * 1.99 * 1.99));
  CHECK(V(0, 1) == std::exp(-0.01 * 4.0));
  EvalOptions nocut;
  nocut.expcutoff = 1.0;
  auto U = orbital_values(w, pts, orbs, nocut);
  CHECK(U(0, 0) == std::exp(-40.0));
}

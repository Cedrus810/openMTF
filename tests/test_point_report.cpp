#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <string>

#include "openmtf/elements.hpp"
#include "openmtf/io.hpp"
#include "openmtf/point_report.hpp"
#include "wfn_writer.hpp"

using namespace openmtf;
static const std::string kTmp = OPENMTF_TEST_TMPDIR;

TEST_CASE("point report is internally consistent for a one-orbital wavefunction", "[point-report]") {
  const std::string f = kTmp + "/point_report.wfn";
  write_wfn(f, {{"H", 0.1, -0.2, 0.3, 1.0}}, {{1, 1, 0.75}}, {{2.0, -0.5, {0.8}}});
  const auto w = read_wavefunction(f);
  const Vec3 p{0.6, 0.4, -0.5};
  PointReportOptions opt;
  opt.orbital = 1;
  opt.par.orbital = 0;
  const PointReport r = point_report(w, p, opt);

  CHECK(r.has_wavefunction);
  CHECK(r.rho > 0.0);
  CHECK(std::abs(r.rho_alpha + r.rho_beta - r.rho) < 1e-14 * r.rho);
  CHECK(std::abs(r.spin) < 1e-15);
  CHECK(r.selected.grad.norm() > 0.0);
  CHECK(std::abs(r.potential_energy + r.kinetic_k + r.kinetic_g) < 1e-14);
  CHECK(std::abs(r.energy_density + r.kinetic_k) < 1e-14);
  CHECK((r.stress - r.stress.transpose()).norm() < 1e-14);
  CHECK((r.hessian_eigenvectors.transpose() * r.hessian_eigenvectors - Eigen::Matrix3d::Identity()).norm() < 1e-12);
  CHECK((r.selected.hess * r.hessian_eigenvectors - r.hessian_eigenvectors * r.hessian_eigenvalues.asDiagonal()).norm() < 1e-11);

  const std::string text = format_point_report(r, opt);
  CHECK(text.find("Density of all electrons:") != std::string::npos);
  CHECK(text.find("Wavefunction value for orbital       1 :") != std::string::npos);
  CHECK(text.find("Eigenvectors (columns) of Hessian:") != std::string::npos);
  CHECK(text.find("Stress tensor polarizability:") != std::string::npos);

  const auto d = decompose_point(w, p, Func::Rho, {1});
  CHECK(d.contributions.size() == 1);
  CHECK(std::abs(d.contributions[0].value - d.total) < 1e-14 * d.total);
}

TEST_CASE("point report ALIE decomposition and structure-only branch", "[point-report]") {
  const std::string f = kTmp + "/point_report_alie.wfn";
  write_wfn(f, {{"He", 0.0, 0.0, 0.0, 2.0}}, {{1, 1, 1.2}}, {{2.0, -0.5, {0.7}}});
  const auto w = read_wavefunction(f);
  PointReportOptions opt;
  opt.alie_decompose = true;
  const PointReport r = point_report(w, Vec3{0.4, -0.3, 0.2}, opt);
  CHECK(r.alie_orbitals.size() == 1);
  CHECK(std::abs(r.alie_orbitals[0].contribution - r.alie) < 1e-12);
  CHECK(format_point_report(r, opt).find("Contribution of each orbital") != std::string::npos);

  Wavefunction structure;
  structure.format = "xyz";
  structure.atoms = {{2, "He", 2.0, {0.0, 0.0, 0.0}}};
  const PointReport s = point_report(structure, Vec3{0.4, -0.3, 0.2}, opt);
  CHECK_FALSE(s.has_wavefunction);
  CHECK(s.rho > 0.0);
  CHECK(format_point_report(s, opt).find("does not contain wavefunction information") != std::string::npos);
}

TEST_CASE("non-default point report derivative branches agree with finite differences", "[point-report]") {
  const std::string f = kTmp + "/point_report_derivs.wfn";
  write_wfn(f, {{"He", 0.0, 0.0, 0.0, 2.0}}, {{1, 1, 1.2}}, {{2.0, -0.5, {0.7}}});
  const auto w = read_wavefunction(f);
  const Vec3 p{0.4, -0.3, 0.2};
  const double h = 2e-4;
  for (int fn : {2, 3, 9, 10, 11, 13, 24, 25}) {
    PointReportOptions opt;
    opt.iprintfunc = fn;
    opt.par.orbital = 0;
    const PointReport r = point_report(w, p, opt);
    auto val = [&](const Vec3& q) {
      if (fn == 13 || fn == 24) {
        const auto d = density(w, std::span<const Vec3>(&q, 1), 1);
        const double gn = d.grad.row(0).norm();
        return fn == 13 ? 0.161620459673995 * gn / std::pow(d.rho(0), 4.0/3.0)
                        : gn / std::pow(d.rho(0), 1.1);
      }
      return evaluate(w, static_cast<Func>(fn), std::span<const Vec3>(&q, 1), opt.par)(0);
    };
    CHECK(std::abs(r.selected.value - val(p)) < 1e-12 * (1 + std::abs(val(p))));
    for (int a = 0; a < 3; ++a) {
      Vec3 pp = p, pm = p;
      pp[static_cast<size_t>(a)] += h; pm[static_cast<size_t>(a)] -= h;
      double fd = (val(pp) - val(pm)) / (2*h);
      if (fn == 25) fd /= 12.0 * kBohrToAngstrom;  // original uses Angstrom distance and omits the factor 12
      CAPTURE(fn, a, fd, r.selected.grad[a]);
      CHECK(std::abs(fd - r.selected.grad[a]) < 2e-5 * (1 + std::abs(fd)));
    }
  }
}

TEST_CASE("point report orbital derivative block matches density identities", "[point-report]") {
  const std::string f = kTmp + "/point_report_orb.wfn";
  write_wfn(f, {{"He", 0.0, 0.0, 0.0, 2.0}}, {{1, 1, 1.2}}, {{2.0, -0.5, {0.7}}});
  const auto w = read_wavefunction(f);
  const Vec3 p{0.4, -0.3, 0.2};
  PointReportOptions opt;
  opt.iprintfunc = 4;
  opt.orbital = 1;
  opt.par.orbital = 0;
  const PointReport r = point_report(w, p, opt);
  CHECK(std::abs(r.orbital_value - r.selected.value) < 1e-15);
  CHECK(format_point_report(r, opt).find("value of orbital wavefunction") != std::string::npos);
}

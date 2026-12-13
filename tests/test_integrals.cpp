// Integrals: libcint basis-layer overlap vs an independent Obara-Saika overlap of the GTF expansion.
// Uses the Multiwfn example files if OPENMTF_TEST_EXAMPLES points to them (skipped otherwise).
#include <catch2/catch_test_macros.hpp>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <string>

#include "example_guard.hpp"
#include "gtf_build.hpp"
#include "openmtf/errors.hpp"
#include "openmtf/gtf.hpp"
#include "openmtf/integrals.hpp"
#include "openmtf/io.hpp"
#include "wfn_writer.hpp"

using namespace openmtf;

namespace {

double s1d(int la, int lb, double a, double b, double A, double B) {
  const double p = a + b, P = (a * A + b * B) / p, PA = P - A, PB = P - B;
  double S[8][8] = {};
  S[0][0] = std::sqrt(M_PI / p) * std::exp(-a * b / p * (A - B) * (A - B));
  for (int i = 0; i <= la; ++i)
    for (int j = 0; j <= lb; ++j) {
      if (i == 0 && j == 0)
        continue;
      double v;
      if (i > 0) {
        v = PA * S[i - 1][j];
        if (i > 1)
          v += (i - 1) / (2 * p) * S[i - 2][j];
        if (j > 0)
          v += j / (2 * p) * S[i - 1][j - 1];
      } else {
        v = PB * S[i][j - 1];
        if (j > 1)
          v += (j - 1) / (2 * p) * S[i][j - 2];
      }
      S[i][j] = v;
    }
  return S[la][lb];
}

/// basis -> GTF transform U (nbasis x nprims), by expanding with identity orbital coefficients
Eigen::MatrixXd basis_to_gtf(const Wavefunction& w) {
  Wavefunction u = w;
  const int nb = w.basis->nbasis();
  u.basis_coef = Eigen::MatrixXd::Identity(nb, nb);
  std::vector<detail::RawShell> raw;
  for (const auto& s : w.basis->shells)
    raw.push_back({s.center, s.pure ? -s.l : s.l, s.exps, s.coefs, {}});
  detail::expand_shells(u, raw, w.basis->sph_prog);
  return u.gtf.coef;
}

/// GTF-level dipole component c (0,1,2) about origin O, by <a|x-O|b> = S(la,lb+1) + (B-O) S(la,lb)
Eigen::MatrixXd gtf_dipole(const Wavefunction& w, int comp, const Vec3& O) {
  const int n = w.nprims();
  Eigen::MatrixXd D(n, n);
  for (int k = 0; k < n; ++k)
    for (int l = 0; l < n; ++l) {
      const auto& g = w.gtf.prims[static_cast<size_t>(k)];
      const auto& h = w.gtf.prims[static_cast<size_t>(l)];
      const auto pg = gtf_powers(g.type), ph = gtf_powers(h.type);
      const auto& A = w.atoms[static_cast<size_t>(g.center)].xyz_bohr;
      const auto& B = w.atoms[static_cast<size_t>(h.center)].xyz_bohr;
      const int la[3] = {pg.ix, pg.iy, pg.iz}, lb[3] = {ph.ix, ph.iy, ph.iz};
      double v = 1.0;
      for (int ax = 0; ax < 3; ++ax) {
        const auto a = static_cast<size_t>(ax);
        if (ax == comp)
          v *= s1d(la[ax], lb[ax] + 1, g.exp, h.exp, A[a], B[a]) +
               (B[a] - O[a]) * s1d(la[ax], lb[ax], g.exp, h.exp, A[a], B[a]);
        else
          v *= s1d(la[ax], lb[ax], g.exp, h.exp, A[a], B[a]);
      }
      D(k, l) = v;
    }
  return D;
}

Eigen::MatrixXd gtf_overlap(const Wavefunction& w) {
  const int n = w.nprims();
  Eigen::MatrixXd S(n, n);
  for (int k = 0; k < n; ++k)
    for (int l = 0; l <= k; ++l) {
      const auto& g = w.gtf.prims[static_cast<size_t>(k)];
      const auto& h = w.gtf.prims[static_cast<size_t>(l)];
      const auto pg = gtf_powers(g.type), ph = gtf_powers(h.type);
      const auto& A = w.atoms[static_cast<size_t>(g.center)].xyz_bohr;
      const auto& B = w.atoms[static_cast<size_t>(h.center)].xyz_bohr;
      S(k, l) = S(l, k) = s1d(pg.ix, ph.ix, g.exp, h.exp, A[0], B[0]) * s1d(pg.iy, ph.iy, g.exp, h.exp, A[1], B[1]) *
                          s1d(pg.iz, ph.iz, g.exp, h.exp, A[2], B[2]);
    }
  return S;
}

void compare_file(const std::string& f) {
  auto w = read_wavefunction(f);
  REQUIRE(w.basis);
  const Eigen::MatrixXd U = basis_to_gtf(w);
  const Eigen::MatrixXd Sref = U * gtf_overlap(w) * U.transpose();
  const Eigen::MatrixXd S = overlap(*w.basis, w.atoms);
  Eigen::Index r, c;
  const double d = (S - Sref).cwiseAbs().maxCoeff(&r, &c);
  // map basis index -> shell l
  auto shell_of = [&](Eigen::Index i) {
    int off = 0;
    for (const auto& s : w.basis->shells) {
      if (i < off + s.size())
        return std::to_string(s.l) + (s.pure ? "p" : "c") + "@" + std::to_string(s.center + 1);
      off += s.size();
    }
    return std::string("?");
  };
  if (d > 1e-13)
    std::printf("%s: max |S_libcint - S_OS| = %.3e at (%ld,%ld) shells %s/%s, S = %.6f\n",
                std::filesystem::path(f).filename().c_str(), d, static_cast<long>(r) + 1, static_cast<long>(c) + 1,
                shell_of(r).c_str(), shell_of(c).c_str(), Sref(r, c));
  // both are double-precision evaluations of the same integrals; 1e-12 absolute covers rounding for |S| <= 1
  CHECK(d <= 1e-12);
  // dipole about an off-centre origin; scale = max |D| (coordinates up to ~10 Bohr), same 1e-12 relative
  const Vec3 O{0.3, -0.2, 0.5};
  const auto Dl = dipole(*w.basis, w.atoms, O);
  for (int c = 0; c < 3; ++c) {
    const Eigen::MatrixXd Dref = U * gtf_dipole(w, c, O) * U.transpose();
    const double sc = std::max(1.0, Dref.cwiseAbs().maxCoeff());
    const double dd = (Dl[static_cast<size_t>(c)] - Dref).cwiseAbs().maxCoeff();
    if (!(dd <= 1e-12 * sc))
      std::printf("%s: dipole %c max diff %.3e (scale %.3e)\n", std::filesystem::path(f).filename().c_str(), "xyz"[c],
                  dd, sc);
    CHECK(dd <= 1e-12 * sc);
  }
}

}  // namespace

TEST_CASE("libcint overlap equals Obara-Saika overlap of the GTF expansion (synthetic)", "[integrals]") {
  // tiny .wfn has no basis layer; build a basis-layer wavefunction by hand
  Wavefunction w;
  w.atoms = {{8, "O", 8.0, {0, 0, 0}}, {1, "H", 1.0, {0.0, 1.4, 1.1}}};
  BasisSet B;
  B.shells.push_back({0, 0, false, {130.7, 23.81, 6.44}, {0.154, 0.535, 0.444}, {1}});
  B.shells.push_back({0, 2, true, {1.2, 0.4}, {0.6, 0.5}, {5, 6, 7, 8, 9, 10}});
  B.shells.push_back({1, 3, false, {0.9}, {1.0}, {11, 12, 13, 17, 14, 15, 18, 19, 16, 20}});
  B.shells.push_back({1, 4, true, {0.7}, {1.0}, {21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35}});
  B.sph_prog = 1;
  w.basis = B;
  const int nb = B.nbasis();
  w.basis_coef = Eigen::MatrixXd::Identity(nb, nb);
  w.occ.assign(static_cast<size_t>(nb), 0.0);
  w.energy.assign(static_cast<size_t>(nb), 0.0);
  w.spin.assign(static_cast<size_t>(nb), Spin::AlphaBeta);
  std::vector<detail::RawShell> raw;
  for (const auto& s : B.shells)
    raw.push_back({s.center, s.pure ? -s.l : s.l, s.exps, s.coefs, {}});
  detail::expand_shells(w, raw, 1);
  const Eigen::MatrixXd U = w.gtf.coef;
  const Eigen::MatrixXd Sref = U * gtf_overlap(w) * U.transpose();
  const Eigen::MatrixXd S = overlap(*w.basis, w.atoms);
  CHECK((S - Sref).cwiseAbs().maxCoeff() <= 1e-12);
}

TEST_CASE("libcint overlap equals Obara-Saika overlap on example files", "[integrals][examples]") {
  require_examples();
  const char* ex = std::getenv("OPENMTF_TEST_EXAMPLES");
  if (!ex)
    ex = OPENMTF_EXAMPLES_DIR;
  // every example file with a basis-function layer (fch/fchk/molden/mwfn), up to 3 directory levels
  namespace fs = std::filesystem;
  int n = 0;
  for (auto it = fs::recursive_directory_iterator(ex); it != fs::recursive_directory_iterator(); ++it) {
    if (it.depth() > 2 || !it->is_regular_file())
      continue;
    std::string f = it->path().string(), lo = f;
    for (char& ch : lo)
      ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
    auto ends = [&](const char* e) {
      return lo.size() >= std::strlen(e) && lo.compare(lo.size() - std::strlen(e), std::string::npos, e) == 0;
    };
    if (!(ends(".fch") || ends(".fchk") || ends(".molden") || ends(".molden.input") || ends(".mwfn")))
      continue;
    try {
      read_wavefunction(f);
    } catch (const Unsupported&) {
      std::printf("%s: skipped (unsupported in P1)\n", it->path().filename().c_str());
      continue;
    }
    compare_file(f);
    ++n;
  }
  std::printf("compared %d files\n", n);
  CHECK(n > 0);
}

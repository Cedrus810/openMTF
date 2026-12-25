#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <fstream>

#include "example_guard.hpp"
#include "openmtf/io.hpp"
#include "openmtf/polar.hpp"

using namespace openmtf;

namespace {
std::string write_file(const std::string& name, const std::string& text) {
  const std::string path = std::string(OPENMTF_TEST_TMPDIR) + "/" + name;
  std::ofstream(path) << text;
  return path;
}
bool has(const std::string& s, const std::string& t) {
  return s.find(t) != std::string::npos;
}
bool near(double a, double b, double tol) {
  return std::abs(a - b) <= tol;
}

const char* kStates =
    "3\n1 4.0\n2 5.0\n3 6.5\n"
    "0 0 0.1 0.2 0.3\n0 1 1.0 0.1 -0.2\n0 2 0.3 0.9 0.1\n0 3 -0.4 0.2 0.8\n"
    "1 1 0.6 0.1 0.2\n1 2 0.2 -0.3 0.5\n1 3 0.1 0.4 -0.6\n2 2 -0.3 0.7 0.1\n2 3 0.5 0.2 0.3\n3 3 0.2 -0.1 0.9\n";
}  // namespace

TEST_CASE("Gaussian polarizabilities match Multiwfn NH3 reference", "[polar]") {
  require_examples();
  const std::string dir = OPENMTF_EXAMPLES_DIR "/polar/";
  const auto s = parse_gaussian_polar(dir + "NH3_polar_static.out");
  CHECK(has(s.text, " Isotropic average polarizability:         14.23653\n"));
  CHECK(has(s.text, " Magnitude of first hyperpolarizability:         45.79501\n"));
  CHECK((*s.beta)[2][2][2] == 26.6132);
  CHECK((*s.beta)[2][0][0] == (*s.beta)[0][0][2]);
  PolarParseOptions o;
  o.frequency = 2;
  o.shg = true;
  o.hrs_start = -180;
  const auto d = parse_gaussian_polar(dir + "NH3_polar_dynamic.out", o);
  CHECK(d.frequencies == std::vector<double>{0, 0.0656, 0.0719});
  CHECK(has(d.text, " Depolarization ratio (DR):   5.594\n"));
  CHECK(d.hrs_text.starts_with("-180.0          145.318790\n"));
  PolarParseOptions g;
  g.task = 7;
  const auto c = parse_gaussian_polar(dir + "NH3_gamma.out", g);
  CHECK((*c.gamma)[0][1][1][0] == (*c.gamma)[0][0][1][1]);
  CHECK(near(summarize(*c.gamma).average1, 5054.485, 0.001));
  // The volume does not depend on the unit of the report (it did in the original)
  o = {};
  o.unit = PolarUnit::Si;
  CHECK(has(parse_gaussian_polar(dir + "NH3_polar_static.out", o).text, " volume:       2.109636 Angstrom^3\n"));
}

TEST_CASE("Invalid polar options are refused", "[polar]") {
  const std::string f = write_file("polar_empty.out", "nothing\n");
  PolarParseOptions o;
  CHECK_THROWS_AS(parse_gaussian_polar(f), std::runtime_error);
  o.task = 2;
  o.frequency = 1;
  CHECK_THROWS_AS(parse_gaussian_polar(f, o), std::invalid_argument);
  o = {};
  o.shg = true;
  CHECK_THROWS_AS(parse_gaussian_polar(f, o), std::invalid_argument);
}

TEST_CASE("Sum-over-states tensors equal the direct sums and their symmetries", "[polar]") {
  const SosData d = read_sos(write_file("sos3.txt", kStates));
  REQUIRE(d.nstates() == 3);
  const double w = 0.03;
  double a = 0;
  for (int i = 1; i <= 3; ++i)
    a += d.dipole[0](0, i) * d.dipole[1](0, i) * (1 / (d.energy[size_t(i)] - w) + 1 / (d.energy[size_t(i)] + w));
  CHECK(near(sos_alpha(d, w, 3)[0][1], a, 1e-12 * std::abs(a)));
  // gamma(-w0;w1,w2,w3), xxxx, part I by the triple sum of the original
  const std::array<double, 4> f{-0.04, 0.03, 0.02, -0.01};
  std::array<int, 4> p{0, 1, 2, 3};
  double g1 = 0;
  auto bar = [&](int i, int j) { return d.dipole[0](i, j) - (i == j ? d.dipole[0](0, 0) : 0); };
  do {
    for (int i = 1; i <= 3; ++i)
      for (int j = 1; j <= 3; ++j)
        for (int k = 1; k <= 3; ++k)
          g1 += d.dipole[0](0, i) * bar(i, j) * bar(j, k) * d.dipole[0](k, 0) /
                ((d.energy[size_t(i)] + f[size_t(p[0])]) * (d.energy[size_t(j)] - f[size_t(p[2])] - f[size_t(p[3])]) *
                 (d.energy[size_t(k)] - f[size_t(p[3])]));
  } while (std::next_permutation(p.begin(), p.end()));
  const SosGamma g = sos_gamma(d, {0.03, 0.02, -0.01}, 3);
  CHECK(near(g.part1[0][0][0][0], g1, 1e-10 * std::abs(g1)));
  CHECK(near(g.total[0][1][2][0], g.part1[0][1][2][0] + g.part2[0][1][2][0], 1e-9 * std::abs(g.part1[0][1][2][0])));
  // Static tensors are symmetric in all indices
  const Tensor3 b = sos_beta(d, 0, 0, 3);
  CHECK(near(b[0][1][2], b[2][0][1], 1e-10 * std::abs(b[0][1][2])));
  const Tensor5 t = sos_delta(d, {0, 0, 0, 0}, 3);
  CHECK(near(t[0][1][2][0][1], t[1][0][1][2][0], 1e-9 * std::abs(t[0][1][2][0][1])));
}

TEST_CASE("SOS scans, level models and errors", "[polar]") {
  const SosData d = read_sos(write_file("sos3.txt", kStates));
  const auto s = sos_scan_gamma_states(d, {0, 0, 0}, 3, 2);
  CHECK(s.table.rows() == 2);
  CHECK(s.table(1, 0) == 3);
  CHECK(sos_scan_alpha_frequency(d, 0, 0.05, 0.01).table.cols() == 10);
  // norm of the dipole variation of state 1: (0.5, -0.1, -0.1); the original printed |sum| = 0.300
  CHECK(has(sos_level_table(d), "   0.500  -0.100  -0.100   0.520\n"));
  CHECK_THROWS_AS(sos_alpha(d, 0, 4), std::invalid_argument);
  const SosData a = read_sos(write_file("sos_alpha.txt", "-1\n1 4.0\n0 0 0 0 0\n0 1 1 0 0\n"));
  CHECK_THROWS_AS(sos_beta(a, 0, 0, 1), std::invalid_argument);
  CHECK_THROWS_AS(read_sos(write_file("sos_bad.txt", "2\n1 4.0\n")), std::runtime_error);
}

TEST_CASE("Vector representation and density inputs", "[polar]") {
  Tensor2 a;
  a[0][0] = 1, a[1][1] = 2, a[2][2] = 3;
  const auto r = polar_vectors(write_file("alpha_t.txt", tensor_text(a)), 1);
  CHECK(r.representation == std::array<double, 3>{1, 2, 3});
  CHECK(near(r.vectors(0, 2), 3 * 0.015, 1e-15));  // the first point is the pole
  CHECK(polar_density_names(3, 2) == std::vector<std::string>{"Z-2", "Z-1", "Z+1", "Z+2"});
  Wavefunction w;
  w.atoms.push_back({.Z = 1, .symbol = "H", .nuclear_charge = 1, .xyz_bohr = {0, 0, 0}});
  const auto in = polar_density_inputs(w, 2, 0, 0, 2);
  CHECK(has(in[0], "nosymm field=X+30\n"));
  CHECK(has(in[2], "nosymm field=X-30\n"));
  CHECK_FALSE(has(in[1], "field="));
}

TEST_CASE("Polarizability density matches Multiwfn H2CO integral", "[polar]") {
  require_examples();
  const std::string dir = OPENMTF_EXAMPLES_DIR "/polar/polardens";
  const Wavefunction w = read_wavefunction(dir + "/Z-1.wfx");
  const GridSpec g = grid_counts(w, 20, 21, 22);
  const double dv = g.dx * g.dy * g.dz;
  CHECK(near(polar_density(dir, 1, 2, true, g, 2).sum() * dv, 23.161681, 1e-6));
}

#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <fstream>

#include "example_guard.hpp"
#include "openmtf/excitation_analysis.hpp"
#include "openmtf/integrals.hpp"
#include "openmtf/io.hpp"
#include "openmtf/polar.hpp"

using namespace openmtf;

namespace {
bool has(const std::string& s, const std::string& t) {
  return s.find(t) != std::string::npos;
}
double trace(const Eigen::MatrixXd& a, const Eigen::MatrixXd& b) {
  return a.cwiseProduct(b).sum();
}

// Triplet O2 (9 alpha, 7 beta electrons), one state of norm 1 with more alpha than beta character
ExcitationData o2_states() {
  const std::string path = std::string(OPENMTF_TEST_TMPDIR) + "/o2_excited.txt";
  std::ofstream(path)
      << "Excited State   1     0   6.0000\n   8A -> 10A   0.80000\n   9A -> 11A   0.00000\n   7B ->  8B   0.60000\n\n";
  return read_excitations(path);
}
}  // namespace

TEST_CASE("State-to-state dipole moments match Multiwfn 4-nitroaniline reference", "[excitation]") {
  require_examples();
  const auto w = read_wavefunction(OPENMTF_EXAMPLES_DIR "/excit/4-nitroaniline.fch");
  const auto d = read_excitations(OPENMTF_EXAMPLES_DIR "/excit/4-nitroaniline.out");
  const auto m = state_dipoles(w, d);
  CHECK(std::abs(m.moment[1](0, 2) + 1.794252) < 1e-6);
  CHECK(std::abs(m.moment[2](1, 3) + 1.506098) < 1e-6);
  CHECK(m.moment[2](3, 1) == m.moment[2](1, 3));
  // The SOS input is read back by the sum-over-states module
  const std::string path = std::string(OPENMTF_TEST_TMPDIR) + "/sos_4na.txt";
  std::ofstream(path) << m.sos_text();
  const SosData s = read_sos(path);
  CHECK(s.nstates() == 3);
  CHECK(std::abs(s.dipole[1](2, 0) + 1.794252) < 1e-6);
  const auto g = state_dipoles(w, d, true);
  CHECK(g.moment[0](2, 1) == -g.moment[0](1, 2));
  CHECK(g.sos_text().empty());
  // The partition between two states sums up to the same moment
  const auto p = decompose_state_pair_dipole(w, d, 1, 3);
  CHECK(std::abs(p.total[2] - m.moment[2](1, 3)) < 1e-9);
}

TEST_CASE("Excited-state densities hold all electrons in the open-shell case", "[excitation]") {
  require_examples();
  const auto w = read_wavefunction(OPENMTF_EXAMPLES_DIR "/O2.fch");
  const auto d = o2_states();
  const Eigen::MatrixXd S = overlap(*w.basis, w.atoms);
  const auto p = state_pair_density_matrices(w, d, 1, 1);
  CHECK(std::abs(trace(p.alpha, S) - 9) < 1e-6);  // the original gives 9 * 0.64
  CHECK(std::abs(trace(p.beta, S) - 7) < 1e-6);
  const auto n = excited_state_natural_orbitals(w, d, 1, 0);
  double a = 0, b = 0;
  const int nb = w.basis->nbasis();
  for (int i = 0; i < nb; ++i)
    a += n.occ[size_t(i)], b += n.occ[size_t(nb + i)];
  CHECK(std::abs(a - 9) < 1e-6);
  CHECK(std::abs(b - 7) < 1e-6);
  CHECK(std::abs(n.occ[8] - 0.64) < 1e-6);  // 8A -> 10A with weight 0.64: 0.36 left in 8A, 0.64 moved
}

TEST_CASE("Excited-state natural orbitals do not depend on the choice of the orbitals", "[excitation]") {
  require_examples();
  // Rotating two virtual orbitals together with the coefficients must not change the occupation numbers
  auto w = read_wavefunction(OPENMTF_EXAMPLES_DIR "/H2O.fch");
  ExcitationData d;
  ExcitationState s;
  s.index = 1;
  const double c = std::cos(0.4), n = std::sin(0.4), r = std::sqrt(0.5);
  s.transitions = {{.left = 5, .right = 6, .coefficient = r}};
  d.states = {s};
  const auto a = excited_state_natural_orbitals(w, d, 1, 0);
  const Eigen::RowVectorXd p = w.basis_coef.row(5), q = w.basis_coef.row(6);
  w.basis_coef.row(5) = c * p + n * q;
  w.basis_coef.row(6) = -n * p + c * q;
  d.states[0].transitions = {{.left = 5, .right = 6, .coefficient = r * c},
                             {.left = 5, .right = 7, .coefficient = -r * n}};
  const auto b = excited_state_natural_orbitals(w, d, 1, 0);
  for (size_t i = 0; i < a.occ.size(); ++i)
    CHECK(std::abs(a.occ[i] - b.occ[i]) < 1e-9);
}

TEST_CASE("ROHF state densities and natural orbitals conserve each spin population", "[excitation][rohf]") {
  const auto w = read_wavefunction(OPENMTF_TEST_DATA_DIR "/rohf_o2.mwfn");
  const auto d = read_excitations(OPENMTF_TEST_DATA_DIR "/rohf_o2_excited.txt");
  const Eigen::MatrixXd S = overlap(*w.basis, w.atoms);
  const auto p = state_pair_density_matrices(w, d, 1, 1);
  CHECK(std::abs(trace(p.alpha, S) - 9.0) < 1e-8);
  CHECK(std::abs(trace(p.beta, S) - 7.0) < 1e-8);

  const auto n = excited_state_natural_orbitals(w, d, 1, 0);
  const int nb = w.basis->nbasis();
  REQUIRE(n.nmo() == 2 * nb);
  double a = 0, b = 0;
  for (int i = 0; i < nb; ++i)
    a += n.occ[size_t(i)], b += n.occ[size_t(nb + i)];
  CHECK(std::abs(a - 9.0) < 1e-8);
  CHECK(std::abs(b - 7.0) < 1e-8);

  const auto m = state_dipoles(w, d);
  CHECK(m.moment[0](0, 1) == m.moment[0](1, 0));
  CHECK(std::isfinite(m.moment[0](1, 1)));
}

TEST_CASE("Spin-flip state densities move one electron between spin blocks", "[excitation][spinflip]") {
  require_examples();
  const auto w = read_wavefunction(OPENMTF_EXAMPLES_DIR "/O2.fch");
  const auto d = read_excitations(OPENMTF_TEST_DATA_DIR "/spinflip_o2_excited.txt");
  const Eigen::MatrixXd S = overlap(*w.basis, w.atoms);
  const auto p = state_pair_density_matrices(w, d, 1, 1);
  CHECK(std::abs(trace(p.alpha, S) - 8.0) < 1e-8);
  CHECK(std::abs(trace(p.beta, S) - 8.0) < 1e-8);

  const auto n = excited_state_natural_orbitals(w, d, 1, 0);
  const int nb = w.basis->nbasis();
  double a = 0, b = 0;
  for (int i = 0; i < nb; ++i)
    a += n.occ[size_t(i)], b += n.occ[size_t(nb + i)];
  CHECK(std::abs(a - 8.0) < 1e-8);
  CHECK(std::abs(b - 8.0) < 1e-8);

  const auto m = state_dipoles(w, d);
  CHECK(m.moment[0](0, 1) == 0.0);
  CHECK(m.moment[1](0, 1) == 0.0);
  CHECK(m.moment[2](0, 1) == 0.0);
  CHECK(std::isfinite(m.moment[0](1, 1)));
  const auto pair = decompose_state_pair_dipole(w, d, 1, 1);
  CHECK(std::abs(pair.total[0] - m.moment[0](1, 1)) < 1e-10);
  CHECK(std::abs(pair.total[1] - m.moment[1](1, 1)) < 1e-10);
  CHECK(std::abs(pair.total[2] - m.moment[2](1, 1)) < 1e-10);
}

TEST_CASE("Dissymmetry factors match Multiwfn references", "[excitation]") {
  require_examples();
  const std::string dir = OPENMTF_EXAMPLES_DIR "/excit/g_factor/";
  const auto g = dissymmetry_factors(dir + "TDDFT_S0geom.out");
  const auto o = dissymmetry_factors(dir + "TDDFT_S0geom_ORCA.out");
  CHECK(g.states.size() == o.states.size());
  CHECK(std::abs(g.states[0].wavelength_nm - 339.46) < 1e-9);
  CHECK(std::abs(o.states[2].electric[1] + 2.03347) < 1e-9);
  CHECK(has(g.vmd_script, "set etran(1,1)"));
  const auto c = dissymmetry_factors(dir + "TDDFT_S0geom.out", true);
  CHECK(c.states[0].magnetic[0] == -g.states[0].magnetic[0]);
  CHECK(std::abs(c.states[0].g - g.states[0].g) < 1e-12);
  CHECK_THROWS_AS(dissymmetry_factors(OPENMTF_EXAMPLES_DIR "/polar/NH3_gamma.out"), std::runtime_error);
}

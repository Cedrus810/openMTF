#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <fstream>

#include "example_guard.hpp"
#include "openmtf/excitation_analysis.hpp"
#include "openmtf/io.hpp"
#include "showmat.hpp"

using namespace openmtf;

namespace {
std::string written(const std::string& name, const std::string& text) {
  const std::string path = std::string(OPENMTF_TEST_TMPDIR) + "/" + name;
  std::ofstream(path) << text;
  return path;
}
const char* kO2 =
    "Excited State   1     0   6.0000\n   8A -> 10A   0.60000\n   9A -> 11A   0.30000\n   7B ->  8B   0.45000\n"
    "   7B <-  8B   0.08000\n\n";
}  // namespace

TEST_CASE("Configuration coefficients are edited by orbital, spin and direction", "[excitation]") {
  ExcitationData d = read_excitations(written("edit_o2.txt", kO2));
  auto& t = d.states[0].transitions;
  set_coefficients(d, 1, "7B<-8B=0.2");
  CHECK(t[2].coefficient == 0.45);
  CHECK(t[3].coefficient == 0.2);
  set_coefficients(d, 1, "8A-9A -> * = 1D-1");
  CHECK(t[0].coefficient == 0.1);
  CHECK(t[1].coefficient == 0.1);
  set_coefficients(d, 1, "*<>8B=0");
  CHECK(t[2].coefficient == 0.0);
  CHECK(t[3].coefficient == 0.0);
  // Orbital 8 without a spin, an unknown pair and unreadable text
  CHECK_THROWS_AS(set_coefficients(d, 1, "8->10=0.1"), std::invalid_argument);
  CHECK_THROWS_AS(set_coefficients(d, 1, "1A->10A=0.1"), std::invalid_argument);
  CHECK_THROWS_AS(set_coefficients(d, 1, "8A=0.1"), std::invalid_argument);
  const auto back = read_excitations(written("edited_state.txt", excited_state_text(d, 1)));
  REQUIRE(back.states.size() == 1);
  CHECK(back.states[0].energy_ev == 6.0);
  REQUIRE(back.states[0].transitions.size() == 4);
  CHECK(back.states[0].transitions[1].coefficient == 0.1);
  CHECK(back.states[0].transitions[3].direction == ExcitationDirection::Backward);
  CHECK(back.states[0].transitions[3].left_spin == Spin::Beta);
}

TEST_CASE("Atom transition matrices contract the transition density matrix", "[excitation]") {
  require_examples();
  const auto w = read_wavefunction(OPENMTF_EXAMPLES_DIR "/excit/4-nitroaniline.fch");
  const auto d = read_excitations(OPENMTF_EXAMPLES_DIR "/excit/4-nitroaniline.out");
  auto p = transition_density_matrices(w, d, 1);
  const Eigen::MatrixXd squares = atom_transition_matrix(w, p.alpha, 1), four = atom_transition_matrix(w, p.alpha, 4);
  CHECK(std::abs(squares.sum() - p.alpha.squaredNorm()) < 1e-12);
  CHECK(std::abs(four(0, 1) - std::sqrt(squares(0, 1))) < 1e-14);
  // The diagonal is the sum of |P_ii| only, without the squares the original adds
  CHECK(std::abs(four.trace() - p.alpha.diagonal().cwiseAbs().sum()) < 1e-12);
  const auto f = transition_matrix_map(w, squares, {{1, 2, 3}, {4, 5}}, false, true);
  CHECK(std::abs(f.map(0, 1) - squares.block(0, 3, 3, 2).sum() / squares.sum()) < 1e-14);
  CHECK(transition_matrix_map(w, squares).map.rows() == 10);
  // A written matrix is read back
  const std::string path =
      written("tdmat_test.txt", detail::showmatgau(p.alpha, "Transition density matrix", 0, "f14.8"));
  CHECK(is_transition_matrix_file(path));
  CHECK((read_transition_matrix(path, w, 1) - squares).cwiseAbs().maxCoeff() < 1e-6);
  symmetrize(p, TdmSymmetry::Sqrt2);
  CHECK((p.alpha - p.alpha.transpose()).cwiseAbs().maxCoeff() == 0.0);
}

TEST_CASE("Charge transfer between two displaced Gaussian densities", "[excitation]") {
  Cube c;
  c.nx = c.ny = c.nz = 61;
  c.org = {-6, -6, -6};
  c.axes = {Vec3{0.2, 0, 0}, Vec3{0, 0.2, 0}, Vec3{0, 0, 0.2}};
  c.values.resize(61 * 61 * 61);
  const double norm = std::pow(M_PI, -1.5);
  for (int k = 0, q = 0; k < 61; ++k)
    for (int j = 0; j < 61; ++j)
      for (int i = 0; i < 61; ++i, ++q) {
        const double x = -6 + 0.2 * i, y = -6 + 0.2 * j, z = -6 + 0.2 * k;
        c.values[q] =
            norm * (std::exp(-(x - 3) * (x - 3) - y * y - z * z) - std::exp(-(x + 3) * (x + 3) - y * y - z * z));
      }
  const auto r = density_difference_ct(c);
  CHECK(std::abs(r.positive.integral - 1) < 1e-3);
  CHECK(std::abs(r.negative.integral + 1) < 1e-3);
  CHECK(std::abs(r.distance_bohr - 6) < 2e-3);
  CHECK(std::abs(r.dipole_variation[0] + 6) < 5e-3);
  CHECK(std::abs(r.positive.rmsd_bohr[1] - std::sqrt(0.5)) < 1e-3);
  CHECK(r.t_index_bohr > 0);
}

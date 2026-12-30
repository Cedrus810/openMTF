#include <catch2/catch_test_macros.hpp>
#include <cmath>

#include "example_guard.hpp"
#include "openmtf/excitation.hpp"
#include "openmtf/excitation_analysis.hpp"
#include "openmtf/integrals.hpp"
#include "openmtf/io.hpp"

using namespace openmtf;

TEST_CASE("NTO eigenvalues match Multiwfn uracil reference", "[excitation][nto]") {
  require_examples();
  const auto w = read_wavefunction(OPENMTF_EXAMPLES_DIR "/excit/NTO/uracil.fch");
  const auto ex = read_excitations(OPENMTF_EXAMPLES_DIR "/excit/NTO/uracil.out");
  const auto nto = natural_transition_orbitals(w, ex, 1);
  REQUIRE(nto.pair_eigenvalues_alpha.size() >= 10);
  const double expected[10] = {0.997984, 0.002341, 0.000198, 0.000160, 0.000099,
                               0.000039, 0.000022, 0.000022, 0.000014, 0.000009};
  for (int i = 0; i < 10; ++i)
    CHECK(std::abs(nto.pair_eigenvalues_alpha[i] - expected[i]) <= 5e-7);
  CHECK(std::abs(nto.pair_eigenvalues_alpha.head(10).sum() - 1.000888) < 5e-7);

  const int nb = w.basis->nbasis();
  const int nocc = static_cast<int>(std::lround(w.n_alpha()));
  const Eigen::MatrixXd s = overlap(*w.basis, w.atoms);
  const Eigen::MatrixXd cocc = nto.orbitals.basis_coef.block(0, 0, nocc, nb);
  const Eigen::MatrixXd cvir = nto.orbitals.basis_coef.block(nocc, 0, nb - nocc, nb);
  CHECK((cocc * s * cocc.transpose() - Eigen::MatrixXd::Identity(nocc, nocc)).norm() < 2e-7);
  CHECK((cvir * s * cvir.transpose() - Eigen::MatrixXd::Identity(nb - nocc, nb - nocc)).norm() < 2e-7);

  // The primitive expansion (used for orbital values and grids) holds the same orbitals as basis_coef
  const Eigen::MatrixXd occ_gtf = nto.occupied_vectors_alpha.transpose() * w.gtf.coef.topRows(nocc);
  CHECK((nto.orbitals.gtf.coef.topRows(nocc) - occ_gtf).cwiseAbs().maxCoeff() < 1e-10);
}

TEST_CASE("Transition density matrix has the expected basis representation", "[excitation][tdm]") {
  require_examples();
  const auto w = read_wavefunction(OPENMTF_EXAMPLES_DIR "/excit/NTO/uracil.fch");
  const auto ex = read_excitations(OPENMTF_EXAMPLES_DIR "/excit/NTO/uracil.out");
  const auto tdm = transition_density_matrices(w, ex, 1);
  REQUIRE(tdm.alpha.rows() == w.basis->nbasis());
  REQUIRE(tdm.alpha.cols() == w.basis->nbasis());
  CHECK(tdm.beta.size() == 0);
  CHECK(tdm.alpha.allFinite());
  CHECK(tdm.alpha.norm() > 0.0);
  CHECK(std::abs(tdm.alpha(0, 4) - 0.00050665) < 1e-8);
  CHECK(std::abs(tdm.alpha(1, 4) + 0.00113712) < 1e-8);
  CHECK(std::abs(tdm.alpha(42, 91) - 0.00102587) < 1e-8);
}

TEST_CASE("ROHF transition densities and NTOs keep alpha and beta apart", "[excitation][rohf][nto][tdm]") {
  const auto w = read_wavefunction(OPENMTF_TEST_DATA_DIR "/rohf_o2.mwfn");
  const auto ex = read_excitations(OPENMTF_TEST_DATA_DIR "/rohf_o2_excited.txt");
  const int nb = w.basis->nbasis();
  const auto tdm = transition_density_matrices(w, ex, 1);
  REQUIRE(tdm.alpha.rows() == nb);
  REQUIRE(tdm.beta.rows() == nb);
  const Eigen::MatrixXd expected_alpha = 0.8 * w.basis_coef.row(7).transpose() * w.basis_coef.row(9);
  const Eigen::MatrixXd expected_beta = 0.6 * w.basis_coef.row(6).transpose() * w.basis_coef.row(9);
  CHECK((tdm.alpha - expected_alpha).cwiseAbs().maxCoeff() < 1e-12);
  CHECK((tdm.beta - expected_beta).cwiseAbs().maxCoeff() < 1e-12);

  const auto nto = natural_transition_orbitals(w, ex, 1);
  REQUIRE(nto.pair_eigenvalues_alpha.size() == nb - 9);
  REQUIRE(nto.pair_eigenvalues_beta.size() == nb - 7);
  CHECK(std::abs(nto.pair_eigenvalues_alpha[0] - 0.64) < 1e-12);
  CHECK(std::abs(nto.pair_eigenvalues_beta[0] - 0.36) < 1e-12);
  CHECK(std::abs(nto.pair_eigenvalues_alpha.sum() + nto.pair_eigenvalues_beta.sum() - 1.0) < 1e-12);
  CHECK(nto.orbitals.nmo() == 2 * nb);
}

TEST_CASE("ROHF beta electrons can be excited into singly occupied orbitals", "[excitation][rohf][nto][tdm]") {
  const auto w = read_wavefunction(OPENMTF_TEST_DATA_DIR "/rohf_o2.mwfn");  // orbitals 8 and 9 are singly occupied
  auto pair = [](int left, int right, Spin spin, double c) {
    return ExcitationTransition{left, right, c, ExcitationDirection::Forward, spin, spin};
  };
  ExcitationData ex;
  ex.states.resize(2);
  ex.states[0].index = 1, ex.states[0].energy_ev = 5.0;
  ex.states[0].transitions = {pair(7, 8, Spin::Beta, 1.0)};
  // the same spatial pair for both spins must neither add up nor cancel
  ex.states[1].index = 2, ex.states[1].energy_ev = 6.0;
  ex.states[1].transitions = {pair(7, 10, Spin::Alpha, std::sqrt(0.5)), pair(7, 10, Spin::Beta, -std::sqrt(0.5))};
  const auto tdm = transition_density_matrices(w, ex, 1);
  CHECK(tdm.alpha.cwiseAbs().maxCoeff() == 0.0);
  const Eigen::MatrixXd expected = w.basis_coef.row(6).transpose() * w.basis_coef.row(7);
  CHECK((tdm.beta - expected).cwiseAbs().maxCoeff() < 1e-12);
  CHECK(major_mo_transitions(w, ex).file_text.find("Hb -> Lb 100.0%") != std::string::npos);
  const auto nto = natural_transition_orbitals(w, ex, 2);
  CHECK(std::abs(nto.pair_eigenvalues_alpha[0] - 0.5) < 1e-12);
  CHECK(std::abs(nto.pair_eigenvalues_beta[0] - 0.5) < 1e-12);
  // alpha electrons cannot go there
  ex.states[0].transitions = {pair(7, 8, Spin::Alpha, 1.0)};
  CHECK_THROWS_AS(transition_density_matrices(w, ex, 1), std::invalid_argument);
}

TEST_CASE("Spin-flip TDM and NTO are explicitly rejected", "[excitation][spinflip]") {
  require_examples();
  const auto w = read_wavefunction(OPENMTF_EXAMPLES_DIR "/O2.fch");
  const auto ex = read_excitations(OPENMTF_TEST_DATA_DIR "/spinflip_o2_excited.txt");
  CHECK_THROWS_AS(transition_density_matrices(w, ex, 1), std::invalid_argument);
  CHECK_THROWS_AS(natural_transition_orbitals(w, ex, 1), std::invalid_argument);
}

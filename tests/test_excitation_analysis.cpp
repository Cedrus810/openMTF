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

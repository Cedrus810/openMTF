#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <cmath>

#include "example_guard.hpp"
#include "openmtf/excitation.hpp"
#include "openmtf/excitation_analysis.hpp"
#include "openmtf/io.hpp"
#include "openmtf/orbtools.hpp"

using namespace openmtf;

TEST_CASE("Delta_r matches Multiwfn 4-nitroaniline reference", "[excitation][metrics]") {
  require_examples();
  const auto w = read_wavefunction(OPENMTF_EXAMPLES_DIR "/excit/4-nitroaniline.fch");
  const auto ex = read_excitations(OPENMTF_EXAMPLES_DIR "/excit/4-nitroaniline.out");
  const auto dr = delta_r_index(w, ex, 1);
  CHECK(std::abs(dr.value_bohr - 2.739249) < 5e-7);
  CHECK(std::abs(dr.value_angstrom - 1.449548) < 5e-7);
  const auto expected_pairs = std::count_if(ex.states[0].transitions.begin(), ex.states[0].transitions.end(),
                                            [](const auto& t) { return t.direction == ExcitationDirection::Forward; });
  CHECK(dr.contributions.size() == static_cast<std::size_t>(expected_pairs));
}

TEST_CASE("Electric transition dipole decomposition is internally consistent", "[excitation][metrics]") {
  require_examples();
  const auto w = read_wavefunction(OPENMTF_EXAMPLES_DIR "/excit/4-nitroaniline.fch");
  const auto ex = read_excitations(OPENMTF_EXAMPLES_DIR "/excit/4-nitroaniline.out");
  const auto d = decompose_electric_transition_dipole(w, ex, 1);
  CHECK(std::abs(d.total[0]) < 1e-6);
  CHECK(std::abs(d.total[1]) < 1e-6);
  CHECK(std::abs(d.total[2] - 0.000017) < 1e-6);
  CHECK(std::abs(d.norm - 0.000017) < 1e-6);
  for (int k = 0; k < 3; ++k)
    CHECK(std::abs(d.atom_contribution.row(k).sum() - d.total[k]) < 1e-10);
}

TEST_CASE("IFCT and CTS match Multiwfn 4-nitroaniline reference", "[excitation][metrics]") {
  require_examples();
  const auto w = read_wavefunction(OPENMTF_EXAMPLES_DIR "/excit/4-nitroaniline.fch");
  const auto ex = read_excitations(OPENMTF_EXAMPLES_DIR "/excit/4-nitroaniline.out");
  std::vector<int> f1, f2;
  for (int i = 1; i <= 9; ++i)
    f1.push_back(i);
  for (int i = 10; i <= 16; ++i)
    f2.push_back(i);
  const std::vector<std::vector<int>> fragments{f1, f2};
  const auto ifct = interfragment_charge_transfer(w, ex, 1, fragments);
  CHECK(std::abs(ifct.fragment_hole[0] - 0.0241) < 5e-5);
  CHECK(std::abs(ifct.fragment_hole[1] - 0.9759) < 5e-5);
  CHECK(std::abs(ifct.fragment_electron[0] - 0.1897) < 5e-5);
  CHECK(std::abs(ifct.fragment_electron[1] - 0.8103) < 5e-5);
  CHECK(std::abs(ifct.intrinsic_ct - 0.20466) < 5e-5);
  CHECK(std::abs(ifct.intrinsic_le - 0.79534) < 5e-5);
  REQUIRE(ifct.apparent_ct);
  CHECK(std::abs(*ifct.apparent_ct - 0.16557) < 5e-5);

  const auto cts = charge_transfer_spectrum(w, ex, fragments);
  REQUIRE(cts.states.size() == 3);
  CHECK(std::abs(cts.states[1].fragment_hole[0] - 0.6589) < 5e-5);
  CHECK(std::abs(cts.states[1].fragment_electron[1] - 0.7048) < 5e-5);
  CHECK(std::abs(cts.states[1].ct_matrix(0, 1) - 0.4644) < 5e-5);
  CHECK(cts.files.at("CT_multiple/total_spectrum.txt").find("3 1") != std::string::npos);
}

TEST_CASE("Mulliken atomic transition charges match Multiwfn reference", "[excitation][metrics]") {
  require_examples();
  const auto w = read_wavefunction(OPENMTF_EXAMPLES_DIR "/excit/4-nitroaniline.fch");
  const auto ex = read_excitations(OPENMTF_EXAMPLES_DIR "/excit/4-nitroaniline.out");
  const auto charges = mulliken_transition_charges(w, ex, 1);
  CHECK(!charges.open_shell);
  CHECK(charges.beta.size() == 0);
  CHECK(std::abs(charges.alpha[0] - 0.000250) < 5e-7);
  CHECK(std::abs(charges.alpha[1] + 0.000023) < 5e-7);
  CHECK(std::abs(charges.alpha.sum()) < 1e-8);
  CHECK(charges.alpha_file.find(" C    -0.003279    0.022698    1.208952    0.000250") != std::string::npos);
}

TEST_CASE("Major MO transitions match Multiwfn reference", "[excitation][metrics]") {
  require_examples();
  const auto w = read_wavefunction(OPENMTF_EXAMPLES_DIR "/excit/4-nitroaniline.fch");
  const auto ex = read_excitations(OPENMTF_EXAMPLES_DIR "/excit/4-nitroaniline.out");
  const auto major = major_mo_transitions(w, ex);
  REQUIRE(major.states.size() == 3);
  REQUIRE(major.states[0].size() == 1);
  CHECK(major.states[0][0].left == 34);
  CHECK(major.states[0][0].right == 37);
  CHECK(std::abs(major.states[0][0].contribution_percent - 95.8) < 0.05);
  const std::string expected =
      " #   1   4.0557 eV    305.70 nm   f=  0.00000   Spin multiplicity= 1:\n"
      "   H-2 -> L 95.8%\n"
      " #   2   4.2762 eV    289.94 nm   f=  0.33720   Spin multiplicity= 1:\n"
      "   H -> L 97.4%\n"
      " #   3   4.5846 eV    270.44 nm   f=  0.00010   Spin multiplicity= 1:\n"
      "   H-3 -> L 96.0%\n";
  CHECK(major.file_text == expected);
}

TEST_CASE("Lambda index matches Multiwfn 4-nitroaniline reference", "[excitation][metrics]") {
  require_examples();
  const auto w = read_wavefunction(OPENMTF_EXAMPLES_DIR "/excit/4-nitroaniline.fch");
  const auto ex = read_excitations(OPENMTF_EXAMPLES_DIR "/excit/4-nitroaniline.out");
  const auto lambda = lambda_index(w, ex, 1, -1.0);
  CHECK(std::abs(lambda.value - 0.452244) < 5e-7);
  CHECK(std::abs(lambda.coefficient_sum_squares - 0.472079) < 5e-7);
  CHECK(lambda.contributions.size() == 494);
  CHECK(lambda.file_text.find("     407     34     37       0.6726100          0.4415377") != std::string::npos);
}

TEST_CASE("Ghost-hunter index matches Multiwfn 4-nitroaniline reference", "[excitation][metrics]") {
  require_examples();
  const auto w = read_wavefunction(OPENMTF_EXAMPLES_DIR "/excit/4-nitroaniline.fch");
  const auto ex = read_excitations(OPENMTF_EXAMPLES_DIR "/excit/4-nitroaniline.out");
  const auto ghost = ghost_hunter_index(w, ex, 1, 1, 6.0, 0.01, 4, false);
  CHECK(std::abs(ghost.hole_integral - 0.999620) < 5e-7);
  CHECK(std::abs(ghost.electron_integral - 1.002670) < 5e-7);
  CHECK(std::abs(ghost.transition_integral - -0.000147) < 5e-7);
  CHECK(std::abs(ghost.sm_index - 0.26984) < 5e-6);
  CHECK(std::abs(ghost.sr_index - 0.51772) < 5e-6);
  CHECK(std::abs(ghost.distance_angstrom - 0.819) < 5e-4);
  CHECK(std::abs(ghost.ghost_index_ev - -11.239) < 5e-4);
  CHECK(std::abs(ghost.ghost_first_ev - 6.343) < 5e-4);
  CHECK(std::abs(ghost.ghost_second_ev - 17.582) < 5e-4);
  CHECK_FALSE(ghost.probable_ghost);
}

TEST_CASE("Density polarization matches Multiwfn 4-nitroaniline reference", "[excitation][metrics]") {
  require_examples();
  const auto w = read_wavefunction(OPENMTF_EXAMPLES_DIR "/excit/4-nitroaniline.fch");
  const auto ex = read_excitations(OPENMTF_EXAMPLES_DIR "/excit/4-nitroaniline.out");
  const auto grid = grid_fixed_spacing(w, 5, {0.4}, 6.0);
  const std::vector<PointCharge> charges{{Vec3{0.0, 0.0, 0.0}, 0.1}};
  const auto polar = density_polarization(w, ex, charges, grid, 1, 4, true);
  REQUIRE(polar.states.size() == 3);
  CHECK(polar.grid.nx == 32);
  CHECK(polar.grid.ny == 62);
  CHECK(polar.grid.nz == 51);
  CHECK(std::abs(polar.states[0].c_k - -0.00012029) < 5e-9);
  CHECK(std::abs(polar.states[1].c_k - 0.00103245) < 5e-9);
  CHECK(std::abs(polar.states[2].c_k - -0.00004594) < 5e-9);
  CHECK(std::abs(polar.states[1].e2_kj_mol - -0.00043980) < 5e-9);
  CHECK(std::abs(polar.total_e2_ev - -0.000005) < 5e-7);
  CHECK(std::abs(polar.integral - -1.80786188e-6) < 5e-14);
  CHECK(std::abs(polar.amount_electrons - 0.00094401) < 5e-9);
  CHECK(polar.sorted_states == std::vector<int>{1, 0, 2});
  CHECK(polar.cubes.size() == 3);
  for (const auto* name : {"denspolar.cub", "transdens.cub", "extpot.cub"}) {
    CHECK(polar.cubes.at(name).find("Totally       101184 grid points") != std::string::npos);
    CHECK(polar.cubes.at(name).find("-6.090255") != std::string::npos);
  }
  CHECK_THROWS_AS(density_polarization(w, ex, {}, grid), std::invalid_argument);
  CHECK_THROWS_AS(density_polarization(w, ex, charges, grid, 4), std::invalid_argument);
}

TEST_CASE("ROHF excitation metrics use spatial orbital indices", "[excitation][rohf][metrics]") {
  const auto w = read_wavefunction(OPENMTF_TEST_DATA_DIR "/rohf_o2.mwfn");
  const auto ex = read_excitations(OPENMTF_TEST_DATA_DIR "/rohf_o2_excited.txt");
  const auto dr = delta_r_index(w, ex, 1);
  REQUIRE(dr.contributions.size() == 2);
  CHECK(dr.contributions[0].left == 8);
  CHECK(dr.contributions[0].right == 10);
  CHECK(dr.contributions[1].left == 7);
  CHECK(dr.contributions[1].right == 10);
  CHECK(std::abs(dr.coefficient_sum_squares - 1.0) < 1e-12);
  CHECK(std::isfinite(dr.value_bohr));

  const auto dip = decompose_electric_transition_dipole(w, ex, 1);
  CHECK(dip.orbital_pairs.size() == 2);
  CHECK(std::isfinite(dip.norm));
  const auto lam = lambda_index(w, ex, 1, -1.0);
  REQUIRE(lam.contributions.size() == 2);
  CHECK(lam.contributions[0].left == 8);
  CHECK(lam.contributions[1].left == 7);
  CHECK(std::isfinite(lam.value));

  const auto major = major_mo_transitions(w, ex);
  REQUIRE(major.states.size() == 1);
  REQUIRE(major.states[0].size() == 2);
  CHECK(major.file_text.find("Ha-1 -> La 64.0%") != std::string::npos);
  CHECK(major.file_text.find("Hb -> Lb+2 36.0%") != std::string::npos);

  const auto he = hole_electron_orbitals(w, ex, 1);
  CHECK(std::abs(he.hole[7] - 0.64) < 1e-12);
  CHECK(std::abs(he.hole[6] - 0.36) < 1e-12);
  CHECK(std::abs(he.electron[9] - 1.0) < 1e-12);
  CHECK(he.report.find(" MO    8, Occ:") != std::string::npos);

  const auto grid = grid_fixed_spacing(w, 5, {0.5}, 6.0);
  const std::vector<PointCharge> charges{{Vec3{0.0, 0.0, 0.0}, 0.1}};
  const auto polar = density_polarization(w, ex, charges, grid, 1, 2, false);
  CHECK(std::isfinite(polar.states[0].c_k));
  CHECK(polar.selected_transition_density.norm() > 0.0);
}

TEST_CASE("Spin-flip metrics keep left and right spin blocks distinct", "[excitation][spinflip][metrics]") {
  require_examples();
  const auto w = read_wavefunction(OPENMTF_EXAMPLES_DIR "/O2.fch");
  const auto ex = read_excitations(OPENMTF_TEST_DATA_DIR "/spinflip_o2_excited.txt");
  const int nb = w.basis->nbasis();
  const auto dr = delta_r_index(w, ex, 1);
  REQUIRE(dr.contributions.size() == 1);
  CHECK(dr.contributions[0].left == 8);
  CHECK(dr.contributions[0].right == nb + 10);
  CHECK(dr.contributions[0].left_spin == Spin::Alpha);
  CHECK(dr.contributions[0].right_spin == Spin::Beta);
  CHECK(std::isfinite(dr.value_bohr));

  const auto dip = decompose_electric_transition_dipole(w, ex, 1);
  REQUIRE(dip.orbital_pairs.size() == 1);
  CHECK(dip.norm == 0.0);
  CHECK(dip.total == std::array<double, 3>{0.0, 0.0, 0.0});
  CHECK(dip.orbital_pairs[0].norm == 0.0);
  const auto charges = mulliken_transition_charges(w, ex, 1);
  CHECK(charges.alpha.isZero(0.0));
  CHECK(charges.beta.isZero(0.0));

  const auto lam = lambda_index(w, ex, 1, -1.0);
  REQUIRE(lam.contributions.size() == 1);
  CHECK(lam.contributions[0].left == 8);
  CHECK(lam.contributions[0].right == nb + 10);
  CHECK(std::isfinite(lam.value));

  const auto major = major_mo_transitions(w, ex);
  REQUIRE(major.states[0].size() == 1);
  CHECK(major.file_text.find("Ha-1 -> Lb+2 100.0%") != std::string::npos);
  const auto he = hole_electron_orbitals(w, ex, 1);
  CHECK(std::abs(he.hole[7] - 1.0) < 1e-12);
  CHECK(std::abs(he.electron[nb + 9] - 1.0) < 1e-12);
  CHECK(he.report.find(" MO    8A, Occ:") != std::string::npos);
  CHECK(he.report.find(" MO   10B, Occ:") != std::string::npos);

  const auto grid = grid_fixed_spacing(w, 5, {0.5}, 6.0);
  const std::vector<PointCharge> point_charges{{Vec3{0.0, 0.0, 0.0}, 0.1}};
  const auto polar = density_polarization(w, ex, point_charges, grid, 1, 2, false);
  CHECK(polar.states[0].c_k == 0.0);
  CHECK(polar.selected_transition_density.isZero(0.0));
}

#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <fstream>

#include "example_guard.hpp"
#include "openmtf/excitation.hpp"

using namespace openmtf;

TEST_CASE("Gaussian excitation output parser reads states and configurations", "[excitation]") {
  require_examples();
  const auto d = read_excitations(OPENMTF_EXAMPLES_DIR "/excit/4-nitroaniline.out");
  REQUIRE(d.program == ExcitationProgram::Gaussian);
  REQUIRE(d.states.size() == 3);
  CHECK(d.states[0].index == 1);
  CHECK(d.states[0].multiplicity == 1);
  CHECK(std::abs(d.states[0].energy_ev - 4.0557) < 1e-12);
  CHECK(std::abs(d.states[0].wavelength_nm - 305.71) < 1e-12);
  CHECK(std::abs(d.states[0].oscillator_strength) < 1e-12);
  REQUIRE(!d.states[0].transitions.empty());
  CHECK(d.states[0].transitions.front().left == 11);
  CHECK(d.states[0].transitions.front().right == 38);
  CHECK(d.states[0].transitions.front().direction == ExcitationDirection::Forward);
  CHECK(std::abs(d.states[0].transitions.front().coefficient - 0.00017) < 1e-12);
  CHECK(std::abs(d.states[1].energy_ev - 4.2762) < 1e-12);
  CHECK(std::abs(d.states[1].oscillator_strength - 0.3372) < 1e-12);
  CHECK(std::abs(d.states[2].energy_ev - 4.5846) < 1e-12);
}

TEST_CASE("ORCA excitation output parser reads states configurations and spectrum", "[excitation]") {
  require_examples();
  const auto d = read_excitations(OPENMTF_EXAMPLES_DIR "/excit/g_factor/TDDFT_S0geom_ORCA.out");
  REQUIRE(d.program == ExcitationProgram::Orca);
  REQUIRE(d.states.size() == 30);
  CHECK(d.states[0].index == 1);
  CHECK(d.states[0].multiplicity == 1);
  CHECK(std::abs(d.states[0].energy_ev - 3.649183) < 1e-6);
  CHECK(std::abs(d.states[0].oscillator_strength - 0.002576269) < 1e-12);
  CHECK(std::abs(d.states[0].electric_dipole[1] - 0.16930) < 1e-12);
  REQUIRE(!d.states[0].transitions.empty());
  CHECK(d.states[0].transitions.front().left == 82);
  CHECK(d.states[0].transitions.front().right == 88);
  CHECK(d.states[0].transitions.front().left_spin == Spin::Alpha);
  CHECK(d.states[0].transitions.front().right_spin == Spin::Alpha);
  CHECK(std::abs(d.states[0].transitions.front().coefficient - 0.020280) < 1e-12);
}

TEST_CASE("Plain-text excitation parser preserves de-excitation direction", "[excitation]") {
  const std::string path = std::string(OPENMTF_TEST_TMPDIR) + "/state.txt";
  {
    std::ofstream out(path);
    out << " Excited State   1  1  4.123456\n"
           "     11 ->   38   0.125000\n"
           "     36 <- 185  -0.025000\n";
  }
  const auto d = read_excitations(path);
  REQUIRE(d.program == ExcitationProgram::PlainText);
  REQUIRE(d.states.size() == 1);
  CHECK(d.states[0].multiplicity == 1);
  CHECK(std::abs(d.states[0].energy_ev - 4.123456) < 1e-12);
  REQUIRE(d.states[0].transitions.size() == 2);
  CHECK(d.states[0].transitions[1].direction == ExcitationDirection::Backward);
  CHECK(std::abs(d.states[0].transitions[1].coefficient + 0.025) < 1e-12);
}

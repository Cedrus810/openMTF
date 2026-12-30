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

TEST_CASE("GAMESS-US excitation output parser splits X and Y amplitudes", "[excitation]") {
  require_examples();
  const auto d = read_excitations(OPENMTF_EXAMPLES_DIR "/excit/H2CO_TDDFT_GAMESS.gms");
  REQUIRE(d.program == ExcitationProgram::Gamess);
  REQUIRE(d.states.size() == 3);
  const auto& s = d.states[1];
  CHECK(s.index == 2);
  CHECK(s.multiplicity == 1);
  CHECK(std::abs(s.energy_ev - 9.089068) < 1e-12);
  CHECK(std::abs(s.oscillator_strength - 0.160018) < 1e-12);
  REQUIRE(s.transitions.size() == 4);
  CHECK(s.transitions[3].left == 8);
  CHECK(s.transitions[3].right == 10);
  CHECK(s.transitions[2].direction == ExcitationDirection::Forward);
  CHECK(s.transitions[3].direction == ExcitationDirection::Backward);
  CHECK(std::abs(s.transitions[2].coefficient + 0.998020 / std::sqrt(2.0)) < 1e-12);
  CHECK(std::abs(s.transitions[3].coefficient - 0.024955 / std::sqrt(2.0)) < 1e-12);
}

TEST_CASE("Firefly excitation output parser reorders de-excitations", "[excitation]") {
  require_examples();
  const auto d = read_excitations(OPENMTF_EXAMPLES_DIR "/excit/H2CO_TDDFT_Firefly.gms");
  REQUIRE(d.program == ExcitationProgram::Firefly);
  REQUIRE(d.states.size() == 4);
  const auto& s = d.states[3];
  CHECK(s.multiplicity == 1);
  CHECK(std::abs(s.energy_ev - 9.7922) < 1e-12);
  CHECK(std::abs(s.wavelength_nm - 126.62) < 1e-12);
  CHECK(std::abs(s.oscillator_strength - 0.0403700) < 1e-12);
  REQUIRE(s.transitions.size() == 14);
  CHECK(s.transitions[1].left == 4);
  CHECK(s.transitions[1].right == 10);
  CHECK(s.transitions[1].direction == ExcitationDirection::Backward);
  CHECK(std::abs(s.transitions[1].coefficient - 0.02207361 / std::sqrt(2.0)) < 1e-12);
}

TEST_CASE("GAMESS-US unrestricted excitations keep spin and normalization", "[excitation]") {
  // Synthetic: columns follow the unrestricted branch of excittrans.f90:1008 (coefficients in columns 22-48, BET marks
  // beta).
  const std::string path = std::string(OPENMTF_TEST_TMPDIR) + "/ugamess.gms";
  {
    std::ofstream out(path);
    out << "          *         GAMESS VERSION = 18 AUG 2016 (R1)          *\n"
           " SCFTYP=UHF          RUNTYP=ENERGY       EXETYP=RUN\n\n"
           " STATE #   1  ENERGY =    6.000000 EV\n"
           " OSCILLATOR STRENGTH =    0.100000\n"
           "     OCC     VIR  AMPLITUDE      AMPLITUDE\n"
           "     ---     ---   --------       --------\n"
           "      8      10  ALP   0.800000      -0.010000\n"
           "      7       9  BET   0.600000       0.020000\n\n";
  }
  const auto d = read_excitations(path);
  REQUIRE(d.states.size() == 1);
  CHECK(d.states[0].multiplicity == 0);
  const auto& t = d.states[0].transitions;
  REQUIRE(t.size() == 4);
  CHECK(t[0].left_spin == Spin::Alpha);
  CHECK(t[2].left_spin == Spin::Beta);
  CHECK(t[2].right_spin == Spin::Beta);
  CHECK(std::abs(t[2].coefficient - 0.6) < 1e-12);
}

namespace {
ExcitationData read_bdf_text(const std::string& name, const std::string& text) {
  const std::string path = std::string(OPENMTF_TEST_TMPDIR) + "/" + name;
  std::ofstream(path) << text;
  return read_excitations(path);
}
}  // namespace

// The BDF fragments below are outputs shown in the BDF manual (guide/TD and Application pages).
TEST_CASE("BDF excitation output parser keeps the sign of c_i", "[excitation]") {
  const auto d = read_bdf_text(
      "azulene_bdf.out",
      R"( No.     1    w=      1.6155 eV     -385.8030480568 a.u.  f=    0.0026   D<Pab>= 0.0000   Ova= 0.4881
      CV(0):    A(  33 )->   A(  36 )  c_i: -0.1361  Per:  1.9%  IPA:     5.454 eV  Oai: 0.7151
      CV(0):    A(  34 )->   A(  35 )  c_i: -0.9847  Per: 97.0%  IPA:     2.582 eV  Oai: 0.4815

 No.     2    w=      3.3776 eV     -385.7382935086 a.u.  f=    0.0013   D<Pab>= 0.0000   Ova= 0.8097
      CV(0):    A(  33 )->   A(  35 )  c_i: -0.6839  Per: 46.8%  IPA:     4.083 eV  Oai: 0.8197
      CV(0):    A(  34 )->   A(  36 )  c_i:  0.7092  Per: 50.3%  IPA:     3.953 eV  Oai: 0.8078

)");
  REQUIRE(d.program == ExcitationProgram::Bdf);
  REQUIRE(d.states.size() == 2);
  const auto& s = d.states[1];
  CHECK(s.multiplicity == 1);
  CHECK(std::abs(s.energy_ev - 3.3776) < 1e-12);
  CHECK(std::abs(s.oscillator_strength - 0.0013) < 1e-12);
  REQUIRE(s.transitions.size() == 2);
  CHECK(s.transitions[0].left == 33);
  CHECK(s.transitions[0].right == 35);
  CHECK(std::abs(s.transitions[0].coefficient + 0.6839 / std::sqrt(2.0)) < 1e-12);
  CHECK(std::abs(s.transitions[1].coefficient - 0.7092 / std::sqrt(2.0)) < 1e-12);
}

TEST_CASE("BDF orbitals of irreps are renumbered by the active orbital list", "[excitation]") {
  const auto d = read_bdf_text("water_bdf.out",
                               R"(            Print [Active] Orbital List
             ---[Alpha set]---
  idx irep (rep,ibas,type)       F_av(eV)     iact
---------------------------------------------------
   1    1   A1     1   2          -520.34813    0.05
   2    1   A1     2   2           -26.42196    1.84
   3    3   B1     1   2           -13.66589    2.96
   4    1   A1     3   2            -9.50404    2.49
   5    4   B2     1   2            -7.62124    2.12
   6    1   A1     4   0             1.23186    9.86
   7    3   B1     2   0             3.27539   11.48

 No.     1    w=      9.3784 eV      -76.0358398606 a.u.  f= 0.0767   D<Pab>= 0.0000   Ova= 0.5201
      CV(0):   A1(   3 )->  A1(   4 )  c_i:  0.9883  Per: 97.7%  IPA:    10.736 eV  Oai: 0.5163
      CV(0):   B1(   1 )->  B1(   2 )  c_i: -0.1265  Per:  1.6%  IPA:    16.941 eV  Oai: 0.6563

 No.     1    w=      8.0000 eV      -76.0000000000 a.u.  f= 0.0000   D<Pab>= 2.0000   Ova= 0.5201
      CV(1):   B2(   1 )->  A1(   4 )  c_i:  1.0000  Per: 100.0%  IPA:    8.853 eV  Oai: 0.5163
)");
  REQUIRE(d.states.size() == 2);
  CHECK(std::abs(d.states[0].oscillator_strength - 0.0767) < 1e-12);
  const auto& t = d.states[0].transitions;
  REQUIRE(t.size() == 2);
  CHECK(t[0].left == 4);
  CHECK(t[0].right == 6);
  CHECK(t[1].left == 3);
  CHECK(t[1].right == 7);
  CHECK(d.states[1].index == 2);
  CHECK(d.states[1].multiplicity == 3);
  CHECK(d.states[1].transitions[0].left == 5);
}

TEST_CASE("BDF open-shell pairs keep spin and normalization", "[excitation]") {
  // First pair as in the manual, second one in the form of its spin-flip summary; irreps set to A.
  const auto d = read_bdf_text(
      "open_bdf.out",
      R"( No.     1    w=      2.8862 eV     -594.3472248862 a.u.  f= 0.0000   D<Pab>= 0.0717   Ova= 0.5262
     CO(bb):    A(  20 )->   A(  24 )  c_i: -0.9623  Per: 92.6%  IPA:     8.586 eV  Oai: 0.5360
     OO(ab):    A(   6 )->   A(   5 )  c_i:  0.2040  Per:  4.2%  IPA:    13.866 eV  Oai: 0.4328
)");
  REQUIRE(d.states.size() == 1);
  CHECK(d.states[0].multiplicity == 0);
  const auto& t = d.states[0].transitions;
  REQUIRE(t.size() == 2);
  CHECK(t[0].left_spin == Spin::Beta);
  CHECK(t[0].right_spin == Spin::Beta);
  CHECK(std::abs(t[0].coefficient + 0.9623) < 1e-12);
  CHECK(t[1].left_spin == Spin::Alpha);
  CHECK(t[1].right_spin == Spin::Beta);
}

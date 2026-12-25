#include <catch2/catch_test_macros.hpp>
#include <fstream>

#include "example_guard.hpp"
#include "openmtf/nbo.hpp"

using namespace openmtf;

TEST_CASE("NBO output parser reads NAO list and NAOMO", "[nbo]") {
  require_examples();
  const NaoInfo n = read_nbo_output(OPENMTF_EXAMPLES_DIR "/H2O_NAOMO.out");
  REQUIRE(n.natoms == 3);
  REQUIRE(n.nnao == 19);
  REQUIRE(n.nmo == 19);
  CHECK_FALSE(n.open_shell);
  CHECK(n.naomo.rows() == 19);
  CHECK(n.naomo.cols() == 19);
  CHECK(std::abs(n.occupancy[0][0] - 1.99992) < 1e-12);
  // The original (orballcomp_NAO) does not normalize: composition = NAOMO coefficient^2 x 100, with the four-decimal
  // coefficients printed by NBO. Reference values are summed per atom directly from the raw coefficients of
  // H2O_NAOMO.out (first and last MO); the original prints 99.880 / 0.060 / 0.060 for MO 1.
  const auto first = nao_orbital_composition(n, 0);  // C++ API: 0-based orbital index
  CHECK(first.orbital == 0);
  CHECK(std::abs(first.atom_percent[0] - 99.879833) < 1e-9);
  CHECK(std::abs(first.atom_percent[1] - 0.060320) < 1e-9);
  CHECK(std::abs(first.atom_percent[2] - 0.060320) < 1e-9);
  CHECK(std::abs(first.atom_percent.sum() - 100.000473) < 1e-9);
  const auto last = nao_orbital_composition(n, 18);
  CHECK(std::abs(last.atom_percent[0] - 99.911901) < 1e-9);
  CHECK(std::abs(last.atom_percent[1] - 0.043061) < 1e-9);
  CHECK(std::abs(last.atom_percent[2] - 0.043061) < 1e-9);
  CHECK(std::abs(last.atom_percent.sum() - 99.998023) < 1e-9);
  CHECK_THROWS_AS(nao_orbital_composition(n, -1), std::invalid_argument);
  CHECK_THROWS_AS(nao_orbital_composition(n, 19), std::invalid_argument);
  CHECK_THROWS_AS(nao_multicenter_bond_order(n, {1, 2}), std::invalid_argument);
}

TEST_CASE("NBO output parser reads DMNAO and decomposes Wiberg order", "[nbo]") {
  require_examples();
  const NaoInfo n = read_nbo_output(OPENMTF_EXAMPLES_DIR "/H2CO_DMNAO.out");
  REQUIRE(n.natoms == 4);
  REQUIRE(n.nnao == 34);
  REQUIRE(n.dmnao.rows() == 34);
  CHECK(n.nmo == 0);
  const auto mc = nao_multicenter_bond_order(n, {1, 2});
  CHECK(std::abs(mc.total - 0.92927302) < 1e-8);
  const auto d = decompose_wiberg_nao(n, 1, 2);
  CHECK(std::abs(d.total - mc.total) < 1e-12);
  double sum = 0.0;
  for (const auto& p : d.pairs)
    sum += p.total;
  CHECK(std::abs(sum - d.total) < 1e-12);
}

TEST_CASE("NBO open-shell set metadata keeps the total-density section", "[nbo]") {
  const std::string path = std::string(OPENMTF_TEST_TMPDIR) + "/open_shell_nbo.out";
  {
    std::ofstream out(path);
    out << "Alpha spin orbitals\n"
           "NATURAL POPULATIONS: total\n"
           " 1 O 1 S Cor(1S) 1.99992 -20.39645\n"
           "NATURAL POPULATIONS: alpha\n"
           " 1 O 1 S Val(2S) 1.74644 -1.14691\n"
           "NATURAL POPULATIONS: beta\n"
           " 1 O 1 S Ryd(3S) 0.00135 1.42530\n";
  }
  const NaoInfo n = read_nbo_output(path);
  REQUIRE(n.open_shell);
  REQUIRE(n.nnao == 1);
  CHECK(n.set[0] == "Cor");
  CHECK(n.set_spin[0][0] == "Cor");
  CHECK(n.set_spin[0][1] == "Val");
  CHECK(n.set_spin[0][2] == "Ryd");
  CHECK(std::abs(n.occupancy[0][0] - 1.99992) < 1e-12);
  CHECK(std::abs(n.occupancy[0][1] - 1.74644) < 1e-12);
  CHECK(std::abs(n.occupancy[0][2] - 0.00135) < 1e-12);
}

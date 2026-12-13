#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <string>

#include "example_guard.hpp"
#include "openmtf/basin.hpp"
#include "openmtf/io.hpp"

using namespace openmtf;

// Reference values: Multiwfn 2026.11.29 main menu 17 (and 7 -> 14, 9 -> 12), nt=1, low-quality grid
// (experiments/2026-12-05_P4R_M5, cases named in comments).
namespace {
const std::string EX = OPENMTF_EXAMPLES_DIR;
bool has(const std::string& text, const std::string& line) {
  return text.find(line) != std::string::npos;
}
}  // namespace

TEST_CASE("basin analysis: generation, uniform-grid integration and LI/DI match Multiwfn", "[basin]") {
  require_examples();
  Basins b(read_wavefunction(EX + "/H2O.fch"), 4);  // H2O_rho
  const std::string g = b.generate(1, BasinGridSetup{});
  CHECK(has(g, " Number of points in X,Y,Z is   53   65   57   Total:      196365"));
  CHECK(has(g, " There are        9442 grids at basin boundary"));
  CHECK(has(g, " The number of interbasin grids:        9235"));
  CHECK(b.num_attractors() == 3);
  CHECK(has(b.integrate(1), "       2          9.0096592495        880.26400000"));
  CHECK(has(b.lidi(1), "     1    0.60699926    0.60172663    0.00527263"));
  // ELF basins and labels (H2O_elf)
  Basins e(read_wavefunction(EX + "/H2O.fch"), 4);
  e.generate(9, BasinGridSetup{});
  CHECK(e.num_attractors() == 5);
  const std::string lab = e.elf_labels();
  CHECK(has(lab, " Basin    3  Pop.:  2.2327  Vol.:   42.035  Label: V(O1)"));
  CHECK(has(lab, " Basin    5  Pop.:  2.0549  Vol.:    0.057  Label: C(O1)"));
}

TEST_CASE("basin analysis: mixed grids, boundary refinement and the P3 entries match Multiwfn", "[basin]") {
  require_examples();
  const auto h2o = read_wavefunction(EX + "/H2O.fch");
  Basins b(h2o, 4);  // H2O_mix: 7 -> 1, then 7 -> 2 (refines the labels)
  b.generate(1, BasinGridSetup{});
  CHECK(has(b.integrate_mixed(1, 1), "       2          9.2594478815         880.264         137.288"));
  CHECK(has(b.integrate_mixed(2, 1), "       2          9.1623513781         876.240         133.264"));
  Eigen::VectorXd q;  // H2O_aimchg
  aim_charges(h2o, 1, &q, nullptr, 4);
  REQUIRE(q.size() == 3);
  CHECK(std::abs(q(0) - -1.15297385) <= 1e-8);
  CHECK(std::abs(q(1) - 0.57480063) <= 1e-8);
  CHECK(std::abs(q(2) - 0.57817323) <= 1e-8);
  // O2_aimdi: open shell, uniform-grid BOM as in the original
  CHECK(has(aim_di(read_wavefunction(EX + "/O2.fch"), 1, 0.05, nullptr, 4),
            " #    1:    1(O )    2(O ) Alpha:   0.718760 Beta:  1.520337 Total:  2.239098"));
}

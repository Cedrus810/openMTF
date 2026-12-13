#include <catch2/catch_test_macros.hpp>
#include <cmath>

#include "example_guard.hpp"
#include "openmtf/io.hpp"
#include "openmtf/weak.hpp"

using namespace openmtf;

// Reference values: Multiwfn 2026.11.29 main menu 20, low-quality grid, nt=1
// (experiments/2026-12-04_P4R_M2, cases H2O_nci_A, igmO2_igmh_A, vdwH2O_C).
namespace {
bool close_e(double got, double ref, int digits = 8) {  // within one unit of the last printed digit of E16.8
  const double u = std::pow(10.0, std::floor(std::log10(std::abs(ref))) - (digits - 1));
  return std::abs(got - ref) <= u * (1 + 1e-6);
}
}  // namespace

TEST_CASE("NCI scatter, IGMH integrals and vdW potential match Multiwfn", "[weak]") {
  require_examples();
  EvalOptions eo;
  eo.nthreads = 4;
  const auto h2o = read_wavefunction(OPENMTF_EXAMPLES_DIR "/H2O.fch");
  const WeakScatter s = weak_scatter(h2o, 1, weak_grid(h2o, 1), {}, eo);
  REQUIRE(s.grid.nx == 37);
  REQUIRE(s.grid.ny == 71);
  REQUIRE(s.grid.nz == 50);
  CHECK(close_e(s.f1(0), -0.49697230e-3));
  CHECK(close_e(s.f2(0), 0.51528743e1));
  CHECK(close_e(s.f1(8564), -0.19165167e-1));
  CHECK(close_e(s.f2(8564), 0.14938826e1));

  const auto o2 = read_wavefunction(OPENMTF_EXAMPLES_DIR "/O2.fch");
  IgmOptions o;
  o.type = 2;
  o.fragments = {{1}, {2}};
  o.nthreads = 4;
  const IgmResult r = igm_analysis(o2, igm_grid(o2, 1), o);
  CHECK(std::abs(r.dg_int - 1.009046) < 1e-6);
  CHECK(std::abs(r.dg_inter_int - 1.009046) < 1e-6);
  CHECK(std::abs(r.dg_intra_int) < 1e-6);

  const VdwPotentialGrids v = vdw_potential(h2o, vdw_grid(h2o, 1), 6, 4);
  REQUIRE(v.grid.nx == 47);
  REQUIRE(v.grid.ny == 56);
  REQUIRE(v.grid.nz == 51);
  // cube order (i outer, k inner) index 5000 -> i=1, j=42, k=2
  const double val = v.vdw(1 + 47 * (42 + 56 * 2));
  CHECK(std::abs(val - (-1.11525e-2)) <= 1e-7 * (1 + 1e-6));
}

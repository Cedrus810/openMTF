#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <string>
#include <vector>

#include "example_guard.hpp"
#include "openmtf/io.hpp"
#include "openmtf/topology.hpp"

using namespace openmtf;

// Reference values: Multiwfn 2026.11.29 main menu 2, nt=1 (experiments/2026-12-04_P4R_M4, cases named in comments).
namespace {
const std::string EX = OPENMTF_EXAMPLES_DIR;
bool has(const std::string& text, const std::string& line) {
  return text.find(line) != std::string::npos;
}
bool within(const Vec3& got, const Vec3& ref, double unit) {
  for (int c = 0; c < 3; ++c)
    if (std::abs(got[static_cast<size_t>(c)] - ref[static_cast<size_t>(c)]) > unit * (1 + 1e-9))
      return false;
  return true;
}
std::vector<int> types(const Topology& t) {
  std::vector<int> ty;
  for (const auto& c : t.cps())
    ty.push_back(c.type);
  return ty;
}
}  // namespace

TEST_CASE("topology of rho: CP search, properties and paths match Multiwfn", "[topology]") {
  require_examples();
  // acet_rho: search 2 and 3, paths 8, CP 9 from CPprop.txt
  Topology t(read_wavefunction(EX + "/acetic_acid.wfn"), 4);
  CHECK(has(t.search_nuclei(), " Totally find     8 new critical points"));
  CHECK(has(t.search_pairs(), " Totally find     7 new critical points"));
  CHECK(types(t) == std::vector<int>{1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2, 2});
  CHECK(within(t.cps()[8].r, {-0.715069794717, -3.073834554659, -0.000942188206}, 1e-12));
  CHECK(has(t.cp_properties(9), " Density of all electrons:  0.3644991204E+00"));
  CHECK(has(t.generate_paths(1), " Totally found    14 new paths"));
  CHECK(t.paths().size() == 14);
  CHECK(has(t.poincare_hopf(), " Fine, Poincare-Hopf relationship is satisfied, all CPs may have been found"));
}

TEST_CASE("topology of the Laplacian, curvature and Shannon index match Multiwfn", "[topology]") {
  require_examples();
  const auto h2o = read_wavefunction(EX + "/H2O.fch");
  {  // H2O_lapl: -11 3, search 2 and 3
    Topology t(h2o, 4);
    t.select_function(3);
    t.search_nuclei();
    t.search_pairs();
    CHECK(types(t) == std::vector<int>{4, 4, 4, 3, 2, 3});
    CHECK(within(t.cps()[3].r, {-0.0, -0.795614401197, -0.406817749327}, 1e-12));
    CHECK(has(t.cp_properties(4), " Laplacian of electron density: -0.9770999551E+00"));
  }
  {  // H2O_curv: CP 4 along x
    Topology t(h2o, 4);
    t.search_nuclei();
    t.search_pairs();
    CHECK(
        has(t.curvature(4, {0, 0, 0}, {1, 0, 0}), "Electron density curvature is                 -1.7438537166 a.u."));
  }
  // benz_shannon: CPs 15,16,20,23,22,18 after search 2, 3 and paths
  Topology b(read_wavefunction(EX + "/benzene.fch"), 4);
  b.search_nuclei();
  b.search_pairs();
  b.generate_paths(1);
  const std::string s = b.shannon_aromaticity({15, 16, 20, 23, 22, 18});
  CHECK(has(s, " Total electron density:   1.8735581424"));
  CHECK(has(s, " Total Shannon entropy:   1.7917594692"));
}

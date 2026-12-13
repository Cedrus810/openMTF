#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <map>
#include <string>

#include "example_guard.hpp"
#include "openmtf/fuzzy.hpp"
#include "openmtf/io.hpp"

using namespace openmtf;

// Reference values: Multiwfn 2026.11.29 main menu 15, nt=1 (experiments/2026-12-04_P4R_M3, cases named in comments).
namespace {
bool within(double got, double ref, double unit) {
  return std::abs(got - ref) <= unit * (1 + 1e-9);
}
const std::string EX = OPENMTF_EXAMPLES_DIR;
}  // namespace

TEST_CASE("fuzzy atomic space: integrals, multipoles and partitions match Multiwfn", "[fuzzy]") {
  require_examples();
  const auto h2o = read_wavefunction(EX + "/H2O.fch");
  FuzzyOptions o;
  o.nthreads = 4;
  FuncParams par;
  // H2O_hstar_t1_rho, H2O_hi_t1_rho, H2O_mbis_t1_rho, H2O_hirsh_t1_rho: rho of O
  const std::map<Partition, double> ref{{Partition::HirshfeldStar, 8.31952751},
                                        {Partition::HirshfeldI, 8.90655731},
                                        {Partition::Mbis, 8.82532938},
                                        {Partition::Hirshfeld, 8.30202125}};
  for (const auto& [p, v] : ref) {
    FuzzyOptions op = o;
    op.partition = p;
    op.atmrad_dir = EX + "/atmrad";
    op.atomwfn_dir = EX + "/atomwfn";
    const FuzzyResult r = fuzzy_integrate(h2o, 1, par, op);
    CHECK(within(r.values(0), v, 1e-8));
    CHECK(within(r.scalars[0], 9.99999946, 1e-8));
  }
  // H2O_t2: atomic charge of O
  const FuzzyResult m = fuzzy_multipoles(h2o, false, o);
  CHECK(within(8 + m.values(0), -0.644024, 1e-6));  // charge = Z + electron monopole
  // acetic acid, Pyykko radii (acet_rad2_t1) and 5 Becke iterations (acet_iter5_t4)
  const auto acet = read_wavefunction(EX + "/acetic_acid.wfn");
  FuzzyOptions r2 = o;
  r2.radius_definition = 2;
  CHECK(within(fuzzy_integrate(acet, 1, par, r2).values(0), 8.05583561, 1e-8));
  FuzzyOptions i5 = o;
  i5.becke_iterations = 5;
  const FuzzyResult di = fuzzy_lidi(acet, i5);
  CHECK(within(di.matrix(1, 0), 0.85079982, 1e-8));
  CHECK(within(di.li(0), 7.284, 1e-3));
}

TEST_CASE("fuzzy atomic space: DI-based indices and atomic volumes match Multiwfn", "[fuzzy]") {
  require_examples();
  FuzzyOptions o;
  o.nthreads = 4;
  const auto o2 = read_wavefunction(EX + "/O2.fch");
  CHECK(within(fuzzy_lidi(o2, o).matrix(0, 1), 2.47801506, 1e-8));  // O2_t4 (UHF)
  const auto bz = read_wavefunction(EX + "/benzene.fch");
  const std::vector<std::vector<int>> ring{{1, 2, 3, 4, 5, 6}};
  CHECK(within(fuzzy_pdi(bz, ring, o).scalars[0], 0.104762, 1e-6));                // benz_t5
  CHECK(within(fuzzy_plr(bz, ring, o).scalars[0], 0.630558, 1e-6));                // benz_t10
  const FuzzyResult mci = fuzzy_multicenter_di(bz, {{1, 2, 3}, {1, 2, 3, 4}}, o);  // benz_t11
  CHECK(within(mci.scalars[0], 0.0386181, 1e-7));
  CHECK(within(mci.scalars[1], -0.0297957, 1e-7));
  CHECK(within(fuzzy_fragment_lidi(bz, {1, 2, 3, 4, 5, 6}, {7, 8, 9, 10, 11, 12}, o).scalars[2], 5.911472,
               1e-6));                                                                             // benz_t44
  CHECK(within(fuzzy_info_aromaticity(bz, 1, {1, 2, 3, 4, 5, 6}, o).scalars[0], 5.243500, 1e-6));  // benz_t12_1
  const auto sih4 = read_wavefunction(EX + "/SiH4_C6/SiH4.fch");                                   // SiH4_t13
  const FuzzyResult v = fuzzy_atomic_volume(sih4, {{1, EX + "/SiH4_C6/H.wfn"}, {14, EX + "/SiH4_C6/Si.wfn"}}, o);
  CHECK(within(v.matrix(0, 0), 54.907, 1e-3));
  CHECK(within(v.matrix(0, 1), 102.975, 1e-3));
  CHECK(within(v.matrix(1, 0), 4.930, 1e-3));
  // 101 (H2O_t101_rho) and the ispecial=2 task 99 (sp2_H2O_t99): atomic .wfn Hirshfeld spaces
  const auto h2o = read_wavefunction(EX + "/H2O.fch");
  FuzzyOptions aw = o;
  aw.atomwfn_dir = EX + "/atomwfn";
  CHECK(within(fuzzy_hirshfeld_molgrid(h2o, 1, {}, aw).scalars[0], 9.99999946, 1e-8));
  aw.ispecial2 = true;
  const FuzzyResult e99 = fuzzy_information_entropy(h2o, 99, aw);
  CHECK(within(e99.matrix(0, 0), 0.35860093, 1e-8));
  CHECK(within(e99.matrix(0, 6), 2.93216098, 1e-8));
  CHECK_THROWS(fuzzy_information_entropy(h2o, 99, o));  // needs ispecial=2
  // Overlap integrals need the Becke partition
  FuzzyOptions h = o;
  h.partition = Partition::HirshfeldStar;
  CHECK_THROWS(fuzzy_overlap_integrate(bz, 3, {}, h));
}

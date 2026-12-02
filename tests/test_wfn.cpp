#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <string>

#include "openmtf/errors.hpp"
#include "openmtf/io.hpp"
#include "wfn_writer.hpp"

using namespace openmtf;
static const std::string kTmp = OPENMTF_TEST_TMPDIR;

TEST_CASE("read a closed-shell .wfn", "[wfn]") {
  const std::string f = kTmp + "/h2.wfn";
  write_wfn(f, {{"H", 0, 0, -0.7, 1.0}, {"H", 0, 0, 0.7, 1.0}},
            {{1, 1, 1.24}, {1, 4, 0.8}, {2, 1, 1.24}, {2, 4, 0.8}},
            {{2.0, -0.6, {0.5, 0.1, 0.5, -0.1}}, {2.0, 0.3, {0.6, 0.2, -0.6, 0.2}}});
  auto w = read_wavefunction(f);
  CHECK(w.format == "wfn");
  CHECK(w.natoms() == 2);
  CHECK(w.nprims() == 4);
  CHECK(w.nmo() == 2);
  CHECK(w.atoms[1].Z == 1);
  CHECK(w.atoms[1].xyz_bohr[2] == 0.7);
  CHECK(w.gtf.prims[3].center == 1);
  CHECK(w.gtf.prims[3].type == 4);
  CHECK(w.gtf.coef(0, 1) == 0.1);
  CHECK(w.total_energy == -1.234567890123);
  CHECK(w.virial_ratio == 2.00123456);
  CHECK(w.kind == WfnKind::RestrictedSD);
  CHECK(w.n_electrons() == 4.0);
}

TEST_CASE("Multiwfn occupation rules: sum==nmo means unrestricted, other integer sets mean RO", "[wfn]") {
  const std::string f = kTmp + "/rules.wfn";
  // occupations 2,0 with nmo=2: sum == nmo and all integer -> unrestricted branch (as in Multiwfn readwfn)
  write_wfn(f, {{"He", 0, 0, 0, 2.0}}, {{1, 1, 1.0}}, {{2.0, -0.9, {1.0}}, {0.0, 0.5, {0.3}}});
  CHECK(read_wavefunction(f).kind == WfnKind::UnrestrictedSD);
  // occupations 2,1,0: sum 3 == nmo -> unrestricted too; 2,2,1 -> RO
  write_wfn(f, {{"Li", 0, 0, 0, 3.0}}, {{1, 1, 1.0}}, {{2.0, -2.0, {1.0}}, {2.0, -1.0, {0.5}}, {1.0, -0.2, {0.1}}});
  auto w = read_wavefunction(f);
  CHECK(w.kind == WfnKind::RestrictedOpenShell);
  CHECK(w.spin[2] == Spin::Alpha);
  CHECK(w.spin[0] == Spin::AlphaBeta);
  CHECK(w.n_alpha() == 3.0);
  CHECK(w.n_beta() == 2.0);
}

TEST_CASE("unrestricted .wfn: first beta orbital found by energy drop", "[wfn]") {
  const std::string f = kTmp + "/u.wfn";
  write_wfn(f, {{"Li", 0, 0, 0, 3.0}}, {{1, 1, 10.0}, {1, 1, 0.5}},
            {{1, -2.4, {0.9, 0.1}}, {1, -0.2, {0.1, 0.9}}, {1, -2.3, {0.9, 0.1}}});
  auto w = read_wavefunction(f);
  CHECK(w.kind == WfnKind::UnrestrictedSD);
  REQUIRE(w.spin.size() == 3);
  CHECK(w.spin[0] == Spin::Alpha);
  CHECK(w.spin[1] == Spin::Alpha);
  CHECK(w.spin[2] == Spin::Beta);
  CHECK(w.n_alpha() == 2.0);
  CHECK(w.n_beta() == 1.0);
}

TEST_CASE("error paths carry file and line", "[wfn][errors]") {
  const std::string f = kTmp + "/trunc.wfn";
  write_wfn(f, {{"H", 0, 0, 0, 1.0}}, {{1, 1, 1.0}, {1, 1, 0.3}, {1, 1, 0.1}, {1, 1, 0.05}, {1, 1, 0.02}, {1, 1, 0.01}},
            {{2.0, -0.5, {1, 2, 3, 4, 5, 6}}}, /*truncate_coefs=*/true);
  try {
    read_wavefunction(f);
    FAIL("expected ParseError");
  } catch (const ParseError& e) {
    CHECK_THAT(e.what(), Catch::Matchers::ContainsSubstring("trunc.wfn:"));
    CHECK_THAT(e.what(), Catch::Matchers::ContainsSubstring("end of file"));
    CHECK(e.line() > 0);
  }
  CHECK_THROWS_AS(read_wavefunction(kTmp + "/x.unknown"), Unsupported);
  CHECK_THROWS_AS(read_wavefunction(kTmp + "/does_not_exist.wfn"), ParseError);

  const std::string g = kTmp + "/badtype.wfn";
  write_wfn(g, {{"H", 0, 0, 0, 1.0}}, {{1, 57, 1.0}}, {{2.0, -0.5, {1.0}}});
  CHECK_THROWS_AS(read_wavefunction(g), Unsupported);
}

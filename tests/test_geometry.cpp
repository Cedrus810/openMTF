#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <sstream>
#include <string>

#include "example_guard.hpp"
#include "gtf_build.hpp"
#include "openmtf/geometry.hpp"
#include "openmtf/io.hpp"

using namespace openmtf;

namespace {
const std::string EX = OPENMTF_EXAMPLES_DIR;
}  // namespace

TEST_CASE("CObas2CO (regenerate_gtf_coef) reproduces the GTF coefficients of the readers", "[geometry]") {
  require_examples();
  for (const char* f :
       {"H2O.fch", "Au_def2TZVP.fch", "H2CO_aVTZ.fch", "C6H5Br.mwfn", "ferrocene.mwfn", "HNO2_FOD.molden.input"}) {
    Wavefunction w = read_wavefunction(EX + "/" + f);
    REQUIRE(w.basis.has_value());
    const Eigen::MatrixXd before = w.gtf.coef;
    detail::regenerate_gtf_coef(w);
    INFO(f);
    CHECK((w.gtf.coef.array() == before.array()).all());
  }
}

TEST_CASE("Dipole alignment works from a primitive-only wavefunction", "[geometry]") {
  require_examples();
  Wavefunction w = read_wavefunction(EX + "/acetic_acid.wfn");
  REQUIRE(!w.basis.has_value());
  const std::string text = geom_align(w, 7, {}, {0.0, 0.0, 0.0}, 1);
  const std::string marker = "X,Y,Z of the dipole moment:";
  const auto pos = text.find(marker);
  REQUIRE(pos != std::string::npos);
  std::istringstream ss(text.substr(pos + marker.size()));
  double x = 0.0, y = 0.0, z = 0.0;
  REQUIRE(ss >> x >> y >> z);
  CHECK(std::abs(x - 1.240610) < 5.0e-7);
  CHECK(std::abs(y - -1.143727) < 5.0e-7);
  CHECK(std::abs(z - -0.000379) < 5.0e-7);
}

#include <catch2/catch_test_macros.hpp>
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

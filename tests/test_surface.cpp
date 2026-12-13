#include <catch2/catch_test_macros.hpp>
#include <string>

#include "example_guard.hpp"
#include "openmtf/io.hpp"
#include "openmtf/surface.hpp"

using namespace openmtf;

// Reference values: Multiwfn 2026.11.29 main menu 12, nt=1 (experiments/2026-12-05_P4R_M6, cases named in comments).
namespace {
const std::string EX = OPENMTF_EXAMPLES_DIR;
bool has(const std::string& text, const std::string& line) {
  return text.find(line) != std::string::npos;
}
}  // namespace

TEST_CASE("surface analysis: rho isosurface with mapped ESP matches Multiwfn", "[surface]") {
  require_examples();
  Surface s(read_wavefunction(EX + "/H2O.fch"), 4);  // H2O_esp: default settings
  const std::string a = s.analyze();
  CHECK(has(a, " Volume:   177.08109 Bohr^3  (  26.24071 Angstrom^3)"));
  CHECK(has(a, " Overall surface area:         154.10505 Bohr^2  (  43.15381 Angstrom^2)"));
  CHECK(has(a, "*    1 -0.06231728   -1.695739  -39.104715      -0.056580  -0.009702   1.867185"));
  CHECK(has(a, " Overall variance (sigma^2_tot):  0.00069662 a.u.^2 (   274.30699 (kcal/mol)^2)"));
  CHECK(has(a, " Balance of charges (nu):   0.24938017"));
  CHECK(has(a, " Nonpolar surface area (|ESP| <= 10 kcal/mol):      7.77 Angstrom^2  ( 18.00 %)"));
  // option 12 on the oxygen
  CHECK(has(s.local_properties({1}, false),
            " Minimal value:   -39.104715 kcal/mol   Maximal value:    -4.668009 kcal/mol"));
}

TEST_CASE("surface analysis: Hirshfeld surface and contact area match Multiwfn", "[surface]") {
  require_examples();
  Surface s(read_wavefunction(EX + "/PhenolDimer.wfn"), 4);  // PD_hirsh: Hirshfeld surface of atoms 1-13
  std::vector<int> frag;
  for (int i = 1; i <= 13; ++i)
    frag.push_back(i);
  s.set_surface(5, 0.5, 1, {}, frag);
  const std::string a = s.analyze();
  CHECK(has(a, " Volume:  3282.05960 Bohr^3  ( 486.35105 Angstrom^3)"));
  CHECK(has(a, " Overall surface area:         267.58931 Bohr^2  (  74.93264 Angstrom^2)"));
  const std::string c = s.contact_analysis();
  CHECK(has(c, "The area of the local contact surface is    74.933 Angstrom^2"));
  CHECK(has(c, "The number of points on the contact surface:              6819"));
}

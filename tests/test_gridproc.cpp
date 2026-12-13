#include <catch2/catch_test_macros.hpp>

#include <filesystem>
#include <fstream>
#include <string>
#include <thread>

#include "openmtf/gridproc.hpp"

using namespace openmtf;

namespace {
// 4 x 3 x 5 grid with gridv2 skewed in the XY plane; reference numbers from Multiwfn 2026.11.29 main menu 13 on this
// file (experiments/2026-12-04_P4R_M1/unit/: 17 -> 1, 18 -> Z -> 7, 19 0.5/0.4/ENTER -> y, 9 with three points).
const char* kTiny =
    " tiny\n"
    " tiny\n"
    "    2   -0.600000   -0.400000   -0.800000\n"
    "    4    0.400000    0.000000    0.000000\n"
    "    3    0.150000    0.350000    0.000000\n"
    "    5    0.000000    0.000000    0.300000\n"
    "    8    8.000000    0.200000    0.100000    0.000000\n"
    "    1    1.000000    0.900000    0.300000    0.400000\n"
    "  4.00452E-001  5.17367E-001  5.92951E-001  5.77734E-001  4.63134E-001\n"
    "  5.78744E-001  7.27689E-001  8.20001E-001  7.87893E-001  6.19603E-001\n"
    "  6.38512E-001  7.74309E-001  8.52039E-001  8.02199E-001  6.12730E-001\n"
    "  6.52765E-001  7.75787E-001  8.41892E-001  7.82952E-001  5.87149E-001\n"
    "  7.63464E-001  9.24167E-001  1.01570E+000  9.55262E-001  7.28493E-001\n"
    "  7.12330E-001  8.51698E-001  9.28162E-001  8.66432E-001  6.53444E-001\n"
    "  6.52765E-001  7.75787E-001  8.41892E-001  7.82952E-001  5.87149E-001\n"
    "  6.48896E-001  8.02016E-001  8.93784E-001  8.50771E-001  6.60233E-001\n"
    "  5.04984E-001  6.35373E-001  7.16280E-001  6.88479E-001  5.41694E-001\n"
    "  4.00452E-001  5.17367E-001  5.92951E-001  5.77734E-001  4.63134E-001\n"
    "  3.16669E-001  4.53250E-001  5.50319E-001  5.60583E-001  4.75836E-001\n"
    "  1.59853E-001  2.82556E-001  3.76996E-001  4.09340E-001  3.73720E-001\n";

Cube tiny() {
  const std::string fn = std::string(OPENMTF_TEST_TMPDIR) + "/gridproc_tiny.cub";
  // Tests run in parallel share the file: write privately and swap it in atomically so a concurrent
  // reader never sees a half-written cube.
  const std::string tmp = fn + ".tmp." +
                          std::to_string(std::hash<std::thread::id>{}(std::this_thread::get_id()));
  std::ofstream(tmp) << kTiny;
  std::filesystem::rename(tmp, fn);
  return read_cube(fn);
}
bool has(const std::string& text, const std::string& line) { return text.find(line) != std::string::npos; }
}  // namespace

TEST_CASE("grid statistics and integral curves match Multiwfn on a skewed grid", "[gridproc]") {
  const Cube c = tiny();
  const GridProcText s = gridproc_statistics(c, {});
  CHECK(has(s.report, " The minimum value:  0.15985300E+00 at    0.900000    0.300000   -0.800000 Bohr"));
  CHECK(has(s.report, " Differential element:   0.0420000000 Bohr^3"));
  CHECK(has(s.report, " Average value:  0.64831448E+00"));
  CHECK(has(s.report, " Root mean square (RMS):  0.67315632E+00"));
  CHECK(has(s.report, " Standard deviation:  0.18118433E+00"));
  CHECK(has(s.report, " Integral of all data:                       1.6337524980"));
  CHECK(has(s.report, " Positive part:          0.09229724         -0.05002912         -0.19014498"));
  const IntegralCurves ic = gridproc_integral_curves(c, 'Z');
  CHECK(ic.intcurve_txt ==
      "   -0.80000000   -0.42334177        0.2700552120\n"
      "   -0.50000000   -0.26458861        0.6076245840\n"
      "   -0.20000000   -0.10583544        0.9865891980\n"
      "    0.10000000    0.05291772        1.3495671000\n"
      "    0.40000000    0.21167088        1.6337524980\n");
  CHECK(has(ic.report, " Minimum and maximum of local integral curve:  0.90018404E+00  0.12632154E+01"));
  CHECK_THROWS_AS(gridproc_integral_curves(c, 'X'), std::invalid_argument);  // gridv1 . gridv2 != 0
  CHECK_THROWS_AS(gridproc_plane(c, 2, 0.0), std::invalid_argument);         // orthogonal grids only
}

TEST_CASE("grid translation with atom wrapping and plane projection match Multiwfn", "[gridproc]") {
  Cube c = tiny();
  const GridProcText t = gridproc_translate(c, 0.5, 0.4, 0.0, true);
  CHECK(has(t.report, " Translate along the 1st axis by    2 grids"));
  CHECK(has(t.report, " Translation vector:    0.502718    0.185212    0.000000 Angstrom"));
  CHECK(has(t.report, "wrap them into the box"));
  REQUIRE(c.atoms.size() == 2);
  CHECK(std::abs(c.atoms[0].xyz_bohr[0] - 1.15) < 5e-7);
  CHECK(std::abs(c.atoms[0].xyz_bohr[1] - 0.45) < 5e-7);
  CHECK(std::abs(c.atoms[1].xyz_bohr[0] - (-0.2)) < 5e-7);
  CHECK(std::abs(c.atoms[1].xyz_bohr[1] - (-0.4)) < 5e-7);
  // in the reference run option 9 follows option 19, i.e. it works on the translated grid
  const GridProcText p = gridproc_plane_points(c, {Vec3{0, 0, 0}, Vec3{0.3, 0, 0.2}, Vec3{0, 0.3, 0.1}}, 0.0, true);
  CHECK(has(p.report, " The angle between your defined plane and XY plane is  36.70 degrees"));
  CHECK(has(p.report, "        15 points are presented in the plane you defined"));
  CHECK(p.file.rfind(
      "  -0.391804  -0.248820   0.000000     0.635373000000000\n"
      "  -0.339700  -0.077244   0.000000     0.775787000000000\n"
      "  -0.128842  -0.223174   0.000000     0.376996000000000\n", 0) == 0);
}

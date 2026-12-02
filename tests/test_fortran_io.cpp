#include <catch2/catch_test_macros.hpp>
#include <fstream>
#include <limits>
#include <string>

#include "fortran_fmt.hpp"
#include "fortran_io.hpp"
#include "fortran_pow.hpp"

using namespace openmtf::detail;

TEST_CASE("Fortran reals", "[fortran]") {
  double x;
  REQUIRE(parse_fortran_real(" 0.12345678E+01", x));
  CHECK(x == 1.2345678);
  REQUIRE(parse_fortran_real("-0.5D-02", x));
  CHECK(x == -0.005);
  REQUIRE(parse_fortran_real("    ", x));
  CHECK(x == 0.0);
  REQUIRE(parse_fortran_real("0.1-100", x));  // exponent letter omitted
  CHECK(x == 0.1e-100);
  CHECK_FALSE(parse_fortran_real("abc", x));
}

TEST_CASE("fixed-width fields spanning records", "[fortran]") {
  const std::string f = std::string(OPENMTF_TEST_TMPDIR) + "/fixed.txt";
  {
    std::ofstream o(f);
    // (20x,20i3) with 22 values over 2 records; (5E16.8) as Fortran writes it (one blank before a minus sign)
    o << "CENTRE ASSIGNMENTS    1  1  1  1  1  1  1  1  1  1  2  2  2  2  2  2  2  2  2  2\n";
    o << "CENTRE ASSIGNMENTS    3  3\n";
    o << "  0.10000000E+01 -0.20000000E+01  0.30000000E+01 -0.40000000E+01  0.50000000E+01\n";
    o << " -0.60000000E+01\n";
  }
  LineReader r(f);
  auto c = read_fixed_ints(r, 20, 3, 20, 22, "CENTRE");
  REQUIRE(c.size() == 22);
  CHECK(c[0] == 1);
  CHECK(c[10] == 2);
  CHECK(c[21] == 3);
  auto v = read_fixed_reals(r, 0, 16, 5, 6, "coef");
  CHECK(v[1] == -2.0);
  CHECK(v[5] == -6.0);
  CHECK(r.line_no() == 4);
  CHECK_THROWS_AS(r.next(), openmtf::ParseError);
}

TEST_CASE("Fortran descriptors print non-finite values without an exponent", "[fortran]") {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  CHECK(fmt_E(nan, 20, 10) == std::string(17, ' ') + "NaN");
  CHECK(fmt_1PE(nan, 20, 10, 3) == std::string(17, ' ') + "NaN");
  CHECK(fmt_E(std::numeric_limits<double>::infinity(), 16, 8) == std::string(8, ' ') + "Infinity");
}

TEST_CASE("integer real powers use extended-precision square and multiply", "[fortran]") {
  CHECK(powr8i4(1.1, 17) == 5.054470284992945);
  CHECK(powr8i4(0.1, 23) == 1.0000000000000013e-23);
  CHECK(powr8i4(-1.23456789012345, 19) == -54.800505808708515);
  CHECK(powr8i4(3.7, -7) == 0.00010533869446181866);
  CHECK(powr8i4(0.0, 0) == 1.0);
  CHECK(powr8i4(2.0, 10) == 1024.0);
}

TEST_CASE("loclabel semantics", "[fortran]") {
  const std::string f = std::string(OPENMTF_TEST_TMPDIR) + "/loc.txt";
  {
    std::ofstream o(f);
    o << "a\nxx $MOSPIN yy\nb\n";
  }
  LineReader r(f);
  r.next();
  r.next();
  REQUIRE(r.locate("$MOSPIN", true));
  CHECK(r.next() == "xx $MOSPIN yy");
  CHECK_FALSE(r.locate("$MOSPIN", false));
  CHECK(r.eof());
}

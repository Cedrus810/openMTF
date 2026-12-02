#include <catch2/catch_test_macros.hpp>
#include <fstream>
#include <string>

#include "fortran_io.hpp"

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

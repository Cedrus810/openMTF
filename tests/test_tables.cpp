#include <catch2/catch_test_macros.hpp>
#include <set>
#include <string>

#include "openmtf/elements.hpp"
#include "openmtf/gtf.hpp"

using namespace openmtf;

TEST_CASE("GTF names agree with power tables", "[gtf]") {
  for (int t = 1; t <= kMaxGtfType; ++t) {
    auto p = gtf_powers(t);
    std::string n(gtf_name(t));
    int cx = 0, cy = 0, cz = 0;
    for (char c : n) {
      cx += c == 'X';
      cy += c == 'Y';
      cz += c == 'Z';
    }
    if (t == 1) {
      CHECK(n == "S");
      CHECK(p.l() == 0);
    } else {
      CHECK(cx == p.ix);
      CHECK(cy == p.iy);
      CHECK(cz == p.iz);
    }
  }
  CHECK_THROWS(gtf_powers(0));
  CHECK_THROWS(gtf_powers(57));
}

TEST_CASE("each shell has all distinct Cartesian components", "[gtf]") {
  const int first[6] = {1, 2, 5, 11, 21, 36}, count[6] = {1, 3, 6, 10, 15, 21};
  for (int l = 0; l <= 5; ++l) {
    std::set<std::string> seen;
    for (int t = first[l]; t < first[l] + count[l]; ++t) {
      CHECK(gtf_l(t) == l);
      seen.insert(std::string(gtf_name(t)));
    }
    CHECK(static_cast<int>(seen.size()) == count[l]);
  }
}

TEST_CASE(".wfn g order maps onto the internal g order by name", "[gtf]") {
  // .wfn/.wfx/.molden g order (Multiwfn readwfn comment)
  const char* wfn_g[15] = {"XXXX", "YYYY", "ZZZZ", "XXXY", "XXXZ", "XYYY", "YYYZ", "XZZZ",
                           "YZZZ", "XXYY", "XXZZ", "YYZZ", "XXYZ", "XYYZ", "XYZZ"};
  for (int k = 0; k < 15; ++k) CHECK(gtf_name(gtf_type_from_wfn_g(21 + k)) == wfn_g[k]);
  CHECK(gtf_type_from_wfn_g(5) == 5);
  CHECK(gtf_type_from_wfn_g(40) == 40);
}

TEST_CASE("element names follow Multiwfn elename2idx", "[elements]") {
  CHECK(element_index("C") == 6);
  CHECK(element_index("CL") == 17);
  CHECK(element_index("cl") == 17);
  CHECK(element_index("Au") == 79);
  CHECK(element_index("Bq") == 0);
  CHECK(element_index("C1") == 0);  // only two chars, no match -> ghost (Multiwfn behaviour)
  CHECK(element_symbol(0) == "Bq");
  CHECK(element_symbol(118) == "Og");
}

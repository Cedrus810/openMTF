// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#include "openmtf/gtf.hpp"

#include <stdexcept>
#include <string>

namespace openmtf {
namespace {
// Multiwfn define.f90 type2ix/type2iy/type2iz (index 1..56 -> [0..55]).
constexpr std::array<int, 56> kIx = {0, 1, 0, 0, 2, 0, 0, 1, 1, 0, 3, 0, 0, 2, 2, 0, 1, 1, 0, 1, 0, 0, 0, 0, 0, 1, 1, 1,
                                     1, 2, 2, 2, 3, 3, 4, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 4, 4, 5};
constexpr std::array<int, 56> kIy = {0, 0, 1, 0, 0, 2, 0, 1, 0, 1, 0, 3, 0, 1, 0, 2, 2, 0, 1, 1, 0, 1, 2, 3, 4, 0, 1, 2,
                                     3, 0, 1, 2, 0, 1, 0, 0, 1, 2, 3, 4, 5, 0, 1, 2, 3, 4, 0, 1, 2, 3, 0, 1, 2, 0, 1, 0};
constexpr std::array<int, 56> kIz = {0, 0, 0, 1, 0, 0, 2, 0, 1, 1, 0, 0, 3, 0, 1, 1, 0, 2, 2, 1, 4, 3, 2, 1, 0, 3, 2, 1,
                                     0, 2, 1, 0, 1, 0, 0, 5, 4, 3, 2, 1, 0, 4, 3, 2, 1, 0, 3, 2, 1, 0, 2, 1, 0, 1, 0, 0};
constexpr std::array<std::string_view, 56> kNames = {
    "S",     "X",     "Y",     "Z",     "XX",    "YY",    "ZZ",    "XY",    "XZ",    "YZ",    "XXX",   "YYY",
    "ZZZ",   "XXY",   "XXZ",   "YYZ",   "XYY",   "XZZ",   "YZZ",   "XYZ",   "ZZZZ",  "YZZZ",  "YYZZ",  "YYYZ",
    "YYYY",  "XZZZ",  "XYZZ",  "XYYZ",  "XYYY",  "XXZZ",  "XXYZ",  "XXYY",  "XXXZ",  "XXXY",  "XXXX",  "ZZZZZ",
    "YZZZZ", "YYZZZ", "YYYZZ", "YYYYZ", "YYYYY", "XZZZZ", "XYZZZ", "XYYZZ", "XYYYZ", "XYYYY", "XXZZZ", "XXYZZ",
    "XXYYZ", "XXYYY", "XXXZZ", "XXXYZ", "XXXYY", "XXXXZ", "XXXXY", "XXXXX"};
// readwfn convGseq for types 21..35
constexpr std::array<int, 15> kConvG = {35, 25, 21, 34, 33, 29, 24, 26, 22, 32, 30, 23, 31, 28, 27};

void check(int type) {
  if (type < 1 || type > kMaxGtfType) throw std::out_of_range("GTF type out of range 1..56: " + std::to_string(type));
}
}  // namespace

GtfPowers gtf_powers(int type) {
  check(type);
  const auto i = static_cast<size_t>(type - 1);
  return {kIx[i], kIy[i], kIz[i]};
}

std::string_view gtf_name(int type) {
  check(type);
  return kNames[static_cast<size_t>(type - 1)];
}

int gtf_type_from_wfn_g(int type) {
  if (type >= 21 && type <= 35) return kConvG[static_cast<size_t>(type - 21)];
  return type;
}

}  // namespace openmtf

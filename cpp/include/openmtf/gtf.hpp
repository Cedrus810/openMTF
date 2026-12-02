// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Cartesian Gaussian-type function (GTF) types, numbered exactly as Multiwfn's internal convention
// (define.f90: GTFtype2name, type2ix/iy/iz):
//   1 S | 2-4 X Y Z | 5-10 XX YY ZZ XY XZ YZ | 11-20 XXX YYY ZZZ XXY XXZ YYZ XYY XZZ YZZ XYZ
//   21-35 g in .fch order (ZZZZ YZZZ YYZZ YYYZ YYYY XZZZ XYZZ XYYZ XYYY XXZZ XXYZ XXYY XXXZ XXXY XXXX)
//   36-56 h (ZZZZZ ... XXXXX)
// A GTF value is  x^ix y^iy z^iz exp(-a r^2)  relative to its center, NOT normalized; normalization and
// contraction live in the orbital coefficients (as in Multiwfn's CO array).
#pragma once
#include <array>
#include <string_view>

namespace openmtf {

inline constexpr int kMaxGtfType = 56;

struct GtfPowers {
  int ix, iy, iz;
  int l() const { return ix + iy + iz; }
};

/// Powers of x, y, z for GTF type t (1..56). Throws std::out_of_range otherwise.
GtfPowers gtf_powers(int type);

/// Name as printed by Multiwfn ("S", "X", "XX", ..., "XXXXX").
std::string_view gtf_name(int type);

/// Angular momentum of a GTF type (0 for S ... 5 for H).
inline int gtf_l(int type) { return gtf_powers(type).l(); }

/// Convert a g-type index as used in .wfn/.wfx/.molden (21 XXXX 22 YYYY 23 ZZZZ 24 XXXY 25 XXXZ 26 XYYY 27 YYYZ
/// 28 XZZZ 29 YZZZ 30 XXYY 31 XXZZ 32 YYZZ 33 XXYZ 34 XYYZ 35 XYZZ) to the internal index. Other types unchanged.
/// Mirrors `convGseq` in Multiwfn readwfn.
int gtf_type_from_wfn_g(int type);

}  // namespace openmtf

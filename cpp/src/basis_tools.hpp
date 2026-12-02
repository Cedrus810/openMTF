// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#pragma once
#include <vector>

#include <Eigen/Dense>

namespace openmtf::detail {

/// Multiwfn `normgau(type, exp)`: normalization of a Cartesian GTF x^i y^j z^k exp(-a r^2):
/// (2a/pi)^(3/4) * sqrt( (8a)^(i+j+k) i! j! k! / ((2i)! (2j)! (2k)!) ).
double normgau(int gtf_type, double exp);

/// Multiwfn `s2f` for Cartesian shells in .fch order: GTF types of the components of an l-shell
/// (l = 0..5; .fch f order XXX YYY ZZZ XYY XXY XXZ XZZ YZZ YYZ XYZ is mapped onto Multiwfn types).
const std::vector<int>& fch_cartesian_types(int l);

/// Multiwfn readmolden `s2f` for Cartesian shells in .molden order (f as .fch; g: xxxx yyyy zzzz xxxy xxxz yyyx yyyz
/// zzzx zzzy xxyy xxzz yyzz xxyz yyxz zzxy; h kept in Multiwfn order, as Multiwfn does).
const std::vector<int>& molden_cartesian_types(int l);

/// Multiwfn `renormgau_ORCA(exp, L)`: normalization factor of an (L,0,0) GTF, used to strip ORCA's factor.
double renormgau_orca(double exp, int L);

/// Multiwfn `renormmoldengau`: scale contraction coefficients so the contracted (L,0,0) function has unit norm.
void renorm_molden_shell(int L, const std::vector<double>& exps, std::vector<double>& coefs);

/// Multiwfn `gensphcartab`: matrix (ncart x nsph) expressing each spherical function (m = 0,+1,-1,+2,-2,...)
/// in the Cartesian components of the same shell, in the Cartesian order of the source program.
/// prog = 1: .fch order (g in Multiwfn/.fch order); prog = 2: .molden order (g differs). l = 2..5.
Eigen::MatrixXd sph_to_cart(int l, int prog);

}  // namespace openmtf::detail

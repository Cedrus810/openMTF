// openMTF — independent C++20 implementation; Multiwfn is a compatibility reference.
//
// Exchange-correlation functionals of user-defined functions 1000 and 1100-1102. XcFunctional evaluates them with libxc
// (dftxc_libxc.cpp) and is what the program uses. own_xc_* (dftxc.cpp) are openMTF's own implementations from the
// published formulas, kept as a reserve and checked against libxc by the tests; see doc/functionals.md.
#pragma once
#include <array>
#include <memory>
#include <vector>

struct xc_func_type;

namespace openmtf::detail {

/// Multiwfn iDFTxcsel: X 0 LSDA, 1 B88, 2 PBE, 3 PW91; C 30 VWN5, 31 P86, 32 LYP, 33 PW91, 34 PBE; XC 70 B97,
/// 71 HCTH/407, 80 SVWN5, 81 BP86, 82 BLYP, 83 BPW91, 84 PBE, 85 PW91.
bool is_xc_functional(int sel);

/// Densities and gradient products of the two spins: rho_a, rho_b, |grad a|^2, |grad b|^2, grad a . grad b.
using XcInput = std::array<double, 5>;

struct XcDerivatives {
  double value = 0;
  std::array<double, 5> d{};                  ///< first derivatives in the order of XcInput
  std::array<std::array<double, 5>, 5> dd{};  ///< second derivatives
};

/// A functional evaluated by libxc. Construction is expensive, evaluation is thread-safe.
class XcFunctional {
 public:
  explicit XcFunctional(int sel);
  double energy_density(const XcInput& in) const;
  XcDerivatives derivatives(const XcInput& in) const;

 private:
  struct Deleter {
    void operator()(xc_func_type* f) const;
  };
  std::vector<std::unique_ptr<xc_func_type, Deleter>> terms_;
};

/// The same functionals without libxc: Slater exchange; VWN5 (Can. J. Phys. 58, 1200); B88 (PRA 38, 3098); P86
/// (PRB 33, 8822) with PZ81; LYP (PRB 37, 785); PW91 (PRB 46, 6671) with PW92 (PRB 45, 13244); PBE (PRL 77, 3865);
/// B97 (JCP 107, 8554); HCTH/407 (JCP 114, 5497).
double own_xc_energy_density(int sel, const XcInput& in);
XcDerivatives own_xc_derivatives(int sel, const XcInput& in);

}  // namespace openmtf::detail

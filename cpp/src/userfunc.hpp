// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161,
// 082503 (2024).
//
// User-defined real-space functions (function 100): Multiwfn function.f90 `userfunc`, selected by iuserfunc.
#pragma once
#include <memory>
#include <string>
#include <vector>

#include "openmtf/realspace.hpp"

namespace openmtf::detail {

/// Standard functions at single points with the scratch space kept between calls (one object per thread).
class StandardPoint {
 public:
  StandardPoint(const Wavefunction& w, const FuncParams& par, double expcutoff);
  ~StandardPoint();
  double operator()(Func f, const Vec3& p);  ///< not for EspTotal
  double pair_function(const Vec3& r1, const Vec3& r2, int pairfunctype);

 private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

/// Data shared by all points and threads: ESP codes, promolecular wavefunctions, interpolation grid.
class UserFunction {
 public:
  UserFunction(const Wavefunction& w, const FuncParams& par, const EvalOptions& opt);
  ~UserFunction();
  /// Evaluator of one thread
  class Point {
   public:
    explicit Point(const UserFunction& shared);
    ~Point();
    double operator()(const Vec3& p);

   private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
  };

 private:
  struct Shared;
  std::unique_ptr<Shared> s_;
};

/// The element wavefunctions "<symbol>.wfn" (one-letter symbols followed by a space) of a folder, one per atom of w, at
/// its atoms: the promolecule of functions 49 and 57-59
std::vector<Wavefunction> element_wavefunctions(const Wavefunction& w, const std::string& dir);

/// 1/Gamma(delta) int_0^1 (1-t)^(delta-1) t^n exp(x t^2) dt for x <= 0; exp(x) for delta = 0
double fractional_integral(int n, double x, double delta);

}  // namespace openmtf::detail

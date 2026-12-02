// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
// LIBRETA: J. Zhang, J. Chem. Theory Comput. 14, 572 (2018); ESP algorithm: Phys. Chem. Chem. Phys. 23, 20323 (2021).
//
// Electronic ESP exactly as Multiwfn's default code (iESPcode = 2, LIBRETA "fast version", eleesp2), ported from
// libreta_hybrid/libreta.f90 (formshell, formblock, calceanargs) and ean.f90 (eanblock); the generated VRR/HRR
// routines are translated mechanically (tools/translate_libreta.py -> libreta_gen/). Single-precision constants
// of the original (PI2, ZeroTol, the Boys table, dX1, ...) are kept as single precision.
#pragma once
#include <vector>

#include "openmtf/wavefunction.hpp"

namespace openmtf::detail {

class LibretaEsp {
 public:
  explicit LibretaEsp(const Wavefunction& w);   // initlibreta: formshell + formblock
  double operator()(const Vec3& C) const;       // eleesp2: -sum of eanblock (sign of electrons included)

 private:
  struct Block {                                 // blockargs
    int idxLAB = 0, KAB = 0;
    double AB[3] = {0, 0, 0};
    std::vector<double> p, rec_p2, MABdps, maxD;
    std::vector<double> centerP, PA;             // 3 x KAB, column-major (Fortran (3,KAB))
    std::vector<double> D;                       // KAB x ShellPairSize(idxLAB), column-major
  };
  std::vector<Block> blocks_;                    // in Multiwfn's summation order (idxLAB outer, idxRAB inner)
};

}  // namespace openmtf::detail

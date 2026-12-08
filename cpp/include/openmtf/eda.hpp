// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Main function 21 (EDA.f90). 21 -> 1 EDA-FF is geometry-only and lives in geometry.hpp (eda_ff_session).
#pragma once
#include <string>

#include "openmtf/wavefunction.hpp"

namespace openmtf {

/// 21 -> 2 EDA-SBL (EDA_SBL, EDA.f90:637): ET, EJ, ENuc from the "ET=" line and ENTVJ, Ex, Ec from the "Ex= " line of
/// a Gaussian output with ExtraLinks=L608 (EV = ENTVJ - ET - EJ - ENuc); TW = integral of the Weizsacker kinetic energy
/// density sum_s |grad rho_s|^2 / (8 rho_s) (KEDall form 4, EDF halves added to each spin) on the Becke grid of
/// intfunc_silent (radpot x sphpot, radcut). Returns the screen lines from the citation on (progress bar omitted).
std::string eda_sbl(const Wavefunction& w, const std::string& gaussian_out, int radpot = 75, int sphpot = 434, double radcut = 10.0,
                    int nthreads = 1);

}  // namespace openmtf

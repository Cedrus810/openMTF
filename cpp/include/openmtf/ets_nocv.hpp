// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Main function 23 (ETS_NOCV.f90): extended transition state - natural orbitals for chemical valence.
#pragma once
#include <map>
#include <string>
#include <vector>

namespace openmtf {

/// ETS-NOCV of the complex `path` with fragment files `frags` (fragment 1 first; basis functions required). The frozen
/// state comes from the Loewdin orthogonalization of the occupied fragment orbitals (occorb_Lowdinorth), NOCVs from the
/// difference density matrix (gennatorb). Actions (post-processing menu, in order; "flip=y|n" answers for
/// unrestricted fragments come first):
///   pairdef=P:I,J   -6 pair P made of NOCV orbitals I and J
///   grid=G          -5 setgrid option 1|2|3 (also asked automatically by 2-10 when undefined: "grid=" must precede)
///   export[=PATH]   -4 NOCV information (default NOCV.txt)
///   thres=X         -3
///   genfock         -2 Fock/KS matrix from the complex orbital energies, then NOCV orbital energies
///   loadfock=PATH   -1
///   print           0
///   orbcube=I[:PATH]   6 NOCV_I.cub
///   pair=LIST[/LIST...][:PATH]  7 NOCV pair density of each selection (LIST e.g. 1,3-4; default file NOCVpair.cub)
///   pauli[=PATH] / orbdef[=PATH] / edd[=PATH]   8 / 9 / 10 (Pauli.cub, orb_def.cub, EDD.cub)
///   popvar          15 (hidden) fragment population variation
/// Files go to `files`. Returns the screen lines from the fragment question on.
std::string ets_nocv_session(const std::string& path, const std::vector<std::string>& frags, const std::vector<std::string>& actions,
                             std::map<std::string, std::string>* files, int nthreads = 1);

}  // namespace openmtf

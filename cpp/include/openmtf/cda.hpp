// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Main function 16 (CDA.f90): generalized charge decomposition analysis (GCDA/CDA) and extended CDA (ECDA).
#pragma once
#include <map>
#include <string>
#include <vector>

namespace openmtf {

/// CDA session on the complex file `complex_path` and the fragment files (.mwfn/.fch/.molden/.gms, fragment 1 first;
/// at least two). The files must carry basis functions (the Gaussian-output mode of the original is not implemented).
/// Actions (in order; the menu loop of the original):
///   flip=y|n   answers of "Flip electron spin of complex/fragment N?" (asked for every open-shell file in loading
///              order; missing answers are "n"); must precede the menu actions
///   thres:X    -3 output threshold of options 0/1
///   out        -2 switch output destination (screen / CDA.txt)
///   cda[:I,J]  0 CDA and ECDA (fragment pair asked when more than two fragments)
///   full[:I,J] 1 full CDA
///   comp:Q/Q   2 fragment orbital contributions; Q = "N" (complex orbital) or "F,N" (fragment F orbital N); then 0
///   cofo       3 coFO.txt
///   ovlp       4 ovlpint.txt
///   dec:[I,J:]N=T/N=T   6 decomposition of complex orbital N into FO pairs, threshold T (empty: 0.001); then 0
/// With two fragments CDA and ECDA are printed first, as the original does. Files (CDA.txt, coFO.txt, ovlpint.txt) go
/// to `files`. Returns the screen lines from the citation on.
/// Original bug fixed: the coordinate check between complex and fragments skips the atoms of fragments 2, 3, ...
/// (loop bound natmCDA(ifrag) instead of the fragment's last atom index).
std::string cda_session(const std::string& complex_path, const std::vector<std::string>& frag_paths, const std::vector<std::string>& actions,
                        std::map<std::string, std::string>* files);

}  // namespace openmtf

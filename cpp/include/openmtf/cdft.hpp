// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Main function 22 (CDFT.f90): conceptual density functional theory.
#pragma once
#include <map>
#include <string>
#include <vector>

namespace openmtf {

/// A session of main function 22 on the wavefunction file `path` (the file loaded at start). The N, N+p, N-q (and N-2)
/// state files are N.wfn, N+p.wfn, N-q.wfn (N-2.wfn) of the current folder, as the original looks for them; otherwise
/// the paths given after "=" of the action are used in order. Actions (the original's menu in order):
///   degen[=P,Q]    -3 degeneracy of LUMO / HOMO (empty = the suggested values)
///   opsh-degen[=a,b,c,d]  12 -> 1 degeneracies of LUMO(alpha), HOMO(alpha), LUMO(beta), HOMO(beta) (empty = suggested);
///                     unrestricted wavefunctions only
///   opsh-gen[=KW]   12 -> 2 Gaussian inputs state<charge>_<multiplicity>.gjf of the five states of the spin-polarized
///                     formalism (KW empty = B3LYP/6-31G* SCF=conver=7; "gen": basis.txt)
///   prog=1|2       -2
///   gen=KW|N|N+p|N-q[|N-2][|N+1][|N-1]  1 input files of the states (Gaussian N.gjf ... or ORCA N.inp ...): KW the
///                     keywords (empty = default), then "charge multiplicity" of the states as the original asks them
///                     (empty N field = the default charges and multiplicities). Gaussian "gen": basis.txt of the
///                     current folder. The original's offer to run Gaussian/ORCA (gaupath/orcapath) is not done here.
///   wcubic         -1 toggle w_cubic and epsilon
///   indices[=F/F]  2  CDFT.txt
///   fukui=G[/S...] 3  Fukui function grids; G = setgrid option 1|2|3; S = sub-menu choices 5..8 (export f+.cub,
///                     f-.cub, f0.cub, DD.cub) or "-1,X" (scale factor)
///   delta=X        4
///   owweights      5
///   owcond         6
///   owgrid=G[/S]   7  OW_f+.cub, OW_f-.cub, OW_f0.cub, OW_DD.cub
///   superdeloc     8
///   fukuipot=G[/S] 9  f+P.cub, f-P.cub, f0P.cub, DDP.cub
///   bdd[=y|n]      10 BDD (y: BDD.txt and BDD_sorted.txt)
/// Files go to `files`. Returns the screen lines from the citation note on.
/// Original bugs fixed: the coordinate check of options 3 and 9 prints x instead of z for the N+p / N-q atom;
/// orbwei_Fukui leaves its cut-off index undefined when no orbital weight is below 0.001 (all orbitals used here).
std::string cdft_session(const std::string& path, const std::vector<std::string>& actions, std::map<std::string, std::string>* files,
                         int nthreads = 1);

}  // namespace openmtf

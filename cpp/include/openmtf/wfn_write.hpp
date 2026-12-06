// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Wavefunction writers (fileIO.f90 outwfn, outmwfn, outfch): the text of the file the original writes.
#pragma once
#include <string>

#include "openmtf/wavefunction.hpp"

namespace openmtf {

/// outwfn (fileIO.f90:7821): .wfn text. Orbitals with zero occupation are left out (n_zero_occ receives their
/// number). sort_atoms (isortatmind=1, as 6 -> 0 uses): atoms without GTFs are left out and the GTF centres
/// renumbered. The original also renumbers the GTF centres of the loaded wavefunction in memory then; this writer
/// does not change `w`.
std::string wfn_text(const Wavefunction& w, bool sort_atoms = true, int* n_zero_occ = nullptr);

/// outfch (fileIO.f90:8321): .fch text (needs the basis-function layer). Level line "SP RB3LYP/UB3LYP/ROB3LYP
/// 6-31G(d)" as the original writes it; "Total SCF Density" (and "Spin SCF Density" for unrestricted kinds) from the
/// current orbitals and occupations.
std::string fch_text(const Wavefunction& w);

/// outmwfn (fileIO.f90:8708): .mwfn text. matrices: 0 wavefunction only, 1 with density matrices, 2 also the
/// overlap matrix (outmwfn iprint). Orbitals with all-zero coefficients are left out when nindbasis < nbasis
/// (n_zero receives their number).
std::string mwfn_text(const Wavefunction& w, int matrices = 0, int* n_zero = nullptr);

}  // namespace openmtf

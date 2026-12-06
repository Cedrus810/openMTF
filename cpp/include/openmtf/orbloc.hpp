// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Main function 19 (orbloc.f90): orbital localization (Pipek-Mezey with Mulliken / Loewdin population, Foster-Boys),
// LMO energies and compositions. The functions return the text the original prints.
#pragma once
#include <array>
#include <string>
#include <vector>

#include <Eigen/Dense>

#include "openmtf/wavefunction.hpp"

namespace openmtf {

struct OrbLocOptions {
  int method = 1;          ///< 1 PM-Mulliken, 2 PM-Loewdin, 3 PM-Becke, 10 Foster-Boys
  int maxcyc = 80;
  double crit = 1e-4;
  bool docore = true;      ///< -5: also localize core orbitals
  int energies = 0;        ///< -4: 0 none, 1 Fock from orbital energies and coefficients, 2 Fock loaded from fock_file
  std::string fock_file;
  int compmethod = 2;      ///< -9: 0 none, 1 Mulliken (occupied) + SCPA (unoccupied), 2 Hirshfeld, 3 Becke
  double crit1c = 0.85, crit2c = 0.80;  ///< -10
  int pm_exponent = 2;     ///< -7
};

/// gen_orbatmcomp_space (orbcomp.f90:1062), isolated systems, igrid = 0 (25 x 170 points, radcut 15): atomic
/// contributions (natoms x orbs.size(), each column normalized) of orbitals orbs (0-based) by Hirshfeld (itype 1,
/// built-in free-atom densities) or Becke (itype 2) partition.
/// igrid 0: 25 x 170 points, 1: 30 x 302 points (iautointgrid = 1; radcut 15). Periodic systems: Hirshfeld on the
/// uniform grid along the cell (0.35 / 0.25 Bohr for igrid 0 / 1); Becke stops with the original's error.
Eigen::MatrixXd orbital_atom_composition(const Wavefunction& w, int itype, const std::vector<int>& orbs, int nthreads = 1, int igrid = 0);

/// orbloc: isel 1 occupied orbitals, 2 occupied and unoccupied separately, 3 the orbitals `orblist` (1-based within
/// their spin) of type `orbtype` (1 occupied, 2 unoccupied alpha/total, 3 occupied beta, 4 unoccupied beta).
/// `w` receives the localized orbitals; `newfch` the exported new.fch. Returns the screen lines.
/// lmo_class (if not null) receives per orbital (alpha then beta, 0-based) {type, atom1, atom2}: type 1 one-centre,
/// 2 two-centre, 0 otherwise (Multiwfn orbtype/orbatm; atoms 1-based).
std::string localize_orbitals(Wavefunction& w, int isel, int orbtype, const std::vector<int>& orblist, const OrbLocOptions& opt,
                              std::string* newfch, int nthreads = 1, std::vector<std::array<int, 3>>* lmo_class = nullptr);

/// -8 (ilmocen) after reloading new.fch: centres <phi|r|phi> of the LMOs (LMOcen.txt), appended to `w` as Bq atoms; with
/// `dipole` the dipole moment analysis of occupied LMOs (LMOdip.txt) using the one/two-centre classes of lmo_class.
/// Original bug fixed: the beta part tests the alpha LMOs for "more delocalized LMOs".
std::string lmo_centers_dipoles(Wavefunction& w, int isel, bool docore, const std::vector<std::array<int, 3>>& lmo_class, bool dipole,
                                std::string* lmocen, std::string* lmodip);

}  // namespace openmtf

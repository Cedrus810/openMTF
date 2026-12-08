// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// File writers of 100 -> 2 (otherfunc.f90 outfile) not covered elsewhere: each returns the text of the file the original
// writes. Structure: pqr, pdb with boundary images (1a), chg, cml, gro, POSCAR. Wavefunction: wfx, molden, mkl, .47.
// Grid data: vti, VASP grid. (wfn/fch/mwfn: wfn_write.hpp; xyz/pdb/cif: geometry.hpp; cube: grids.hpp.)
#pragma once
#include <optional>
#include <string>

#include <Eigen/Dense>

#include "openmtf/grids.hpp"
#include "openmtf/modwfn.hpp"
#include "openmtf/wavefunction.hpp"

namespace openmtf {

/// outpqr (fileIO.f90:5635): charges are Multiwfn's a%charge (the charges of a .chg file), radii Bondi vdW radii.
std::string pqr_text(const Wavefunction& w);
/// outpdb_PBC (fileIO.f90:5594, hidden option 1a): pdb with the images of atoms within 0.01 Bohr of a cell wall
/// (construct_atmp_withbound); residue index = index of the unique atom. Needs a cell.
std::string pdb_boundary_text(const Wavefunction& w);
/// outchg (fileIO.f90:5752): element, x, y, z (Angstrom), a%charge.
std::string chg_text(const Wavefunction& w);
/// outcml (fileIO.f90:5708); bohr = iunit 1 (the cml written after a .vti). Bonds from the file's connectivity when
/// it has one (.mol/.mol2), otherwise genconnmat(1,0).
std::string cml_text(const Wavefunction& w, bool bohr = false);
/// outgro (fileIO.f90:9689)
std::string gro_text(const Wavefunction& w);
/// outPOSCAR (fileIO.f90:7638); `title` is the input file name without extension. Throws without a cell (the
/// original refuses: "POSCAR cannot be generated, because the loaded file does not contain cell information!").
std::string poscar_text(const Wavefunction& w, const std::string& title);

/// outwfx (fileIO.f90:7901): orbitals with zero occupation are left out.
std::string wfx_text(const Wavefunction& w);
/// outmolden (fileIO.f90:8076); `date_time` replaces the original's "Date: YYYY-MM-DD Time: HH:MM:SS" (empty = now).
std::string molden_text(const Wavefunction& w, const std::string& date_time = "");
/// outmkl (fileIO.f90:8174); for_orca: answer y to "Will the generated .mkl file be used for ORCA?" (refuses Cartesian
/// functions, flips the sign of the F(+-3), G(-4..+3) ... functions as orca_2mkl does).
std::string mkl_text(const Wavefunction& w, bool for_orca);
/// out47 (fileIO.f90:8412). fock: nullopt = no $FOCK field (answer 0); otherwise the matrices written (answer 1 with
/// fock_from_orbitals, or 2 with a loaded matrix). Throws for pure functions with l >= 4 (the original's error).
std::string nbo47_text(const Wavefunction& w, const std::optional<FockMatrices>& fock);

/// CP2Kmate 6 (cp2kmate.f90:36): CP2K_overlap.txt, showmatgau of Sbas (lower triangle; periodic systems: the
/// image-sum overlap of genSbas_curr).
std::string cp2k_overlap_text(const Wavefunction& w);

/// outvti (fileIO.f90:7740): grid values v(i + nx*(j + ny*k)).
std::string vti_text(const GridSpec& g, const Eigen::VectorXd& v);
/// outVASPgrd (fileIO.f90:7775): POSCAR part with atoms shifted by -origin (cell = grid vectors x counts when the
/// system has no cell), then the counts and the values; `title` as for poscar_text.
std::string vasp_grid_text(const Wavefunction& w, const GridSpec& g, const Eigen::VectorXd& v, const std::string& title);

}  // namespace openmtf

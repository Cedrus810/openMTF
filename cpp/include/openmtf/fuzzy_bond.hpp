// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Grid-based bond orders of the bond order menu (9):
//   7  fuzzy bond order (FBO): fuzzyana(1) -> delocalization index in Becke fuzzy atomic spaces (fuzzy.f90:22)
//   8  Laplacian bond order (LBO): fuzzyana(2) -> -10 x integral of negative Laplacian in fuzzy overlap space
//   10 intrinsic bond strength index (IBSI): bondorder.f90:839 IBSI with calcatmpairdg (visweak.f90:971)
// Isolated systems only, Becke partition with the defaults of fuzzyana (modified CSD radii, 3 iterations).
#pragma once
#include <optional>
#include <string>
#include <vector>

#include <Eigen/Dense>

#include "openmtf/matrix_analysis.hpp"
#include "openmtf/wavefunction.hpp"

namespace openmtf {

struct FuzzyBondOptions {
  /// 0 = Multiwfn's adaptive choice with iautointgrid=1 (FBO 45/170, LBO 45/302); otherwise the settings.ini values.
  int radpot = 0, sphpot = 0;
  double radcut = 10.0;     ///< settings.ini radcut (Bohr)
  double threshold = 0.05;  ///< settings.ini bndordthres
  std::optional<Fragment> fragment1, fragment2;  ///< bond order menu option -1
  int nthreads = 1;  ///< OpenMP threads over grid points (CLI --nthreads); results do not depend on it
  /// Periodic systems (Hirshfeld partition on the uniform grid, AOMFOM_evengrid): grid spacing in Bohr; 0 = the
  /// original's default (0.35 for the fuzzy bond order, 0.2 for 15 -> 3). LBO refuses periodic systems.
  double pbc_spacing = 0;
};

struct FuzzyBondResult {
  bool spin_resolved = false;        ///< UHF/ROHF/U-post-HF: alpha and beta are filled (FBO only)
  Eigen::MatrixXd total, alpha, beta;  ///< FBO: DI matrices, diagonal = row sum. LBO: -10*ovlpintneg, diagonal = row sum
  Eigen::VectorXd li, li_alpha, li_beta;  ///< localization indices (FBO)
  double aom_error = 0, aom_error_beta = 0;  ///< identmaterr(AOMsum)/ncenter (FBO)
  std::optional<double> fragment_total, fragment_alpha, fragment_beta;
  std::string report;       ///< screen output in Multiwfn's order and format
  std::string matrix_file;  ///< bndmat.txt contents (written by Multiwfn when answering y)
};

FuzzyBondResult fuzzy_bond_order(const Wavefunction& wfn, const FuzzyBondOptions& opts = {});
FuzzyBondResult laplacian_bond_order(const Wavefunction& wfn, const FuzzyBondOptions& opts = {});

/// Fuzzy atomic space analysis 15 -> 3 (Becke partition, atomic grids, 45/170 with iautointgrid=1): atomic overlap
/// matrices of the occupied orbitals and the AOM.txt text written by the original.
struct AomResult {
  bool spin_resolved = false;                 ///< UHF / U-post-HF: alpha in `aom`, beta in `aom_beta`
  std::vector<Eigen::MatrixXd> aom, aom_beta;  ///< per atom
  Eigen::MatrixXd sum, sum_beta;
  double error = 0, error_beta = 0;
  std::string report;
  std::string file_text;  ///< AOM.txt
};
AomResult atomic_overlap_matrices(const Wavefunction& wfn, const FuzzyBondOptions& opts = {});

/// Read one lower-triangular "f14.8" matrix block of an AOM.txt / BOM.txt / FOM.txt file (util.f90 loclabel +
/// readmatgau(semi=1, "f14.8", 6, 5)), located by its title line; the matrix is symmetrized as the original does.
Eigen::MatrixXd read_overlap_matrix(const std::string& path, const std::string& title, int size);

/// Bond order density / natural adaptive orbital analysis (bond order menu 20, otherfunc2.f90 BOD), R and U SCF only.
/// mode 1: AOMs of two atoms; 2: BOMs of two basins; 3: FOMs built from AOMs of two fragments; 4: FOM.txt.
struct BodOptions {
  int mode = 1;
  std::string file;            ///< AOM.txt / BOM.txt / FOM.txt (empty = default name in the working directory)
  int center1 = 0, center2 = 0;  ///< modes 1/2: 1-based atom or basin indices
  Fragment fragment1, fragment2;  ///< mode 3
  int energy_mode = 0;            ///< 0: zero energies; 1: Fock from orbitals; 2: Fock from fock_file
  std::string fock_file;          ///< energy_mode 2: plain text, .47/.mwfn, ORCA output or CP2K .csr Fock matrix
  std::string output_file = "NAdOs.mwfn";  ///< empty: return the text without creating an artifact
};
struct BodResult {
  Eigen::VectorXd eigenvalues, eigenvalues_beta;  ///< as printed (closed shell: times 2), descending
  Eigen::MatrixXd nado_coef, nado_coef_beta;      ///< NAdOs in basis functions (rows = NAdOs), descending order
  Eigen::VectorXd energy, energy_beta;            ///< NAdO energies in Hartree (zero unless requested)
  std::string mwfn_file;                          ///< NAdOs.mwfn contents
  std::string report;
};
BodResult bod_nado(const Wavefunction& wfn, const BodOptions& opts);

struct IbsiOptions {
  /// IGM type of the IBSI menu option 2: 1 = promolecular IGM, 2 = IGMH, -1 = mIGM; 0 = original default (IGMH when
  /// the file has GTFs, which openMTF wavefunctions always have).
  int igm_type = 0;
  /// calcatmpairdg grid menu: 1 (30/110), 2 (40/170), 3 (60/302), 4 (75/434), 5 (radpot/sphpot below). The original
  /// has no default; 2 is used here.
  int grid = 2;
  int radpot = 75, sphpot = 434;  ///< settings.ini values used by grid 5
  double radcut = 10.0;
  double refval = 0.0;            ///< 0 = original reference value for the IGM type
  double dist_threshold = 3.5;    ///< Angstrom, menu option 5
  std::vector<int> atoms;         ///< 1-based, menu option 3; empty = all
  std::optional<Fragment> fragment1, fragment2;
  int nthreads = 1;  ///< OpenMP threads over grid points (CLI --nthreads); results do not depend on it
};

struct IbsiResult {
  Eigen::MatrixXd dg_pair;  ///< Int(dg_pair) over the atom list (natmlist x natmlist)
  Eigen::MatrixXd ibsi;     ///< IBSI for printed pairs (idx < jdx, distance <= threshold), else 0
  std::optional<double> fragment_ibsi;
  std::string report;
};

IbsiResult ibsi(const Wavefunction& wfn, const IbsiOptions& opts = {});

/// calcatmpairdg (visweak.f90:971, iapprox=1): integrals of delta-g_pair over Becke atomic grids (radpot x sphpot) for
/// every pair (list1[i], list2[j]) of 1-based atoms; igm 1 = IGM, 2 = IGMH, -1 = mIGM. Used by IBSI and IGM option 6.
Eigen::MatrixXd atom_pair_dg(const Wavefunction& wfn, int igm, const std::vector<int>& list1, const std::vector<int>& list2,
                             int radpot, int sphpot, double radcut = 10.0, int nthreads = 1);

}  // namespace openmtf

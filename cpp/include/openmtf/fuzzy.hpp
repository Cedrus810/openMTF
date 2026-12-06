// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Fuzzy atomic space analysis (main menu 15, fuzzy.f90 fuzzyana), isolated systems. Each task of the menu is one
// function; settings of the menu (-1 partition, -2 Becke radii, -3 Becke iterations, -4 FLU references, -5 atom list,
// -6 AOM grid) are fields of FuzzyOptions with the original defaults. Reports reproduce the original screen output
// (without prompts, progress bars and wall-clock lines); files are returned as text with the original names.
#pragma once
#include <map>
#include <optional>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include <Eigen/Dense>

#include "openmtf/realspace.hpp"
#include "openmtf/wavefunction.hpp"

namespace openmtf {

/// Partition of option -1: 1 Becke, 2 Hirshfeld (atomic .wfn files), 3 Hirshfeld* (built-in radial densities),
/// 4 Hirshfeld-I, 5 MBIS.
enum class Partition : int { Becke = 1, Hirshfeld = 2, HirshfeldStar = 3, HirshfeldI = 4, Mbis = 5 };

struct FuzzyOptions {
  Partition partition = Partition::Becke;
  /// Option -2: -1 modified CSD (covr_tianlu), 1 CSD (covr), 2 Pyykko, 3 Suresh, 4 Hugo.
  int radius_definition = -1;
  /// Option -2 -> 10/11: (element Z, radius in Angstrom), applied after radius_definition.
  std::vector<std::pair<int, double>> radius_overrides;
  int becke_iterations = 3;  ///< option -3 (nbeckeiter)
  int aom_grid = 1;          ///< option -6 (iAOMgrid): 1 atomic grid, 2 molecular grid
  std::vector<int> atoms;    ///< option -5 (atmcalclist), 1-based; empty = all atoms
  std::vector<std::tuple<int, int, double>> flu_references;  ///< option -4: (Z1, Z2, value) added to the defaults
  int radpot = 75, sphpot = 434;  ///< settings.ini
  double radcut = 10.0;           ///< settings.ini (Bohr)
  bool auto_grid = true;          ///< settings.ini iautointgrid=1: 45/170 for the AOM-based tasks
  bool all_orbitals = false;      ///< settings.ini ispecial=3: AOM over all orbitals
  /// settings.ini ispecial=2 (fuzzy.f90:90-93): the Hirshfeld partition (2) is forced and expcutoff=1 (no GTF
  /// screening) for the whole session; required by tasks 99/102/103/104.
  bool ispecial2 = false;
  std::string atomwfn_dir = "atomwfn";  ///< partition 2 and deformation density: folder of the element .wfn files
  std::string atmrad_dir;               ///< Hirshfeld-I .rad folder ("" = atmrad/ in the working directory)
  int nthreads = 1;
  /// Periodic systems (the Hirshfeld partition with built-in atomic densities is forced, fuzzy.f90:94): spacing (Bohr)
  /// of the uniform grid along the cell (setgrid_for_PBC(0.2, 1)); also used by the AOM-based tasks (AOMFOM_evengrid).
  double pbc_spacing = 0.2;
  /// Task 33 of periodic systems, FOM mode 3: fragment 2 = atoms outside fragment 1 whose |total Mayer bond order| with
  /// any fragment-1 atom exceeds this threshold (fragment2 must then be empty).
  std::optional<double> fom_mayer_threshold;
  /// Periodic systems, partition 4 / 5: grid spacing (Bohr) of Hirshfeld_I_evengrid(2,1) / MBIS(2,1).
  double pbc_partition_spacing = 0.2;
};

struct FuzzyResult {
  std::string report;                         ///< screen output in the original order and format
  std::map<std::string, std::string> files;   ///< file name -> contents (AOM.txt, LIDI.txt, multipole.txt, ...)
  Eigen::VectorXd values;                     ///< per-atom result of tasks 1, 12, 13 (polarizability) etc.
  Eigen::MatrixXd matrix, matrix_alpha, matrix_beta;  ///< DI / CLRK / overlap-region integrals
  Eigen::VectorXd li, li_alpha, li_beta;
  std::vector<double> scalars;                ///< task-specific numbers in print order (PDI, FLU, MCI, ...)
  std::vector<Eigen::MatrixXd> aom;           ///< task 3: AOM of each atom (alpha part for open shell), full precision
};

/// Task 1: integrate real-space function `func` (Func number; -2 = deformation density) in the fuzzy atomic spaces,
/// always with the molecular grid (iintgrid=2).
FuzzyResult fuzzy_integrate(const Wavefunction& w, int func, const FuncParams& par, const FuzzyOptions& o = {});
/// Task 2: atomic and molecular multipole moments and <r^2>; to_file = menu choice 2 (multipole.txt, atom_moment.txt).
FuzzyResult fuzzy_multipoles(const Wavefunction& w, bool to_file, const FuzzyOptions& o = {});
/// Task 3: AOM.txt.
FuzzyResult fuzzy_aom(const Wavefunction& w, const FuzzyOptions& o = {});
/// Task 33: FOM.txt for one fragment (fragment2 empty) or two fragments.
FuzzyResult fuzzy_fom(const Wavefunction& w, const std::vector<int>& fragment1, const std::vector<int>& fragment2,
                      const FuzzyOptions& o = {});
/// Task 4: LI and DI; LIDI.txt is always returned (the original writes it when answering y).
FuzzyResult fuzzy_lidi(const Wavefunction& w, const FuzzyOptions& o = {});
/// Task 44: fragment LI and interfragment DI.
FuzzyResult fuzzy_fragment_lidi(const Wavefunction& w, const std::vector<int>& fragment1, const std::vector<int>& fragment2,
                                const FuzzyOptions& o = {});
/// Task 5: PDI for each six-membered ring (atoms in ring order).
FuzzyResult fuzzy_pdi(const Wavefunction& w, const std::vector<std::vector<int>>& rings, const FuzzyOptions& o = {});
/// Task 6: FLU for each ring.
FuzzyResult fuzzy_flu(const Wavefunction& w, const std::vector<std::vector<int>>& rings, const FuzzyOptions& o = {});
/// Task 7: FLU-pi from the given (1-based) pi orbitals, for each ring.
FuzzyResult fuzzy_flu_pi(const Wavefunction& w, const std::vector<int>& pi_orbitals,
                         const std::vector<std::vector<int>>& rings, const FuzzyOptions& o = {});
/// Task 8: integration of `func` in the fuzzy overlap regions (Becke partition only); intovlp.txt returned.
FuzzyResult fuzzy_overlap_integrate(const Wavefunction& w, int func, const FuncParams& par, const FuzzyOptions& o = {});
/// Task 9: condensed linear response kernel; CLRK.txt returned.
FuzzyResult fuzzy_clrk(const Wavefunction& w, const FuzzyOptions& o = {});
/// Task 10: PLR for each six-membered ring.
FuzzyResult fuzzy_plr(const Wavefunction& w, const std::vector<std::vector<int>>& rings, const FuzzyOptions& o = {});
/// Task 11: multicenter DI for each atom list (3..10 atoms are evaluated, as in the original).
FuzzyResult fuzzy_multicenter_di(const Wavefunction& w, const std::vector<std::vector<int>>& atom_sets,
                                 const FuzzyOptions& o = {});
/// Task 12: information-theoretic aromaticity index; kind 1 Shannon, 2 Fisher, 3 GBP entropy.
FuzzyResult fuzzy_info_aromaticity(const Wavefunction& w, int kind, const std::vector<int>& ring, const FuzzyOptions& o = {});
/// Task 101 (intHirsh_molgrid, LSB.f90:445): integrate `func` in Hirshfeld atomic spaces built from the atomic .wfn
/// files (atomwfn_dir) on the molecular grid; independent of the partition option.
FuzzyResult fuzzy_hirshfeld_molgrid(const Wavefunction& w, int func, const FuncParams& par, const FuzzyOptions& o = {});
/// Tasks 99, 102, 103, 104 (ispecial=2 only): 99 relative Shannon/Fisher entropy w.r.t. the free atoms and the 1st/2nd
/// order terms; 102 quadratic/cubic Renyi entropy; 103 Renyi relative entropy; 104 = 99 plus relative g1, g2, g3.
FuzzyResult fuzzy_information_entropy(const Wavefunction& w, int task, const FuzzyOptions& o = {});
/// Task 13: effective/free volume, Tkatchenko-Scheffler polarizability and C6. free_atom_files: element Z -> path of
/// the free-atom wavefunction (any supported format).
FuzzyResult fuzzy_atomic_volume(const Wavefunction& w, const std::map<int, std::string>& free_atom_files,
                                const FuzzyOptions& o = {});

}  // namespace openmtf

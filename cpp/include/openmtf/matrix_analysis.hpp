// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Matrix-based population, orbital-composition and bond-order analyses (P3).
#pragma once
#include <cstddef>
#include <optional>
#include <span>
#include <string>
#include <vector>

#include <Eigen/Dense>

#include "openmtf/wavefunction.hpp"

namespace openmtf {

using Fragment = std::vector<int>;  ///< 1-based atom indices, as in Multiwfn input

enum class Spin : int;  // defined in wavefunction.hpp

/// Basis-function density matrix P. Total includes all orbitals; alpha/beta follow Multiwfn's genP rules.
Eigen::MatrixXd density_matrix(const Wavefunction& wfn, Spin spin);

struct BasisLayout {
  std::vector<int> basis_atom;   ///< 0-based atom for each basis function
  std::vector<int> basis_shell;  ///< 0-based shell for each basis function
  std::vector<int> basis_type;   ///< GTF type number
  std::vector<int> atom_start;   ///< 0-based, -1 when an atom has no basis functions
  std::vector<int> atom_end;     ///< exclusive
  std::vector<int> shell_start;
  std::vector<int> shell_end;
};
BasisLayout basis_layout(const Wavefunction& wfn);

enum class ChargeMethod : int {
  Mulliken = 5,
  Lowdin = 6,
  Scpa = 7,
  StoutPolitzer = 8,
  Bickelhaupt = 9,
  Hirshfeld = 1,
  Vdd = 2,
  Becke = 10,
  Adch = 11,
  Chelpg = 12,
  Mk = 13,
  HirshfeldI = 15,
  Cm5 = 16,
  Cm5Scaled = -16,
  Eem = 17,
  Resp = 18,
  Gasteiger = 19,
  Mbis = 20,
  Cmbis = 21,
  Embis = 22,
  Aembis = 23,
  Qeq = 24
};

struct ChargeOptions {
  std::optional<Fragment> fragment;
  double threshold = 0.05;  ///< display threshold for orbital/basis contributions
  std::string atmrad_dir;   ///< Hirshfeld-I .rad folder; empty = "atmrad" in the working directory (as Multiwfn)
  /// EEM (17) and QEq/EQEq (24): net charge of the system; unset = Multiwfn default (nuclear charges - electrons,
  /// rounded when within 1e-3 of an integer).
  std::optional<double> net_charge;
  int eem_parameter_set = 2;  ///< EEM menu option 1: 1..4 (original default 2)
  int qeq_variant = 1;        ///< QEq menu option 2: 1 original QEq, 2 QEq^HF, 3 Gaussian =OldQEq
  bool eqeq = false;          ///< QEq menu option 3 (EQEq) instead of option 1
  int nthreads = 1;  ///< OpenMP threads over grid points (CLI --nthreads); results do not depend on it
  /// Periodic systems, Hirshfeld (1) and CM5 (16/-16): 1 = evenly distributed grids along the cell
  /// (spacecharge_evengrid, the original's default), 2 = atomic centre grids (not available here).
  int pbc_algorithm = 1;
  double pbc_spacing = 0.2;  ///< Bohr, setgrid_for_PBC(0.2, 1): spacing of the uniform grid
};

struct ChargeResult {
  ChargeMethod method = ChargeMethod::Mulliken;
  Eigen::VectorXd population;
  Eigen::VectorXd alpha_population;
  Eigen::VectorXd beta_population;
  Eigen::VectorXd spin_population;
  Eigen::VectorXd charge;
  Eigen::VectorXd normalized_charge;  ///< grid methods: after normalize_atmchg
  Eigen::VectorXd uncorrected_charge;  ///< Becke (10) / ADCH (11): charges before the atomic dipole moment correction
  Eigen::VectorXd basis_population;
  Eigen::VectorXd basis_alpha_population;
  Eigen::VectorXd basis_beta_population;
  Eigen::VectorXd basis_spin_population;
  Eigen::VectorXd shell_population;
  Eigen::VectorXd shell_alpha_population;
  Eigen::VectorXd shell_beta_population;
  Eigen::VectorXd shell_spin_population;
  Eigen::MatrixXd gross_atom;  ///< total gross atomic population matrix
  bool open_shell = false;
  int iterations = 0;
  std::optional<double> fragment_charge;
  std::optional<double> fragment_population;
  std::optional<double> fragment_spin_population;
  double chi_eq = 0.0;            ///< EEM / QEq / EQEq: equalized electronegativity
  std::vector<int> clamped;       ///< QEq: 1 for atoms at their valence-shell charge bounds
  std::string report;             ///< screen output in Multiwfn's format (grid and empirical methods)
  Eigen::MatrixXd atomic_dipole;  ///< 3 x natoms: Becke (10) / ADCH (11) atomic dipole moments (a.u.)
  std::vector<double> cycle_change;  ///< Hirshfeld-I / MBIS: maximum charge change of each cycle
  bool converged = true;
};

ChargeResult empirical_charges(const Wavefunction& wfn, ChargeMethod method, const ChargeOptions& opts = {});
ChargeResult compute_charges(const Wavefunction& wfn, ChargeMethod method, const ChargeOptions& opts = {});
std::string format_charge_report(const Wavefunction& wfn, const ChargeResult& result);

/// Charges Multiwfn writes to <name>.chg (outatmchg): the final printed charges, i.e. normalized_charge when the
/// method normalizes, otherwise charge.
const Eigen::VectorXd& chg_charges(const ChargeResult& result);
/// outatmchg (population.f90:358): "(a,3f12.6,f15.10)" name, X, Y, Z (Angstrom), charge per atom.
std::string chg_file_text(const Wavefunction& wfn, const Eigen::VectorXd& charge);

/// One line of a .chg file (fileIO.f90 readchg): element name, X/Y/Z (read in Angstrom, stored in Bohr), charge.
struct ChgAtom {
  std::string name;
  int Z = 0;
  Vec3 xyz_bohr{0.0, 0.0, 0.0};
  double charge = 0.0;
};
std::vector<ChgAtom> read_chg_file(const std::string& path);

/// Population menu 7 -> -2 (coulint_atmchg, population.f90:292): electrostatic interaction energy between two
/// fragments of point charges loaded from a .chg file. As in the original the running sum is a default REAL.
struct ChargeInteraction {
  double hartree = 0, kj_mol = 0, kcal_mol = 0;
  std::string report;
};
ChargeInteraction fragment_charge_interaction(const std::vector<ChgAtom>& atoms, const Fragment& frag1, const Fragment& frag2);

/// Orbital composition menu 8 -> 100 (orbcomp.f90 LOBA): oxidation states from Hirshfeld atomic contributions to the
/// occupied orbitals (gen_orbatmcomp_space itype=1, 25/170 grid, radcut 15). threshold_percent: LOBA with that
/// threshold; mloba: assign each orbital to the atom of maximal contribution (input "m").
struct LobaOptions {
  double threshold_percent = 50.0;
  bool mloba = false;
  std::optional<Fragment> fragment;  ///< LOBA input -1
  int nthreads = 1;  ///< OpenMP threads over grid points (CLI --nthreads); results do not depend on it
  /// Periodic systems, Hirshfeld (1) and CM5 (16/-16): 1 = evenly distributed grids along the cell
  /// (spacecharge_evengrid, the original's default), 2 = atomic centre grids (not available here).
  int pbc_algorithm = 1;
  double pbc_spacing = 0.2;  ///< Bohr, setgrid_for_PBC(0.2, 1): spacing of the uniform grid
};
struct LobaResult {
  Eigen::MatrixXd atom_composition;  ///< natoms x norb, fractions (orbitals 1..norb)
  std::vector<int> oxidation_state;  ///< nint per atom
  int sum = 0;
  std::optional<int> fragment_oxidation_state;
  std::string report;
};
LobaResult loba(const Wavefunction& wfn, const LobaOptions& opts = {});

enum class OrbCompMethod : int {
  Mulliken = 1,
  StoutPolitzer = 2,
  Scpa = 3,
  FragmentMulliken = 4,
  FragmentStoutPolitzer = 5,
  FragmentScpa = 6,
  Hirshfeld = 8,
  Becke = 9,
  HirshfeldI = 10
};

struct OrbCompOptions {
  OrbCompMethod method = OrbCompMethod::Mulliken;
  std::optional<Fragment> fragment1;
  std::optional<Fragment> fragment2;
  double threshold = 0.5;  ///< percent (Multiwfn compthres)
  std::string atmrad_dir;  ///< Hirshfeld-I .rad folder; empty = "atmrad" in the working directory
  int nthreads = 1;  ///< OpenMP threads over grid points (CLI --nthreads); results do not depend on it
  /// Periodic systems, Hirshfeld (1) and CM5 (16/-16): 1 = evenly distributed grids along the cell
  /// (spacecharge_evengrid, the original's default), 2 = atomic centre grids (not available here).
  int pbc_algorithm = 1;
  double pbc_spacing = 0.2;  ///< Bohr, setgrid_for_PBC(0.2, 1): spacing of the uniform grid
};

struct OrbitalComposition {
  int orbital = 0;  ///< 0-based row in Wavefunction::basis_coef
  int spin_column = 0;  ///< 0-based alpha/beta column
  Eigen::VectorXd basis_local;
  Eigen::VectorXd basis_cross;
  Eigen::VectorXd basis_total;
  Eigen::VectorXd shell_total;
  Eigen::VectorXd atom_total;  ///< percent
  double fragment1 = 0.0;
  double fragment_internal_cross = 0.0;
  double fragment_external_cross = 0.0;
  double fragment1_part = 0.0;
  double fragment2_part = 0.0;
  double fragment12_total = 0.0;
  double delocalization_index = 0.0;
  double sum_before_normalization = 0.0;  ///< grid methods 8-10: percent, as printed by orbatmcomp_space
};

struct OrbCompResult {
  std::vector<OrbitalComposition> orbitals;
};
OrbCompResult orbital_composition(const Wavefunction& wfn, std::vector<int> orbitals,
                                 const OrbCompOptions& opts = {});
std::string format_orbital_composition(const Wavefunction& wfn, const OrbCompResult& result,
                                       const OrbCompOptions& opts);

enum class BondOrderMethod : int { Mayer = 1, Wiberg = 3, Mulliken = 4 };

struct BondOrderOptions {
  std::optional<Fragment> fragment1;
  std::optional<Fragment> fragment2;
  double threshold = 0.05;
};

struct BondOrderResult {
  BondOrderMethod method = BondOrderMethod::Mayer;
  Eigen::MatrixXd total;
  Eigen::MatrixXd alpha;
  Eigen::MatrixXd beta;
  Eigen::VectorXd valence;
  Eigen::VectorXd free_valence;
  bool open_shell = false;
  std::optional<double> fragment_alpha;
  std::optional<double> fragment_beta;
  std::optional<double> fragment_total;
};
BondOrderResult bond_order_matrix(const Wavefunction& wfn, BondOrderMethod method,
                                  const BondOrderOptions& opts = {});
std::string format_bond_order_report(const Wavefunction& wfn, const BondOrderResult& result,
                                     const BondOrderOptions& opts);

/// Per-orbital contributions to the two-center Mulliken bond order (menu 9 -> 5).
struct BondOrderOrbitalContribution {
  int orbital = 0;
  double occupancy = 0.0;
  double energy = 0.0;
  double value = 0.0;
};
BondOrderOrbitalContribution decompose_mulliken_bond_order(const Wavefunction& wfn, int atom1, int atom2,
                                                          int orbital);

struct McboOptions {
  int type = 0;  ///< Multiwfn iMCBOtype: 0 ordered, 1 forward/reverse average, 2 all permutations
};
struct McboResult {
  double mixed = 0.0;
  double alpha = 0.0;
  double beta = 0.0;
  double total = 0.0;
  double normalized_mixed = 0.0;
  double normalized_total = 0.0;
};
McboResult multicenter_bond_order(const Wavefunction& wfn, const Fragment& atoms, const McboOptions& opts = {});
/// 25 -> 1 / 9 -> ... "-3".."-6": automatic search of all 3..6-centre combinations (each forward and reversed) on the
/// mixed PS matrix; prints those with |MCBO| >= thres and the maximum. Fixed original bug: the maximum compares
/// magnitudes (the original compares |MCBO| with the signed running maximum).
std::string multicenter_search_text(const Wavefunction& wfn, int ncen, double thres, const McboOptions& opts = {});

struct OrbitalPerturbation {
  int orbital = 0;
  double occupancy = 0.0;
  double energy = 0.0;
  double alpha = 0.0;
  double beta = 0.0;
  double total = 0.0;
  double variance = 0.0;
};
struct OrbitalPerturbationResult {
  double before_alpha = 0.0;
  double before_beta = 0.0;
  double before_total = 0.0;
  std::vector<OrbitalPerturbation> perturbations;
  double summed_variance = 0.0;
};
OrbitalPerturbationResult orbital_perturbed_mayer(const Wavefunction& wfn, int atom1, int atom2);

struct Av1245Result {
  double av1245 = 0.0;
  double avmin = 0.0;
  Fragment avmin_atoms;
  std::vector<double> four_center;
};
Av1245Result av1245(const Wavefunction& wfn, const Fragment& atoms);

}  // namespace openmtf

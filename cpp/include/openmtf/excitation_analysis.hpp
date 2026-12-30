// openMTF — independent C++20 implementation; Multiwfn is a compatibility reference.
#pragma once

#include <Eigen/Dense>
#include <map>
#include <optional>
#include <string>
#include <vector>

#include "openmtf/excitation.hpp"
#include "openmtf/grids.hpp"
#include "openmtf/wavefunction.hpp"

namespace openmtf {

enum class TransitionDensityType {
  Electric = 1,  ///< excitation and de-excitation contributions are not distinguished
  Velocity = 2   ///< de-excitation contributions enter with a minus sign
};

struct TransitionDensityMatrices {
  Eigen::MatrixXd alpha,
      beta;  ///< basis-function representation; beta is empty for closed-shell restricted wavefunctions
};

struct NtoResult {
  Eigen::VectorXd occupied_eigenvalues_alpha, pair_eigenvalues_alpha;
  Eigen::VectorXd occupied_eigenvalues_beta, pair_eigenvalues_beta;
  Eigen::MatrixXd occupied_vectors_alpha, virtual_vectors_alpha;
  Eigen::MatrixXd occupied_vectors_beta, virtual_vectors_beta;
  Wavefunction orbitals;  ///< input wavefunction with occupied/virtual orbitals replaced by NTOs
  std::string report;
};

TransitionDensityMatrices transition_density_matrices(const Wavefunction& wfn, const ExcitationData& excitations,
                                                      int state_index,
                                                      TransitionDensityType type = TransitionDensityType::Electric);

/// Natural transition orbitals of the spin-conserving transition density. For ROHF the alpha and beta NTOs
/// differ, so the result has two sets of orbitals as for UHF; spin-flip states are rejected because their ground-state
/// transition density vanishes by spin orthogonality.
NtoResult natural_transition_orbitals(const Wavefunction& wfn, const ExcitationData& excitations, int state_index);

struct DeltaRContribution {
  int pair = 0;
  int left = 0, right = 0;  ///< global 1-based orbital indices
  Spin left_spin = Spin::AlphaBeta, right_spin = Spin::AlphaBeta;
  double coefficient = 0.0;  ///< excitation + de-excitation coefficient
  double distance_bohr = 0.0;
  double value_bohr = 0.0, value_angstrom = 0.0;
};

struct DeltaRResult {
  double value_bohr = 0.0, value_angstrom = 0.0;
  double coefficient_sum_squares = 0.0;
  std::vector<Vec3> orbital_centroids;  ///< Bohr, one per Wavefunction::basis_coef row
  std::vector<DeltaRContribution> contributions;
  std::string report;
};

DeltaRResult delta_r_index(const Wavefunction& wfn, const ExcitationData& excitations, int state_index);

struct DipoleContribution {
  int pair = 0;
  int left = 0, right = 0;  ///< global 1-based orbital indices
  Spin left_spin = Spin::AlphaBeta, right_spin = Spin::AlphaBeta;
  double coefficient = 0.0;
  std::array<double, 3> dipole{};
  double norm = 0.0;
};

struct TransitionDipoleDecomposition {
  std::array<double, 3> total{};
  double norm = 0.0, oscillator_strength = 0.0;
  std::vector<DipoleContribution> orbital_pairs;
  Eigen::MatrixXd basis_contribution;  ///< 3 x nbasis, Mulliken partition
  Eigen::MatrixXd atom_contribution;   ///< 3 x natoms
  std::array<Eigen::MatrixXd, 3> atom_matrices;
  Eigen::MatrixXd atom_total_matrix;
  std::string report;
};

TransitionDipoleDecomposition decompose_electric_transition_dipole(const Wavefunction& wfn,
                                                                   const ExcitationData& excitations, int state_index);
/// The same for the magnetic transition dipole moment; the oscillator strength is left at zero.
TransitionDipoleDecomposition decompose_magnetic_transition_dipole(const Wavefunction& wfn,
                                                                   const ExcitationData& excitations, int state_index);
/// Electric transition dipole moment between two excited states (equal indices: the electronic dipole moment of the
/// state) as basis-function and atom contributions; orbital_pairs is empty.
TransitionDipoleDecomposition decompose_state_pair_dipole(const Wavefunction& wfn, const ExcitationData& excitations,
                                                          int state_i, int state_j);
/// Unsymmetrized transition density matrices between two excited states.
TransitionDensityMatrices state_pair_density_matrices(const Wavefunction& wfn, const ExcitationData& excitations,
                                                      int state_i, int state_j);

/// 18 -> 5: (transition) dipole moments of and between all states, electronic part, a.u.
struct StateDipoles {
  bool magnetic = false, ground_only = false;
  std::array<Eigen::MatrixXd, 3> moment;  ///< (n+1) x (n+1), 0 = ground state; zero between states of different spin
  std::array<double, 3> nuclear{};        ///< nuclear part of the electric dipole moment
  std::vector<int> multiplicity;
  std::vector<double> energy_ev;
  std::string text() const;        ///< transdipmom.txt
  std::string sos_text() const;    ///< SOS.txt, input of read_sos(); empty for magnetic moments or mixed spins
  std::string state_text() const;  ///< dipmom.txt, total dipole moments of the states; empty in the same cases
};
StateDipoles state_dipoles(const Wavefunction& wfn, const ExcitationData& excitations, bool magnetic = false,
                           bool ground_only = false);

/// 18 -> 13: natural orbitals of an excited state (unrelaxed density). Configurations with coefficients below
/// cross_threshold are left out of the cross terms (cfgcrossthres in settings.ini).
Wavefunction excited_state_natural_orbitals(const Wavefunction& wfn, const ExcitationData& excitations, int state_index,
                                            double cross_threshold = 0.01);

/// 18 -> 18: ECD or CPL dissymmetry factors from the transition moments in a Gaussian or ORCA output.
struct DissymmetryState {
  double energy_ev = 0, wavelength_nm = 0;
  std::array<double, 3> electric{}, magnetic{};  ///< a.u.; for CPL the magnetic moment is inverted
  double angle_degree = 0;
  double rotatory_strength = 0, dipole_strength = 0;  ///< cgs
  double g = 0;
};
struct DissymmetryResult {
  bool cpl = false;
  std::vector<DissymmetryState> states;
  std::string report, vmd_script;
};
DissymmetryResult dissymmetry_factors(const std::string& path, bool cpl = false);

/// 18 -> -1: set the coefficients of the orbital pairs selected by `edit`, e.g. "12->46=0.1", "8A-9A->*=0", "*<-*=0"
/// ("<>" selects both directions). Returns the screen line; throws if no pair matches.
std::string set_coefficients(ExcitationData& data, int state_index, const std::string& edit);
/// Orbital pairs with |coefficient| >= threshold and their contributions.
std::string orbital_pair_table(const ExcitationData& data, int state_index, double threshold = 0.0);
/// The state as a plain-text excitation file, readable by read_excitations().
std::string excited_state_text(const ExcitationData& data, int state_index);

/// (P + P^T) / 2 or, as printed by Gaussian with IOp(6/8=3), (P + P^T) / sqrt(2).
enum class TdmSymmetry { None = 0, Mean = 1, Sqrt2 = 2 };
void symmetrize(TransitionDensityMatrices& tdm, TdmSymmetry symmetry);

/// 18 -> 2: atom transition matrix from a transition density matrix P. contraction 1: sum of P^2; 2: its square root;
/// 3: sum of |P|; 4: Chem. Rev. 102, 3171 (2002), sum of |P_ii| on the diagonal, sqrt(sum of P^2) elsewhere.
Eigen::MatrixXd atom_transition_matrix(const Wavefunction& wfn, const Eigen::MatrixXd& tdm, int contraction);
/// Files recognized by their names: tdmat*.txt (contracted), AAtrdip*.txt and atmCTmat.txt (atom matrices).
bool is_transition_matrix_file(const std::string& path);
Eigen::MatrixXd read_transition_matrix(const std::string& path, const Wavefunction& wfn, int contraction);
struct TransitionMatrixResult {
  Eigen::MatrixXd atoms;     ///< all atoms, not normalized
  Eigen::MatrixXd map;       ///< the matrix of tmat.txt: fragments, all atoms or non-hydrogen atoms
  double normalization = 1;  ///< sum of all elements of `atoms` if normalized
  std::string report, text;  ///< text: tmat.txt; without hydrogens the indices count non-hydrogen atoms
};
TransitionMatrixResult transition_matrix_map(const Wavefunction& wfn, const Eigen::MatrixXd& atoms,
                                             const std::vector<std::vector<int>>& fragments = {},
                                             bool hydrogens = false, bool normalize = false);

/// 18 -> 3: charge transfer from grid data of a density difference, J. Chem. Theory Comput. 7, 2498 (2011).
struct DensityPart {
  double integral = 0;
  Vec3 centroid_bohr{}, rmsd_bohr{};
  double rmsd_norm = 0;
  Eigen::VectorXd gaussian;  ///< C+ or C-
};
struct DensityDifferenceResult {
  GridSpec grid;
  DensityPart positive, negative;
  Vec3 dipole_variation{};
  double distance_bohr = 0, h_ct_bohr = 0, h_index_bohr = 0, t_index_bohr = 0, delta_sigma_bohr = 0;
  double overlap = 0;  ///< S+-
  std::string report, positive_cube, negative_cube;
};
DensityDifferenceResult density_difference_ct(const Cube& cube);

struct HoleElectronComposition {
  Eigen::VectorXd atom_hole, atom_electron;  ///< normalized fractions
  double hole_sum = 0, electron_sum = 0;     ///< sums before the normalization
};

HoleElectronComposition hole_electron_mulliken(const Wavefunction& wfn, const ExcitationData& excitations,
                                               int state_index);
/// 18 -> 1 -> 3, method 2: atomic grids of 75 x 434 points (periodic systems: uniform grid of 0.35 Bohr).
HoleElectronComposition hole_electron_hirshfeld(const Wavefunction& wfn, const ExcitationData& excitations,
                                                int state_index, int nthreads = 1);

/// 18 -> 1 -> 2 and 4: contributions of orbitals and of basis functions (Mulliken partition) to hole and electron.
struct HoleElectronContributions {
  Eigen::VectorXd hole, electron;         ///< orbitals: weights; basis functions: normalized fractions
  double hole_sum = 0, electron_sum = 0;  ///< sums, before the normalization for basis functions
  std::string report;                     ///< contributions of at least threshold_percent
};
HoleElectronContributions hole_electron_orbitals(const Wavefunction& wfn, const ExcitationData& excitations,
                                                 int state_index, double threshold_percent = 0.5);
HoleElectronContributions hole_electron_basis(const Wavefunction& wfn, const ExcitationData& excitations,
                                              int state_index, double threshold_percent = 0.5);

/// 18 -> 1 -> 3: table of atom and fragment contributions; columns hole, electron, overlap = sqrt(hole * electron)
/// (0 unless both are positive).
struct HoleElectronAtoms {
  Eigen::MatrixXd atoms, fragments;
  std::string report;
  std::string atom_text, heavy_atom_text, fragment_text;  ///< he_atm.txt, he_atmnoh.txt, he_frag.txt
};
HoleElectronAtoms hole_electron_atoms(const Wavefunction& wfn, const HoleElectronComposition& composition,
                                      const std::vector<std::vector<int>>& fragments = {});

struct IfctResult {
  std::vector<std::vector<int>> fragments;  ///< 1-based atom indices
  Eigen::VectorXd fragment_hole, fragment_electron;
  Eigen::MatrixXd ct_matrix;  ///< rows = hole fragment, columns = electron fragment
  Eigen::VectorXd population_variation;
  double intrinsic_ct = 0.0, intrinsic_le = 0.0;
  std::optional<double> apparent_ct, apparent_le;
  Eigen::MatrixXd atom_ct_matrix;
  std::string report;
};

IfctResult interfragment_charge_transfer(const Wavefunction& wfn, const ExcitationData& excitations, int state_index,
                                         const std::vector<std::vector<int>>& fragments);

struct CtsResult {
  std::vector<IfctResult> states;
  std::string ifct_data, ifct_major;
  std::map<std::string, std::string> files;
  std::string report;
};

CtsResult charge_transfer_spectrum(const Wavefunction& wfn, const ExcitationData& excitations,
                                   const std::vector<std::vector<int>>& fragments);

struct AtomicTransitionCharges {
  Eigen::VectorXd alpha, beta;  ///< Mulliken atomic transition charges; beta is empty for restricted wavefunctions
  bool open_shell = false;
  std::string alpha_file, beta_file;
  std::string report;
};

AtomicTransitionCharges mulliken_transition_charges(const Wavefunction& wfn, const ExcitationData& excitations,
                                                    int state_index);

struct MajorTransition {
  int pair = 0;
  int left = 0, right = 0;  ///< 1-based indices within the spin block
  Spin left_spin = Spin::AlphaBeta, right_spin = Spin::AlphaBeta;
  double coefficient = 0.0;
  double contribution_percent = 0.0;
  ExcitationDirection direction = ExcitationDirection::Forward;
};

struct MajorTransitionsResult {
  double threshold_percent = 5.0;
  std::vector<std::vector<MajorTransition>> states;
  std::string report;
  std::string file_text;
};

MajorTransitionsResult major_mo_transitions(const Wavefunction& wfn, const ExcitationData& excitations,
                                            double threshold_percent = 5.0);

struct LambdaContribution {
  int pair = 0;
  int left = 0, right = 0;  ///< global 1-based orbital indices
  Spin left_spin = Spin::AlphaBeta, right_spin = Spin::AlphaBeta;
  double coefficient = 0.0;  ///< excitation + de-excitation coefficient
  double overlap = 0.0;      ///< integral of |phi_left| |phi_right|
  double contribution = 0.0;
};

struct LambdaResult {
  double value = 0.0;
  double coefficient_sum_squares = 0.0;
  double threshold = 0.0;
  std::vector<LambdaContribution> contributions;  ///< all forward MO pairs
  std::string report;
  std::string file_text;  ///< Multiwfn lambda.txt content, filtered by threshold
};

LambdaResult lambda_index(const Wavefunction& wfn, const ExcitationData& excitations, int state_index,
                          double threshold = 0.0);

struct GhostHunterResult {
  GridSpec grid;
  Eigen::VectorXd hole, electron, transition_density, sm, sr;  ///< index i + nx*(j + ny*k)
  double hole_integral = 0.0, electron_integral = 0.0, transition_integral = 0.0;
  std::array<double, 3> transition_dipole{};
  double sm_index = 0.0, sr_index = 0.0;
  Vec3 hole_centroid_bohr{}, electron_centroid_bohr{};
  double distance_bohr = 0.0, distance_angstrom = 0.0;
  std::array<double, 3> dipole_variation{};
  double dipole_variation_norm = 0.0;
  std::array<double, 3> hole_rmsd_bohr{}, electron_rmsd_bohr{};
  double hole_rmsd_norm = 0.0, electron_rmsd_norm = 0.0;
  std::array<double, 3> delta_sigma_bohr{};
  double delta_sigma_norm = 0.0;
  std::array<double, 3> h_bohr{};
  double h_ct_bohr = 0.0, h_index_bohr = 0.0, t_index_bohr = 0.0;
  double hdi = 0.0, edi = 0.0;
  double ghost_index_ev = 0.0, ghost_first_ev = 0.0, ghost_second_ev = 0.0;
  double excitation_energy_ev = 0.0;
  bool probable_ghost = false;
  std::string report;
  std::map<std::string, std::string> cubes;  ///< hole.cub, electron.cub, transdens.cub when requested
};

GhostHunterResult ghost_hunter_index(const Wavefunction& wfn, const ExcitationData& excitations, int state_index,
                                     int grid_quality = 1, double aug3d = 6.0, double cross_threshold = 0.01,
                                     int nthreads = 1, bool with_cubes = false);

/// 18 -> 1 -> 1: hole-electron analysis on a grid. grid_quality 1-3 as setgrid; aug3d is not used for periodic systems.
struct HoleElectronOptions {
  int grid_quality = 1;
  double aug3d = 6.0;
  double cross_threshold = 0.01;  ///< cfgcrossthres in settings.ini
  int nthreads = 1;
  bool magnetic = false;  ///< also the transition magnetic dipole density
  bool coulomb = false;   ///< also the Coulomb attraction between Cele and Chole
};
struct HoleElectronResult : GhostHunterResult {
  Eigen::VectorXd hole_local, hole_cross, electron_local, electron_cross;
  Eigen::MatrixXd magnetic_density;  ///< npoints x 3 on request
  std::array<double, 3> transition_magnetic_dipole{};
  Eigen::VectorXd cele, chole;
  std::optional<double> coulomb_hartree;
  /// Grid data by name, see hole_electron_grid_names().
  Eigen::VectorXd values(const std::string& name) const;
};
HoleElectronResult hole_electron_analysis(const Wavefunction& wfn, const ExcitationData& excitations, int state_index,
                                          const HoleElectronOptions& options = {});
const std::vector<std::string>& hole_electron_grid_names();
/// File name of a grid, e.g. hole -> hole.cub, transdip-x -> transdipdens_x.cub.
std::string hole_electron_cube_name(const std::string& name);

struct PointCharge {
  Vec3 xyz_bohr{};
  double value = 0.0;  ///< e
};

struct PolarizationStateContribution {
  int state_index = 0;
  double energy_hartree = 0.0;
  double integral = 0.0;
  double c_k = 0.0;
  double e2_hartree = 0.0;
  double e2_kj_mol = 0.0;
};

struct DensityPolarizationResult {
  GridSpec grid;
  std::vector<PointCharge> charges;
  Eigen::VectorXd external_potential, density_polarization;
  std::vector<PolarizationStateContribution> states;
  std::vector<int> sorted_states;  ///< descending |c_k|
  double total_e2_hartree = 0.0, total_e2_ev = 0.0, total_e2_kj_mol = 0.0;
  double integral = 0.0, amount_electrons = 0.0;
  Eigen::VectorXd selected_transition_density;
  int selected_state = 1;
  std::string report;
  std::map<std::string, std::string> cubes;  ///< denspolar.cub, transdens.cub, extpot.cub when requested
};

DensityPolarizationResult density_polarization(const Wavefunction& wfn, const ExcitationData& excitations,
                                               const std::vector<PointCharge>& charges, const GridSpec& grid,
                                               int selected_state = 1, int nthreads = 1, bool with_cubes = false);

}  // namespace openmtf

// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161,
// 082503 (2024).
//
// Main menu 10 (DOS.f90): TDOS, PDOS, OPDOS, MO-PDOS, COHP, local DOS at a point or along a line, photoelectron
// spectrum. Every function returns the numbers the original plots and the text files it exports.
#pragma once

#include <Eigen/Dense>
#include <optional>
#include <string>
#include <vector>

#include "openmtf/modwfn.hpp"
#include "openmtf/spectrum.hpp"
#include "openmtf/wavefunction.hpp"

namespace openmtf {

enum class DosUnit { Hartree, Ev };
enum class DosSpin { Default, Alpha, Beta, Both };  ///< Default: all orbitals (restricted) or alpha (unrestricted)
enum class DosMethod { Default, Mulliken, Scpa, Hirshfeld, Becke };  ///< Default: Mulliken, SCPA for periodic systems

/// Energy levels to broaden. With `wfn` the levels are its orbitals; otherwise they come from a text file or a
/// Gaussian output (one set of levels, no fragments).
struct DosInput {
  std::optional<Wavefunction> wfn;
  std::vector<double> energy;  ///< Hartree
  std::vector<double> occ;
  std::vector<double> strength;  ///< empty: 1 for every level
  std::vector<double> fwhm;      ///< empty: the default; otherwise in the unit of the file
  bool ev = false;               ///< the file is in eV
};

/// .txt/.dat: "nlevels type" and then the levels, type 1/3 energy and occupation in a.u./eV, 2/4 also strength and
/// FWHM (the format of orginfo.txt). .out/.log: Gaussian output with pop=full (`beta`: its beta orbitals).
/// Any other file is read as a wavefunction.
DosInput read_dos_input(const std::string& path, bool beta = false);

/// Option -5: sets one property of some levels (1-based; with spin beta counted from the first beta orbital).
struct DosOverride {
  enum class What { Energy, Occupation, Strength, Fwhm } what = What::Energy;
  std::vector<int> orbitals;
  double value = 0;
};
DosOverride dos_override_from_string(const std::string& text);  ///< "energy|occ|strength|fwhm:INDICES:VALUE"

/// Energies, widths and ranges are in the working unit. Order of application: unit, fwhm, overrides, shift.
struct DosOptions {
  std::optional<DosUnit> unit;  ///< default a.u.; eV for periodic systems, eV level files and COHP
  DosSpin spin = DosSpin::Default;
  DosMethod method = DosMethod::Default;
  BroadeningFunction broadening = BroadeningFunction::Gaussian;
  double gaussian_weight = 0.5;
  std::optional<double> fwhm, scale;
  std::optional<double> xlow, xhigh;  ///< an explicit range is not moved by the shift
  double shift = 0;
  bool shift_homo = false;  ///< shift by minus the HOMO energy
  int npoints = 3000;
  std::vector<std::vector<int>> atom_fragments;   ///< 1-based atoms (at most 10 fragments)
  std::vector<std::vector<int>> basis_fragments;  ///< 1-based basis functions (Mulliken and SCPA)
  std::vector<std::vector<int>> mo_fragments;     ///< 1-based orbitals: MO-PDOS
  bool opdos = true;                              ///< OPDOS between fragments 1 and 2 when both exist
  bool opdos_nearest = false;                     ///< OPDOS between every atom and its nearest atom (no fragments)
  std::optional<double> degeneracy_ev;            ///< line heights show the degeneracy found with this threshold (eV)
  std::vector<DosOverride> overrides;
  std::string fock_file;  ///< COHP: read the Fock/KS matrix instead of building it from the orbitals
  bool lowdin = false;    ///< COHP: transform to the Lowdin orthonormal basis first
  int nthreads = 1;
};

struct DosResult {
  DosUnit unit = DosUnit::Hartree;
  double xlow = 0, xhigh = 0, scale = 0;
  std::optional<double> homo;  ///< highest occupied level of the plotted set, shifted
  // The levels of the plotted set (after overrides and shift)
  std::vector<double> energy, occ, strength, fwhm;
  Eigen::VectorXd x, tdos, opdos, cohp, ldos;  ///< curves; those not requested are empty. cohp is COHP, not -COHP
  Eigen::MatrixXd pdos;                        ///< npoints x nfragments
  Eigen::VectorXd line_x, line_tdos, line_opdos, line_cohp, line_ldos;  ///< three points per level
  Eigen::MatrixXd line_pdos;
  double tdos_center = 0;
  std::vector<double> pdos_center;
  Eigen::VectorXd overlap_population;  ///< per level: OPDOS weights, or COHP in eV
  double cohp_occupied = 0, cohp_unoccupied = 0;
  std::string report, curve_text, line_text, levels_text;
};

DosResult compute_dos(const DosInput& in, const DosOptions& opt = {});                            ///< 10 -> 0 / 00 / -0
DosResult compute_cohp(const DosInput& in, const DosOptions& opt = {});                           ///< 10 -> -7 -> 0
DosResult compute_ldos_point(const DosInput& in, const Vec3& point, const DosOptions& opt = {});  ///< 10 -> 10
std::string dos_level_list(const DosResult& r);                                                   ///< 10 -> -4

struct LdosLineResult {
  DosUnit unit = DosUnit::Hartree;
  Eigen::VectorXd x;         ///< 200 energies
  Eigen::VectorXd position;  ///< Bohr from the starting point
  Eigen::MatrixXd map;       ///< energies x points
  std::string report, text;
};
LdosLineResult compute_ldos_line(const DosInput& in, const Vec3& from, const Vec3& to, int npoints_line,
                                 const DosOptions& opt = {});  ///< 10 -> 11

/// 10 -> 12, in eV with Gaussian broadening; the spins are not distinguished.
struct PesOptions {
  double shift = 0;
  double xlow = 0, xhigh = 5;
  std::optional<double> fwhm;  ///< default: the levels' own widths if they differ, else 0.2 eV
  double scale = 0.2;
  int npoints = 3000;
};
struct PesResult {
  double homo = 0;                                     ///< eV
  std::vector<double> binding_energy, strength, fwhm;  ///< occupied levels, not shifted
  Eigen::VectorXd x, y, line_x, line_y;
  std::string report, curve_text, line_text, levels_text;
};
PesResult compute_pes(const DosInput& in, const PesOptions& opt = {});

}  // namespace openmtf

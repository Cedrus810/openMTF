// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// cMBIS (population menu 7 -> 21): frj's MBIS with atomic multipoles, atomic volumes, bond orders, dS-Info,
// optional double numerical integration (Vnn/Vne/Jee) and optional multipole-constrained decomposition.
// Port of ext/frj.f90 MBIS_frj (isolated systems, imode=0) and its helpers calc_multipole_frj, condensempl,
// makehfunc, makempole, dblint, outatommpl.
#pragma once
#include <array>
#include <optional>
#include <string>
#include <vector>

#include <Eigen/Dense>

#include "openmtf/wavefunction.hpp"

namespace openmtf {

struct CmbisOptions {
  /// MBIS_wrapper grid menu: -3 (5/6), -2 (25/170), -1 (20/110), 0 (30/302 with iautointgrid=1),
  /// 1 (60/434), 2 (90/974), 3 (25/170); radial points are augmented by 10/20/30 for rows 4/5/6+.
  int grid_quality = 0;
  int max_cycles = 0;                ///< menu option 2; 0 = original default (cMBIS 100, EMBIS 200)
  double crit = 1e-4;                ///< menu option 3
  int shell_convergence = -1;        ///< menu option -5 (ishellconv): -1 = original default (cMBIS/EMBIS 0, AEMBIS 1)
  bool ignore_far = true;            ///< menu option -4 (ignorefar)
  bool print_shells = false;         ///< menu option -2 (ioutshell)
  bool print_intermediate = false;   ///< menu option -1 (ioutmedchg)
  bool double_integration = false;   ///< "Proceed to double numerical integration ... 0=no, 1=yes"
  /// Multipole constraint menu: 0 = none, 10/20/21/30/31/32/40/41/42/43; -10 = skip to the density plot.
  int constraint = 0;
  /// Contents of fort.80 for the density plot ("Proceed to plot density along given directions?"); empty = no plot.
  /// cMBIS only.
  std::string plot_input;
  /// EMBIS menu option -3: path of an MBIS .mpl file whose "MBIS parameters" table gives the initial shells.
  std::string embis_init_mpl;
  int nthreads = 1;  ///< OpenMP threads over grid points (CLI --nthreads); results do not depend on it
  /// Periodic systems (cMBIS only; MBIS_frj imode=1): spacing (Bohr) of the uniform grid along the cell.
  double pbc_spacing = 0.2;
};

/// Atomic and condensed molecular multipoles (condensempl). Index conventions follow frj.f90.
struct MbisMultipoles {
  Eigen::MatrixXd achg;   ///< 2 x natoms: un-normalized, normalized
  Eigen::MatrixXd adip;   ///< 3 x natoms
  Eigen::MatrixXd aquad, aquadt;  ///< 6 x natoms (xx,xy,xz,yy,yz,zz)
  Eigen::MatrixXd aoct, aoctt;    ///< 10 x natoms
  Eigen::MatrixXd ahex, ahext;    ///< 15 x natoms
  double mchg = 0.0;
  Eigen::MatrixXd mdip;            ///< 3 x 3 (rank 0, 1, sum)
  Eigen::MatrixXd mquad, mquadt;   ///< 6 x 4
  Eigen::MatrixXd moct, moctt;     ///< 10 x 5
  Eigen::MatrixXd mhex, mhext;     ///< 15 x 6
  double tsum1 = 0.0, tsum2 = 0.0;  ///< single-precision sums, as printed ("Ss")
};

struct MolecularMultipoles {
  std::array<double, 3> dip{};
  std::array<double, 6> quad{}, quadt{};
  std::array<double, 10> oct{}, octt{};
  std::array<double, 15> hex{}, hext{};
};

struct CmbisResult {
  Eigen::VectorXd charge;                 ///< raw charges printed by printatmchg (no normalization for imode=0)
  int cycles = 0;
  bool converged = false;
  Eigen::VectorXd atomic_volume;
  Eigen::MatrixXd bond_order;             ///< full matrix (only i<j > 0.05 printed)
  double dsinfo = 0.0;                    ///< unconstrained dS-Info
  std::vector<std::vector<double>> shell_pop, shell_sigma;  ///< final shpop/shsig (cMBIS)
  std::vector<std::vector<std::array<double, 9>>> shell_alpha;  ///< final shalpha 3x3 row-major (EMBIS, AEMBIS)
  std::vector<std::vector<std::array<double, 3>>> shell_beta;   ///< AEMBIS shbeta (Cartesian)
  std::vector<std::vector<std::array<double, 3>>> shell_beta_rot;  ///< AEMBIS shbeta_rot (alpha eigenframe), as printed
  MolecularMultipoles exact;              ///< calc_multipole_frj
  MbisMultipoles mpl;                     ///< condensempl after the unconstrained MBIS
  // double integration (optional)
  bool has_dblint = false;
  double dbl_nelec = 0.0, dbl_vnn = 0.0, dbl_vne = 0.0, dbl_jee = 0.0, dbl_vaa_total = 0.0;
  Eigen::MatrixXd dbl_vaa;                ///< kJ/mol
  // constrained decomposition (optional)
  bool has_constrained = false;
  MbisMultipoles constrained_mpl;
  std::vector<std::vector<double>> constrained_shell_pop, constrained_shell_sigma;
  double constrained_dsinfo = 0.0;
  std::vector<double> kappa;              ///< 34 Lagrange multipliers at the end
  std::string plot_output;                ///< fort.81 contents if a plot was requested
  /// Contents of the atomic multipole file the original writes when answering "y" to "Output atomic multipoles to
  /// <name>.<ext> in current folder?": ext = mbis_mpl (cMBIS), embis_mpl (EMBIS), aembis_mpl (AEMBIS).
  std::string mpl_file;
  std::string constrained_mpl_file;       ///< cmbis_mpl (cMBIS) / cembis_mpl (EMBIS) after the constrained run
  std::string report;                     ///< text in the order and format Multiwfn prints it
};

CmbisResult cmbis(const Wavefunction& wfn, const CmbisOptions& opts = {});

/// EMBIS (menu 7 -> 22): ext/frj.f90 subroutine EMBIS, imode=0. Same options as cMBIS except dblint and plot,
/// which the original does not offer for EMBIS.
CmbisResult embis(const Wavefunction& wfn, const CmbisOptions& opts = {});

/// AEMBIS (menu 7 -> 23): ext/frj.f90 subroutine AEMBIS, imode=0. No constraint, dblint or plot options in the
/// original. embis_init_mpl reads the "Alpha: xx xy xz yy yz zz" table of an .embis_mpl file.
CmbisResult aembis(const Wavefunction& wfn, const CmbisOptions& opts = {});

/// Electronic + nuclear Cartesian multipole moments up to rank 4 (calc_multipole_frj), plus traceless forms.
MolecularMultipoles molecular_multipoles_frj(const Wavefunction& wfn);

}  // namespace openmtf

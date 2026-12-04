// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// ESP fitting charges of population menu 7 (population.f90): 13 MK and 12 CHELPG (fitESP, setMKpt, setCHELPGpt,
// setESPfitvdwr, fitESP_calcESP, unitspherept), isolated systems. ESP is evaluated with the internal code selected
// by settings.ini iESPcode=2 (LIBRETA), as the original does when cubegenpath is not set.
#pragma once
#include <optional>
#include <string>
#include <vector>

#include <Eigen/Dense>

#include "openmtf/matrix_analysis.hpp"
#include "openmtf/wavefunction.hpp"

namespace openmtf {

struct EspFitOptions {
  /// Menu option 2: MK point density (per Angstrom^2) / CHELPG grid spacing (Bohr). <= 0 = original default
  /// (6.0 per Angstrom^2; 0.3 Angstrom).
  double mk_density = 0.0, chelpg_spacing = 0.0;
  /// Menu option 3: MK layer scale factors (empty = 1.4, 1.6, 1.8, 2.0) / CHELPG box extension (Bohr, <= 0 = 2.8 A).
  std::vector<double> mk_layers;
  double chelpg_extension = 0.0;
  std::vector<int> atoms;  ///< menu option 4: 1-based atoms used to generate fitting points; empty = all
  int esp_type = 1;        ///< menu option 5: 1 nuclear + electronic, 2 electronic only
  /// Menu option 10: 1 automatic (MK/CHELPG radii; elements without one get UFF/1.2, i.e. pressing ENTER at the
  /// prompt), 2 UFF radii scaled by 1/1.2.
  int radii = 1;
  std::optional<Fragment> fragment;
  int nthreads = 1;  ///< OpenMP threads over grid points (CLI --nthreads); results do not depend on it
};

struct EspFitResult {
  Eigen::VectorXd charge;                 ///< fitted atomic charges
  std::vector<Vec3> points;               ///< fitting points (Bohr)
  std::vector<double> esp;                ///< ESP at the fitting points (a.u.)
  double rmse = 0, rrmse = 0;
  Eigen::Vector3d dipole = Eigen::Vector3d::Zero();  ///< from fitted charges (a.u.)
  std::optional<double> fragment_charge, fragment_population;
  std::string report;                     ///< screen output in Multiwfn's format
};

/// method 12 = CHELPG, 13 = MK
EspFitResult esp_fit_charges(const Wavefunction& wfn, int method, const EspFitOptions& opts = {});

/// RESP (menu 7 -> 18, population.f90 RESP / RESPiter / showeqvcons), single conformer, no additional centres, no
/// Gaussian ESP file. Fitting points: EspFitOptions with grid_type 1 (MK, default) or 2 (CHELPG); MK uses all atoms
/// (RESP has no option 4), mk_layers sets the layer factors.
struct RespOptions {
  bool two_stage = true;      ///< menu 1 (standard two-stage RESP) or 2 (one-stage fitting)
  int grid_type = 1;          ///< menu 3: 1 MK, 2 CHELPG
  EspFitOptions points;       ///< density/spacing/extension/layers/radii/esp_type (atoms is ignored)
  double hyper_a = 0.0005, hyper_a_1 = 0.0005, hyper_a_2 = 0.001, hyper_b = 0.1;  ///< menu 4
  int max_iter = 300;
  double conv = 0.000001;
  /// menu 5: 0 none, 1 custom (equivalence groups below), 2 H in each =CH2, -CH2-, CH3 (default)
  int equivalence = 2;
  std::vector<std::vector<int>> equivalence_groups;          ///< 1-based, for equivalence = 1
  std::vector<std::pair<std::vector<int>, double>> charge_constraints;  ///< menu 6 (first stage only)
};

struct RespResult : EspFitResult {
  Eigen::VectorXd stage1_charge;  ///< two-stage RESP: charges after stage 1
};

RespResult resp_charges(const Wavefunction& wfn, const RespOptions& opts = {});

}  // namespace openmtf

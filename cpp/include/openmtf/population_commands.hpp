// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
// P8-M4 batch 2: structured commands charge (main function 7), orbcomp (8), bondorder (9) and chgint (7 -> -2 on a
// .chg file). The CLI and openmtf.run() both fill the argument structs from validated registry values (ArgValues)
// and render the same Result<...>; the text report is Result::report, files are Result::artifacts.
#pragma once

#include <map>
#include <optional>
#include <string>
#include <variant>
#include <vector>

#include "openmtf/cmbis.hpp"
#include "openmtf/command_spec.hpp"
#include "openmtf/esp_fit.hpp"
#include "openmtf/fuzzy_bond.hpp"
#include "openmtf/matrix_analysis.hpp"
#include "openmtf/result.hpp"
#include "openmtf/wavefunction.hpp"

namespace openmtf {

// ---- charge
struct ChargeArgs {
  std::map<std::string, std::string> parameters;  ///< given and default values by Python name (envelope)
  int method = 0;
  int nthreads = 1;
  std::optional<Fragment> fragment1;
  std::vector<int> atoms;  ///< ESP fitting (12/13): atoms used to generate fitting points; empty = all
  std::string atmrad;
  std::optional<double> net_charge;
  int eem_set = 2, qeq_variant = 1;
  bool eqeq = false;
  int pbc_grid = 1;
  double pbc_spacing = 0.2;
  int esp_type = 1, fit_radii = 1;
  double mk_density = 0, chelpg_spacing = 0, chelpg_extension = 0;  ///< 0 = method default
  std::vector<double> mk_layers;
  bool resp_one_stage = false;
  int resp_grid = 1, resp_eqv = 2;
  std::string resp_eqv_file, resp_chgcons_file;
  int cmbis_grid = 0, cmbis_constraint = 0;
  bool cmbis_dblint = false;
  std::string cmbis_plot;  ///< fort.80-style plot input file
  bool cmbis_mpl = false;  ///< .mbis_mpl/.embis_mpl/... artifacts named after the input file
  std::string chg;         ///< artifact name of the .chg file; empty = none
};

struct ChargeCommandResult {
  int method = 0;
  std::variant<ChargeResult, EspFitResult, RespResult, CmbisResult> value;
};

ChargeArgs charge_args(const ArgValues& v);
Result<ChargeCommandResult> run_charge(const Wavefunction& w, const ChargeArgs& a);

// ---- orbcomp
struct OrbcompArgs {
  std::map<std::string, std::string> parameters;  ///< given and default values by Python name (envelope)
  int method = 0;
  int nthreads = 1;
  std::vector<int> orbitals;  ///< 1-based; empty = all
  double loba_threshold = 0;  ///< percent; 0 = LOBA default (50)
  bool mloba = false;
  std::optional<Fragment> fragment1, fragment2;
  std::string atmrad;
};

struct OrbcompCommandResult {
  int method = 0;
  std::variant<OrbCompResult, LobaResult> value;
};

OrbcompArgs orbcomp_args(const ArgValues& v);
Result<OrbcompCommandResult> run_orbcomp(const Wavefunction& w, const OrbcompArgs& a);

// ---- bondorder
struct BondorderArgs {
  std::map<std::string, std::string> parameters;  ///< given and default values by Python name (envelope)
  int method = 0;
  int nthreads = 1;
  std::vector<int> atoms;  ///< 1-based, order kept (multicenter bond orders depend on it)
  int orbital = 0;         ///< method 5: 1-based orbital; 0 = all occupied
  int bod_mode = 1;
  std::string bod_file;
  int bod_energy = 0;
  std::string bod_fock, bod_out;
  int ibsi_grid = 2, ibsi_igm = 0;
  int mcbo_type = 0;
  std::optional<Fragment> fragment1, fragment2;
  std::optional<double> pbc_spacing;
};

struct BondorderCommandResult {
  int method = 0;
  std::variant<BondOrderResult, McboResult, Av1245Result, std::vector<BondOrderOrbitalContribution>,
               OrbitalPerturbationResult, FuzzyBondResult, BodResult, IbsiResult>
      value;
};

BondorderArgs bondorder_args(const ArgValues& v);
Result<BondorderCommandResult> run_bondorder(const Wavefunction& w, const BondorderArgs& a);

// ---- chgint
struct ChgintArgs {
  std::map<std::string, std::string> parameters;  ///< given and default values by Python name (envelope)
  Fragment fragment1, fragment2;
};

ChgintArgs chgint_args(const ArgValues& v);
Result<ChargeInteraction> run_chgint(const std::string& chg_path, const ChgintArgs& a);

}  // namespace openmtf

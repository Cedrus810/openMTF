// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#pragma once
#include <array>
#include <optional>
#include <string>
#include <vector>

#include <Eigen/Dense>

namespace openmtf {

struct NaoInfo {
  int natoms = 0;
  int nnao = 0;
  int nmo = 0;
  bool open_shell = false;
  std::vector<int> center;       ///< 0-based atom for each NAO
  std::vector<std::string> symbol;
  std::vector<std::string> type;
  std::vector<std::string> set;  ///< Cor/Val/Ryd (holds the last NATURAL POPULATIONS section read, i.e. beta for open shell)
  std::vector<std::array<std::string, 3>> set_spin;  ///< NAOset(i, 0:2): total, alpha, beta (alpha/beta empty for closed shell)
  std::vector<std::string> shell;
  std::vector<std::array<double, 3>> occupancy;
  std::vector<std::array<double, 3>> energy;
  std::vector<int> atom_start, atom_end;  ///< 0-based NAO range, exclusive
  std::vector<int> shell_index;           ///< 0-based unique shell for each NAO
  std::vector<std::string> shell_name;
  std::vector<int> shell_center;
  Eigen::MatrixXd dmnao, dmnao_alpha, dmnao_beta;
  Eigen::MatrixXd naomo, naomo_beta;
  Eigen::MatrixXd aonao;
};

NaoInfo read_nbo_output(const std::string& path);

struct NaoOrbitalComposition {
  int orbital = 0;  ///< 0-based
  int spin = 0;     ///< 0 total/closed, 1 alpha, 2 beta
  Eigen::VectorXd nao_percent;
  Eigen::VectorXd atom_percent;
  Eigen::VectorXd shell_percent;
};

NaoOrbitalComposition nao_orbital_composition(const NaoInfo& info, int orbital, int spin = 0);

struct NaoMcboResult {
  double mixed = 0.0, alpha = 0.0, beta = 0.0, total = 0.0;
  double normalized_mixed = 0.0, normalized_total = 0.0;
};

NaoMcboResult nao_multicenter_bond_order(const NaoInfo& info, const std::vector<int>& atoms, int type = 0);

struct NaoWibergContribution {
  int nao1 = 0, nao2 = 0;  ///< 0-based
  int atom1 = 0, atom2 = 0;
  int shell1 = 0, shell2 = 0;
  double alpha = 0.0, beta = 0.0, total = 0.0;
};

struct NaoWibergDecomposition {
  std::vector<NaoWibergContribution> pairs;
  std::vector<NaoWibergContribution> shell_pairs;
  double alpha = 0.0, beta = 0.0, total = 0.0;
};

NaoWibergDecomposition decompose_wiberg_nao(const NaoInfo& info, int atom1, int atom2);

}  // namespace openmtf

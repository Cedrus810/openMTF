// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#pragma once

#include <string>
#include <vector>

#include <Eigen/Dense>

#include "openmtf/density.hpp"
#include "openmtf/intgrid.hpp"
#include "openmtf/result.hpp"
#include "openmtf/wavefunction.hpp"

namespace openmtf {

struct InfoAtom {
  int Z = 0;
  std::string symbol;
  double charge = 0.0;
  Vec3 xyz_bohr{};
};

struct InfoGtf {
  int center = 0;
  std::string type;
  double exponent = 0.0;
};

struct InfoOrbital {
  double energy = 0.0;
  double occupation = 0.0;
  int spin = 0;
};

struct InfoResult {
  std::string format;
  std::string title;
  int kind = 0;
  std::string kind_name;
  int natoms = 0;
  int nprims = 0;
  int nmo = 0;
  int nbasis = 0;
  double nelec = 0.0, nalpha = 0.0, nbeta = 0.0;
  double total_energy = 0.0, virial_ratio = 0.0;
  bool needs_edf = false;
  std::size_t edf_prims = 0;
  std::string edf_source;
  std::vector<InfoAtom> atoms;
  std::vector<InfoGtf> gtf;
  std::vector<InfoOrbital> orbitals;
  Eigen::MatrixXd gtf_coef;
  bool with_coef = false;
  std::vector<std::string> warnings;
};

struct OrthonormResult {
  int nbasis = 0;
  std::size_t n_present = 0, n_occupied = 0;
  double max_dev_present = 0.0, max_dev_occupied = 0.0;
  double max_ratio_present = 0.0, max_ratio_occupied = 0.0;
  int worst_a = 0, worst_b = 0;
  double dev_at_worst = 0.0, bound_at_worst = 0.0;
  double diagS_min = 0.0, diagS_max = 0.0;
  bool pass = false;
};

struct PointResult {
  std::vector<Vec3> points;
  DensityResult density;
  std::vector<int> orbitals;
  Eigen::MatrixXd values;
  Eigen::MatrixXd abs_scale;
  int deriv = 0;
};

struct FuncResult {
  int func = 0;
  Eigen::VectorXd values;
};

struct IntegrateCommandResult {
  int func = 0;
  int radpot = 0, sphpot = 0, iradcut = 0;
  std::size_t npoints = 0;
  IntegralResult integral;
};

/// Argument helpers shared by the CLI and openmtf.run() so both accept and reject the same input.
/// Reference point "x,y,z" (Bohr) or "x,y,z A" (Angstrom) of functions 17/19 (1000 -> 1), returned in Bohr.
Vec3 parse_reference_point(const std::string& text);
/// Sets par.orbital from the 1-based orbital for functions 4 and 44 (range-checked); other functions ignore it.
FuncParams checked_func_params(const Wavefunction& w, int func, int orbital1, FuncParams par);
/// 1-based orbital list of `point`, range-checked.
void check_orbital_list(const Wavefunction& w, const std::vector<int>& orbitals1);

Result<InfoResult> run_info(const Wavefunction& w, bool with_coef);
Result<OrthonormResult> run_orthonorm(const Wavefunction& w);
Result<PointResult> run_point(const Wavefunction& w, std::vector<Vec3> points, double unit, int deriv,
                              const std::vector<int>& orbitals, int nthreads);
Result<FuncResult> run_func(const Wavefunction& w, std::vector<Vec3> points, double unit, int func,
                            const FuncParams& par, int nthreads);
Result<IntegrateCommandResult> run_integrate(const Wavefunction& w, int func, const FuncParams& par, int radpot,
                                             int sphpot, double radcut, int nthreads);

}  // namespace openmtf

// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161,
// 082503 (2024).
//
// Main menu 24 (hyper_polar.f90): (hyper)polarizabilities. Parsing of Gaussian "polar" outputs, the sum-over-states
// (SOS) method, the unit-sphere and vector representations, and (hyper)polarizability densities by finite fields.
// Atomic polarizabilities (24 -> 4) are main menu 15 -> 13 (fuzzy.hpp).
#pragma once

#include <Eigen/Dense>
#include <array>
#include <optional>
#include <string>
#include <vector>

#include "openmtf/grids.hpp"
#include "openmtf/wavefunction.hpp"

namespace openmtf {

template <int Rank>
struct CartesianTensor {
  std::array<CartesianTensor<Rank - 1>, 3> c{};
  CartesianTensor<Rank - 1>& operator[](int i) {
    return c[static_cast<size_t>(i)];
  }
  const CartesianTensor<Rank - 1>& operator[](int i) const {
    return c[static_cast<size_t>(i)];
  }
};
template <>
struct CartesianTensor<1> {
  std::array<double, 3> c{};
  double& operator[](int i) {
    return c[static_cast<size_t>(i)];
  }
  double operator[](int i) const {
    return c[static_cast<size_t>(i)];
  }
};
using Tensor2 = CartesianTensor<2>;
using Tensor3 = CartesianTensor<3>;
using Tensor4 = CartesianTensor<4>;
using Tensor5 = CartesianTensor<5>;

// ---------------------------------------------------------------- 24 -> 1, Gaussian output
enum class PolarUnit { Au = 1, Si = 2, Esu = 3 };

struct PolarParseOptions {
  /// The original's options 1-7, i.e. the kind of the Gaussian task: 1 analytic 3rd derivatives (HF/DFT), 2 analytic
  /// 2nd derivatives (MP2, TDDFT), 3 polar=cubic, 4 analytic 1st derivatives (CCSD), 5 polar=doublenumer/enonly,
  /// 6 energies only (archive section), 7 polar=gamma.
  int task = 1;
  PolarUnit unit = PolarUnit::Au;
  int frequency = 0;  ///< 0 = static result; otherwise the 1-based frequency of a CPHF=RdFreq/DCSHG task (tasks 1, 7)
  bool shg = false;   ///< frequency-dependent: beta(-2w;w,w) or gamma(-2w;w,w,0) instead of the -w;w,0(,0) ones
  std::optional<double> hrs_start;  ///< beta(-2w;w,w): scattering intensity for 360 angles from this one (degree)
};

struct PolarParseResult {
  std::vector<double> frequencies;              ///< a.u., those of the file (only read when a frequency is asked for)
  std::optional<std::array<double, 3>> dipole;  ///< a.u.
  Tensor2 alpha;                                ///< a.u.
  std::optional<Tensor3> beta;                  ///< a.u., sign already corrected
  std::optional<Tensor4> gamma;                 ///< a.u.
  std::string text;                             ///< polar.txt of the original, in the chosen unit
  std::string hrs_text;                         ///< HRS_angle.txt
};
PolarParseResult parse_gaussian_polar(const std::string& path, const PolarParseOptions& opt = {});

/// alpha.txt / beta.txt / gamma.txt of the original: a.u., last index fastest.
std::string tensor_text(const Tensor2& t);
std::string tensor_text(const Tensor3& t);
std::string tensor_text(const Tensor4& t);

// ---------------------------------------------------------------- 24 -> 2, sum over states
struct SosData {
  bool only_alpha = false;                ///< no transition dipoles between excited states
  std::vector<double> energy;             ///< a.u., index 0 = ground state (0)
  std::array<Eigen::MatrixXd, 3> dipole;  ///< (n+1) x (n+1), symmetric, a.u.; diagonal = dipole moment of the state
  int nstates() const {
    return static_cast<int>(energy.size()) - 1;
  }
};
/// Gaussian output (excitation energies, ground-to-excited dipoles) or text file: number of states (negative: only
/// ground-to-excited dipoles follow), "index energy(eV)" lines, "i j x y z" lines for all pairs i <= j.
SosData read_sos(const std::string& path);

struct AlphaSummary {
  double isotropic = 0, anisotropy1 = 0, anisotropy2 = 0;
  std::array<double, 3> eigenvalues{};
};
struct BetaSummary {
  double x = 0, y = 0, z = 0, magnitude = 0, projection = 0, parallel = 0, parallel_z = 0, perpendicular_z = 0;
};
struct GammaSummary {
  double x = 0, y = 0, z = 0, magnitude = 0, average1 = 0, average2 = 0, perpendicular = 0;
};
AlphaSummary summarize(const Tensor2& alpha);
BetaSummary summarize(const Tensor3& beta, const std::array<double, 3>& dipole);
GammaSummary summarize(const Tensor4& gamma);

struct SosGamma {
  Tensor4 total, part1, part2;  ///< total = part1 + part2
};
// Frequencies in a.u.; the states 1..nstates are used.
Tensor2 sos_alpha(const SosData& d, double w, int nstates);
Tensor3 sos_beta(const SosData& d, double w1, double w2, int nstates);
SosGamma sos_gamma(const SosData& d, const std::array<double, 3>& w, int nstates);
Tensor5 sos_delta(const SosData& d, const std::array<double, 4>& w, int nstates);

std::string sos_state_list(const SosData& d);
std::string sos_frequency_text(const std::vector<double>& w);
std::string sos_alpha_report(const Tensor2& alpha);
std::string sos_beta_report(const Tensor3& beta, const std::array<double, 3>& dipole);
std::string sos_gamma_report(const Tensor4& gamma);
std::string sos_delta_report(const Tensor5& delta);

/// Scans over the number of states or over frequencies; `table` has the columns of alpha_n/alpha_w/beta_n/...txt.
struct SosScan {
  Eigen::MatrixXd table;
  std::string text;                      ///< alpha_n.txt, beta_w.txt, ...
  std::string components;                ///< beta_*_comp.txt, gamma_*_comp.txt
  std::string components1, components2;  ///< gamma_I_*_comp.txt, gamma_II_*_comp.txt
};
SosScan sos_scan_alpha_states(const SosData& d, double w);
SosScan sos_scan_alpha_frequency(const SosData& d, double from, double to, double step);
SosScan sos_scan_beta_states(const SosData& d, double w1, double w2);
SosScan sos_scan_beta_frequency(const SosData& d, const std::vector<std::vector<double>>& w);
SosScan sos_scan_gamma_states(const SosData& d, const std::array<double, 3>& w, int max_states, int step);
SosScan sos_scan_gamma_frequency(const SosData& d, const std::vector<std::vector<double>>& w, int nstates);

/// Option 20: two-level model of beta for one state or for each state of a range, three-level model for two states.
std::string sos_level_table(const SosData& d);
std::string sos_level_model(const SosData& d, const std::vector<int>& states, bool each);

// ---------------------------------------------------------------- 24 -> 5, unit sphere and vectors
struct PolarVectorOptions {
  double sphere_radius = 2.0;  ///< Angstrom; polar_sphere_radius() fits it to a structure
  int npoints = 600;
  double scale = 0.015, radius = 0.025;              ///< arrows on the sphere
  double vector_scale = 0.05, vector_radius = 0.15;  ///< arrow of the vector representation
  bool color = true;
  std::optional<double> longest;  ///< rescale the arrows so that the longest one has this length
};
struct PolarVectorResult {
  Eigen::MatrixXd points, vectors;  ///< n x 3, Angstrom; scaled vectors
  std::array<double, 3> representation{};
  std::string report, sphere_script, vector_script;  ///< NAME.tcl and NAME_vec.tcl (VMD)
};
/// 0.8 times the largest interatomic distance: the original's rule, which it only applies when another function has
/// already generated its distance matrix; otherwise it uses 2 Angstrom.
double polar_sphere_radius(const Wavefunction& structure);
/// order 1/2/3: alpha/beta/gamma, read from a file written by tensor_text().
PolarVectorResult polar_vectors(const std::string& tensor_file, int order, const PolarVectorOptions& opt = {});

// ---------------------------------------------------------------- 24 -> 3, densities by finite differences
/// Files needed for the order (1-3) and direction (0-2): X-1, X+1 / X-1, X_0, X+1 / X-2, X-1, X+1, X+2.
std::vector<std::string> polar_density_names(int order, int direction);
/// Gaussian inputs (.gjf) under the fields, in the order of polar_density_names().
std::vector<std::string> polar_density_inputs(const Wavefunction& w, int order, int direction, int charge,
                                              int multiplicity);
/// (Hyper)polarizability density on the grid from the .wfx files in `folder`; contribution: multiplied by minus the
/// coordinate (spatial contribution to the (hyper)polarizability).
Eigen::VectorXd polar_density(const std::string& folder, int order, int direction, bool contribution,
                              const GridSpec& grid, int nthreads = 1);

}  // namespace openmtf

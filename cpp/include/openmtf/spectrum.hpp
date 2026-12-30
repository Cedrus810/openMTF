// openMTF — independent C++20 implementation; Multiwfn is a compatibility reference.
#pragma once

#include <array>
#include <Eigen/Dense>
#include <string>
#include <vector>

namespace openmtf {

enum class SpectrumType { IR = 1, Raman = 2, UVVis = 3, ECD = 4, VCD = 5, ROA = 6, NMR = 7 };
enum class SpectrumProgram { PlainText, Gaussian, Orca, Bdf, Cp2k };
enum class BroadeningFunction { Lorentzian = 1, Gaussian = 2, PseudoVoigt = 3 };
enum class SpectrumUnit { Wavenumber = 0, Ev = 1, Nm = 2, ThousandWavenumber = 3, Ppm = 4 };

struct SpectralLine {
  int index = 0;
  double position = 0.0;
  double strength = 0.0;
  double fwhm = 0.0;
  std::string label;       ///< NMR element or user legend
  int atom_index = 0;      ///< 1-based atom index for NMR
  std::vector<int> atom_indices;  ///< all atoms merged into one NMR term
  std::array<double, 3> transition_dipole{};
  bool has_transition_dipole = false;
};

struct SpectrumData {
  SpectrumType type = SpectrumType::IR;
  SpectrumProgram program = SpectrumProgram::PlainText;
  std::string source_path;
  std::vector<SpectralLine> lines;
};

struct SpectrumOptions {
  BroadeningFunction broadening = BroadeningFunction::Lorentzian;
  double gaussian_weight = 0.5;
  double scale = 1.0;
  double shift = 0.0;
  int npoints = 3000;
  bool auto_range = true;
  double xlow = 0.0;
  double xhigh = 1000.0;
  SpectrumUnit unit = SpectrumUnit::Wavenumber;
  int uv_direction = 0;  ///< 0 total, 1 X, 2 Y, 3 Z, 4 XY, 5 XZ, 6 YZ, 7 arbitrary vector
  std::array<double, 3> uv_vector{1.0, 0.0, 0.0};
  bool individual_contributions = false;
  double contribution_threshold = 0.0;  ///< 0 = all transitions
  std::string nmr_element;  ///< empty = automatic (C, otherwise H, otherwise first element)
  int nmr_shift_mode = 0;   ///< 0 shielding, 1 reference shielding, 2 linear scaling
  double nmr_reference = 0.0;
  double nmr_slope = 1.0;
  double nmr_intercept = 0.0;
  double nmr_degeneracy = 0.05;
  bool normalize_mix_weights = true;
};

struct SpectrumResult {
  SpectrumData data;
  Eigen::VectorXd x, y;            // sampled curve in the selected output unit
  Eigen::VectorXd line_x, line_y;  // three points per transition in the selected output unit
  std::string report;
  std::string curve_text;
  std::string line_text;
  std::string transition_text;
  Eigen::MatrixXd contributions;  ///< curve points x transitions, filled on request
  std::vector<int> contribution_indices;  ///< 1-based transition indices for contribution columns
  std::string contribution_text;
};

struct MixedSpectrumResult {
  SpectrumResult total;
  std::vector<Eigen::VectorXd> curves;
  std::vector<std::string> legends;
  std::string curve_all_text;
};

SpectrumData read_spectrum(const std::string& path, SpectrumType type, int rotatory_form = 2, int roa_type = 2,
                           int incident_frequency = 1);
SpectrumType spectrum_type_from_string(const std::string& text);
BroadeningFunction broadening_function_from_string(const std::string& text);
SpectrumUnit spectrum_unit_from_string(const std::string& text);
SpectrumResult compute_spectrum(const SpectrumData& data, const SpectrumOptions& options);
MixedSpectrumResult compute_mixed_spectrum(const std::vector<SpectrumData>& systems,
                                           const std::vector<double>& weights,
                                           const SpectrumOptions& options);
SpectrumOptions default_spectrum_options(SpectrumType type);

}  // namespace openmtf

// openMTF — independent C++20 implementation; Multiwfn is a compatibility reference.
#include "openmtf/spectrum.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <stdexcept>

#include "fortran_fmt.hpp"

namespace openmtf {
namespace {

constexpr double kEv2InvCm = 8065.5447;
constexpr double kEv2Nm = 1239.842;

std::string trim(std::string s) {
  const auto a = s.find_first_not_of(" \t\r\n");
  if (a == std::string::npos)
    return {};
  const auto b = s.find_last_not_of(" \t\r\n");
  return s.substr(a, b - a + 1);
}

std::vector<double> numbers(const std::string& text) {
  std::vector<double> values;
  const char* begin = text.c_str();
  const char* end = begin + text.size();
  while (begin < end) {
    char* next = nullptr;
    const double value = std::strtod(begin, &next);
    if (next == begin) {
      ++begin;
      continue;
    }
    values.push_back(value);
    begin = next;
  }
  return values;
}

std::vector<double> after_marker(const std::string& line, const std::string& marker) {
  const auto pos = line.rfind(marker);
  if (pos == std::string::npos)
    return {};
  return numbers(line.substr(pos + marker.size()));
}

double default_fwhm(SpectrumType type) {
  switch (type) {
    case SpectrumType::IR:
    case SpectrumType::Raman:
    case SpectrumType::VCD:
    case SpectrumType::ROA:
      return 8.0;
    case SpectrumType::UVVis:
      return 2.0 / 3.0;
    case SpectrumType::ECD:
      return 0.2;
    case SpectrumType::NMR:
      break;
  }
  throw std::invalid_argument("NMR spectra use a separate reader");
}

void validate(SpectrumData& data) {
  if (data.lines.empty())
    throw std::runtime_error("no spectral lines found in input");
  for (std::size_t i = 0; i < data.lines.size(); ++i) {
    auto& line = data.lines[i];
    line.index = static_cast<int>(i) + 1;
    if (!std::isfinite(line.position) || !std::isfinite(line.strength) || !std::isfinite(line.fwhm))
      throw std::runtime_error("non-finite spectral line");
    if (line.fwhm <= 0.0)
      throw std::runtime_error("spectral FWHM must be positive");
  }
}

SpectrumData read_plain_text(const std::string& path, SpectrumType type, const std::vector<std::string>& lines) {
  SpectrumData data;
  data.type = type;
  data.program = SpectrumProgram::PlainText;
  data.source_path = path;
  std::size_t first = 0;
  while (first < lines.size() && lines[first].empty())
    ++first;
  if (first == lines.size())
    throw std::runtime_error("empty spectrum input");
  std::istringstream header(lines[first]);
  std::string count_text, type_text, extra;
  const bool has_header = static_cast<bool>(header >> count_text >> type_text) && !(header >> extra) &&
                          count_text.find_first_not_of("+-0123456789") == std::string::npos &&
                          type_text.find_first_not_of("+-0123456789") == std::string::npos;
  if (has_header) {
    const int count = std::stoi(count_text);
    const int input_type = std::stoi(type_text);
    if (count < 0 || (input_type != 1 && input_type != 2))
      throw std::runtime_error("invalid plain-text spectrum header");
    std::size_t row = first + 1;
    while (static_cast<int>(data.lines.size()) < count && row < lines.size()) {
      std::istringstream ss(lines[row++]);
      SpectralLine line;
      if (!(ss >> line.position >> line.strength))
        continue;
      line.fwhm = default_fwhm(type);
      if (input_type == 2)
        ss >> line.fwhm;
      data.lines.push_back(line);
    }
  } else {
    for (std::size_t row = first; row < lines.size(); ++row) {
      if (lines[row].empty() || lines[row][0] == '#')
        continue;
      const auto values = numbers(lines[row]);
      if (values.size() < 2)
        continue;
      SpectralLine line;
      line.position = values[0];
      line.strength = values[1];
      line.fwhm = values.size() >= 3 ? values[2] : default_fwhm(type);
      data.lines.push_back(line);
    }
  }
  validate(data);
  return data;
}

std::string vibrational_label(SpectrumType type, int roa_type) {
  switch (type) {
    case SpectrumType::IR:
      return "IR Inten";
    case SpectrumType::Raman:
      return "Raman Activ";
    case SpectrumType::VCD:
      return "Rot. str.";
    case SpectrumType::ROA: {
      const char* names[] = {"Raman1", "ROA1", "Raman2", "ROA2", "Raman3", "ROA3"};
      if (roa_type < 1 || roa_type > 6)
        throw std::invalid_argument("ROA type must be 1..6");
      return names[roa_type - 1];
    }
    default:
      break;
  }
  return {};
}

SpectrumData read_gaussian_vibrational(const std::string& path, SpectrumType type,
                                       const std::vector<std::string>& lines, int roa_type, int incident_frequency) {
  SpectrumData data;
  data.type = type;
  data.program = SpectrumProgram::Gaussian;
  data.source_path = path;
  const std::string label = vibrational_label(type, roa_type);
  for (std::size_t i = 0; i < lines.size(); ++i) {
    if (lines[i].find("Frequencies --") == std::string::npos)
      continue;
    const auto positions = after_marker(lines[i], "--");
    if (positions.empty())
      continue;
    std::vector<double> strengths;
    for (std::size_t j = i + 1; j < lines.size(); ++j) {
      if (lines[j].find("Frequencies --") != std::string::npos)
        break;
      if (lines[j].find(label) != std::string::npos &&
          (type != SpectrumType::ROA || lines[j].find("Fr=") != std::string::npos)) {
        if (type == SpectrumType::ROA) {
          const auto freq = numbers(lines[j].substr(lines[j].find("Fr=") + 3));
          if (!freq.empty() && static_cast<int>(freq[0]) != incident_frequency)
            continue;
        }
        strengths = after_marker(lines[j], "--");
        break;
      }
    }
    if (strengths.empty() && type == SpectrumType::Raman) {
      for (std::size_t j = i + 1; j < lines.size(); ++j) {
        if (lines[j].find("Frequencies --") != std::string::npos)
          break;
        if (lines[j].find("RamAct Fr=") == std::string::npos)
          continue;
        const auto freq = numbers(lines[j].substr(lines[j].find("Fr=") + 3));
        if (!freq.empty() && static_cast<int>(freq[0]) != incident_frequency)
          continue;
        strengths = after_marker(lines[j], "--");
        break;
      }
    }
    if (strengths.size() != positions.size())
      throw std::runtime_error("Gaussian frequency/intensity block has inconsistent length");
    for (std::size_t k = 0; k < positions.size(); ++k)
      data.lines.push_back({0, positions[k], strengths[k], default_fwhm(type)});
  }
  validate(data);
  return data;
}
}  // namespace

SpectrumData read_gaussian_electronic(const std::string& path, SpectrumType type, const std::vector<std::string>& lines,
                                      int rotatory_form) {
  SpectrumData data;
  data.type = type;
  data.program = SpectrumProgram::Gaussian;
  data.source_path = path;
  std::size_t section = std::string::npos;
  for (std::size_t i = 0; i < lines.size(); ++i)
    if (lines[i].find("Excitation energies and oscillator strengths:") != std::string::npos)
      section = i;
  if (section == std::string::npos)
    throw std::runtime_error("Gaussian excitation section not found");
  for (std::size_t i = section + 1; i < lines.size(); ++i) {
    if (lines[i].find("Excited State") == std::string::npos)
      continue;
    const auto ev_pos = lines[i].find(" eV");
    const auto f_pos = lines[i].find("f=", ev_pos == std::string::npos ? 0 : ev_pos);
    if (ev_pos == std::string::npos || f_pos == std::string::npos)
      continue;
    const auto energy_start = lines[i].rfind(' ', ev_pos - 1);
    if (energy_start == std::string::npos)
      continue;
    const std::string energy_text = lines[i].substr(energy_start + 1, ev_pos - energy_start - 1);
    char* energy_end = nullptr;
    const double energy = std::strtod(energy_text.c_str(), &energy_end);
    if (energy_end == energy_text.c_str() || *energy_end != '\0')
      continue;
    SpectralLine line;
    line.position = energy;
    const std::string strength_text = lines[i].substr(f_pos + 2);
    char* strength_end = nullptr;
    line.strength = std::strtod(strength_text.c_str(), &strength_end);
    if (strength_end == strength_text.c_str())
      continue;
    line.fwhm = default_fwhm(type);
    data.lines.push_back(line);
  }
  if (type == SpectrumType::ECD) {
    const std::string marker = rotatory_form == 1 ? "R(length)" : "R(velocity)";
    std::size_t table = std::string::npos;
    for (std::size_t i = 0; i < lines.size(); ++i)
      if (lines[i].find(marker) != std::string::npos)
        table = i;
    if (table == std::string::npos)
      throw std::runtime_error("Gaussian rotatory-strength table not found");
    std::vector<double> strengths;
    for (std::size_t i = table + 1; i < lines.size(); ++i) {
      std::istringstream ss(lines[i]);
      int state_index = 0;
      double a = 0.0, b = 0.0, c = 0.0, strength = 0.0;
      if (!(ss >> state_index >> a >> b >> c >> strength)) {
        if (!strengths.empty())
          break;
        continue;
      }
      strengths.push_back(strength);
    }
    if (strengths.size() < data.lines.size())
      throw std::runtime_error("Gaussian rotatory-strength table is incomplete");
    for (std::size_t i = 0; i < data.lines.size(); ++i)
      data.lines[i].strength = strengths[i];
  }
  validate(data);
  return data;
}

SpectrumData read_orca(const std::string& path, SpectrumType type, const std::vector<std::string>& lines) {
  SpectrumData data;
  data.type = type;
  data.program = SpectrumProgram::Orca;
  data.source_path = path;
  if (type == SpectrumType::UVVis || type == SpectrumType::ECD) {
    const std::string marker =
        type == SpectrumType::UVVis ? "ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS" : "CD SPECTRUM";
    std::size_t section = std::string::npos;
    for (std::size_t i = 0; i < lines.size(); ++i)
      if (lines[i].find(marker) != std::string::npos)
        section = i;
    if (section == std::string::npos)
      throw std::runtime_error("ORCA electronic spectrum section not found");
    for (std::size_t i = section + 1; i < lines.size(); ++i) {
      if (lines[i].find("->") == std::string::npos) {
        if (!data.lines.empty() && trim(lines[i]).empty())
          break;
        continue;
      }
      std::istringstream row(lines[i].substr(lines[i].find("->") + 2));
      std::string right_state;
      row >> right_state;
      std::vector<double> values;
      for (double value; row >> value;)
        values.push_back(value);
      if (values.size() < 4)
        continue;
      SpectralLine line;
      line.position = values.size() >= 2 && values[1] > 100.0 ? values[1] / kEv2InvCm : values[0];
      line.strength = values[3];
      line.fwhm = default_fwhm(type);
      data.lines.push_back(line);
    }
  } else {
    const std::string marker = type == SpectrumType::IR      ? "IR SPECTRUM"
                               : type == SpectrumType::Raman ? "RAMAN SPECTRUM"
                               : type == SpectrumType::VCD   ? "VCD-Intensity"
                                                             : "ROA";
    std::size_t section = std::string::npos;
    for (std::size_t i = 0; i < lines.size(); ++i)
      if (lines[i].find(marker) != std::string::npos)
        section = i;
    if (section == std::string::npos)
      throw std::runtime_error("ORCA vibrational spectrum section not found");
    for (std::size_t i = section + 1; i < lines.size(); ++i) {
      if (trim(lines[i]).empty()) {
        if (!data.lines.empty())
          break;
        continue;
      }
      std::istringstream ss(lines[i]);
      std::string mode;
      if (!(ss >> mode))
        continue;
      const auto values = numbers(lines[i].substr(lines[i].find(mode) + mode.size()));
      if (values.size() < 2)
        continue;
      SpectralLine line;
      line.position = values[0];
      line.strength = values.back();
      line.fwhm = default_fwhm(type);
      data.lines.push_back(line);
    }
  }
  validate(data);
  return data;
}

SpectrumData read_spectrum(const std::string& path, SpectrumType type, int rotatory_form, int roa_type,
                           int incident_frequency) {
  if (type == SpectrumType::NMR)
    throw std::invalid_argument("NMR spectra are not implemented yet");
  std::ifstream in(path);
  if (!in)
    throw std::runtime_error("cannot open spectrum input: " + path);
  std::vector<std::string> lines;
  for (std::string line; std::getline(in, line);)
    lines.push_back(trim(line));
  bool gaussian = false, orca = false;
  for (const auto& line : lines) {
    if (line.find("Gaussian, Inc") != std::string::npos || line.find("Entering Gaussian System") != std::string::npos)
      gaussian = true;
    if (line.find("O   R   C   A") != std::string::npos)
      orca = true;
  }
  if (gaussian) {
    if (type == SpectrumType::UVVis || type == SpectrumType::ECD)
      return read_gaussian_electronic(path, type, lines, rotatory_form);
    return read_gaussian_vibrational(path, type, lines, roa_type, incident_frequency);
  }
  if (orca)
    return read_orca(path, type, lines);
  return read_plain_text(path, type, lines);
}

SpectrumType spectrum_type_from_string(const std::string& text) {
  if (text == "ir")
    return SpectrumType::IR;
  if (text == "raman")
    return SpectrumType::Raman;
  if (text == "uv-vis")
    return SpectrumType::UVVis;
  if (text == "ecd")
    return SpectrumType::ECD;
  if (text == "vcd")
    return SpectrumType::VCD;
  if (text == "roa")
    return SpectrumType::ROA;
  throw std::invalid_argument("unknown spectrum type '" + text + "'");
}

BroadeningFunction broadening_function_from_string(const std::string& text) {
  if (text == "lorentzian")
    return BroadeningFunction::Lorentzian;
  if (text == "gaussian")
    return BroadeningFunction::Gaussian;
  if (text == "pseudo-voigt")
    return BroadeningFunction::PseudoVoigt;
  throw std::invalid_argument("unknown broadening function '" + text + "'");
}

SpectrumUnit spectrum_unit_from_string(const std::string& text) {
  if (text == "cm-1")
    return SpectrumUnit::Wavenumber;
  if (text == "ev")
    return SpectrumUnit::Ev;
  if (text == "nm")
    return SpectrumUnit::Nm;
  if (text == "1000cm-1")
    return SpectrumUnit::ThousandWavenumber;
  throw std::invalid_argument("unknown spectrum unit '" + text + "'");
}

SpectrumOptions default_spectrum_options(SpectrumType type) {
  SpectrumOptions options;
  options.broadening = (type == SpectrumType::UVVis || type == SpectrumType::ECD) ? BroadeningFunction::Gaussian
                                                                                  : BroadeningFunction::Lorentzian;
  options.unit =
      (type == SpectrumType::UVVis || type == SpectrumType::ECD) ? SpectrumUnit::Nm : SpectrumUnit::Wavenumber;
  options.scale = type == SpectrumType::IR ? 100.0 : type == SpectrumType::UVVis ? 28700.0 : 1.0;
  return options;
}

namespace {

bool vibrational(SpectrumType type) {
  return type == SpectrumType::IR || type == SpectrumType::Raman || type == SpectrumType::VCD ||
         type == SpectrumType::ROA;
}

double output_position(double internal_position, SpectrumType type, SpectrumUnit unit) {
  if (vibrational(type))
    return internal_position;
  if (unit == SpectrumUnit::Nm)
    return kEv2Nm / internal_position;
  if (unit == SpectrumUnit::ThousandWavenumber)
    return internal_position * kEv2InvCm / 1000.0;
  return internal_position;
}

double internal_position(double output, SpectrumType type, SpectrumUnit unit) {
  if (vibrational(type))
    return output;
  if (unit == SpectrumUnit::Nm)
    return kEv2Nm / output;
  if (unit == SpectrumUnit::ThousandWavenumber)
    return output * 1000.0 / kEv2InvCm;
  return output;
}

double unit_factor(SpectrumType type, SpectrumUnit unit) {
  if (vibrational(type))
    return 1.0;
  return unit == SpectrumUnit::ThousandWavenumber ? kEv2InvCm / 1000.0 : 1.0;
}

std::string fixed(double value, int width, int decimals) {
  return detail::fmt_F(value, width, decimals);
}

std::string scientific(double value) {
  return detail::fmt_1PE(value, 18, 8, 3);
}

}  // namespace

SpectrumResult compute_spectrum(const SpectrumData& data, const SpectrumOptions& options) {
  if (data.lines.empty())
    throw std::invalid_argument("spectrum has no lines");
  if (options.npoints < 2)
    throw std::invalid_argument("spectrum point count must be at least 2");
  if (!std::isfinite(options.scale) || !std::isfinite(options.shift) || !std::isfinite(options.gaussian_weight) ||
      options.gaussian_weight < 0.0 || options.gaussian_weight > 1.0)
    throw std::invalid_argument("invalid spectrum options");
  if (vibrational(data.type) && options.unit != SpectrumUnit::Wavenumber)
    throw std::invalid_argument("vibrational spectra use cm^-1");
  if (!vibrational(data.type) && options.unit == SpectrumUnit::Wavenumber)
    throw std::invalid_argument("electronic spectra cannot use cm^-1; use eV, nm or 1000 cm^-1");

  SpectrumResult result;
  result.data = data;
  double min_position = data.lines.front().position;
  double max_position = data.lines.front().position;
  for (const auto& line : data.lines) {
    min_position = std::min(min_position, line.position);
    max_position = std::max(max_position, line.position);
  }

  double xlow = options.xlow;
  double xhigh = options.xhigh;
  if (options.auto_range) {
    if (vibrational(data.type)) {
      xlow = 4000.0;
      xhigh = 0.0;
    } else if (options.unit == SpectrumUnit::Nm) {
      const double lambda_min = kEv2Nm / max_position;
      const double lambda_max = kEv2Nm / min_position;
      xlow = std::max(1.0e-6, lambda_min - 40.0);
      xhigh = lambda_max + 40.0;
    } else {
      double span = max_position - min_position;
      if (span == 0.0)
        span = std::abs(data.lines.front().position);
      if (span == 0.0)
        span = 1.0;
      xlow = output_position(min_position - 0.3 * span, data.type, options.unit);
      xhigh = output_position(max_position + 0.3 * span, data.type, options.unit);
    }
  }
  if (!std::isfinite(xlow) || !std::isfinite(xhigh) || xlow == xhigh)
    throw std::invalid_argument("invalid spectrum X range");
  if (options.unit == SpectrumUnit::Nm && (xlow <= 0.0 || xhigh <= 0.0))
    throw std::invalid_argument("wavelength range must be positive");

  result.x.resize(options.npoints);
  result.y = Eigen::VectorXd::Zero(options.npoints);
  result.line_x.resize(3 * data.lines.size());
  result.line_y = Eigen::VectorXd::Zero(3 * data.lines.size());
  const double factor = unit_factor(data.type, options.unit);
  const double effective_scale = options.scale / factor;
  for (int i = 0; i < options.npoints; ++i) {
    const double output = xlow + (xhigh - xlow) * static_cast<double>(i) / (options.npoints - 1);
    const double energy = internal_position(output, data.type, options.unit);
    result.x[i] = output + options.shift;
    double value = 0.0;
    for (const auto& line : data.lines) {
      const double delta = energy - line.position;
      double contribution = 0.0;
      if (options.broadening == BroadeningFunction::Lorentzian ||
          options.broadening == BroadeningFunction::PseudoVoigt) {
        const double preterm = line.strength * 0.5 / std::acos(-1.0) * line.fwhm;
        contribution += (options.broadening == BroadeningFunction::PseudoVoigt ? 1.0 - options.gaussian_weight : 1.0) *
                        preterm / (delta * delta + 0.25 * line.fwhm * line.fwhm);
      }
      if (options.broadening == BroadeningFunction::Gaussian || options.broadening == BroadeningFunction::PseudoVoigt) {
        const double sigma = line.fwhm / 2.0 / std::sqrt(2.0 * std::log(2.0));
        const double amplitude = line.strength / (sigma * std::sqrt(2.0 * std::acos(-1.0)));
        contribution += (options.broadening == BroadeningFunction::PseudoVoigt ? options.gaussian_weight : 1.0) *
                        amplitude * std::exp(-delta * delta / (2.0 * sigma * sigma));
      }
      value += contribution;
    }
    result.y[i] = effective_scale * value;
  }
  for (std::size_t i = 0; i < data.lines.size(); ++i) {
    const double x = output_position(data.lines[i].position, data.type, options.unit) + options.shift;
    result.line_x[3 * i] = x;
    result.line_x[3 * i + 1] = x;
    result.line_x[3 * i + 2] = x;
    result.line_y[3 * i + 1] = data.lines[i].strength;
  }

  std::ostringstream curve;
  for (int i = 0; i < options.npoints; ++i)
    curve << fixed(result.x[i], 13, 5) << scientific(result.y[i]) << "\n";
  result.curve_text = curve.str();
  std::ostringstream line;
  for (Eigen::Index i = 0; i < result.line_x.size(); ++i)
    line << fixed(result.line_x[i], 16, 5) << scientific(result.line_y[i]) << "\n";
  line << " \n";
  result.line_text = line.str();
  std::ostringstream transition;
  transition << detail::fmt_I(data.lines.size(), 6) << detail::fmt_I(2, 6) << "\n";
  for (const auto& entry : data.lines) {
    const double position =
        options.unit == SpectrumUnit::ThousandWavenumber ? entry.position * kEv2InvCm / 1000.0 : entry.position;
    const double fwhm = options.unit == SpectrumUnit::ThousandWavenumber ? entry.fwhm * kEv2InvCm / 1000.0 : entry.fwhm;
    transition << fixed(position, 15, 6) << fixed(entry.strength, 15, 6) << fixed(fwhm, 15, 6) << "\n";
  }
  result.transition_text = transition.str();

  const char* type_name = data.type == SpectrumType::IR      ? "IR"
                          : data.type == SpectrumType::Raman ? "Raman"
                          : data.type == SpectrumType::UVVis ? "UV-Vis"
                          : data.type == SpectrumType::ECD   ? "ECD"
                          : data.type == SpectrumType::VCD   ? "VCD"
                                                             : "ROA";
  const char* program = data.program == SpectrumProgram::Gaussian ? "Gaussian"
                        : data.program == SpectrumProgram::Orca   ? "ORCA"
                                                                  : "plain text";
  const char* broadening = options.broadening == BroadeningFunction::Lorentzian ? "Lorentzian"
                           : options.broadening == BroadeningFunction::Gaussian ? "Gaussian"
                                                                                : "Pseudo-Voigt";
  const char* unit = options.unit == SpectrumUnit::Wavenumber ? "cm^-1"
                     : options.unit == SpectrumUnit::Ev       ? "eV"
                     : options.unit == SpectrumUnit::Nm       ? "nm"
                                                              : "1000 cm^-1";
  std::ostringstream report;
  report << "Spectrum type: " << type_name << "\n"
         << "Input program: " << program << "\n"
         << "Number of transitions: " << data.lines.size() << "\n"
         << "Broadening function: " << broadening << "\n"
         << "X unit: " << unit << "\n"
         << "X range: " << fixed(xlow, 12, 5) << " to " << fixed(xhigh, 12, 5) << "\n"
         << "Number of curve points: " << options.npoints << "\n"
         << "Scale ratio: " << fixed(options.scale, 12, 6) << "\n"
         << "Curve data: spectrum_curve.txt\n"
         << "Discrete line data: spectrum_line.txt\n"
         << "Transition data: transinfo.txt\n";
  result.report = report.str();
  return result;
}

}  // namespace openmtf

// openMTF — independent C++20 implementation; Multiwfn is a compatibility reference.
#include "openmtf/spectrum.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>

#include "fortran_fmt.hpp"

namespace openmtf {
namespace {

constexpr double kEv2InvCm = 8065.5447;
constexpr double kEv2Nm = 1239.842;
constexpr double kAu2Ev = 27.2113838;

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
      return 0.2;
  }
  throw std::invalid_argument("unknown spectrum type");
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

std::string element_symbol(std::string text) {
  text = trim(text);
  if (text.empty()) return {};
  text[0] = static_cast<char>(std::toupper(static_cast<unsigned char>(text[0])));
  if (text.size() > 1) text[1] = static_cast<char>(std::tolower(static_cast<unsigned char>(text[1])));
  if (text.size() > 2) text.resize(2);
  return text;
}

SpectralLine nmr_line(int atom, const std::string& element, double shielding) {
  SpectralLine line;
  line.atom_index = atom;
  line.label = element_symbol(element);
  line.position = shielding;
  line.strength = 1.0;
  line.fwhm = line.label == "H" ? 0.02 : 0.2;
  return line;
}

SpectrumData read_nmr_plain_text(const std::string& path, const std::vector<std::string>& lines) {
  SpectrumData data;
  data.type = SpectrumType::NMR;
  data.program = SpectrumProgram::PlainText;
  data.source_path = path;
  for (const auto& row : lines) {
    if (row.empty() || row[0] == '#') continue;
    std::istringstream ss(row);
    std::string first, second;
    if (!(ss >> first >> second)) continue;
    const bool indexed = first.find_first_not_of("+-0123456789") == std::string::npos;
    if (indexed) {
      double shielding = 0.0;
      if (!(ss >> shielding)) continue;
      data.lines.push_back(nmr_line(std::stoi(first), second, shielding));
      continue;
    }
    char* end = nullptr;
    const double value = std::strtod(second.c_str(), &end);
    if (end == second.c_str() || *end != '\0') continue;
    data.lines.push_back(nmr_line(static_cast<int>(data.lines.size()) + 1, first, value));
  }
  validate(data);
  return data;
}

SpectrumData read_nmr_gaussian(const std::string& path, const std::vector<std::string>& lines) {
  SpectrumData data;
  data.type = SpectrumType::NMR;
  data.program = SpectrumProgram::Gaussian;
  data.source_path = path;
  std::size_t section = std::string::npos;
  for (std::size_t i = 0; i < lines.size(); ++i)
    if (lines[i].find("Magnetic shielding tensor (ppm)") != std::string::npos) section = i;
  if (section == std::string::npos) throw std::runtime_error("Gaussian magnetic shielding tensor not found");
  for (std::size_t i = section + 1; i < lines.size(); ++i) {
    const auto iso = lines[i].find("Isotropic");
    if (iso == std::string::npos) {
      if (!data.lines.empty() && lines[i].find("End of") != std::string::npos) break;
      continue;
    }
    std::istringstream head(lines[i].substr(0, iso));
    int atom = 0;
    std::string element;
    if (!(head >> atom >> element)) continue;
    const auto eq = lines[i].find('=', iso);
    if (eq == std::string::npos) continue;
    char* end = nullptr;
    const double shielding = std::strtod(lines[i].c_str() + eq + 1, &end);
    if (end == lines[i].c_str() + eq + 1) continue;
    data.lines.push_back(nmr_line(atom, element, shielding));
  }
  validate(data);
  return data;
}

SpectrumData read_nmr_orca(const std::string& path, const std::vector<std::string>& lines) {
  SpectrumData data;
  data.type = SpectrumType::NMR;
  data.program = SpectrumProgram::Orca;
  data.source_path = path;
  std::size_t section = std::string::npos;
  for (std::size_t i = 0; i < lines.size(); ++i)
    if (lines[i].find("Nucleus  Element") != std::string::npos) section = i;
  if (section == std::string::npos) throw std::runtime_error("ORCA NMR shielding table not found");
  for (std::size_t i = section + 3; i < lines.size(); ++i) {
    if (trim(lines[i]).empty()) {
      if (!data.lines.empty()) break;
      continue;
    }
    std::istringstream ss(lines[i]);
    int atom = 0;
    std::string element;
    double shielding = 0.0;
    if (!(ss >> atom >> element >> shielding)) break;
    data.lines.push_back(nmr_line(atom + 1, element, shielding));
  }
  validate(data);
  return data;
}

SpectrumData read_nmr_bdf(const std::string& path, const std::vector<std::string>& lines) {
  SpectrumData data;
  data.type = SpectrumType::NMR;
  data.program = SpectrumProgram::Bdf;
  data.source_path = path;
  std::size_t count = std::string::npos;
  for (std::size_t i = 0; i < lines.size(); ++i)
    if (lines[i].find("Number of atoms") != std::string::npos) count = i;
  if (count == std::string::npos || count + 1 >= lines.size())
    throw std::runtime_error("BDF atom count not found");
  const auto colon = lines[count].find(':');
  const std::size_t value_line = colon == std::string::npos ? count + 1 : count;
  const auto value_colon = lines[value_line].find(':');
  if (value_colon == std::string::npos) throw std::runtime_error("invalid BDF atom count line");
  const int natoms = std::stoi(lines[value_line].substr(value_colon + 1));
  if (natoms < 1) throw std::runtime_error("invalid BDF atom count");

  std::vector<std::string> elements;
  for (std::size_t i = 0; i < lines.size(); ++i) {
    if (lines[i].find("NMR shielding tensor and constant of nucleus") == std::string::npos) continue;
    for (std::size_t j = i + 1; j < lines.size() && j <= i + 3; ++j) {
      const auto atom = lines[j].find("atom");
      if (atom == std::string::npos) continue;
      std::istringstream ss(lines[j].substr(atom + 4));
      std::string element;
      if (ss >> element) elements.push_back(element_symbol(element));
      break;
    }
  }
  std::size_t iso = std::string::npos;
  for (std::size_t i = 0; i < lines.size(); ++i)
    if (lines[i].find("Isotropic/anisotropic constant by atom order") != std::string::npos) iso = i;
  if (iso == std::string::npos) throw std::runtime_error("BDF isotropic shielding table not found");
  std::vector<double> values;
  for (std::size_t i = iso + 2; i < lines.size() && static_cast<int>(values.size()) < natoms; ++i) {
    std::istringstream ss(lines[i]);
    double shielding = 0.0, anisotropy = 0.0;
    if (ss >> shielding >> anisotropy) values.push_back(shielding);
  }
  if (static_cast<int>(values.size()) != natoms) throw std::runtime_error("incomplete BDF isotropic shielding table");
  for (int i = 0; i < natoms; ++i)
    data.lines.push_back(nmr_line(i + 1, i < static_cast<int>(elements.size()) ? elements[i] : "X", values[i]));
  validate(data);
  return data;
}

SpectrumData read_nmr_cp2k(const std::string& path, const std::vector<std::string>& lines) {
  SpectrumData data;
  data.type = SpectrumType::NMR;
  data.program = SpectrumProgram::Cp2k;
  data.source_path = path;
  std::size_t section = std::string::npos;
  for (std::size_t i = 0; i < lines.size(); ++i)
    if (lines[i].find("Shielding atom at atomic positions") != std::string::npos) section = i;
  if (section == std::string::npos) throw std::runtime_error("CP2K NMR shielding section not found");
  int atom = 0;
  for (std::size_t i = section + 1; i < lines.size(); ++i) {
    const auto iso = lines[i].find("ISOTROPY =");
    if (iso == std::string::npos) continue;
    char* end = nullptr;
    const double shielding = std::strtod(lines[i].c_str() + iso + 10, &end);
    if (end == lines[i].c_str() + iso + 10) continue;
    std::string element = "X";
    for (std::size_t j = i; j-- > section + 1;) {
      std::istringstream ss(lines[j]);
      std::string token;
      while (ss >> token) {
        if (token.size() <= 2 && token.find_first_of("0123456789") == std::string::npos) {
          element = token;
          break;
        }
      }
      if (element != "X") break;
    }
    data.lines.push_back(nmr_line(++atom, element, shielding));
  }
  validate(data);
  return data;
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
  if (type == SpectrumType::UVVis) {
    std::size_t table = std::string::npos;
    for (std::size_t i = 0; i < lines.size(); ++i)
      if (lines[i].find("Ground to excited state transition electric dipole moments") != std::string::npos)
        table = i;
    if (table != std::string::npos) {
      std::map<int, std::array<double, 3>> dipoles;
      for (std::size_t i = table + 1; i < lines.size(); ++i) {
        std::istringstream ss(lines[i]);
        int state = 0;
        double x = 0.0, y = 0.0, z = 0.0;
        if (!(ss >> state >> x >> y >> z)) {
          if (!dipoles.empty()) break;
          continue;
        }
        dipoles[state] = {x, y, z};
      }
      for (std::size_t i = 0; i < data.lines.size(); ++i) {
        const auto it = dipoles.find(static_cast<int>(i) + 1);
        if (it != dipoles.end()) {
          data.lines[i].transition_dipole = it->second;
          data.lines[i].has_transition_dipole = true;
        }
      }
    }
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
      if (type == SpectrumType::UVVis && values.size() >= 8) {
        line.transition_dipole = {values[5], values[6], values[7]};
        line.has_transition_dipole = true;
      }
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
  std::ifstream in(path);
  if (!in)
    throw std::runtime_error("cannot open spectrum input: " + path);
  std::vector<std::string> lines;
  for (std::string line; std::getline(in, line);)
    lines.push_back(trim(line));
  bool gaussian = false, orca = false, bdf = false, cp2k = false;
  for (const auto& line : lines) {
    if (line.find("Gaussian, Inc") != std::string::npos || line.find("Entering Gaussian System") != std::string::npos)
      gaussian = true;
    if (line.find("O   R   C   A") != std::string::npos)
      orca = true;
    if (line == "BDF" || line.find(" BDF ") != std::string::npos)
      bdf = true;
    if (line.find("CP2K|") != std::string::npos || line.find("Shielding atom at atomic positions") != std::string::npos)
      cp2k = true;
  }
  if (gaussian) {
    if (type == SpectrumType::NMR) return read_nmr_gaussian(path, lines);
    if (type == SpectrumType::UVVis || type == SpectrumType::ECD)
      return read_gaussian_electronic(path, type, lines, rotatory_form);
    return read_gaussian_vibrational(path, type, lines, roa_type, incident_frequency);
  }
  if (orca)
    return type == SpectrumType::NMR ? read_nmr_orca(path, lines) : read_orca(path, type, lines);
  if (type == SpectrumType::NMR && bdf) return read_nmr_bdf(path, lines);
  if (type == SpectrumType::NMR && cp2k) return read_nmr_cp2k(path, lines);
  if (type == SpectrumType::NMR) return read_nmr_plain_text(path, lines);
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
  if (text == "nmr")
    return SpectrumType::NMR;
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
  if (text == "ppm")
    return SpectrumUnit::Ppm;
  throw std::invalid_argument("unknown spectrum unit '" + text + "'");
}

SpectrumOptions default_spectrum_options(SpectrumType type) {
  SpectrumOptions options;
  options.broadening = (type == SpectrumType::UVVis || type == SpectrumType::ECD) ? BroadeningFunction::Gaussian
                                                                                  : BroadeningFunction::Lorentzian;
  options.unit = type == SpectrumType::NMR       ? SpectrumUnit::Ppm
                 : type == SpectrumType::UVVis || type == SpectrumType::ECD ? SpectrumUnit::Nm
                                                                              : SpectrumUnit::Wavenumber;
  options.scale = type == SpectrumType::IR ? 100.0 : type == SpectrumType::UVVis ? 28700.0 : 1.0;
  return options;
}

namespace {

bool vibrational(SpectrumType type) {
  return type == SpectrumType::IR || type == SpectrumType::Raman || type == SpectrumType::VCD ||
         type == SpectrumType::ROA;
}

bool electronic(SpectrumType type) { return type == SpectrumType::UVVis || type == SpectrumType::ECD; }

double output_position(double internal_position, SpectrumType type, SpectrumUnit unit) {
  if (vibrational(type) || type == SpectrumType::NMR)
    return internal_position;
  if (unit == SpectrumUnit::Nm)
    return kEv2Nm / internal_position;
  if (unit == SpectrumUnit::ThousandWavenumber)
    return internal_position * kEv2InvCm / 1000.0;
  return internal_position;
}

double internal_position(double output, SpectrumType type, SpectrumUnit unit) {
  if (vibrational(type) || type == SpectrumType::NMR)
    return output;
  if (unit == SpectrumUnit::Nm)
    return kEv2Nm / output;
  if (unit == SpectrumUnit::ThousandWavenumber)
    return output * 1000.0 / kEv2InvCm;
  return output;
}

double unit_factor(SpectrumType type, SpectrumUnit unit) {
  if (vibrational(type) || type == SpectrumType::NMR)
    return 1.0;
  return unit == SpectrumUnit::ThousandWavenumber ? kEv2InvCm / 1000.0 : 1.0;
}

std::string fixed(double value, int width, int decimals) {
  return detail::fmt_F(value, width, decimals);
}

std::string scientific(double value) {
  return detail::fmt_1PE(value, 18, 8, 3);
}

double directional_strength(const SpectralLine& line, const SpectrumOptions& options) {
  if (!line.has_transition_dipole)
    throw std::invalid_argument("directional UV-Vis requires transition dipole moments in the input");
  const auto& d = line.transition_dipole;
  double projected = 0.0;
  switch (options.uv_direction) {
    case 1: projected = d[0] * d[0]; break;
    case 2: projected = d[1] * d[1]; break;
    case 3: projected = d[2] * d[2]; break;
    case 4: projected = d[0] * d[0] + d[1] * d[1]; break;
    case 5: projected = d[0] * d[0] + d[2] * d[2]; break;
    case 6: projected = d[1] * d[1] + d[2] * d[2]; break;
    case 7: {
      const double norm = std::sqrt(options.uv_vector[0] * options.uv_vector[0] +
                                    options.uv_vector[1] * options.uv_vector[1] +
                                    options.uv_vector[2] * options.uv_vector[2]);
      if (!(norm > 0.0)) throw std::invalid_argument("--uv-vector must be nonzero");
      const double dot = (options.uv_vector[0] * d[0] + options.uv_vector[1] * d[1] +
                          options.uv_vector[2] * d[2]) / norm;
      projected = dot * dot;
      break;
    }
    default: throw std::invalid_argument("UV direction must be 0..7");
  }
  return 2.0 / 3.0 * projected * line.position / kAu2Ev;
}

SpectrumData prepare_spectrum(const SpectrumData& input, const SpectrumOptions& options) {
  SpectrumData data = input;
  if (data.type == SpectrumType::UVVis && options.uv_direction != 0) {
    if (options.uv_direction < 0 || options.uv_direction > 7)
      throw std::invalid_argument("UV direction must be 0..7");
    for (auto& line : data.lines) line.strength = directional_strength(line, options);
  }
  if (data.type != SpectrumType::NMR) return data;

  std::string element = element_symbol(options.nmr_element);
  if (element.empty()) {
    for (const auto& line : data.lines)
      if (line.label == "C") { element = "C"; break; }
    if (element.empty())
      for (const auto& line : data.lines)
        if (line.label == "H") { element = "H"; break; }
    if (element.empty() && !data.lines.empty()) element = data.lines.front().label;
  }
  std::vector<SpectralLine> selected;
  for (const auto& line : data.lines)
    if (element == "All" || line.label == element) selected.push_back(line);
  if (selected.empty()) throw std::invalid_argument("no NMR lines for element " + element);
  for (auto& line : selected) {
    if (options.nmr_shift_mode == 1)
      line.position = options.nmr_reference - line.position;
    else if (options.nmr_shift_mode == 2) {
      if (options.nmr_slope == 0.0) throw std::invalid_argument("NMR scaling slope must be nonzero");
      line.position = (line.position - options.nmr_intercept) / options.nmr_slope;
    }
  }
  data.lines.clear();
  for (const auto& line : selected) {
    bool merged = false;
    for (auto& term : data.lines) {
      if (std::abs(term.position - line.position) < options.nmr_degeneracy) {
        term.strength += line.strength;
        term.atom_indices.push_back(line.atom_index);
        merged = true;
        break;
      }
    }
    if (!merged) {
      SpectralLine term = line;
      if (!term.atom_indices.empty()) term.atom_indices.clear();
      term.atom_indices.push_back(line.atom_index);
      data.lines.push_back(term);
    }
  }
  for (std::size_t i = 0; i < data.lines.size(); ++i) data.lines[i].index = static_cast<int>(i) + 1;
  return data;
}

}  // namespace

SpectrumResult compute_spectrum(const SpectrumData& input, const SpectrumOptions& options) {
  if (input.lines.empty())
    throw std::invalid_argument("spectrum has no lines");
  if (options.npoints < 2)
    throw std::invalid_argument("spectrum point count must be at least 2");
  if (!std::isfinite(options.scale) || !std::isfinite(options.shift) || !std::isfinite(options.gaussian_weight) ||
      options.gaussian_weight < 0.0 || options.gaussian_weight > 1.0)
    throw std::invalid_argument("invalid spectrum options");
  if (vibrational(input.type) && options.unit != SpectrumUnit::Wavenumber)
    throw std::invalid_argument("vibrational spectra use cm^-1");
  if (input.type == SpectrumType::NMR && options.unit != SpectrumUnit::Ppm)
    throw std::invalid_argument("NMR spectra use ppm");
  if (electronic(input.type) && options.unit == SpectrumUnit::Wavenumber)
    throw std::invalid_argument("electronic spectra cannot use cm^-1; use eV, nm or 1000 cm^-1");
  if (electronic(input.type) && options.unit == SpectrumUnit::Ppm)
    throw std::invalid_argument("electronic spectra cannot use ppm");
  if (options.uv_direction != 0 && input.type != SpectrumType::UVVis)
    throw std::invalid_argument("directional spectra are only available for UV-Vis");
  if (!std::isfinite(options.nmr_reference) || !std::isfinite(options.nmr_slope) ||
      !std::isfinite(options.nmr_intercept) || !std::isfinite(options.nmr_degeneracy) ||
      options.nmr_degeneracy < 0.0)
    throw std::invalid_argument("invalid NMR options");

  SpectrumData data = prepare_spectrum(input, options);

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
    } else if (data.type == SpectrumType::NMR) {
      if (max_position == min_position) {
        xlow = std::floor(min_position - 1.0);
        xhigh = std::ceil(max_position + 1.0);
      } else {
        const double extend = (max_position - min_position) / 5.0;
        xlow = std::floor(min_position - extend);
        xhigh = std::ceil(max_position + extend);
      }
      if (options.nmr_shift_mode != 0) std::swap(xlow, xhigh);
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
  std::vector<int> contribution_column(data.lines.size(), -1);
  if (options.individual_contributions) {
    for (std::size_t j = 0; j < data.lines.size(); ++j) {
      if (options.contribution_threshold != 0.0 &&
          std::abs(data.lines[j].strength) < options.contribution_threshold)
        continue;
      contribution_column[j] = static_cast<int>(result.contribution_indices.size());
      result.contribution_indices.push_back(static_cast<int>(j) + 1);
    }
    result.contributions.resize(options.npoints, result.contribution_indices.size());
  }
  result.line_x.resize(3 * data.lines.size());
  result.line_y = Eigen::VectorXd::Zero(3 * data.lines.size());
  const double factor = unit_factor(data.type, options.unit);
  const double effective_scale = options.scale / factor;
  for (int i = 0; i < options.npoints; ++i) {
    const double output = xlow + (xhigh - xlow) * static_cast<double>(i) / (options.npoints - 1);
    const double energy = internal_position(output, data.type, options.unit);
    result.x[i] = output + options.shift;
    double value = 0.0;
    for (std::size_t j = 0; j < data.lines.size(); ++j) {
      const auto& line = data.lines[j];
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
      if (options.individual_contributions && contribution_column[j] >= 0)
        result.contributions(i, contribution_column[j]) = effective_scale * contribution;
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
  for (int i = 0; i < options.npoints; ++i) {
    curve << fixed(result.x[i], 13, 5);
    if (data.type == SpectrumType::NMR)
      curve << fixed(result.y[i], 13, 5);
    else
      curve << scientific(result.y[i]);
    curve << "\n";
  }
  result.curve_text = curve.str();
  std::ostringstream line;
  for (Eigen::Index i = 0; i < result.line_x.size(); ++i) {
    line << fixed(result.line_x[i], data.type == SpectrumType::NMR ? 13 : 16, 5);
    if (data.type == SpectrumType::NMR)
      line << fixed(result.line_y[i], 13, 5);
    else
      line << scientific(result.line_y[i]);
    line << "\n";
  }
  if (data.type != SpectrumType::NMR) line << " \n";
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
  if (options.individual_contributions) {
    std::ostringstream out;
    out << fixed(result.x[0], 13, 5) << scientific(result.y[0]);
    for (Eigen::Index j = 0; j < result.contributions.cols(); ++j)
      out << scientific(result.contributions(0, j));
    out << "\n";
    for (int i = 1; i < options.npoints; ++i) {
      out << fixed(result.x[i], 13, 5) << scientific(result.y[i]);
      for (Eigen::Index j = 0; j < result.contributions.cols(); ++j)
        out << scientific(result.contributions(i, j));
      out << "\n";
    }
    result.contribution_text = out.str();
  }

  const char* type_name = data.type == SpectrumType::IR      ? "IR"
                          : data.type == SpectrumType::Raman ? "Raman"
                          : data.type == SpectrumType::UVVis ? "UV-Vis"
                          : data.type == SpectrumType::ECD   ? "ECD"
                           : data.type == SpectrumType::VCD   ? "VCD"
                           : data.type == SpectrumType::ROA   ? "ROA"
                                                              : "NMR";
  const char* program = data.program == SpectrumProgram::Gaussian ? "Gaussian"
                        : data.program == SpectrumProgram::Orca   ? "ORCA"
                        : data.program == SpectrumProgram::Bdf    ? "BDF"
                        : data.program == SpectrumProgram::Cp2k   ? "CP2K"
                                                                  : "plain text";
  const char* broadening = options.broadening == BroadeningFunction::Lorentzian ? "Lorentzian"
                           : options.broadening == BroadeningFunction::Gaussian ? "Gaussian"
                                                                                : "Pseudo-Voigt";
  const char* unit = options.unit == SpectrumUnit::Wavenumber ? "cm^-1"
                     : options.unit == SpectrumUnit::Ev       ? "eV"
                      : options.unit == SpectrumUnit::Nm       ? "nm"
                      : options.unit == SpectrumUnit::Ppm      ? "ppm"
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
  if (data.type == SpectrumType::NMR)
    report << "NMR element: " << (options.nmr_element.empty() ? "auto" : options.nmr_element) << "\n"
           << "Chemical-shift mode: " << options.nmr_shift_mode << "\n";
  if (data.type == SpectrumType::UVVis && options.uv_direction != 0)
    report << "UV-Vis direction: " << options.uv_direction << "\n";
  if (options.individual_contributions) report << "Individual contributions: spectrum_contributions.txt\n";
  result.report = report.str();
  return result;
}

MixedSpectrumResult compute_mixed_spectrum(const std::vector<SpectrumData>& systems,
                                           const std::vector<double>& weights,
                                           const SpectrumOptions& options) {
  if (systems.empty() || systems.size() != weights.size())
    throw std::invalid_argument("mixed spectrum needs one weight per system");
  double sum = 0.0;
  for (std::size_t i = 0; i < systems.size(); ++i) {
    if (systems[i].type != systems.front().type)
      throw std::invalid_argument("all mixed spectra must have the same type");
    if (!std::isfinite(weights[i])) throw std::invalid_argument("spectrum weights must be finite");
    sum += weights[i];
  }
  if (!(sum > 0.0)) throw std::invalid_argument("spectrum weights must have a positive sum");
  std::vector<double> w = weights;
  if (options.normalize_mix_weights && std::abs(sum - 1.0) > 1.0e-12)
    for (auto& value : w) value /= sum;

  MixedSpectrumResult mixed;
  mixed.legends.reserve(systems.size());
  for (const auto& system : systems) mixed.legends.push_back(system.source_path);

  SpectrumData combined = systems.front();
  if (combined.type == SpectrumType::NMR) {
    const std::size_t natoms = combined.lines.size();
    for (const auto& system : systems)
      if (system.lines.size() != natoms)
        throw std::invalid_argument("mixed NMR spectra must have the same number of atoms");
    combined.lines.clear();
    for (std::size_t atom = 0; atom < natoms; ++atom) {
      double shielding = 0.0;
      for (std::size_t i = 0; i < systems.size(); ++i) {
        const auto& line = systems[i].lines[atom];
        if (line.atom_index != systems.front().lines[atom].atom_index ||
            line.label != systems.front().lines[atom].label)
          throw std::invalid_argument("mixed NMR spectra must have identical atom ordering and elements");
        shielding += w[i] * line.position;
      }
      SpectralLine line = systems.front().lines[atom];
      line.position = shielding;
      line.strength = 1.0;
      combined.lines.push_back(line);
    }
  } else {
    combined.lines.clear();
    for (std::size_t i = 0; i < systems.size(); ++i) {
      for (auto line : systems[i].lines) {
        line.strength *= w[i];
        line.label = mixed.legends[i];
        combined.lines.push_back(line);
      }
    }
  }
  mixed.total = compute_spectrum(combined, options);

  SpectrumOptions individual = options;
  individual.auto_range = false;
  individual.xlow = mixed.total.x[0] - options.shift;
  individual.xhigh = mixed.total.x[mixed.total.x.size() - 1] - options.shift;
  individual.individual_contributions = false;
  mixed.curves.reserve(systems.size());
  for (const auto& system : systems) mixed.curves.push_back(compute_spectrum(system, individual).y);

  std::ostringstream all;
  for (int i = 0; i < mixed.total.x.size(); ++i) {
    all << fixed(mixed.total.x[i], 13, 5);
    for (const auto& curve : mixed.curves) all << scientific(curve[i]);
    all << "\n";
  }
  mixed.curve_all_text = all.str();
  return mixed;
}

}  // namespace openmtf

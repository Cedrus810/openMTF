// openMTF — independent C++20 implementation; Multiwfn is a compatibility reference.
#include "openmtf/excitation.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <regex>
#include <sstream>
#include <stdexcept>

namespace openmtf {
namespace {

std::string trim(std::string s) {
  const auto a = s.find_first_not_of(" \t\r\n");
  if (a == std::string::npos)
    return {};
  const auto b = s.find_last_not_of(" \t\r\n");
  return s.substr(a, b - a + 1);
}

std::string lower(std::string s) {
  std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  return s;
}

int multiplicity_from_label(const std::string& label) {
  const std::string s = lower(label);
  if (s.find("singlet") != std::string::npos)
    return 1;
  if (s.find("triplet") != std::string::npos)
    return 3;
  return 0;
}

Spin spin_from_suffix(char c) {
  if (c == 'A' || c == 'a')
    return Spin::Alpha;
  if (c == 'B' || c == 'b')
    return Spin::Beta;
  return Spin::AlphaBeta;
}

ExcitationTransition make_transition(int left, char ls, int right, char rs, const std::string& dir, double coef) {
  ExcitationTransition t;
  t.left = left;
  t.right = right;
  t.left_spin = spin_from_suffix(ls);
  t.right_spin = spin_from_suffix(rs);
  t.direction = dir == "<-" ? ExcitationDirection::Backward : ExcitationDirection::Forward;
  t.coefficient = coef;
  return t;
}

void validate(const ExcitationData& data) {
  if (data.states.empty())
    throw std::runtime_error("no excited states found in excitation output");
  for (const auto& s : data.states) {
    if (s.index <= 0)
      throw std::runtime_error("invalid excited-state index");
    for (const auto& t : s.transitions) {
      if (t.left <= 0 || t.right <= 0)
        throw std::runtime_error("invalid orbital index in excitation output");
      if (!std::isfinite(t.coefficient))
        throw std::runtime_error("non-finite excitation coefficient");
    }
  }
}

}  // namespace

ExcitationData read_excitations(const std::string& path) {
  std::ifstream in(path);
  if (!in)
    throw std::runtime_error("cannot open excitation output: " + path);
  std::vector<std::string> lines;
  std::string line;
  while (std::getline(in, line))
    lines.push_back(trim(line));

  ExcitationData out;
  out.source_path = path;
  const std::regex gaussian_state(
      R"(^\s*Excited State\s+(\d+):\s+(.*?)\s+([-+0-9.Ee]+)\s+eV\s+([-+0-9.Ee]+)\s+nm\s+f=([-+0-9.Ee]+).*$)");
  const std::regex transition(R"(^\s*(\d+)\s*([ABab]?)\s*(->|<-)\s*(\d+)\s*([ABab]?)\s*:?\s*([-+0-9.Ee]+)\s*$)");
  const std::regex orca_state(R"(^\s*STATE\s+(\d+):\s+E=\s*([-+0-9.Ee]+)\s+au\s+([-+0-9.Ee]+)\s+eV.*Mult\s+(\d+).*$)");
  const std::regex orca_spectrum(
      R"(^\s*\S+\s*->\s*(\d+)-\S+\s+([-+0-9.Ee]+)\s+([-+0-9.Ee]+)\s+([-+0-9.Ee]+)\s+([-+0-9.Ee]+)\s+([-+0-9.Ee]+)\s+([-+0-9.Ee]+)\s+([-+0-9.Ee]+)\s+([-+0-9.Ee]+).*$)");

  auto parse_gaussian_like = [&](std::size_t begin) {
    int current = -1;
    for (std::size_t i = begin; i < lines.size(); ++i) {
      std::smatch m;
      if (std::regex_match(lines[i], m, gaussian_state)) {
        ExcitationState s;
        s.index = std::stoi(m[1].str());
        s.label = trim(m[2].str());
        s.multiplicity = multiplicity_from_label(s.label);
        s.energy_ev = std::stod(m[3].str());
        s.wavelength_nm = std::stod(m[4].str());
        s.oscillator_strength = std::stod(m[5].str());
        out.states.push_back(std::move(s));
        current = static_cast<int>(out.states.size()) - 1;
        continue;
      }
      if (current >= 0 && std::regex_match(lines[i], m, transition)) {
        out.states[static_cast<std::size_t>(current)].transitions.push_back(
            make_transition(std::stoi(m[1].str()), m[2].str()[0], std::stoi(m[4].str()), m[5].str()[0], m[3].str(),
                            std::stod(m[6].str())));
        continue;
      }
      if (current >= 0 && !lines[i].empty())
        current = -1;
    }
  };

  std::size_t gaussian_header = std::string::npos;
  for (std::size_t i = 0; i < lines.size(); ++i)
    if (lines[i].find("Excitation energies and oscillator strengths:") != std::string::npos)
      gaussian_header = i;
  if (gaussian_header != std::string::npos) {
    out.program = ExcitationProgram::Gaussian;
    parse_gaussian_like(gaussian_header + 1);
  } else {
    std::size_t orca_header = std::string::npos;
    for (std::size_t i = 0; i < lines.size(); ++i)
      if (lines[i].find("TD-DFT EXCITED STATES") != std::string::npos)
        orca_header = i;
    if (orca_header != std::string::npos) {
      out.program = ExcitationProgram::Orca;
      int current = -1;
      for (std::size_t i = orca_header + 1; i < lines.size(); ++i) {
        std::smatch m;
        if (std::regex_match(lines[i], m, orca_state)) {
          ExcitationState s;
          s.index = std::stoi(m[1].str());
          s.energy_hartree = std::stod(m[2].str());
          s.energy_ev = std::stod(m[3].str());
          s.multiplicity = std::stoi(m[4].str());
          out.states.push_back(std::move(s));
          current = static_cast<int>(out.states.size()) - 1;
          continue;
        }
        if (current >= 0 && std::regex_match(lines[i], m, transition)) {
          out.states[static_cast<std::size_t>(current)].transitions.push_back(
              make_transition(std::stoi(m[1].str()), m[2].str()[0], std::stoi(m[4].str()), m[5].str()[0], m[3].str(),
                              std::stod(m[6].str())));
          continue;
        }
        if (current >= 0 && !lines[i].empty())
          current = -1;
      }

      std::size_t spectrum = std::string::npos;
      for (std::size_t i = 0; i < lines.size(); ++i)
        if (lines[i].find("ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS") != std::string::npos)
          spectrum = i;
      if (spectrum != std::string::npos) {
        bool matched = false;
        for (std::size_t i = spectrum + 1; i < lines.size(); ++i) {
          if (lines[i].find("SPECTRUM VIA") != std::string::npos)
            break;
          std::smatch m;
          if (!std::regex_match(lines[i], m, orca_spectrum)) {
            if (matched && lines[i].empty())
              break;
            continue;
          }
          matched = true;
          const int idx = std::stoi(m[1].str()) - 1;
          if (idx < 0 || idx >= static_cast<int>(out.states.size()))
            continue;
          auto& s = out.states[static_cast<std::size_t>(idx)];
          s.energy_ev = std::stod(m[2].str());
          s.wavelength_nm = std::stod(m[4].str());
          s.oscillator_strength = std::stod(m[5].str());
          s.electric_dipole = {std::stod(m[7].str()), std::stod(m[8].str()), std::stod(m[9].str())};
        }
      }
    } else {
      out.program = ExcitationProgram::PlainText;
      const std::regex plain_state(R"(^\s*Excited State\s+(\d+)\s*:?\s*(.*)$)");
      int current = -1;
      for (std::size_t i = 0; i < lines.size(); ++i) {
        std::smatch m;
        if (std::regex_match(lines[i], m, plain_state)) {
          ExcitationState s;
          s.index = std::stoi(m[1].str());
          const std::string rest = trim(m[2].str());
          if (rest.find("eV") != std::string::npos && std::regex_match(lines[i], m, gaussian_state)) {
            s.label = trim(m[2].str());
            s.multiplicity = multiplicity_from_label(s.label);
            s.energy_ev = std::stod(m[3].str());
            s.wavelength_nm = std::stod(m[4].str());
            s.oscillator_strength = std::stod(m[5].str());
          } else {
            std::istringstream ss(rest);
            int mult = 0;
            double ene = 0.0;
            if (ss >> mult >> ene) {
              s.multiplicity = mult;
              s.energy_ev = ene;
            }
          }
          out.states.push_back(std::move(s));
          current = static_cast<int>(out.states.size()) - 1;
          continue;
        }
        if (current >= 0 && std::regex_match(lines[i], m, transition)) {
          out.states[static_cast<std::size_t>(current)].transitions.push_back(
              make_transition(std::stoi(m[1].str()), m[2].str()[0], std::stoi(m[4].str()), m[5].str()[0], m[3].str(),
                              std::stod(m[6].str())));
          continue;
        }
        if (current >= 0 && !lines[i].empty())
          current = -1;
      }
    }
  }

  validate(out);
  return out;
}

std::string format_excitation_summary(const ExcitationData& data) {
  std::ostringstream out;
  if (data.states.size() == 1)
    out << "Information of the only excited state:\n";
  else
    out << "Summary of excited states:\n";
  char buffer[256];
  for (const auto& s : data.states) {
    if (data.states.size() == 1) {
      std::snprintf(buffer, sizeof buffer, " Excitation Energy:%8.3f eV   Multiplicity:%s    MO pairs:%zu\n",
                    s.energy_ev, s.multiplicity > 0 ? std::to_string(s.multiplicity).c_str() : "?",
                    s.transitions.size());
    } else {
      std::snprintf(buffer, sizeof buffer, " State:%5d    Exc. Energy:%8.3f eV   Multi.:%s    MO pairs:%zu\n", s.index,
                    s.energy_ev, s.multiplicity > 0 ? std::to_string(s.multiplicity).c_str() : "?",
                    s.transitions.size());
    }
    out << buffer;
  }
  return out.str();
}

}  // namespace openmtf

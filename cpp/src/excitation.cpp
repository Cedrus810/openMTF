// openMTF — independent C++20 implementation; Multiwfn is a compatibility reference.
#include "openmtf/excitation.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <map>
#include <regex>
#include <set>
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

// GAMESS-US and Firefly normalize a closed-shell state to 1; the Gaussian convention used here is 0.5.
void to_gaussian_normalization(ExcitationData& data) {
  for (auto& s : data.states)
    for (auto& t : s.transitions)
      t.coefficient /= std::sqrt(2.0);
}

bool contains(const std::string& s, const char* key) {
  return s.find(key) != std::string::npos;
}

bool is_rule(const std::string& s) {
  return s.size() > 2 && s.compare(0, 3, "---") == 0;
}

bool is_bdf_state(const std::string& s) {
  return s.compare(0, 3, "No.") == 0 && contains(s, "D<Pab>=");
}

double value_after_equals(const std::string& line) {
  return std::stod(line.substr(line.find('=', line.find('#') + 1) + 1));
}

std::vector<std::string> words(const std::string& line) {
  std::istringstream ss(line);
  std::vector<std::string> out;
  for (std::string w; ss >> w;)
    out.push_back(w);
  return out;
}

bool restricted_reference(const std::vector<std::string>& lines) {
  for (const auto& l : lines) {
    const auto p = l.find("SCFTYP=");
    if (p != std::string::npos && !contains(l, "INPUT CARD"))
      return l.compare(p + 7, 3, "RHF") == 0;
  }
  return true;
}

// excittrans.f90:495 and :984. One line per MO pair holds X (excitation) and Y (de-excitation).
void parse_gamess(const std::vector<std::string>& lines, ExcitationData& out) {
  const bool restricted = restricted_reference(lines);
  bool triplet = false;
  for (const auto& l : lines)
    triplet = triplet || contains(l, "TRIPLET EXCITATIONS");
  for (std::size_t i = 0; i < lines.size(); ++i) {
    if (lines[i].compare(0, 7, "STATE #") != 0 || !contains(lines[i], "ENERGY ="))
      continue;
    ExcitationState s;
    s.index = std::stoi(lines[i].substr(7));
    if (s.index != static_cast<int>(out.states.size()) + 1)
      break;  // a second set of states belongs to another geometry than the orbitals, which are read from the first
    s.multiplicity = !restricted ? 0 : triplet ? 3 : 1;
    s.energy_ev = value_after_equals(lines[i]);
    while (++i < lines.size() && !is_rule(lines[i]))
      if (contains(lines[i], "OSCILLATOR STRENGTH ="))
        s.oscillator_strength = value_after_equals(lines[i]);
    while (++i < lines.size() && !lines[i].empty()) {
      const auto w = words(lines[i]);
      if (w.size() < 3)
        throw std::runtime_error("cannot read GAMESS-US MO pair: " + lines[i]);
      std::vector<double> amplitude;
      for (std::size_t k = 2; k < w.size(); ++k)
        if (w[k].find('.') != std::string::npos)
          amplitude.push_back(std::stod(w[k]));
      if (amplitude.empty())
        throw std::runtime_error("cannot read GAMESS-US amplitudes: " + lines[i]);
      const char spin = restricted ? '\0' : contains(lines[i], "BET") ? 'B' : 'A';
      const int occ = std::stoi(w[0]), vir = std::stoi(w[1]);
      s.transitions.push_back(make_transition(occ, spin, vir, spin, "->", amplitude[0]));
      if (amplitude.size() > 1)
        s.transitions.push_back(make_transition(occ, spin, vir, spin, "<-", amplitude[1]));
    }
    out.states.push_back(std::move(s));
  }
  if (restricted)
    to_gaussian_normalization(out);
}

// excittrans.f90:472 and :962. De-excitations are listed as "virtual occupied"; energies are in a table at the end.
void parse_firefly(const std::vector<std::string>& lines, ExcitationData& out) {
  std::size_t i = 0;
  for (; i < lines.size() && !contains(lines[i], "STATE       HARTREE        EV"); ++i) {
    if (lines[i].compare(0, 13, "EXCITED STATE") != 0 || !contains(lines[i], "ENERGY="))
      continue;
    ExcitationState s;
    s.index = std::stoi(lines[i].substr(13));
    for (int rules = 0; rules < 2 && ++i < lines.size();)
      rules += is_rule(lines[i]);
    while (++i < lines.size() && !is_rule(lines[i])) {
      const auto w = words(lines[i]);
      if (w.size() < 3)
        throw std::runtime_error("cannot read Firefly MO pair: " + lines[i]);
      const int from = std::stoi(w[0]), to = std::stoi(w[1]);
      s.transitions.push_back(make_transition(std::min(from, to), '\0', std::max(from, to), '\0',
                                              to > from ? "->" : "<-", std::stod(w[2])));
    }
    out.states.push_back(std::move(s));
  }
  ++i;  // the rule below the table header
  for (auto& s : out.states) {
    const auto w = ++i < lines.size() ? words(lines[i]) : std::vector<std::string>{};
    if (w.size() < 7)
      throw std::runtime_error("cannot read the Firefly table of TDDFT excitation energies");
    s.label = w[0];
    s.multiplicity = std::stoi(w[0]);
    s.energy_hartree = std::stod(w[1]);
    s.energy_ev = std::stod(w[2]);
    s.wavelength_nm = std::stod(w[5]);
    s.oscillator_strength = std::stod(w[6]);
  }
  if (restricted_reference(lines))
    to_gaussian_normalization(out);
}

// excittrans.f90:563 and :1061. States are numbered in the order printed, since BDF restarts at 1 for every irrep and
// isf. Coefficients are the signed c_i; Multiwfn takes sqrt(Per/200), which loses the sign.
void parse_bdf(const std::vector<std::string>& lines, ExcitationData& out) {
  const std::regex pair(
      R"(^([A-Z]{2})\((aa|bb|ab|ba|-?\d+)\):\s*([^\s(]+)\(\s*(\d+)\s*\)\s*(->|<-)\s*([^\s(]+)\(\s*(\d+)\s*\)\s*c_i:\s*([-+0-9.]+).*$)");
  // With symmetry the pairs give (irrep, index in irrep); the active orbital list has the index in energy order.
  std::map<std::string, int> order[2];
  std::set<std::string> irreps;
  bool open_shell = false;
  int beta = 0;
  auto field = [](const std::string& l, const char* key) {
    const auto p = l.find(key);
    if (p == std::string::npos)
      throw std::runtime_error("cannot read BDF excited state: " + l);
    return std::stod(l.substr(p + std::strlen(key)));
  };
  auto name = [](const std::string& irrep, int index) { return irrep + "(" + std::to_string(index) + ")"; };
  std::vector<std::vector<std::smatch>> pairs;
  for (std::size_t i = 0; i < lines.size(); ++i) {
    const std::string& l = lines[i];
    if (contains(l, "Ground-state spin: Si="))
      open_shell = open_shell || field(l, "Si=") != 0.0;
    if (contains(l, "Orbital List") || contains(l, "[Alpha set]"))
      beta = 0;
    else if (contains(l, "[Beta set]"))
      beta = 1;
    if (contains(l, "idx irep (rep,ibas,type)")) {
      for (i += 2; i < lines.size(); ++i) {  // skips the rule below the header
        const auto w = words(lines[i]);
        if (w.size() != 7)
          break;
        order[beta][name(w[2], std::stoi(w[3]))] = std::stoi(w[0]);
        irreps.insert(w[2]);
      }
      --i;
      continue;
    }
    if (!is_bdf_state(l))
      continue;
    ExcitationState s;
    s.index = static_cast<int>(out.states.size()) + 1;
    s.energy_ev = field(l, "w=");
    s.oscillator_strength = field(l, " f=");
    pairs.emplace_back();
    for (std::smatch m; i + 1 < lines.size() && std::regex_match(lines[i + 1], m, pair); ++i) {
      pairs.back().push_back(m);
      irreps.insert(m[3].str());
      irreps.insert(m[6].str());
      open_shell = open_shell || m[1].str() != "CV" || std::isalpha(static_cast<unsigned char>(m[2].str()[0]));
    }
    out.states.push_back(std::move(s));
  }
  for (std::size_t k = 0; k < pairs.size(); ++k) {
    auto& s = out.states[k];
    for (const auto& m : pairs[k]) {
      const std::string type = m[2].str();
      const bool labelled = std::isalpha(static_cast<unsigned char>(type[0])) != 0;
      auto orbital = [&](const std::string& irrep, int index, char spin) {
        if (irreps.size() < 2)
          return index;
        const auto& list = order[spin == 'b' && !order[1].empty()];
        const auto it = list.find(name(irrep, index));
        if (it == list.end())
          throw std::runtime_error("BDF orbital " + name(irrep, index) +
                                   " is not in the active orbital list; run BDF with group C(1)");
        return it->second;
      };
      // Spin-adapted pairs of an open-shell reference (X-TDDFT) have no spin label and stay unlabelled.
      const char left = labelled ? type[0] : '\0', right = labelled ? type[1] : '\0';
      s.transitions.push_back(make_transition(orbital(m[3].str(), std::stoi(m[4].str()), left), left,
                                              orbital(m[6].str(), std::stoi(m[7].str()), right), right, m[5].str(),
                                              std::stod(m[8].str())));
      if (!open_shell)
        s.multiplicity = std::stoi(type) == 0 ? 1 : 3;
    }
  }
  if (!open_shell)
    to_gaussian_normalization(out);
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
  for (std::size_t i = 0; i < lines.size() && i < 500; ++i) {  // outputprog (util.f90:2414)
    if (contains(lines[i], "GAMESS VERSION ="))
      out.program = ExcitationProgram::Gamess;
    else if (contains(lines[i], "Firefly Project"))
      out.program = ExcitationProgram::Firefly;
    else
      continue;
    (out.program == ExcitationProgram::Gamess ? parse_gamess : parse_firefly)(lines, out);
    validate(out);
    return out;
  }
  if (std::any_of(lines.begin(), lines.end(), is_bdf_state)) {
    out.program = ExcitationProgram::Bdf;
    parse_bdf(lines, out);
    validate(out);
    return out;
  }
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

const char* excitation_program_name(ExcitationProgram program) {
  switch (program) {
    case ExcitationProgram::Gaussian:
      return "gaussian";
    case ExcitationProgram::Orca:
      return "orca";
    case ExcitationProgram::Gamess:
      return "gamess";
    case ExcitationProgram::Firefly:
      return "firefly";
    case ExcitationProgram::Bdf:
      return "bdf";
    case ExcitationProgram::PlainText:
      break;
  }
  return "plain_text";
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

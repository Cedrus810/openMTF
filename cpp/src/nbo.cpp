// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#include "openmtf/nbo.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <regex>
#include <sstream>
#include <stdexcept>

namespace openmtf {
namespace {

std::string trim(std::string s) {
  const auto a = s.find_first_not_of(" \t\r\n");
  if (a == std::string::npos) return {};
  const auto b = s.find_last_not_of(" \t\r\n");
  return s.substr(a, b - a + 1);
}

double number(const std::string& s) {
  std::string t = s;
  std::replace(t.begin(), t.end(), 'D', 'E');
  std::replace(t.begin(), t.end(), 'd', 'e');
  return std::stod(t);
}

Eigen::MatrixXd read_gaussian_matrix(const std::vector<std::string>& lines, size_t label,
                                     int expected_rows, int expected_cols) {
  std::regex header(R"(^\s*NAO\s+((?:\d+\s*)+)$)");
  std::regex row_re(R"(^\s*(\d+)\.\s+(.*)$)");
  std::map<std::pair<int, int>, double> values;
  std::vector<int> cols;
  int max_row = 0, max_col = 0;
  bool started = false;
  for (size_t i = label + 1; i < lines.size(); ++i) {
    std::smatch m;
    const std::string line = lines[i];
    if (std::regex_match(line, m, header)) {
      cols.clear();
      std::istringstream ss(m[1].str());
      int c;
      while (ss >> c) cols.push_back(c - 1);
      if (!cols.empty()) max_col = std::max(max_col, *std::max_element(cols.begin(), cols.end()) + 1);
      continue;
    }
    if (std::regex_match(line, m, row_re)) {
      const int r = std::stoi(m[1].str()) - 1;
      std::istringstream ss(m[2].str());
      std::vector<std::string> tok;
      std::string s;
      while (ss >> s) tok.push_back(s);
      if (cols.empty() || tok.size() < cols.size()) continue;
      const size_t first = tok.size() - cols.size();
      for (size_t j = 0; j < cols.size(); ++j) values[{r, cols[j]}] = number(tok[first + j]);
      max_row = std::max(max_row, r + 1);
      started = true;
      continue;
    }
    if (started && trim(line).empty()) {
      size_t j = i + 1;
      while (j < lines.size() && trim(lines[j]).empty()) ++j;
      if (j < lines.size() && std::regex_match(lines[j], header)) continue;
      break;
    }
    if (started && !trim(line).empty() && line.find("NAO") != std::string::npos &&
        line.find_first_not_of(" -\t\r") == std::string::npos) continue;
    if (started && line.find("NAO") != std::string::npos) break;
  }
  const int nr = expected_rows > 0 ? expected_rows : max_row;
  const int nc = expected_cols > 0 ? expected_cols : max_col;
  if (nr <= 0 || nc <= 0) throw std::runtime_error("NBO matrix is empty or malformed");
  Eigen::MatrixXd out = Eigen::MatrixXd::Zero(nr, nc);
  for (const auto& [ij, v] : values) {
    if (ij.first < nr && ij.second < nc) out(ij.first, ij.second) = v;
  }
  return out;
}

size_t find_label(const std::vector<std::string>& lines, const std::string& label) {
  for (size_t i = 0; i < lines.size(); ++i)
    if (lines[i].find(label) != std::string::npos) return i;
  return std::string::npos;
}

struct Layout {
  std::vector<int> start, end;
};

double mcbo_do(int n, const std::vector<int>& atoms, const Eigen::MatrixXd& ps, const Layout& l) {
  if (n == 2) {
    double result = 0.0;
    for (int ib = l.start[static_cast<size_t>(atoms[1])]; ib < l.end[static_cast<size_t>(atoms[1])]; ++ib)
      for (int ia = l.start[static_cast<size_t>(atoms[0])]; ia < l.end[static_cast<size_t>(atoms[0])]; ++ia)
        result += ps(ia, ib) * ps(ib, ia);
    return result;
  }
  const int nb = static_cast<int>(ps.rows());
  Eigen::MatrixXd mat1 = Eigen::MatrixXd::Zero(nb, nb), mat2 = ps;
  const int kbeg = l.start[static_cast<size_t>(atoms[0])];
  const int kend = l.end[static_cast<size_t>(atoms[0])];
  bool calc1 = true;
  for (int ic = 1; ic <= n - 2; ++ic) {
    const int ia = n - ic, ja = ia + 1;
    const int ibeg = l.start[static_cast<size_t>(atoms[static_cast<size_t>(ia - 1)])];
    const int iend = l.end[static_cast<size_t>(atoms[static_cast<size_t>(ia - 1)])];
    const int jbeg = l.start[static_cast<size_t>(atoms[static_cast<size_t>(ja - 1)])];
    const int jend = l.end[static_cast<size_t>(atoms[static_cast<size_t>(ja - 1)])];
    for (int ib = ibeg; ib < iend; ++ib)
      for (int kb = kbeg; kb < kend; ++kb) {
        double sum = 0.0;
        for (int jb = jbeg; jb < jend; ++jb)
          sum += ps(ib, jb) * (calc1 ? mat2(jb, kb) : mat1(jb, kb));
        (calc1 ? mat1 : mat2)(ib, kb) = sum;
      }
    calc1 = !calc1;
  }
  double result = 0.0;
  const int jbeg = l.start[static_cast<size_t>(atoms[1])];
  const int jend = l.end[static_cast<size_t>(atoms[1])];
  for (int ib = l.start[static_cast<size_t>(atoms[0])]; ib < l.end[static_cast<size_t>(atoms[0])]; ++ib) {
    double sum = 0.0;
    for (int jb = jbeg; jb < jend; ++jb) sum += ps(ib, jb) * (calc1 ? mat2(jb, ib) : mat1(jb, ib));
    result += sum;
  }
  return result;
}

double mcbo(int n, std::vector<int> atoms, const Eigen::MatrixXd& ps, const Layout& l, int type) {
  if (type == 0) return mcbo_do(n, atoms, ps, l);
  if (type == 1) {
    std::reverse(atoms.begin(), atoms.end());
    return (mcbo_do(n, atoms, ps, l) + mcbo_do(n, atoms, ps, l)) / 2.0;
  }
  if (type != 2) throw std::invalid_argument("NAO MCBO type must be 0, 1 or 2");
  std::vector<int> p(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) p[static_cast<size_t>(i)] = i;
  double result = 0.0;
  do {
    std::vector<int> a(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) a[static_cast<size_t>(i)] = atoms[static_cast<size_t>(p[static_cast<size_t>(i)])];
    result += mcbo_do(n, a, ps, l);
  } while (std::next_permutation(p.begin(), p.end()));
  return result / (2.0 * n);
}

double normalized(double v, int n) {
  if (v == 0.0) return 0.0;
  return v / std::abs(v) * std::pow(std::abs(v), 1.0 / n);
}

}  // namespace

NaoInfo read_nbo_output(const std::string& path) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("cannot open NBO output: " + path);
  std::vector<std::string> lines;
  std::string line;
  while (std::getline(in, line)) lines.push_back(trim(line));
  const bool open = std::any_of(lines.begin(), lines.end(), [](const std::string& s) {
    return s.find("Alpha") != std::string::npos && s.find("spin orbitals") != std::string::npos;
  });
  std::vector<size_t> sections;
  for (size_t i = 0; i < lines.size(); ++i)
    if (lines[i].find("NATURAL POPULATIONS") != std::string::npos) sections.push_back(i);
  if (sections.empty()) throw std::runtime_error("NBO output lacks NATURAL POPULATIONS section");

  NaoInfo info;
  info.open_shell = open;
  std::regex nao_re(R"(^\s*(\d+)\s+([A-Za-z]+)\s*(\d+)\s+(\S+)\s+(Cor|Val|Ryd)\s*\(\s*([^)]*)\)\s+([-+0-9.Ee]+)(?:\s+([-+0-9.Ee]+))?)");
  for (size_t si = 0; si < sections.size(); ++si) {
    const int spin = si == 0 ? 0 : (si == 1 ? 1 : 2);
    const size_t end = si + 1 < sections.size() ? sections[si + 1] : lines.size();
    for (size_t i = sections[si] + 1; i < end; ++i) {
      std::smatch m;
      if (!std::regex_match(lines[i], m, nao_re)) continue;
      const int idx = std::stoi(m[1].str()) - 1;
      if (idx >= static_cast<int>(info.center.size())) {
        info.center.resize(static_cast<size_t>(idx + 1), -1);
        info.symbol.resize(static_cast<size_t>(idx + 1));
        info.type.resize(static_cast<size_t>(idx + 1));
        info.set.resize(static_cast<size_t>(idx + 1));
        info.set_spin.resize(static_cast<size_t>(idx + 1));
        info.shell.resize(static_cast<size_t>(idx + 1));
        info.occupancy.resize(static_cast<size_t>(idx + 1));
        info.energy.resize(static_cast<size_t>(idx + 1));
      }
      info.center[static_cast<size_t>(idx)] = std::stoi(m[3].str()) - 1;
      info.symbol[static_cast<size_t>(idx)] = m[2].str();
      info.type[static_cast<size_t>(idx)] = m[4].str();
      info.set_spin[static_cast<size_t>(idx)][static_cast<size_t>(spin)] = m[5].str();
      if (spin == 0) info.set[static_cast<size_t>(idx)] = m[5].str();
      std::string sh = trim(m[6].str());
      sh.erase(std::remove_if(sh.begin(), sh.end(), [](char c) { return c == ' ' || c == '\t'; }), sh.end());
      info.shell[static_cast<size_t>(idx)] = sh;
      info.occupancy[static_cast<size_t>(idx)][static_cast<size_t>(spin)] = number(m[7].str());
      if (m[8].matched) info.energy[static_cast<size_t>(idx)][static_cast<size_t>(spin)] = number(m[8].str());
    }
  }
  info.nnao = static_cast<int>(info.center.size());
  if (info.nnao == 0 || std::any_of(info.center.begin(), info.center.end(), [](int x) { return x < 0; }))
    throw std::runtime_error("failed to parse NAO list");
  info.natoms = *std::max_element(info.center.begin(), info.center.end()) + 1;
  info.atom_start.assign(static_cast<size_t>(info.natoms), info.nnao);
  info.atom_end.assign(static_cast<size_t>(info.natoms), 0);
  for (int i = 0; i < info.nnao; ++i) {
    const int a = info.center[static_cast<size_t>(i)];
    info.atom_start[static_cast<size_t>(a)] = std::min(info.atom_start[static_cast<size_t>(a)], i);
    info.atom_end[static_cast<size_t>(a)] = i + 1;
  }
  info.shell_index.assign(static_cast<size_t>(info.nnao), -1);
  for (int a = 0; a < info.natoms; ++a)
    for (int i = info.atom_start[static_cast<size_t>(a)]; i < info.atom_end[static_cast<size_t>(a)]; ++i) {
      int found = -1;
      for (int s = 0; s < static_cast<int>(info.shell_name.size()); ++s)
        if (info.shell_center[static_cast<size_t>(s)] == a && info.shell_name[static_cast<size_t>(s)] == info.shell[static_cast<size_t>(i)])
          found = s;
      if (found < 0) {
        found = static_cast<int>(info.shell_name.size());
        info.shell_name.push_back(info.shell[static_cast<size_t>(i)]);
        info.shell_center.push_back(a);
      }
      info.shell_index[static_cast<size_t>(i)] = found;
    }

  const size_t dm = find_label(lines, "NAO density matrix:");
  if (dm != std::string::npos) {
    info.dmnao = read_gaussian_matrix(lines, dm, info.nnao, info.nnao);
    if (open) {
      const size_t beta = find_label(lines, "Beta  spin orbitals");
      size_t dm2 = std::string::npos;
      for (size_t i = beta + 1; i < lines.size(); ++i)
        if (lines[i].find("NAO density matrix:") != std::string::npos) { dm2 = i; break; }
      if (dm2 != std::string::npos) {
        info.dmnao_alpha = info.dmnao;
        info.dmnao_beta = read_gaussian_matrix(lines, dm2, info.nnao, info.nnao);
        info.dmnao = info.dmnao_alpha + info.dmnao_beta;
      }
    }
  }
  const size_t mo = find_label(lines, "MOs in the NAO basis:");
  if (mo != std::string::npos) {
    info.naomo = read_gaussian_matrix(lines, mo, info.nnao, 0);
    info.nmo = static_cast<int>(info.naomo.cols());
    if (open) {
      size_t second = std::string::npos;
      for (size_t i = mo + 1; i < lines.size(); ++i)
        if (lines[i].find("MOs in the NAO basis:") != std::string::npos) { second = i; break; }
      if (second != std::string::npos) info.naomo_beta = read_gaussian_matrix(lines, second, info.nnao, info.nmo);
    }
  }
  for (size_t i = 0; i < lines.size(); ++i)
    if (lines[i].find("NAOs in the AO basis:") != std::string::npos) {
      info.aonao = read_gaussian_matrix(lines, i, 0, info.nnao);
      break;
    }
  return info;
}

NaoOrbitalComposition nao_orbital_composition(const NaoInfo& info, int orbital, int spin) {
  if (orbital < 0 || orbital >= info.nmo) throw std::invalid_argument("NAO orbital index out of range");
  const Eigen::MatrixXd& c = spin == 2 ? info.naomo_beta : info.naomo;
  if (c.rows() == 0) throw std::invalid_argument("requested spin matrix is absent");
  NaoOrbitalComposition r;
  r.orbital = orbital;
  r.spin = spin;
  r.nao_percent.resize(info.nnao);
  for (int i = 0; i < info.nnao; ++i) r.nao_percent[i] = c(i, orbital) * c(i, orbital) * 100.0;
  r.atom_percent = Eigen::VectorXd::Zero(info.natoms);
  r.shell_percent = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(info.shell_name.size()));
  for (int i = 0; i < info.nnao; ++i) {
    r.atom_percent[info.center[static_cast<size_t>(i)]] += r.nao_percent[i];
    r.shell_percent[info.shell_index[static_cast<size_t>(i)]] += r.nao_percent[i];
  }
  return r;
}

NaoMcboResult nao_multicenter_bond_order(const NaoInfo& info, const std::vector<int>& input, int type) {
  if (info.dmnao.rows() == 0 || info.dmnao.cols() == 0)
    throw std::invalid_argument("NBO output has no NAO density matrix (DMNAO)");
  if (input.size() < 2) throw std::invalid_argument("NAO MCBO needs at least two atoms");
  std::vector<int> atoms(static_cast<size_t>(input.size()));
  for (size_t i = 0; i < input.size(); ++i) {
    if (input[i] < 1 || input[i] > info.natoms) throw std::invalid_argument("NAO MCBO atom index out of range");
    atoms[i] = input[i] - 1;
  }
  Layout l{info.atom_start, info.atom_end};
  const int n = static_cast<int>(atoms.size());
  NaoMcboResult r;
  r.mixed = mcbo(n, atoms, info.dmnao, l, type);
  r.normalized_mixed = normalized(r.mixed, n);
  if (info.open_shell) {
    const double f = std::pow(2.0, n - 1);
    r.alpha = f * mcbo(n, atoms, info.dmnao_alpha, l, type);
    r.beta = f * mcbo(n, atoms, info.dmnao_beta, l, type);
    r.total = r.alpha + r.beta;
  } else r.total = r.mixed;
  r.normalized_total = normalized(r.total, n);
  return r;
}

NaoWibergDecomposition decompose_wiberg_nao(const NaoInfo& info, int atom1, int atom2) {
  if (info.dmnao.rows() == 0 || info.dmnao.cols() == 0)
    throw std::invalid_argument("NBO output has no NAO density matrix (DMNAO)");
  if (atom1 < 1 || atom2 < 1 || atom1 > info.natoms || atom2 > info.natoms)
    throw std::invalid_argument("NAO Wiberg atom index out of range");
  NaoWibergDecomposition r;
  std::map<std::pair<int, int>, size_t> shell_map;
  for (int i = info.atom_start[static_cast<size_t>(atom1 - 1)]; i < info.atom_end[static_cast<size_t>(atom1 - 1)]; ++i)
    for (int j = info.atom_start[static_cast<size_t>(atom2 - 1)]; j < info.atom_end[static_cast<size_t>(atom2 - 1)]; ++j) {
      NaoWibergContribution c;
      c.nao1 = i; c.nao2 = j;
      c.atom1 = info.center[static_cast<size_t>(i)]; c.atom2 = info.center[static_cast<size_t>(j)];
      c.shell1 = info.shell_index[static_cast<size_t>(i)]; c.shell2 = info.shell_index[static_cast<size_t>(j)];
      if (info.open_shell) {
        c.alpha = 2.0 * info.dmnao_alpha(i, j) * info.dmnao_alpha(i, j);
        c.beta = 2.0 * info.dmnao_beta(i, j) * info.dmnao_beta(i, j);
      } else c.alpha = info.dmnao(i, j) * info.dmnao(i, j);
      c.total = c.alpha + c.beta;
      r.alpha += c.alpha; r.beta += c.beta; r.total += c.total;
      r.pairs.push_back(c);
      const std::pair<int, int> key{std::min(c.shell1, c.shell2), std::max(c.shell1, c.shell2)};
      auto [it, inserted] = shell_map.try_emplace(key, r.shell_pairs.size());
      if (inserted) {
        NaoWibergContribution s = c;
        s.nao1 = s.nao2 = -1;
        r.shell_pairs.push_back(s);
      } else {
        auto& s = r.shell_pairs[it->second];
        s.alpha += c.alpha; s.beta += c.beta; s.total += c.total;
      }
    }
  return r;
}

}  // namespace openmtf

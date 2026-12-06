// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Thread count of the CLI (--nthreads) and the Python functions (nthreads=): default 1 (decided 2026-12-04); 0 means
// the number of physical cores (user 2026-12-06). OMP_NUM_THREADS is not consulted.
#pragma once
#include <fstream>
#include <set>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>

namespace openmtf {

/// Physical cores: distinct (physical id, core id) pairs of /proc/cpuinfo; else std::thread::hardware_concurrency().
inline int physical_cores() {
  std::ifstream in("/proc/cpuinfo");
  std::set<std::pair<int, int>> cores;
  int phys = -1;
  for (std::string l; std::getline(in, l);) {
    const auto c = l.find(':');
    if (c == std::string::npos) continue;
    if (l.rfind("physical id", 0) == 0) phys = std::stoi(l.substr(c + 1));
    else if (l.rfind("core id", 0) == 0) cores.insert({phys, std::stoi(l.substr(c + 1))});
  }
  if (!cores.empty()) return static_cast<int>(cores.size());
  const unsigned h = std::thread::hardware_concurrency();
  return h > 0 ? static_cast<int>(h) : 1;
}

/// n >= 1 as given, 0 = physical_cores(), negative is an error.
inline int resolve_nthreads(int n) {
  if (n < 0) throw std::invalid_argument("nthreads must be >= 0 (0 = number of physical cores)");
  return n == 0 ? physical_cores() : n;
}

}  // namespace openmtf

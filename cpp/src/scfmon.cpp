// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// 100 -> 6 monitorscf (otherfunc.f90:1125): table of RMSDP / MaxDP / DE (or SCF=QC Delta-E / gradient).
#include "openmtf/scfmon.hpp"

#include <cmath>
#include <fstream>
#include <stdexcept>
#include <vector>

#include "fortran_fmt.hpp"
#include "fortran_io.hpp"

namespace openmtf {

namespace {
std::string D(double x, int w, int d) {  // 1PDw.d
  std::string s = detail::fmt_1PE(x, w, d, 2);
  const size_t p = s.find('E');
  if (p != std::string::npos) s[p] = 'D';
  return s;
}
double num(const std::string& l, size_t start, size_t width) {
  double x = 0;
  if (!detail::parse_fortran_real(detail::field(l, start, width), x)) throw std::runtime_error("bad number in: " + l);
  return x;
}
}  // namespace

std::string scf_monitor_text(const std::string& path, int last) {
  std::ifstream in(path);
  if (!in) throw std::invalid_argument("cannot open " + path);
  std::vector<std::string> L;
  for (std::string l; std::getline(in, l);) {
    if (!l.empty() && l.back() == '\r') l.pop_back();
    L.push_back(l);
  }
  auto loc = [&](const std::string& lab, size_t from) {
    for (size_t i = from; i < L.size(); ++i)
      if (L[i].find(lab) != std::string::npos) return i;
    return std::string::npos;
  };
  std::string o;
  const bool qc = loc(" Quadratic Convergence", 0) != std::string::npos;
  std::vector<double> de, a, b;
  if (!qc) {
    size_t p = loc(" Requested convergence on RMS density matrix", 0);
    if (p == std::string::npos) throw std::invalid_argument("Requested convergence not found in " + path);
    const double aim_rms = num(L[p], 45, 8);
    p = loc(" Requested convergence on MAX density matrix", p);
    const double aim_max = num(L[p], 45, 8);
    p = loc(" Requested convergence on             energy", p);
    const double aim_de = num(L[p], 45, 8);
    for (size_t q = loc(" RMSDP=", p); q != std::string::npos; q = loc(" RMSDP=", q + 1)) {
      a.push_back(num(L[q], 7, 8));
      b.push_back(num(L[q], 22, 8));
      de.push_back(a.size() == 1 ? 0.0 : num(L[q], 34, 9));
    }
    const int n = static_cast<int>(a.size());
    if (n == 0) throw std::invalid_argument("Error: Unable to find SCF convergence information! Did you use #P as requested?");
    const int show = last > 0 && last <= n ? last : n;
    o += " Step#   RMSDP  Conv?   MaxDP  Conv?     DE    Conv?\n";
    for (int i = n - show; i < n; ++i) {
      const std::string c1 = a[static_cast<size_t>(i)] < aim_rms ? "YES" : "NO";
      const std::string c2 = b[static_cast<size_t>(i)] < aim_max ? "YES" : "NO";
      const std::string c3 = i == 0 ? "   " : (std::abs(de[static_cast<size_t>(i)]) < aim_de ? "YES" : "NO");
      auto a5 = [](std::string s) {  // character*3 written with a5: right-justified, trailing blanks kept
        s.resize(3, ' ');
        return "  " + s;
      };
      o += detail::fmt_I(i + 1, 5) + "  " + D(a[static_cast<size_t>(i)], 8, 2) + a5(c1) + "  " + D(b[static_cast<size_t>(i)], 8, 2) + a5(c2) + "  " +
           D(de[static_cast<size_t>(i)], 9, 2) + a5(c3) + "\n";
    }
    o += " Goal  " + D(aim_rms, 8, 2) + std::string(7, ' ') + D(aim_max, 8, 2) + std::string(7, ' ') + D(aim_de, 9, 2) + "\n";
  } else {
    std::vector<double> g;
    for (size_t q = loc("Iteration ", 0); q != std::string::npos; q = loc("Iteration ", q + 1)) {
      const bool first = g.empty();
      de.push_back(first ? 0.0 : [&] {
        double x = 0;
        const auto t = detail::tokens(L[q].size() > 50 ? L[q].substr(50) : "");
        if (t.empty() || !detail::parse_fortran_real(t[0], x)) throw std::runtime_error("bad Iteration line: " + L[q]);
        return x;
      }());
      const auto t = detail::tokens(L[q].size() > 77 ? L[q].substr(77) : "");
      double x = 0;
      if (t.empty() || !detail::parse_fortran_real(t[0], x)) throw std::runtime_error("bad Iteration line: " + L[q]);
      g.push_back(x);
    }
    const int n = static_cast<int>(g.size());
    const int show = last > 0 && last <= n ? last : n;
    o += " Step#       Delta-E         Grad\n";
    for (int i = n - show; i < n; ++i)
      o += detail::fmt_I(i + 1, 5) + "  " + detail::fmt_1PE(de[static_cast<size_t>(i)], 15, 5, 2) + detail::fmt_1PE(g[static_cast<size_t>(i)], 15, 5, 2) + "\n";
  }
  o += loc("SCF Done", 0) != std::string::npos ? " SCF done!\n" : " SCF failed or haven't converged\n";
  return o;
}

}  // namespace openmtf

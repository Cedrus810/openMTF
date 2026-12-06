// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// util.f90 showmatgau (:2071): a matrix in frames of 5 columns, as the original prints it. One implementation for all
// modules (2026-12-06; previously one copy per module).
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>

#include <Eigen/Dense>

#include "fortran_fmt.hpp"

namespace openmtf::detail {

/// Parsed form string of showmatgau: "fW.D", "1PEW.D", "1PEW.DEE" (the original's default is "1PE14.5E3").
struct ShowmatForm {
  bool fixed = false;
  int w = 14, d = 5, e = 3;
  explicit ShowmatForm(const std::string& form) {
    if (form.rfind("f", 0) == 0 && std::sscanf(form.c_str() + 1, "%d.%d", &w, &d) == 2) {
      fixed = true;
      return;
    }
    if (form.rfind("1PE", 0) == 0) {
      const int n = std::sscanf(form.c_str() + 3, "%d.%dE%d", &w, &d, &e);
      if (n == 2) e = 2;
      if (n >= 2) return;
    }
    throw std::invalid_argument("showmatgau: unsupported form " + form);
  }
  std::string operator()(double x) const { return fixed ? fmt_F(x, w, d) : fmt_1PE(x, w, d, e); }
};

/// showmatgau(mat, label, semi, form, formindex): label line only if label is not empty; semi = 1 prints the lower
/// triangle; idx5 = formindex "5x,i5,4x" (else "i8,6x").
inline std::string showmatgau(const Eigen::MatrixXd& m, const std::string& label, int semi = 0, const std::string& form = "1PE14.5E3",
                              bool idx5 = false) {
  std::string o;
  const ShowmatForm cell(form);
  const int n1 = static_cast<int>(m.rows()), n2 = static_cast<int>(m.cols());
  if (!label.empty()) {
    const int nspc = static_cast<int>((79 - static_cast<int>(label.size())) / 2.0);
    const std::string stars(static_cast<size_t>(std::max(0, nspc - 2)), '*');
    o += " " + stars + " " + label + " " + stars + "\n";
  }
  const int nf = static_cast<int>(std::ceil(static_cast<float>(n2) / 5.0f));
  for (int i = 1; i <= nf; ++i) {
    const int ns = (i - 1) * 5 + 1, ne = i != nf ? i * 5 : n2;
    o += "      ";
    for (int j = ns; j <= ne; ++j) o += idx5 ? "     " + fmt_I(j, 5) + "    " : fmt_I(j, 8) + "      ";
    o += "\n";
    for (int k = 1; k <= n1; ++k) {
      if (k < ns && semi == 1) continue;
      o += fmt_I(k, 6);
      for (int j = ns; j <= ne; ++j) {
        if (semi == 1 && k < j) continue;
        o += cell(m(k - 1, j - 1));
      }
      o += "\n";
    }
  }
  return o;
}

}  // namespace openmtf::detail

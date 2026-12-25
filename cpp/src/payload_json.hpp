// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161,
// 082503 (2024). Internal: members of the JSON payloads of `dos` and `polar`.
#pragma once

#include <Eigen/Dense>
#include <string>
#include <vector>

#include "render_util.hpp"

namespace openmtf::payload {

/// Appends ,"key":[...] when there are data; a matrix is written as a list of its columns.
inline void add(std::string& s, const char* key, const Eigen::VectorXd& x, bool strict) {
  if (x.size())
    s += std::string(",\"") + key + "\":" + render_util::values_json(x, strict);
}
inline void add(std::string& s, const char* key, const std::vector<double>& x, bool strict) {
  add(s, key, Eigen::VectorXd(Eigen::Map<const Eigen::VectorXd>(x.data(), static_cast<Eigen::Index>(x.size()))),
      strict);
}
inline void add(std::string& s, const char* key, const Eigen::MatrixXd& m, bool strict) {
  if (!m.size())
    return;
  s += std::string(",\"") + key + "\":[";
  for (Eigen::Index k = 0; k < m.cols(); ++k)
    s += (k ? "," : "") + render_util::values_json(Eigen::VectorXd(m.col(k)), strict);
  s += "]";
}

}  // namespace openmtf::payload

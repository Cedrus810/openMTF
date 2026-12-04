// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// 3x3 routines of util.f90 with the original arithmetic order. Mat3 m[i][j] = Fortran mat(i+1,j+1).
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <utility>

namespace openmtf::detail {

using Mat3 = std::array<std::array<double, 3>, 3>;

// util.f90:1384 detmat with ratio_upper (scaled partial pivoting; the sign of row swaps is not applied, as in the
// original).
inline double detmat3(const Mat3& mat) {
  bool notlower = false, notupper = false;
  for (int i = 0; i < 3 && !notlower; ++i)
    for (int j = i + 1; j < 3; ++j)
      if (std::abs(mat[i][j]) > 1e-12) {
        notlower = true;
        break;
      }
  for (int i = 0; i < 3 && !notupper; ++i)
    for (int j = 0; j < i; ++j)
      if (std::abs(mat[i][j]) > 1e-12) {
        notupper = true;
        break;
      }
  double det = 1.0;
  if (!notlower || !notupper) {
    for (int i = 0; i < 3; ++i) det = det * mat[i][i];
    return det;
  }
  Mat3 m = mat;
  double s[3];
  for (int i = 0; i < 3; ++i) s[i] = std::max({std::abs(m[i][0]), std::abs(m[i][1]), std::abs(m[i][2])});
  for (int i = 0; i < 2; ++i) {
    int t = i;
    double best = -1.0;
    for (int r = i; r < 3; ++r) {
      const double dv = std::abs(m[r][i] / s[r]);
      if (dv > best) {  // maxloc: first maximum
        best = dv;
        t = r;
      }
    }
    std::swap(m[i], m[t]);
    std::swap(s[i], s[t]);
    for (int j = i + 1; j < 3; ++j) {
      const double f = m[j][i] / m[i][i];
      for (int k = i; k < 3; ++k) m[j][k] = m[j][k] - m[i][k] * f;
    }
  }
  for (int i = 0; i < 3; ++i) det = det * m[i][i];
  return det;
}

// util.f90 invmat_3x3: adjugate / determinant; a determinant below 1e-12 in magnitude gives the zero matrix.
inline Mat3 invmat_3x3(const Mat3& a) {
  Mat3 r{};
  r[0][0] = a[1][1] * a[2][2] - a[1][2] * a[2][1];
  r[1][0] = a[1][2] * a[2][0] - a[1][0] * a[2][2];
  r[2][0] = a[1][0] * a[2][1] - a[1][1] * a[2][0];
  r[0][1] = a[0][2] * a[2][1] - a[0][1] * a[2][2];
  r[1][1] = a[0][0] * a[2][2] - a[0][2] * a[2][0];
  r[2][1] = a[0][1] * a[2][0] - a[0][0] * a[2][1];
  r[0][2] = a[0][1] * a[1][2] - a[0][2] * a[1][1];
  r[1][2] = a[0][2] * a[1][0] - a[0][0] * a[1][2];
  r[2][2] = a[0][0] * a[1][1] - a[0][1] * a[1][0];
  const double det = a[0][0] * r[0][0] + a[0][1] * r[1][0] + a[0][2] * r[2][0];
  if (std::abs(det) < 1e-12) return Mat3{};
  for (auto& row : r)
    for (double& x : row) x = x / det;
  return r;
}

}  // namespace openmtf::detail

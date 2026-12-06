// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Cell routines of PBC.f90 with the original arithmetic order: abc2cellv (407), init_PBC (the temporary vectors of
// 1D/2D cells), fract2Cart (99), Cart2fract (113), move_to_cell (130), nearest_mirror / nearest_dist (246), tvec_PBC.
// Amat has the cell vectors as columns; matmul sums over the column index in order.
#pragma once
#include <array>
#include <cmath>

#include "linalg3.hpp"
#include "openmtf/wavefunction.hpp"

namespace openmtf {

using detail::Mat3;
using detail::invmat_3x3;

/// ifdoPBCx/y/z: whether each direction is treated as periodic (settings.ini default 1, cleared by init_PBC for the
/// non-periodic directions).
struct PbcFlags {
  int x = 1, y = 1, z = 1;
};

inline PbcFlags pbc_flags(const Cell& c) {
  PbcFlags f;
  if (c.dims < 1) f.x = 0;
  if (c.dims < 2) f.y = 0;
  if (c.dims < 3) f.z = 0;
  return f;
}

/// abc2cellv: lengths in Bohr, angles in degree.
inline Cell abc2cellv(double a, double b, double c, double alpha, double beta, double gamma) {
  constexpr double pi = 3.141592653589793238462643383279502884;
  alpha = alpha / 180 * pi;
  beta = beta / 180 * pi;
  gamma = gamma / 180 * pi;
  Cell r;
  r.dims = 3;
  r.v[0] = {a, 0, 0};
  r.v[1] = {b * std::cos(gamma), b * std::sin(gamma), 0};
  r.v[2] = {c * std::cos(beta), c * (std::cos(alpha) - std::cos(beta) * std::cos(gamma)) / std::sin(gamma),
            c * std::sqrt(1 - std::pow(std::cos(beta), 2) -
                          std::pow((std::cos(alpha) - std::cos(beta) * std::cos(gamma)) / std::sin(gamma), 2))};
  return r;
}

/// util.f90 vecprod
inline Vec3 vecprod(const Vec3& a, const Vec3& b) {
  return {a[1] * b[2] - a[2] * b[1], -(a[0] * b[2] - a[2] * b[0]), a[0] * b[1] - a[1] * b[0]};
}

/// init_PBC: 1D and 2D cells get temporary orthogonal unit vectors so that fractional coordinates can be formed.
inline void init_pbc_cell(Cell& c) {
  // cellv=cellv/dsqrt(sum(cellv**2)): the original binary multiplies by the reciprocal (seen in the grid point
  // counts nint(|cellv|/spacing) of 1D cells, H2O_1d, setgrid option 1)
  auto normalize = [](Vec3& v) {
    const double r = 1.0 / std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
    for (auto& x : v) x = x * r;
  };
  if (c.dims == 1) {
    c.v[1] = vecprod(c.v[0], {5.0, 7.0, -4.0});
    c.v[2] = vecprod(c.v[0], c.v[1]);
    normalize(c.v[1]);
    normalize(c.v[2]);
  } else if (c.dims == 2) {
    c.v[2] = vecprod(c.v[0], c.v[1]);
    normalize(c.v[2]);
  }
}

inline Mat3 cell_amat(const Cell& c) {
  Mat3 a{};
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) a[static_cast<size_t>(i)][static_cast<size_t>(j)] = c.v[static_cast<size_t>(j)][static_cast<size_t>(i)];
  return a;
}

inline Vec3 matvec3(const Mat3& m, const Vec3& v) {
  Vec3 r;
  for (int i = 0; i < 3; ++i) {
    const auto& row = m[static_cast<size_t>(i)];
    r[static_cast<size_t>(i)] = row[0] * v[0] + row[1] * v[1] + row[2] * v[2];
  }
  return r;
}

inline Vec3 fract2cart(const Cell& c, const Vec3& f) { return matvec3(cell_amat(c), f); }
inline Vec3 cart2fract(const Cell& c, const Vec3& r) { return matvec3(invmat_3x3(cell_amat(c)), r); }

inline Vec3 move_to_cell(const Cell& c, const PbcFlags& p, const Vec3& r) {
  const Mat3 a = cell_amat(c);
  Vec3 f = matvec3(invmat_3x3(a), r);
  if (p.x == 1) f[0] = f[0] - std::floor(f[0]);
  if (p.y == 1) f[1] = f[1] - std::floor(f[1]);
  if (p.z == 1) f[2] = f[2] - std::floor(f[2]);
  return matvec3(a, f);
}

inline Vec3 tvec_pbc(const Cell& c, int i, int j, int k) {
  Vec3 t;
  for (int d = 0; d < 3; ++d)
    t[static_cast<size_t>(d)] = i * c.v[0][static_cast<size_t>(d)] + j * c.v[1][static_cast<size_t>(d)] + k * c.v[2][static_cast<size_t>(d)];
  return t;
}

/// nearest_mirror: image of b closest to a over the neighbouring cells of the periodic directions.
inline Vec3 nearest_mirror(const Cell& c, const PbcFlags& p, const Vec3& a, const Vec3& b) {
  double best = 999999.0;
  Vec3 out = b;
  for (int i = -p.x; i <= p.x; ++i)
    for (int j = -p.y; j <= p.y; ++j)
      for (int k = -p.z; k <= p.z; ++k) {
        const Vec3 t = tvec_pbc(c, i, j, k);
        const Vec3 x{b[0] + t[0], b[1] + t[1], b[2] + t[2]};
        const double d2 = (a[0] - x[0]) * (a[0] - x[0]) + (a[1] - x[1]) * (a[1] - x[1]) + (a[2] - x[2]) * (a[2] - x[2]);
        if (d2 < best) {
          best = d2;
          out = x;
        }
      }
  return out;
}

inline double nearest_dist(const Cell& c, const PbcFlags& p, const Vec3& a, const Vec3& b) {
  const Vec3 m = nearest_mirror(c, p, a, b);
  return std::sqrt((a[0] - m[0]) * (a[0] - m[0]) + (a[1] - m[1]) * (a[1] - m[1]) + (a[2] - m[2]) * (a[2] - m[2]));
}


/// check_on_plane (PBC.f90:638): 1 if r is within thres of a cell wall; the wall distance is in Angstrom
/// (getcellabc lengths) although callers pass the threshold as Bohr, as in the original.
inline bool check_on_plane(const Cell& c, const Vec3& r, double thres) {
  constexpr double b2a = 0.529177210903;
  const Vec3 f = cart2fract(c, r);
  for (int d = 0; d < 3; ++d) {
    const Vec3& v = c.v[static_cast<size_t>(d)];
    const double len = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]) * b2a;
    const double fd = f[static_cast<size_t>(d)];
    if (len * std::abs(fd - static_cast<double>(std::lround(fd))) < thres) return true;
  }
  return false;
}

/// getpointcell (PBC.f90:166): index of the cell containing r (0 along the non-periodic directions).
inline std::array<int, 3> getpointcell(const Cell& c, const Vec3& r) {
  if (c.dims == 0) return {0, 0, 0};
  const PbcFlags p = pbc_flags(c);
  const Vec3 f = matvec3(invmat_3x3(cell_amat(c)), r);
  return {p.x == 1 ? static_cast<int>(std::floor(f[0])) : 0, p.y == 1 ? static_cast<int>(std::floor(f[1])) : 0,
          p.z == 1 ? static_cast<int>(std::floor(f[2])) : 0};
}

/// cellminxyz / cellmaxxyz (PBC.f90:330/347): extent of the 8 cell vertices (cellvertex: vectors of non-periodic
/// directions are zero).
inline void cell_minmax_xyz(const Cell& c, Vec3& mn, Vec3& mx) {
  const PbcFlags p = pbc_flags(c);
  const Vec3 z{0, 0, 0};
  const Vec3& v1 = p.x == 1 ? c.v[0] : z;
  const Vec3& v2 = p.y == 1 ? c.v[1] : z;
  const Vec3& v3 = p.z == 1 ? c.v[2] : z;
  static constexpr int kV[8][3] = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}};
  mn = {999, 999, 999};
  mx = {-999, -999, -999};
  for (const auto& ijk : kV)
    for (size_t d = 0; d < 3; ++d) {
      const double x = ijk[0] * v1[d] + ijk[1] * v2[d] + ijk[2] * v3[d];
      if (x < mn[d]) mn[d] = x;
      if (x > mx[d]) mx[d] = x;
    }
}

/// Centre cell of the image sum of orbderv_PBC / EDFrho_PBC at r. With the neighbouring-GTF list (gen_neigh_GTF,
/// sub.f90:2666; reduced grid of spacing 1.5 Angstrom over the cell's bounding box) a point inside the reduced box
/// uses the cell of its reduced-grid centre (quick path), otherwise its own cell (slow path).
inline std::array<int, 3> pbc_image_centre(const Cell& c, const Vec3& r, bool neigh_list) {
  if (neigh_list) {
    constexpr double spcred = 1.5 / 0.529177210903;
    Vec3 org, mx;
    cell_minmax_xyz(c, org, mx);
    Vec3 cen;
    bool inside = true;
    for (size_t d = 0; d < 3; ++d) {
      const int nred = static_cast<int>(std::floor((mx[d] - org[d]) / spcred));
      const int i = static_cast<int>(std::floor((r[d] - org[d]) / spcred));
      if (i < 0 || i > nred) {
        inside = false;
        break;
      }
      cen[d] = org[d] + i * spcred + spcred / 2;
    }
    if (inside) return getpointcell(c, cen);
  }
  return getpointcell(c, r);
}


/// The image-cell loop of the periodic branches of calcatmdens / calcprodens / proatmgrad / calchessmat_prodens /
/// vdwpotfunc (function.f90): cells getpointcell(r) +- PBCnxnynz (only along periodic directions), translation
/// vector passed to f. Isolated systems: one call with the zero vector.
template <class F>
inline void for_cell_images(const Wavefunction& w, const Vec3& r, F&& f) {
  if (w.cell.dims == 0) {
    f(Vec3{0, 0, 0});
    return;
  }
  const std::array<int, 3> ce = getpointcell(w.cell, r);
  const PbcFlags p = pbc_flags(w.cell);
  const int nx = p.x ? w.pbc_n[0] : 0, ny = p.y ? w.pbc_n[1] : 0, nz = p.z ? w.pbc_n[2] : 0;
  for (int i = ce[0] - nx; i <= ce[0] + nx; ++i)
    for (int j = ce[1] - ny; j <= ce[1] + ny; ++j)
      for (int k = ce[2] - nz; k <= ce[2] + nz; ++k) f(tvec_pbc(w.cell, i, j, k));
}

}  // namespace openmtf

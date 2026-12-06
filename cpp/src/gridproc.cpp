// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// procgriddata.f90 (main menu 13): procgriddata, doproject, drawintcurve (data part), translate_grid, duplicate_grid,
// const_supercell; with grid.f90 getgridxyz / calc_dvol / gridvertex / gridmaxxyz / gridminxyz / ifgridortho /
// grid2cellinfo, PBC.f90 Cart2fract / fract2Cart / check_atom_outcell / PBCwrap_atoms, util.f90 pointprjline /
// potlinedis / pointABCDdis / vecprod / vec2area / linintpol, fileIO.f90 outcube / readcubetmp (grid check).
// Loop orders and the order of floating-point operations follow the original.
#include "openmtf/gridproc.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>

#include "fortran_fmt.hpp"
#include "linalg3.hpp"
#include "openmtf/tables.hpp"
#include "openmtf/elements.hpp"

namespace openmtf {

namespace {

using detail::fmt_1PE;
using detail::fmt_E;
using detail::fmt_F;
constexpr double b2a = kBohrToAngstrom;            // define.f90: 0.529177210903D0
constexpr double pi = 3.141592653589793;           // define.f90

// Unlike detail::fmt_I, a number wider than w is written in full (no '*'); kept as verified in P4 parity
std::string I(long long v, int w) {
  std::string s = std::to_string(v);
  return s.size() < static_cast<size_t>(w) ? std::string(static_cast<size_t>(w) - s.size(), ' ') + s : s;
}

// 0-based (i,j,k)
inline size_t idx(const Cube& c, int i, int j, int k) {
  return static_cast<size_t>(i) + static_cast<size_t>(c.nx) * (static_cast<size_t>(j) + static_cast<size_t>(c.ny) * static_cast<size_t>(k));
}
inline double& val(Cube& c, int i, int j, int k) { return c.values(static_cast<Eigen::Index>(idx(c, i, j, k))); }
inline double val(const Cube& c, int i, int j, int k) { return c.values(static_cast<Eigen::Index>(idx(c, i, j, k))); }

// getgridxyz with 1-based (i,j,k) of the original: orgx+gridv1(1)*(i-1)+gridv2(1)*(j-1)+gridv3(1)*(k-1)
inline Vec3 gridxyz(const Cube& c, int i0, int j0, int k0) {
  const auto& v1 = c.axes[0];
  const auto& v2 = c.axes[1];
  const auto& v3 = c.axes[2];
  const double di = i0, dj = j0, dk = k0;
  return {c.org[0] + v1[0] * di + v2[0] * dj + v3[0] * dk, c.org[1] + v1[1] * di + v2[1] * dj + v3[1] * dk,
          c.org[2] + v1[2] * di + v2[2] * dj + v3[2] * dk};
}

bool ortho(const Cube& c) {  // ifgridortho
  const auto& a = c.axes;
  return std::abs(a[0][1]) < 1e-10 && std::abs(a[0][2]) < 1e-10 && std::abs(a[1][0]) < 1e-10 &&
         std::abs(a[1][2]) < 1e-10 && std::abs(a[2][0]) < 1e-10 && std::abs(a[2][1]) < 1e-10;
}
void require_ortho(const Cube& c) {
  if (!ortho(c)) throw std::invalid_argument("Error: This function is only available for orthogonal grid!");
}

std::string pt_line(double x, double y, double z, double v) {  // (3f11.6,f22.15)
  return fmt_F(x, 11, 6) + fmt_F(y, 11, 6) + fmt_F(z, 11, 6) + fmt_F(v, 22, 15) + "\n";
}

double calc_dvol(const Cube& c) {  // calc_dvol: abs(detmat(mat)), mat(:,i) = gridv_i
  detail::Mat3 m{};
  for (int r = 0; r < 3; ++r)
    for (int col = 0; col < 3; ++col) m[static_cast<size_t>(r)][static_cast<size_t>(col)] = c.axes[static_cast<size_t>(col)][static_cast<size_t>(r)];
  return std::abs(detail::detmat3(m));
}

Vec3 gridvertex(const Cube& c, int idx1) {
  static const int cell[8][3] = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}};
  const int* t = cell[idx1 - 1];
  Vec3 r;
  for (int d = 0; d < 3; ++d) {
    // icell*(nx-1)*gridv1(d): integer product first, then times the real
    r[static_cast<size_t>(d)] = c.org[static_cast<size_t>(d)] + static_cast<double>(t[0] * (c.nx - 1)) * c.axes[0][static_cast<size_t>(d)] +
                                static_cast<double>(t[1] * (c.ny - 1)) * c.axes[1][static_cast<size_t>(d)] +
                                static_cast<double>(t[2] * (c.nz - 1)) * c.axes[2][static_cast<size_t>(d)];
  }
  return r;
}

void check_same_grid(const Cube& a, const Cube& b) {  // readcubetmp
  bool bad = a.nx != b.nx || a.ny != b.ny || a.nz != b.nz;
  for (int r = 0; r < 3 && !bad; ++r)
    for (int d = 0; d < 3; ++d)
      if (std::abs(a.axes[static_cast<size_t>(r)][static_cast<size_t>(d)] - b.axes[static_cast<size_t>(r)][static_cast<size_t>(d)]) > 0.005) bad = true;
  if (bad)
    throw std::invalid_argument(
        "Error: The grid setting of this cube file is inconsistent with that of the grid data stored in memory!");
}

const std::vector<double>& vdwr_bohr() {
  static const std::vector<double> t = [] {
    std::vector<double> v;
    for (const auto& row : data_table("element_vdwr")) v.push_back(row.at(1) / b2a);  // vdwr=vdwr/b2a
    return v;
  }();
  return t;
}

void check_atoms(const Cube& c, const std::vector<int>& atoms) {
  for (int a : atoms)
    if (a < 1 || a > static_cast<int>(c.atoms.size())) throw std::invalid_argument("atom index out of range");
}

double dist2_atom(const Vec3& p, const Atom& a) {
  return (p[0] - a.xyz_bohr[0]) * (p[0] - a.xyz_bohr[0]) + (p[1] - a.xyz_bohr[1]) * (p[1] - a.xyz_bohr[1]) +
         (p[2] - a.xyz_bohr[2]) * (p[2] - a.xyz_bohr[2]);
}

// ------------------------------------------------------------------------------------------- doproject
struct Content {
  double x = 0, y = 0, z = 0, value = 0;
};
double dist2p(const Content& a, const Content& b) {
  return std::sqrt((a.x - b.x) * (a.x - b.x) + (a.y - b.y) * (a.y - b.y) + (a.z - b.z) * (a.z - b.z));
}
double det2_2(double a, double b, double c, double d) { return a * d - b * c; }

GridProcText doproject(const Cube& c, const std::array<Content, 3>& u, double tolerance_angstrom, bool project) {
  GridProcText out;
  std::ostringstream rep;
  Content vec1{u[1].x - u[0].x, u[1].y - u[0].y, u[1].z - u[0].z, 0};  // vecfrom2p
  Content vec2{u[2].x - u[0].x, u[2].y - u[0].y, u[2].z - u[0].z, 0};
  Content vec3;  // vecmul
  vec3.x = vec1.y * vec2.z - vec1.z * vec2.y;
  vec3.y = -(vec1.x * vec2.z - vec1.z * vec2.x);
  vec3.z = vec1.x * vec2.y - vec1.y * vec2.x;
  const double pa = vec3.x, pb = vec3.y, pc = vec3.z;
  const double pd = -vec3.x * u[0].x - vec3.y * u[0].y - vec3.z * u[0].z;
  // cos_2v(content(0,0,1,0),vec3)
  const double cosang = std::abs(0.0 * vec3.x + 0.0 * vec3.y + 1.0 * vec3.z) / std::sqrt(0.0 + 0.0 + 1.0) /
                        std::sqrt(vec3.x * vec3.x + vec3.y * vec3.y + vec3.z * vec3.z);
  const double ang = 360.0 * std::acos(cosang) / (2.0 * pi);
  rep << " The angle between your defined plane and XY plane is " << fmt_F(ang, 6, 2) << " degrees\n";
  if (pa == 0 && pb == 0) {
    rep << " Warning: You defined plane is parallel to XY plane, use function 2 instead! Now exit...\n";
    out.report = rep.str();
    return out;
  } else if (pb == 0 && pc == 0) {
    rep << " Warning: You defined plane is parallel to YZ plane, use function 3 instead! Now exit...\n";
    out.report = rep.str();
    return out;
  } else if (pa == 0 && pc == 0) {
    rep << " Warning: You defined plane is parallel to XZ plane, use function 4 instead! Now exit...\n";
    out.report = rep.str();
    return out;
  }
  const double dx = c.axes[0][0], dy = c.axes[1][1], dz = c.axes[2][2];
  double distoler = std::sqrt(dx * dx + dy * dy + dz * dz) / 4.0;
  rep << " \n Input tolerance distance for projecting grids to your defined plane, unit is Angstrom. (Note: You can "
         "input 0 to use recommended value: "
      << fmt_F(distoler * b2a, 9, 4) << " Angstrom)\n";
  const double temp = tolerance_angstrom / b2a;
  if (temp != 0) distoler = temp;
  std::vector<Content> pd_pts;
  for (int k = 0; k < c.nz; ++k)
    for (int j = 0; j < c.ny; ++j)
      for (int i = 0; i < c.nx; ++i) {
        Content p;
        p.value = val(c, i, j, k);
        const Vec3 g = gridxyz(c, i, j, k);
        p.x = g[0];
        p.y = g[1];
        p.z = g[2];
        // protoplane_pos(point, plane, fa=vec3)
        const double scale = (pa * p.x + pb * p.y + pc * p.z + pd) / (pa * vec3.x + pb * vec3.y + pc * vec3.z);
        Content t{p.x - scale * vec3.x, p.y - scale * vec3.y, p.z - scale * vec3.z, p.value};
        if (dist2p(t, p) < distoler) pd_pts.push_back(t);
      }
  rep << I(static_cast<long long>(pd_pts.size()), 10) << " points are presented in the plane you defined\n";
  if (project) {
    Content p1, p2;
    p1.x = 1;
    p1.y = (-pd - pa * p1.x) / pb;
    p1.z = 0;
    p2.x = 2;
    p2.y = (-pd - pa * p2.x) / pb;
    p2.z = 0;
    const Content v1{p2.x - p1.x, p2.y - p1.y, p2.z - p1.z, 0};
    const double detvalue = det2_2(v1.x, v1.y, pa, pb);
    const double scalex = std::abs(vec3.x) / std::sqrt(vec3.x * vec3.x + vec3.y * vec3.y);
    const double scaley = std::abs(vec3.y) / std::sqrt(vec3.x * vec3.x + vec3.y * vec3.y);
    const int flipmethod = ang > 80 ? 1 : 0;
    Content point1 = p1;  // point1%z stays 0 in the loop
    for (Content& q : pd_pts) {
      point1.x = det2_2(v1.x * q.x + v1.y * q.y, v1.y, -pd, pb) / detvalue;
      point1.y = det2_2(v1.x, v1.x * q.x + v1.y * q.y, pa, -pd) / detvalue;
      const double temp2 = dist2p(q, point1) - dist2p(q, point1) * cosang;
      if (flipmethod == 0) {
        if (q.x > point1.x) q.x = q.x + scalex * temp2;
        else q.x = q.x - scalex * temp2;
        if (q.y > point1.y) q.y = q.y + scaley * temp2;
        else q.y = q.y - scaley * temp2;
      } else {  // the y update uses the distance after x has been updated, as in the original
        if (pa * pb > 0) {
          if (q.z > 0) {
            q.x = point1.x + dist2p(q, point1) * scalex;
            q.y = point1.y + dist2p(q, point1) * scaley;
          } else {
            q.x = point1.x - dist2p(q, point1) * scalex;
            q.y = point1.y - dist2p(q, point1) * scaley;
          }
        } else {
          if (q.z > 0) {
            q.x = point1.x - dist2p(q, point1) * scalex;
            q.y = point1.y + dist2p(q, point1) * scaley;
          } else {
            q.x = point1.x + dist2p(q, point1) * scalex;
            q.y = point1.y - dist2p(q, point1) * scaley;
          }
        }
      }
      q.z = 0;
    }
  }
  std::string f;
  f.reserve(pd_pts.size() * 56);
  for (const Content& q : pd_pts) f += pt_line(q.x * b2a, q.y * b2a, q.z * b2a, q.value);
  out.file = std::move(f);
  out.report = rep.str();
  return out;
}

}  // namespace

// ------------------------------------------------------------------------------------------------ 0
GridProcText gridproc_export_cube(const Cube& c) {
  GridProcText out;
  std::string s;
  s += " Generated by Multiwfn\n";
  s += " Totally " + I(static_cast<long long>(c.nx) * c.ny * c.nz, 12) + " grid points\n";
  const int nat = static_cast<int>(c.atoms.size());
  s += I(nat >= 1 ? nat : 1, 5) + fmt_F(c.org[0], 12, 6) + fmt_F(c.org[1], 12, 6) + fmt_F(c.org[2], 12, 6) + "\n";
  const int n[3] = {c.nx, c.ny, c.nz};
  for (int r = 0; r < 3; ++r)
    s += I(n[r], 5) + fmt_F(c.axes[static_cast<size_t>(r)][0], 12, 6) + fmt_F(c.axes[static_cast<size_t>(r)][1], 12, 6) +
         fmt_F(c.axes[static_cast<size_t>(r)][2], 12, 6) + "\n";
  if (nat >= 1) {
    for (const Atom& a : c.atoms)
      s += I(a.Z, 5) + fmt_F(a.nuclear_charge, 12, 6) + fmt_F(a.xyz_bohr[0], 12, 6) + fmt_F(a.xyz_bohr[1], 12, 6) +
           fmt_F(a.xyz_bohr[2], 12, 6) + "\n";
  } else {
    out.report =
        " Note: Current system has no atom, in order to maximize compatibility of the generated .cub file, a hydrogen "
        "atom is added to 0,0,0\n \n";
    s += I(1, 5) + fmt_F(1.0, 12, 6) + fmt_F(0.0, 12, 6) + fmt_F(0.0, 12, 6) + fmt_F(0.0, 12, 6) + "\n";
  }
  std::string line;
  for (int i = 0; i < c.nx; ++i)
    for (int j = 0; j < c.ny; ++j) {
      line.clear();
      for (int k = 0; k < c.nz; ++k) {
        line += fmt_1PE(val(c, i, j, k), 14, 5, 3);
        if (k % 6 == 5 || k == c.nz - 1) {
          s += line + "\n";
          line.clear();
        }
      }
    }
  out.file = std::move(s);
  return out;
}

// ------------------------------------------------------------------------------------------------ 1
GridProcText gridproc_all_points(const Cube& c) {
  GridProcText out;
  std::string f;
  f.reserve(static_cast<size_t>(c.nx) * c.ny * c.nz * 54);
  for (int k = 0; k < c.nz; ++k)
    for (int j = 0; j < c.ny; ++j)
      for (int i = 0; i < c.nx; ++i) {
        const Vec3 p = gridxyz(c, i, j, k);
        f += fmt_F(p[0] * b2a, 10, 5) + fmt_F(p[1] * b2a, 10, 5) + fmt_F(p[2] * b2a, 10, 5) + fmt_F(val(c, i, j, k), 22, 15) + "\n";
      }
  out.file = std::move(f);
  return out;
}

// ------------------------------------------------------------------------------------------------ 2-4
GridProcText gridproc_plane(const Cube& c, int option, double pos) {
  if (option < 2 || option > 4) throw std::invalid_argument("plane option must be 2, 3 or 4");
  require_ortho(c);
  const double orgx = c.org[0], orgy = c.org[1], orgz = c.org[2];
  const double dx = c.axes[0][0], dy = c.axes[1][1], dz = c.axes[2][2];
  const int axis = option == 2 ? 2 : (option == 3 ? 0 : 1);
  const double org = c.org[static_cast<size_t>(axis)];
  const double d = axis == 0 ? dx : (axis == 1 ? dy : dz);
  const int n = axis == 0 ? c.nx : (axis == 1 ? c.ny : c.nz);
  pos = pos / b2a;
  double rmindist = std::abs(org - pos);
  int sel = 0;
  for (int t = 1; t < n; ++t) {
    const double disttmp = std::abs((org + t * d) - pos);
    if (disttmp < rmindist) {
      rmindist = disttmp;
      sel = t;
    }
  }
  GridProcText out;
  const char* name = option == 2 ? " The X-Y plane closest to your input is Z=" :
                     (option == 3 ? " The YZ plane closest to your input is X=" : " The XZ plane closest to your input is Y=");
  out.report = name + fmt_F((org + sel * d) * b2a, 14, 6) + " Angstrom\n";
  std::string f;
  auto put = [&](int i, int j, int k) {
    f += pt_line((orgx + i * dx) * b2a, (orgy + j * dy) * b2a, (orgz + k * dz) * b2a, val(c, i, j, k));
  };
  if (option == 2) {
    for (int i = 0; i < c.nx; ++i)
      for (int j = 0; j < c.ny; ++j) put(i, j, sel);
  } else if (option == 3) {
    for (int j = 0; j < c.ny; ++j)
      for (int k = 0; k < c.nz; ++k) put(sel, j, k);
  } else {
    for (int i = 0; i < c.nx; ++i)
      for (int k = 0; k < c.nz; ++k) put(i, sel, k);
  }
  out.file = std::move(f);
  return out;
}

// ------------------------------------------------------------------------------------------------ 5-7
GridProcText gridproc_plane_average(const Cube& c, int option, double low, double high) {
  if (option < 5 || option > 7) throw std::invalid_argument("plane average option must be 5, 6 or 7");
  require_ortho(c);
  const double orgx = c.org[0], orgy = c.org[1], orgz = c.org[2];
  const double dx = c.axes[0][0], dy = c.axes[1][1], dz = c.axes[2][2];
  low = low / b2a;
  high = high / b2a;
  int nlayers = 0;
  std::string f;
  auto line3 = [](double a, double b, double v) { return fmt_F(a, 11, 6) + fmt_F(b, 11, 6) + fmt_F(v, 22, 15) + "\n"; };
  if (option == 5) {
    std::vector<double> avg(static_cast<size_t>(c.nx) * c.ny, 0.0);
    for (int k = 0; k < c.nz; ++k)
      if ((orgz + k * dz) > low && (orgz + k * dz) < high) {
        for (int j = 0; j < c.ny; ++j)
          for (int i = 0; i < c.nx; ++i) avg[static_cast<size_t>(i + c.nx * j)] = avg[static_cast<size_t>(i + c.nx * j)] + val(c, i, j, k);
        ++nlayers;
      }
    for (double& x : avg) x = x / nlayers;
    for (int i = 0; i < c.nx; ++i)
      for (int j = 0; j < c.ny; ++j) f += line3((orgx + i * dx) * b2a, (orgy + j * dy) * b2a, avg[static_cast<size_t>(i + c.nx * j)]);
  } else if (option == 6) {
    std::vector<double> avg(static_cast<size_t>(c.ny) * c.nz, 0.0);
    for (int i = 0; i < c.nx; ++i)
      if ((orgx + i * dx) > low && (orgx + i * dx) < high) {
        for (int k = 0; k < c.nz; ++k)
          for (int j = 0; j < c.ny; ++j) avg[static_cast<size_t>(j + c.ny * k)] = avg[static_cast<size_t>(j + c.ny * k)] + val(c, i, j, k);
        ++nlayers;
      }
    for (double& x : avg) x = x / nlayers;
    for (int j = 0; j < c.ny; ++j)
      for (int k = 0; k < c.nz; ++k) f += line3((orgy + j * dy) * b2a, (orgz + k * dz) * b2a, avg[static_cast<size_t>(j + c.ny * k)]);
  } else {
    std::vector<double> avg(static_cast<size_t>(c.nx) * c.nz, 0.0);
    for (int j = 0; j < c.ny; ++j)
      if ((orgy + j * dy) >= low && (orgy + j * dy) <= high) {  // option 7 uses >= / <= in the original
        for (int k = 0; k < c.nz; ++k)
          for (int i = 0; i < c.nx; ++i) avg[static_cast<size_t>(i + c.nx * k)] = avg[static_cast<size_t>(i + c.nx * k)] + val(c, i, j, k);
        ++nlayers;
      }
    for (double& x : avg) x = x / nlayers;
    for (int i = 0; i < c.nx; ++i)
      for (int k = 0; k < c.nz; ++k) f += line3((orgx + i * dx) * b2a, (orgz + k * dz) * b2a, avg[static_cast<size_t>(i + c.nx * k)]);
  }
  GridProcText out;
  out.report = " There are " + I(nlayers, 8) + " layers within the range\n";
  out.file = std::move(f);
  return out;
}

// ------------------------------------------------------------------------------------------------ 8, 9
GridProcText gridproc_plane_atoms(const Cube& c, const std::array<int, 3>& atoms, double tol, bool project) {
  for (int a : atoms)
    if (a < 1 || a > static_cast<int>(c.atoms.size())) throw std::invalid_argument("The atom indices are invalid");
  std::array<Content, 3> u;
  std::ostringstream rep;
  rep << " The coordinate (Angstrom) of the three atoms you inputted:\n";
  for (int t = 0; t < 3; ++t) {
    const Atom& a = c.atoms[static_cast<size_t>(atoms[static_cast<size_t>(t)] - 1)];
    u[static_cast<size_t>(t)] = {a.xyz_bohr[0], a.xyz_bohr[1], a.xyz_bohr[2], 0};
    rep << " Atom " << (t + 1) << "  x, y, z:" << fmt_F(a.xyz_bohr[0] * b2a, 12, 6) << fmt_F(a.xyz_bohr[1] * b2a, 12, 6)
        << fmt_F(a.xyz_bohr[2] * b2a, 12, 6) << "\n";
  }
  GridProcText out = doproject(c, u, tol, project);
  out.report = rep.str() + out.report;
  return out;
}

GridProcText gridproc_plane_points(const Cube& c, const std::array<Vec3, 3>& pts, double tol, bool project) {
  std::array<Content, 3> u;
  for (size_t t = 0; t < 3; ++t) u[t] = {pts[t][0] / b2a, pts[t][1] / b2a, pts[t][2] / b2a, 0};
  return doproject(c, u, tol, project);
}

// ------------------------------------------------------------------------------------------------ 10
GridProcText gridproc_value_range(const Cube& c, double low, double high) {
  if (low == high) {
    low = low - 0.03 * std::abs(low);
    high = high + 0.03 * std::abs(high);
  }
  GridProcText out;
  out.report = " Points with value within " + fmt_1PE(low, 13, 5, 2) + " and " + fmt_1PE(high, 13, 5, 2) + " will be outputted\n";
  std::string f;
  for (int k = 0; k < c.nz; ++k)
    for (int j = 0; j < c.ny; ++j)
      for (int i = 0; i < c.nx; ++i) {
        const double v = val(c, i, j, k);
        if (v >= low && v <= high) {
          const Vec3 p = gridxyz(c, i, j, k);
          f += pt_line(p[0] * b2a, p[1] * b2a, p[2] * b2a, v);
        }
      }
  out.file = std::move(f);
  return out;
}

// ------------------------------------------------------------------------------------------------ 11
GridProcText gridproc_calculate(Cube& c, int op, double value, const Cube* other, char variable) {
  const bool needs_file = op == 2 || op == 4 || op == 6 || op == 8 || op == 10 || op == 11 || op == 12 || op == 18 ||
                          op == 19 || op == 21 || op == 22;
  if (op < 0 || op > 22) throw std::invalid_argument("grid calculation option must be 0-22");
  if (needs_file) {
    if (!other) throw std::invalid_argument("this grid calculation needs a second grid");
    check_same_grid(c, *other);
  }
  Eigen::VectorXd& A = c.values;
  const Eigen::Index n = A.size();
  for (Eigen::Index q = 0; q < n; ++q) {
    double& a = A(q);
    const double b = needs_file ? other->values(q) : 0.0;
    switch (op) {
      case 1: a = a + value; break;
      case 3: a = a - value; break;
      case 5: a = a * value; break;
      case 7: a = a / value; break;
      case 9: a = std::pow(a, value); break;
      case 2: a = a + b; break;
      case 4: a = a - b; break;
      case 6: a = a * b; break;
      case 8: a = a / b; break;
      case 10: a = a * a + b * b; break;
      case 11: a = a * a - b * b; break;
      case 12: a = (a + b) / 2.0; break;
      case 19: a = a * b * std::min(std::abs(a), std::abs(b)) / std::max(std::abs(a), std::abs(b)); break;
      case 21: a = std::min(a, b); break;
      case 22: a = std::min(std::abs(a), std::abs(b)); break;
      case 18: a = a + value * b; break;
      case 13: a = std::abs(a); break;
      case 14: a = std::pow(10.0, a); break;
      case 15: a = std::log10(a); break;
      case 16: a = std::exp(a); break;
      case 17: a = std::log(a); break;
      default: break;
    }
  }
  if (op == 20) {
    if (variable != 'x' && variable != 'X' && variable != 'y' && variable != 'Y' && variable != 'z' && variable != 'Z')
      throw std::invalid_argument("variable must be X, Y or Z");
    for (int k = 0; k < c.nz; ++k)
      for (int j = 0; j < c.ny; ++j)
        for (int i = 0; i < c.nx; ++i) {
          const Vec3 p = gridxyz(c, i, j, k);
          double& a = val(c, i, j, k);
          if (variable == 'x' || variable == 'X') a = a * p[0];
          else if (variable == 'y' || variable == 'Y') a = a * p[1];
          else a = a * p[2];
        }
  }
  return {};
}

// ------------------------------------------------------------------------------------------------ 12
GridProcText gridproc_map_isosurface(const Cube& c, double value, double deviation, const Cube& other) {
  const double high = value + std::abs(value) * 0.01 * deviation;
  const double low = value - std::abs(value) * 0.01 * deviation;
  GridProcText out;
  out.report = " Value between " + fmt_1PE(low, 13, 5, 2) + " and " + fmt_1PE(high, 13, 5, 2) + " are regarded as isosurface points\n";
  check_same_grid(c, other);
  std::string f;
  for (int k = 0; k < c.nz; ++k)
    for (int j = 0; j < c.ny; ++j)
      for (int i = 0; i < c.nx; ++i) {
        const double v = val(c, i, j, k);
        if (v >= low && v <= high) {
          const Vec3 p = gridxyz(c, i, j, k);
          f += pt_line(p[0] * b2a, p[1] * b2a, p[2] * b2a, val(other, i, j, k));
        }
      }
  out.file = std::move(f);
  return out;
}

// ------------------------------------------------------------------------------------------------ 13
GridProcText gridproc_set_by_atom_distance(Cube& c, double vdwscale, double setval, const std::vector<int>& atoms) {
  check_atoms(c, atoms);
  const auto& vdwr = vdwr_bohr();
  const int na = static_cast<int>(atoms.size());
  for (int k = 0; k < c.nz; ++k)
    for (int j = 0; j < c.ny; ++j)
      for (int i = 0; i < c.nx; ++i) {
        const Vec3 p = gridxyz(c, i, j, k);
        if (vdwscale > 0) {
          for (int ind = 0; ind < na; ++ind) {
            const Atom& a = c.atoms[static_cast<size_t>(atoms[static_cast<size_t>(ind)] - 1)];
            const double r = vdwscale * vdwr.at(static_cast<size_t>(a.Z));
            if (dist2_atom(p, a) < r * r) break;  // near an atom of the list: unchanged
            if (ind == na - 1) val(c, i, j, k) = setval;
          }
        } else if (vdwscale < 0) {
          for (int ind = 0; ind < na; ++ind) {
            const Atom& a = c.atoms[static_cast<size_t>(atoms[static_cast<size_t>(ind)] - 1)];
            const double r = vdwscale * vdwr.at(static_cast<size_t>(a.Z));
            if (dist2_atom(p, a) < r * r) {
              val(c, i, j, k) = setval;
              break;
            }
          }
        }
      }
  GridProcText out;
  if (vdwscale > 0)
    out.report = " Done! The value of all points ouside" + fmt_F(std::abs(vdwscale), 10, 6) +
                 " times vdW radius of specified atoms have been set to" + fmt_E(setval, 16, 8) + "\n";
  if (vdwscale < 0)
    out.report = " Done! The value of all points inside" + fmt_F(std::abs(vdwscale), 10, 6) +
                 " times vdW radius of specified atoms have been set to" + fmt_E(setval, 16, 8) + "\n";
  return out;
}

// ------------------------------------------------------------------------------------------------ 14
GridProcText gridproc_set_outside_overlap(Cube& c, double vdwscale, double setval, const std::vector<int>& f1,
                                          const std::vector<int>& f2) {
  check_atoms(c, f1);
  check_atoms(c, f2);
  const auto& vdwr = vdwr_bohr();
  auto inside_any = [&](const Vec3& p, const std::vector<int>& list) {  // the loop with exit / final-cycle test
    for (size_t ind = 0; ind < list.size(); ++ind) {
      const Atom& a = c.atoms[static_cast<size_t>(list[ind] - 1)];
      const double r = vdwscale * vdwr.at(static_cast<size_t>(a.Z));
      if (dist2_atom(p, a) < r * r) return true;
    }
    return false;
  };
  for (int k = 0; k < c.nz; ++k)
    for (int j = 0; j < c.ny; ++j)
      for (int i = 0; i < c.nx; ++i) {
        const Vec3 p = gridxyz(c, i, j, k);
        if (!f1.empty() && !inside_any(p, f1)) {
          val(c, i, j, k) = setval;
        } else if (!f2.empty() && !inside_any(p, f2)) {
          val(c, i, j, k) = setval;
        }
      }
  GridProcText out;
  out.report = " Done! The value of all points outside overlap region of fragment 1 and 2 have been set to" + fmt_1PE(setval, 16, 8, 2) + "\n";
  return out;
}

// ------------------------------------------------------------------------------------------------ 15, 16
GridProcText gridproc_set_range(Cube& c, double low, double high, double setval) {
  GridProcText out;
  out.report = " If the value >= " + fmt_E(low, 15, 8) + " and <=" + fmt_E(high, 15, 8) + ", set it to what value?\n";
  for (Eigen::Index q = 0; q < c.values.size(); ++q)
    if (c.values(q) >= low && c.values(q) <= high) c.values(q) = setval;
  return out;
}

GridProcText gridproc_scale_range(Cube& c, double orglow, double orgup, double rnewlow, double rnewup) {
  if (orglow == 0.0 && orgup == 0.0) {
    orglow = c.values.minCoeff();
    orgup = c.values.maxCoeff();
  }
  Eigen::VectorXd& v = c.values;
  for (Eigen::Index q = 0; q < v.size(); ++q)
    if (v(q) > orgup) v(q) = orgup;
  for (Eigen::Index q = 0; q < v.size(); ++q)
    if (v(q) < orglow) v(q) = orglow;
  for (Eigen::Index q = 0; q < v.size(); ++q) v(q) = v(q) - orglow;
  const double ratiofac = (rnewup - rnewlow) / (orgup - orglow);
  for (Eigen::Index q = 0; q < v.size(); ++q) v(q) = v(q) * ratiofac;
  for (Eigen::Index q = 0; q < v.size(); ++q) v(q) = v(q) + rnewlow;
  return {};
}

// ------------------------------------------------------------------------------------------------ 17
GridProcText gridproc_statistics(const Cube& c, const GridStatOptions& o) {
  // gridmaxxyz / gridminxyz over the 8 vertices
  double rhighx = -999, rhighy = -999, rhighz = -999, rlowx = 999, rlowy = 999, rlowz = 999;
  for (int v = 1; v <= 8; ++v) {
    const Vec3 p = gridvertex(c, v);
    if (p[0] > rhighx) rhighx = p[0];
    if (p[1] > rhighy) rhighy = p[1];
    if (p[2] > rhighz) rhighz = p[2];
  }
  for (int v = 1; v <= 8; ++v) {
    const Vec3 p = gridvertex(c, v);
    if (p[0] < rlowx) rlowx = p[0];
    if (p[1] < rlowy) rlowy = p[1];
    if (p[2] < rlowz) rlowz = p[2];
  }
  double rlowv = c.values.minCoeff(), rhighv = c.values.maxCoeff();
  const int iregion = o.region;
  if (iregion < 0 || iregion > 3) throw std::invalid_argument("statistics region must be 0-3");
  if (iregion != 0 && o.value_range) {
    rlowv = o.value_range->first;
    rhighv = o.value_range->second;
  }
  // iregion 1: the original only reads the limits when the input contains "a" (the read then fails); numeric input
  // keeps the grid extent, so rectangle_angstrom is not applied.
  const double cylx1 = o.cylinder_end1_angstrom[0] / b2a, cyly1 = o.cylinder_end1_angstrom[1] / b2a,
               cylz1 = o.cylinder_end1_angstrom[2] / b2a;
  const double cylx2 = o.cylinder_end2_angstrom[0] / b2a, cyly2 = o.cylinder_end2_angstrom[1] / b2a,
               cylz2 = o.cylinder_end2_angstrom[2] / b2a;
  const double cylrad = o.cylinder_radius_angstrom / b2a;
  const double sphcenx = o.sphere_center_angstrom[0] / b2a, sphceny = o.sphere_center_angstrom[1] / b2a,
               sphcenz = o.sphere_center_angstrom[2] / b2a;
  const double sphrad = o.sphere_radius_angstrom / b2a;
  std::ostringstream rep;
  if (iregion == 0) {
    rep << " The geometry range for statistics\n";
    rep << " Lower and upper limit of X:" << fmt_F(rlowx, 14, 8) << fmt_F(rhighx, 14, 8) << " Bohr\n";
    rep << " Lower and upper limit of Y:" << fmt_F(rlowy, 14, 8) << fmt_F(rhighy, 14, 8) << " Bohr\n";
    rep << " Lower and upper limit of Z:" << fmt_F(rlowz, 14, 8) << fmt_F(rhighz, 14, 8) << " Bohr\n";
  }
  double maxv = val(c, 0, 0, 0), minv = maxv;
  Vec3 maxp = c.org, minp = c.org;
  double sumuppos = 0, sumupneg = 0, cenxpos = 0, cenypos = 0, cenzpos = 0, cenxneg = 0, cenyneg = 0, cenzneg = 0;
  long long igoodpointpos = 0, igoodpointneg = 0;
  double sumupsqrtot = 0;
  std::vector<char> cub_do(static_cast<size_t>(c.nx) * c.ny * c.nz, 0);
  for (int k = 0; k < c.nz; ++k)
    for (int j = 0; j < c.ny; ++j)
      for (int i = 0; i < c.nx; ++i) {
        const double valtmp = val(c, i, j, k);
        if (valtmp < rlowv || valtmp > rhighv) continue;
        const Vec3 p = gridxyz(c, i, j, k);
        const double tmpx = p[0], tmpy = p[1], tmpz = p[2];
        if (iregion == 1) {
          if (tmpx < rlowx || tmpx > rhighx) continue;
          if (tmpy < rlowy || tmpy > rhighy) continue;
          if (tmpz < rlowz || tmpz > rhighz) continue;
        } else if (iregion == 2) {
          // potlinedis -> pointprjline
          const double v12x = cylx2 - cylx1, v12y = cyly2 - cyly1, v12z = cylz2 - cylz1;
          const double t = (v12x * (tmpx - cylx1) + v12y * (tmpy - cyly1) + v12z * (tmpz - cylz1)) /
                           (v12x * v12x + v12y * v12y + v12z * v12z);
          const double prjx = cylx1 + t * v12x, prjy = cyly1 + t * v12y, prjz = cylz1 + t * v12z;
          const double rdist = std::sqrt((tmpx - prjx) * (tmpx - prjx) + (tmpy - prjy) * (tmpy - prjy) + (tmpz - prjz) * (tmpz - prjz));
          if (rdist > cylrad) continue;
          const double cenx = (cylx1 + cylx2) / 2, ceny = (cyly1 + cyly2) / 2, cenz = (cylz1 + cylz2) / 2;
          const double dirx = cylx1 - cylx2, diry = cyly1 - cyly2, dirz = cylz1 - cylz2;
          const double pleD = -dirx * cenx - diry * ceny - dirz * cenz;
          const double dist = std::abs(dirx * tmpx + diry * tmpy + dirz * tmpz + pleD) / std::sqrt(dirx * dirx + diry * diry + dirz * dirz);
          const double cyllength = std::sqrt(dirx * dirx + diry * diry + dirz * dirz);
          if (dist > cyllength / 2) continue;
        } else if (iregion == 3) {
          const double rdist = std::sqrt((tmpx - sphcenx) * (tmpx - sphcenx) + (tmpy - sphceny) * (tmpy - sphceny) +
                                         (tmpz - sphcenz) * (tmpz - sphcenz));
          if (rdist > sphrad) continue;
        }
        cub_do[idx(c, i, j, k)] = 1;
        if (valtmp > 0) {
          sumuppos = sumuppos + valtmp;
          cenxpos = cenxpos + tmpx * valtmp;
          cenypos = cenypos + tmpy * valtmp;
          cenzpos = cenzpos + tmpz * valtmp;
          ++igoodpointpos;
        } else if (valtmp < 0) {
          sumupneg = sumupneg + valtmp;
          cenxneg = cenxneg + tmpx * valtmp;
          cenyneg = cenyneg + tmpy * valtmp;
          cenzneg = cenzneg + tmpz * valtmp;
          ++igoodpointneg;
        }
        if (valtmp > maxv) {
          maxv = valtmp;
          maxp = p;
        }
        if (valtmp < minv) {
          minv = valtmp;
          minp = p;
        }
        sumupsqrtot = sumupsqrtot + valtmp * valtmp;
      }
  const double sumuptot = sumuppos + sumupneg;
  const double cenxtot = (cenxpos + cenxneg) / sumuptot, cenytot = (cenypos + cenyneg) / sumuptot,
               cenztot = (cenzpos + cenzneg) / sumuptot;
  cenxpos = cenxpos / sumuppos;
  cenypos = cenypos / sumuppos;
  cenzpos = cenzpos / sumuppos;
  cenxneg = cenxneg / sumupneg;
  cenyneg = cenyneg / sumupneg;
  cenzneg = cenzneg / sumupneg;
  const long long numpt = static_cast<long long>(c.nx) * c.ny * c.nz;
  const double dvol = calc_dvol(c);
  const double avgtot = sumuptot / static_cast<double>(numpt);
  double stddev = 0;
  for (int k = 0; k < c.nz; ++k)
    for (int j = 0; j < c.ny; ++j)
      for (int i = 0; i < c.nx; ++i)
        if (cub_do[idx(c, i, j, k)]) stddev = stddev + (val(c, i, j, k) - avgtot) * (val(c, i, j, k) - avgtot);
  stddev = std::sqrt(stddev / static_cast<double>(numpt));
  rep << " \n";
  rep << " The minimum value:" << fmt_E(minv, 16, 8) << " at" << fmt_F(minp[0], 12, 6) << fmt_F(minp[1], 12, 6) << fmt_F(minp[2], 12, 6) << " Bohr\n";
  rep << " The maximum value:" << fmt_E(maxv, 16, 8) << " at" << fmt_F(maxp[0], 12, 6) << fmt_F(maxp[1], 12, 6) << fmt_F(maxp[2], 12, 6) << " Bohr\n";
  rep << " Differential element:" << fmt_F(dvol, 15, 10) << " Bohr^3\n";
  rep << " Average value:" << fmt_E(avgtot, 16, 8) << "\n";
  rep << " Root mean square (RMS):" << fmt_E(std::sqrt(sumupsqrtot / static_cast<double>(numpt)), 16, 8) << "\n";
  rep << " Standard deviation:" << fmt_E(stddev, 16, 8) << "\n \n";
  rep << " Volume of positive value space:" << fmt_F(static_cast<double>(igoodpointpos) * dvol, 30, 10) << " Bohr^3\n";
  rep << " Volume of negative value space:" << fmt_F(static_cast<double>(igoodpointneg) * dvol, 30, 10) << " Bohr^3\n";
  rep << " Volume of all space:           " << fmt_F(static_cast<double>(igoodpointpos + igoodpointneg) * dvol, 30, 10) << " Bohr^3\n \n";
  rep << " Summing up positive values:" << fmt_F(sumuppos, 30, 10) << "\n";
  rep << " Summing up negative values:" << fmt_F(sumupneg, 30, 10) << "\n";
  rep << " Summing up all values:     " << fmt_F(sumuptot, 30, 10) << "\n \n";
  rep << " Integral of positive data:" << fmt_F(sumuppos * dvol, 30, 10) << "\n";
  rep << " Integral of negative data:" << fmt_F(sumupneg * dvol, 30, 10) << "\n";
  rep << " Integral of all data:     " << fmt_F(sumuptot * dvol, 30, 10) << "\n \n";
  rep << " X,Y,Z of barycenter (in Bohr)\n";
  rep << " Positive part:" << fmt_F(cenxpos, 20, 8) << fmt_F(cenypos, 20, 8) << fmt_F(cenzpos, 20, 8) << "\n";
  rep << " Negative part:" << fmt_F(cenxneg, 20, 8) << fmt_F(cenyneg, 20, 8) << fmt_F(cenzneg, 20, 8) << "\n";
  if (std::abs(sumuptot) > 0.001)
    rep << " Total:        " << fmt_F(cenxtot, 20, 8) << fmt_F(cenytot, 20, 8) << fmt_F(cenztot, 20, 8) << "\n";
  GridProcText out;
  out.report = rep.str();
  if (iregion != 0) {
    long long cnt = 0;
    for (char x : cub_do) cnt += x;
    std::string f = I(cnt, 12) + "\n \n";  // write(10,*) count(...); write(10,*)
    for (int k = 0; k < c.nz; ++k)
      for (int j = 0; j < c.ny; ++j)
        for (int i = 0; i < c.nx; ++i)
          if (cub_do[idx(c, i, j, k)]) {
            const Vec3 p = gridxyz(c, i, j, k);
            f += "   X" + fmt_F(p[0] * b2a, 12, 6) + fmt_F(p[1] * b2a, 12, 6) + fmt_F(p[2] * b2a, 12, 6) + "\n";
          }
    out.file = std::move(f);
  }
  return out;
}

// ------------------------------------------------------------------------------------------------ 18
double IntegralCurves::interpolate(int curve, double r) const {  // linintpol
  const std::vector<double>& v = curve == 1 ? integral : (curve == 2 ? local_integral : plane_average);
  if (curve < 1 || curve > 3) throw std::invalid_argument("curve must be 1, 2 or 3");
  const double mn = *std::min_element(position.begin(), position.end());
  const double mx = *std::max_element(position.begin(), position.end());
  if (r < mn) throw std::invalid_argument("Error: The inputted position is smaller than lower limit!");
  if (r > mx) throw std::invalid_argument("Error: The inputted position is larger than upper limit!");
  const size_t npt = position.size();
  if (r <= position[0]) return v[0];
  if (r >= position[npt - 1]) return v[npt - 1];
  size_t lowpt = 0, highpt = 0;
  for (size_t ipt = 0; ipt < npt; ++ipt) {
    if (position[ipt] < r) lowpt = ipt;
    else {
      highpt = ipt;
      break;
    }
  }
  const double der = (v[highpt] - v[lowpt]) / (position[highpt] - position[lowpt]);
  return v[lowpt] + der * (r - position[lowpt]);
}

IntegralCurves gridproc_integral_curves(const Cube& c, char dir, std::optional<std::pair<double, double>> range) {
  const auto& g1 = c.axes[0];
  const auto& g2 = c.axes[1];
  const auto& g3 = c.axes[2];
  if (!(g1[1] == 0 && g1[2] == 0) && !(g2[0] == 0 && g2[2] == 0) && !(g3[0] == 0 && g3[1] == 0))
    throw std::invalid_argument("Error: This function cannot be used for present grid.");
  int idir = 0;
  if (dir == 'X' || dir == 'x') idir = 1;
  if (dir == 'Y' || dir == 'y') idir = 2;
  if (dir == 'Z' || dir == 'z') idir = 3;
  auto dot = [](const Vec3& a, const Vec3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; };  // sum(a*b)
  if (idir == 1 && !(g1[1] == 0 && g1[2] == 0 && dot(g1, g2) == 0 && dot(g1, g3) == 0))
    throw std::invalid_argument(
        "Error: To integrate along X axis, grid vector 1 must be parallel to X axis and the other two should be in YZ plane. "
        "The present grid does not meet this condition");
  if (idir == 2 && !(g2[0] == 0 && g2[2] == 0 && dot(g2, g1) == 0 && dot(g2, g3) == 0))
    throw std::invalid_argument(
        "Error: To integrate along Y axis, grid vector 2 must be parallel to Y axis and the other two should be in XZ plane. "
        "The present grid does not meet this condition");
  if (idir == 3 && !(g3[0] == 0 && g3[1] == 0 && dot(g3, g1) == 0 && dot(g3, g2) == 0))
    throw std::invalid_argument(
        "Error: To integrate along Z axis, grid vector 3 must be parallel to Z axis and the other two should be in XY plane. "
        "The present grid does not meet this condition");
  if (idir == 0) throw std::invalid_argument("direction must be X, Y or Z");
  auto vec2area = [](const Vec3& a, const Vec3& b) {  // vecprod + norm
    const double x = a[1] * b[2] - a[2] * b[1];
    const double y = -(a[0] * b[2] - a[2] * b[0]);
    const double z = a[0] * b[1] - a[1] * b[0];
    return std::sqrt(x * x + y * y + z * z);
  };
  const Vec3& gv = idir == 1 ? g1 : (idir == 2 ? g2 : g3);
  const int n = idir == 1 ? c.nx : (idir == 2 ? c.ny : c.nz);
  const double org = c.org[static_cast<size_t>(idir - 1)];
  const double vlen = std::sqrt(gv[0] * gv[0] + gv[1] * gv[1] + gv[2] * gv[2]);
  IntegralCurves r;
  if (range) {
    r.low = range->first / b2a;
    r.high = range->second / b2a;
  } else {
    r.low = org;
    r.high = org + (n - 1) * vlen;
  }
  r.position.assign(static_cast<size_t>(n), 0.0);
  r.integral.assign(static_cast<size_t>(n), 0.0);
  r.local_integral.assign(static_cast<size_t>(n), 0.0);
  r.plane_average.assign(static_cast<size_t>(n), 0.0);
  const double area = idir == 1 ? vec2area(g2, g3) : (idir == 2 ? vec2area(g1, g3) : vec2area(g1, g2));
  const int nplane = idir == 1 ? c.ny * c.nz : (idir == 2 ? c.nx * c.nz : c.nx * c.ny);
  double tmpintval = 0;
  for (int t = 0; t < n; ++t) {
    r.position[static_cast<size_t>(t)] = org + t * vlen;
    if (r.position[static_cast<size_t>(t)] < r.low || r.position[static_cast<size_t>(t)] > r.high) continue;
    double s = 0;  // sum(cubmat(ix,:,:)) etc., column-major order of the section
    if (idir == 1) {
      for (int k = 0; k < c.nz; ++k)
        for (int j = 0; j < c.ny; ++j) s = s + val(c, t, j, k);
    } else if (idir == 2) {
      for (int k = 0; k < c.nz; ++k)
        for (int i = 0; i < c.nx; ++i) s = s + val(c, i, t, k);
    } else {
      for (int j = 0; j < c.ny; ++j)
        for (int i = 0; i < c.nx; ++i) s = s + val(c, i, j, t);
    }
    r.local_integral[static_cast<size_t>(t)] = s * area;
    r.plane_average[static_cast<size_t>(t)] = s / nplane;
    tmpintval = tmpintval + r.local_integral[static_cast<size_t>(t)] * vlen;
    r.integral[static_cast<size_t>(t)] = tmpintval;
  }
  auto mm = [](const std::vector<double>& v) {
    return fmt_E(*std::min_element(v.begin(), v.end()), 16, 8) + fmt_E(*std::max_element(v.begin(), v.end()), 16, 8);
  };
  r.report = " Minimum and maximum of plane-averaged curve:" + mm(r.plane_average) + "\n" +
             " Minimum and maximum of local integral curve:" + mm(r.local_integral) + "\n" +
             " Minimum and maximum of integral curve:      " + mm(r.integral) + "\n";
  auto exportc = [&](const std::vector<double>& v) {
    std::string f;
    for (int t = 0; t < n; ++t) {
      const double p = r.position[static_cast<size_t>(t)];
      if (p < r.low || p > r.high) continue;
      f += fmt_F(p, 14, 8) + fmt_F(p * b2a, 14, 8) + fmt_F(v[static_cast<size_t>(t)], 20, 10) + "\n";
    }
    return f;
  };
  r.intcurve_txt = exportc(r.integral);
  r.locintcurve_txt = exportc(r.local_integral);
  r.pleavgcurve_txt = exportc(r.plane_average);
  return r;
}

// ------------------------------------------------------------------------------------------------ 19
GridProcText gridproc_translate(Cube& c, double ta, double tb, double tc, bool wrap) {
  if (ta < 0) ta = ta + 1;
  if (tb < 0) tb = tb + 1;
  if (tc < 0) tc = tc + 1;
  std::ostringstream rep;
  double move[3] = {0, 0, 0};
  const char* ord[3] = {"1st", "2nd", "3rd"};
  const double tr[3] = {ta, tb, tc};
  const int n[3] = {c.nx, c.ny, c.nz};
  for (int ax = 0; ax < 3; ++ax) {
    const Eigen::VectorXd tmp = c.values;
    const int nmove = static_cast<int>(std::lround(tr[ax] * (n[ax] - 1)));  // nint
    rep << " Translate along the " << ord[ax] << " axis by" << I(nmove, 5) << " grids\n";
    if (nmove > 0) {
      for (int k = 0; k < c.nz; ++k)
        for (int j = 0; j < c.ny; ++j)
          for (int i = 0; i < c.nx; ++i) {
            int s[3] = {i, j, k};
            s[ax] = (s[ax] - nmove + n[ax]) % n[ax];
            val(c, i, j, k) = tmp(static_cast<Eigen::Index>(idx(c, s[0], s[1], s[2])));
          }
      for (int d = 0; d < 3; ++d) move[d] = move[d] + nmove * c.axes[static_cast<size_t>(ax)][static_cast<size_t>(d)];
    }
  }
  GridProcText out;
  if (move[0] == 0 && move[1] == 0 && move[2] == 0) {
    rep << " No translation is performed\n";
    out.report = rep.str();
    return out;
  }
  rep << " Translation vector:" << fmt_F(move[0] * b2a, 12, 6) << fmt_F(move[1] * b2a, 12, 6) << fmt_F(move[2] * b2a, 12, 6) << " Angstrom\n";
  for (Atom& a : c.atoms)
    for (int d = 0; d < 3; ++d) a.xyz_bohr[static_cast<size_t>(d)] = a.xyz_bohr[static_cast<size_t>(d)] + move[d];
  // ifPBC==0: grid2cellinfo (cellv = gridv*n), shift by -org, check_atom_outcell, optional PBCwrap_atoms, shift back
  detail::Mat3 A{};  // Amat(:,i) = cellv_i
  for (int col = 0; col < 3; ++col)
    for (int r = 0; r < 3; ++r) A[static_cast<size_t>(r)][static_cast<size_t>(col)] = c.axes[static_cast<size_t>(col)][static_cast<size_t>(r)] * n[col];
  const detail::Mat3 B = detail::invmat_3x3(A);
  for (Atom& a : c.atoms)
    for (int d = 0; d < 3; ++d) a.xyz_bohr[static_cast<size_t>(d)] = a.xyz_bohr[static_cast<size_t>(d)] - c.org[static_cast<size_t>(d)];
  auto cart2fract = [&](const Vec3& r) {
    Vec3 f;
    for (int i = 0; i < 3; ++i) {
      double s = 0;
      for (int j = 0; j < 3; ++j) s = s + B[static_cast<size_t>(i)][static_cast<size_t>(j)] * r[static_cast<size_t>(j)];
      f[static_cast<size_t>(i)] = s;
    }
    return f;
  };
  bool iout = false;
  for (const Atom& a : c.atoms) {
    const Vec3 f = cart2fract(a.xyz_bohr);
    if (f[0] > 1 || f[1] > 1 || f[2] > 1) iout = true;
  }
  if (iout) {
    rep << " \n There are atoms outside the box of grid data, do you want to wrap them into the box? (y/n)\n";
    if (wrap) {
      for (Atom& a : c.atoms) {
        Vec3 f = cart2fract(a.xyz_bohr);
        for (int d = 0; d < 3; ++d) {
          double& x = f[static_cast<size_t>(d)];
          if (x > 1) x = x - std::trunc(x);
          else if (x < 0) x = x + std::ceil(std::abs(x));
        }
        for (int i = 0; i < 3; ++i) {
          double s = 0;
          for (int j = 0; j < 3; ++j) s = s + A[static_cast<size_t>(i)][static_cast<size_t>(j)] * f[static_cast<size_t>(j)];
          a.xyz_bohr[static_cast<size_t>(i)] = s;
        }
      }
      rep << " Done!\n";
    }
  }
  for (Atom& a : c.atoms)
    for (int d = 0; d < 3; ++d) a.xyz_bohr[static_cast<size_t>(d)] = a.xyz_bohr[static_cast<size_t>(d)] + c.org[static_cast<size_t>(d)];
  out.report = rep.str();
  return out;
}

// ------------------------------------------------------------------------------------------------ 20
GridProcText gridproc_duplicate(Cube& c, int n1, int n2, int n3, bool atoms) {
  GridProcText out;
  if (n1 < 1 || n2 < 1 || n3 < 1) throw std::invalid_argument("number of duplicates must be >= 1");
  if (n1 == 1 && n2 == 1 && n3 == 1) {
    out.report = " No duplication is performed\n";
    return out;
  }
  Vec3 cell[3];  // grid2cellinfo with the original grid
  const int n0[3] = {c.nx, c.ny, c.nz};
  for (int r = 0; r < 3; ++r)
    for (int d = 0; d < 3; ++d) cell[r][static_cast<size_t>(d)] = c.axes[static_cast<size_t>(r)][static_cast<size_t>(d)] * n0[r];
  Cube old = c;
  c.nx = old.nx * n1;
  c.ny = old.ny * n2;
  c.nz = old.nz * n3;
  c.values.resize(static_cast<Eigen::Index>(c.nx) * c.ny * c.nz);
  for (int k = 0; k < c.nz; ++k)
    for (int j = 0; j < c.ny; ++j)
      for (int i = 0; i < c.nx; ++i) val(c, i, j, k) = val(old, i % old.nx, j % old.ny, k % old.nz);
  if (atoms) {  // const_supercell
    std::vector<Atom> sup;
    for (int i1 = 0; i1 < n1; ++i1)
      for (int i2 = 0; i2 < n2; ++i2)
        for (int i3 = 0; i3 < n3; ++i3) {
          Vec3 tv;
          for (int d = 0; d < 3; ++d)
            tv[static_cast<size_t>(d)] = i1 * cell[0][static_cast<size_t>(d)] + i2 * cell[1][static_cast<size_t>(d)] + i3 * cell[2][static_cast<size_t>(d)];
          for (Atom a : old.atoms) {
            for (int d = 0; d < 3; ++d) a.xyz_bohr[static_cast<size_t>(d)] = a.xyz_bohr[static_cast<size_t>(d)] + tv[static_cast<size_t>(d)];
            sup.push_back(a);
          }
        }
    c.atoms = std::move(sup);
  }
  return out;
}

}  // namespace openmtf

// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Basin analysis, main menu 17 (basin.f90). Ported routines and their source lines:
//   generatebasin_wrapper 665, generatebasin 877, elimlowvalatt 1120, detectinterbasgrd 1210, clusdegenatt 1243,
//   updaterealattprop 1448, setgridforbasin 1475, detectboxrho 1801, integratebasin 1927, basinorbcomp 2068,
//   atmpopinbasin 2259, multipolebasin 2308, LIDIbasin 2504, atmidx2attidx 2806, integratebasinmix 2839,
//   gengradmat 3898, HELP_HELV 3935, calc_att2atm 4030, genBOM 4081, outBOMAOM 4529, assignELFbasinlab 4592,
//   export_basinana_info 4948, load_basinana_info 4996; basinana menu items -6/-5/-4/-3/-2 (3-598).
// Isolated systems only (ifPBC = 0). Loops follow the single-thread order of the original.
#include "openmtf/basin.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <sstream>
#include <stdexcept>

extern "C" int LAPACKE_dsyev(int matrix_layout, char jobz, char uplo, int n, double* a, int lda, double* w);

#include "openmtf/density.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/errors.hpp"
#include "openmtf/intgrid.hpp"
#include "openmtf/geometry.hpp"
#include "pbc.hpp"
#include "openmtf/grids.hpp"
#include "openmtf/matrix_analysis.hpp"
#include "openmtf/point_report.hpp"
#include "openmtf/tables.hpp"
#include "openmtf/topology.hpp"

#include "showmat.hpp"
#include "fortran_fmt.hpp"
#include "linalg3.hpp"
#include "orbeval.hpp"

namespace openmtf {

namespace {

constexpr double kPi = 3.141592653589793;
constexpr double kB2A = 0.529177210903;

size_t U(long i) { return static_cast<size_t>(i); }
std::string F(double x, int w, int d) { return detail::fmt_F(x, w, d); }
std::string E(double x, int w, int d) { return detail::fmt_E(x, w, d); }
std::string I(long v, int w) {
  return detail::fmt_I(v, w);
}
std::string A2(std::string s) {
  s.resize(2, ' ');
  return s;
}
std::string trim(const std::string& s) {
  const size_t a = s.find_first_not_of(' ');
  if (a == std::string::npos) return "";
  return s.substr(a, s.find_last_not_of(' ') - a + 1);
}
/// Fortran Ew.dEe without scale factor (0.ddddE+eee).
std::string Ee(double x, int w, int d, int e) {
  std::string s;
  if (detail::fmt_nonfinite(x, w, s)) return s;
  if (x == 0) {
    s = "0." + std::string(static_cast<size_t>(d), '0') + "E+" + std::string(static_cast<size_t>(e), '0');
  } else {
    char buf[64];
    std::snprintf(buf, sizeof buf, "%.*e", d - 1, std::abs(x));  // d.ddd e±xx
    std::string m(buf);
    const size_t p = m.find('e');
    int ex = std::stoi(m.substr(p + 1)) + 1;
    std::string digits = m.substr(0, 1) + m.substr(2, p - 2);
    const std::string es = std::to_string(std::abs(ex));
    s = std::string(x < 0 ? "-" : "") + "0." + digits + "E" + (ex < 0 ? "-" : "+") +
        std::string(static_cast<size_t>(std::max(0, e - static_cast<int>(es.size()))), '0') + es;
  }
  if (s.size() > static_cast<size_t>(w)) return std::string(static_cast<size_t>(w), '*');
  return std::string(static_cast<size_t>(w) - s.size(), ' ') + s;
}

// setupmovevec (sub.f90:5594)
constexpr int V26[26][3] = {{1, 0, 0},   {-1, 0, 0}, {0, 1, 0},   {0, -1, 0},  {0, 0, 1},   {0, 0, -1},  {1, 1, 0},
                            {-1, 1, 0},  {-1, -1, 0}, {1, -1, 0}, {1, 0, 1},   {-1, 0, 1},  {-1, 0, -1}, {1, 0, -1},
                            {0, 1, 1},   {0, 1, -1}, {0, -1, -1}, {0, -1, 1},  {1, 1, 1},   {-1, 1, 1},  {-1, -1, 1},
                            {1, -1, 1},  {1, -1, -1}, {1, 1, -1}, {-1, 1, -1}, {-1, -1, -1}};

const std::vector<double>& table_bohr(const char* name) {
  static std::map<std::string, std::vector<double>> cache;
  auto it = cache.find(name);
  if (it != cache.end()) return it->second;
  std::vector<double> v(kNumElements + 1, 0.0);
  for (const auto& row : data_table(name)) {
    const int z = static_cast<int>(row.at(0));
    if (z >= 0 && z <= kNumElements) v[U(z)] = row.at(1) / kB2A;  // Multiwfn.f90:193-195 x=x/b2a
  }
  return cache.emplace(name, std::move(v)).first->second;
}

double vecang(double ax, double ay, double az, double bx, double by, double bz) {  // util.f90:142
  const double n1 = std::sqrt(ax * ax + ay * ay + az * az), n2 = std::sqrt(bx * bx + by * by + bz * bz);
  double c = (ax * bx + ay * by + az * bz) / n1 / n2;
  if (c > 1) c = 1;
  else if (c < -1) c = -1;
  return std::acos(c) / kPi * 180;
}

double xyz2angle(const Vec3& p1, const Vec3& p2, const Vec3& p3) {  // util.f90:265
  const double v1x = p1[0] - p2[0], v1y = p1[1] - p2[1], v1z = p1[2] - p2[2];
  const double v2x = p3[0] - p2[0], v2y = p3[1] - p2[1], v2z = p3[2] - p2[2];
  const double dot = v1x * v2x + v1y * v2y + v1z * v2z;
  const double n1 = std::sqrt(v1x * v1x + v1y * v1y + v1z * v1z), n2 = std::sqrt(v2x * v2x + v2y * v2y + v2z * v2z);
  double t = dot / (n1 * n2);
  if (t > 1) t = 1;
  if (t < -1) t = -1;
  return std::acos(t) / kPi * 180;
}

double xyz2dih_sign(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& d) {  // util.f90:287
  auto cross = [](const double u[3], const double v[3], double r[3]) {
    r[0] = u[1] * v[2] - u[2] * v[1];
    r[1] = u[2] * v[0] - u[0] * v[2];
    r[2] = u[0] * v[1] - u[1] * v[0];
  };
  const double v12[3] = {b[0] - a[0], b[1] - a[1], b[2] - a[2]};
  const double v23[3] = {c[0] - b[0], c[1] - b[1], c[2] - b[2]};
  const double v34[3] = {d[0] - c[0], d[1] - c[1], d[2] - c[2]};
  double p1[3], p2[3], t[3];
  cross(v12, v23, p1);
  cross(v23, v34, p2);
  double tmp = (p1[0] * p2[0] + p1[1] * p2[1] + p1[2] * p2[2]) /
               (std::sqrt(p1[0] * p1[0] + p1[1] * p1[1] + p1[2] * p1[2]) * std::sqrt(p2[0] * p2[0] + p2[1] * p2[1] + p2[2] * p2[2]));
  if (tmp > 1) tmp = 1;
  if (tmp < -1) tmp = -1;
  double r = std::acos(tmp) / kPi * 180;
  cross(p1, p2, t);
  if (t[0] * v23[0] + t[1] * v23[1] + t[2] * v23[2] < 0) r = -r;
  return r;
}

void pointprjline(const Vec3& p0, const Vec3& p1, const Vec3& p2, Vec3& prj) {  // util.f90:232
  const double vx = p2[0] - p1[0], vy = p2[1] - p1[1], vz = p2[2] - p1[2];
  const double t = (vx * (p0[0] - p1[0]) + vy * (p0[1] - p1[1]) + vz * (p0[2] - p1[2])) / (vx * vx + vy * vy + vz * vz);
  prj = {p1[0] + t * vx, p1[1] + t * vy, p1[2] + t * vz};
}

/// showmatgau(mat, label, semi, "f14.8", fid, formindex="5x,i5,4x" if idx5) (util.f90:2071)
std::string showmatgau(const Eigen::MatrixXd& m, const std::string& label, int semi, bool idx5) {
  return detail::showmatgau(m, label, semi, "f14.8", idx5);
}

/// arr2str_2 (util.f90:1064): "1,3-5,9"
std::string arr2str_2(const std::vector<int>& a) {
  if (a.empty()) return "";
  const int n = *std::max_element(a.begin(), a.end());
  std::vector<int> t(U(n + 2), 0);
  for (int v : a) t[U(v)] = 1;
  std::string s;
  for (int i = 0; i <= n; ++i) {
    if (!t[U(i)]) continue;
    if (!s.empty() && i >= 1 && t[U(i - 1)]) {
      if (i < n && t[U(i + 1)]) continue;
      bool mod = true;
      if (i - 2 >= 0 && !t[U(i - 2)]) mod = false;
      if (mod) s.back() = '-';
    }
    s += std::to_string(i);
    bool more = false;
    for (int k = i + 1; k <= n; ++k)
      if (t[U(k)]) more = true;
    if (more) s += ',';
  }
  return s;
}

/// outcube (fileIO.f90:7703) as text.
template <class Get>
std::string cube_text(const Wavefunction& w, int nx, int ny, int nz, const Vec3& org, const std::array<Vec3, 3>& gv, Get get) {
  std::string o;
  o.reserve(U(static_cast<long>(nx) * ny * nz * 14 + 1000));
  o += " Generated by Multiwfn\n";
  o += " Totally " + I(static_cast<long>(nx) * ny * nz, 12) + " grid points\n";
  o += I(std::max(1, w.natoms()), 5) + F(org[0], 12, 6) + F(org[1], 12, 6) + F(org[2], 12, 6) + "\n";
  const int n[3] = {nx, ny, nz};
  for (int r = 0; r < 3; ++r) o += I(n[r], 5) + F(gv[U(r)][0], 12, 6) + F(gv[U(r)][1], 12, 6) + F(gv[U(r)][2], 12, 6) + "\n";
  if (w.natoms() == 0) o += I(1, 5) + F(1.0, 12, 6) + F(0, 12, 6) + F(0, 12, 6) + F(0, 12, 6) + "\n";
  for (const Atom& a : w.atoms)
    o += I(a.Z, 5) + F(a.nuclear_charge, 12, 6) + F(a.xyz_bohr[0], 12, 6) + F(a.xyz_bohr[1], 12, 6) + F(a.xyz_bohr[2], 12, 6) + "\n";
  for (int i = 1; i <= nx; ++i)
    for (int j = 1; j <= ny; ++j)
      for (int k = 1; k <= nz; ++k) {
        o += detail::fmt_1PE(get(i, j, k), 14, 5, 3);
        if (k % 6 == 0 || k == nz) o += "\n";
      }
  return o;
}

double nedf_electrons(const Wavefunction& w) {
  double s = 0;
  for (int v : w.edf_core_electrons) s += v;
  return s;
}

const char* orbtypename(Spin s) {
  switch (s) {
    case Spin::AlphaBeta: return "Alpha&Beta";
    case Spin::Alpha: return "Alpha";
    default: return "Beta";
  }
}

/// Becke-type switching function of integratebasinmix / genBOM (nbeckeiter = 8): weight of the trust sphere.
double sphere_switch(double dist, double trustrad) {
  double tmps = dist - trustrad;
  if (tmps > 1) return 0;
  if (tmps < -1) return 1;
  for (int it = 1; it <= 8; ++it) tmps = 1.5 * (tmps) - 0.5 * (tmps * tmps * tmps);
  return 0.5 * (1 - tmps);
}

}  // namespace

// ================================================================================================== implementation
struct BasinImpl {
  using B = Basins;
  static size_t id(const B& b, int i, int j, int k) {  // 1-based Fortran indices
    return U(i - 1) + U(b.n_[0]) * (U(j - 1) + U(b.n_[1]) * U(k - 1));
  }
  static Vec3 xyz(const B& b, int i, int j, int k) {  // getgridxyz
    return {b.org_[0] + b.gv_[0][0] * (i - 1) + b.gv_[1][0] * (j - 1) + b.gv_[2][0] * (k - 1),
            b.org_[1] + b.gv_[0][1] * (i - 1) + b.gv_[1][1] * (j - 1) + b.gv_[2][1] * (k - 1),
            b.org_[2] + b.gv_[0][2] * (i - 1) + b.gv_[1][2] * (j - 1) + b.gv_[2][2] * (k - 1)};
  }
  static double dvol(const B& b) {  // calc_dvol: |detmat(gridv1 gridv2 gridv3 as columns)|
    detail::Mat3 m{};
    for (int r = 0; r < 3; ++r)
      for (int c = 0; c < 3; ++c) m[U(r)][U(c)] = b.gv_[U(c)][U(r)];
    return std::abs(detail::detmat3(m));
  }
  static EvalOptions eo(const B& b) {
    EvalOptions o;
    o.nthreads = b.nthreads_;
    return o;
  }
  // ixlow..ixup: 2..n-1 for isolated systems, 1..n for periodic ones (basin.f90:686)
  static bool pbc(const B& b) { return b.w_.cell.dims > 0; }
  template <class Fn>
  static void interior(const B& b, Fn fn) {
    const int lo = pbc(b) ? 1 : 2, d = pbc(b) ? 0 : 1;
    for (int k = lo; k <= b.n_[2] - d; ++k)
      for (int j = lo; j <= b.n_[1] - d; ++j)
        for (int i = lo; i <= b.n_[0] - d; ++i) fn(i, j, k);
  }
  /// PBCgrididx1/2/3 (PBC.f90:680): wrap a 1-based grid index into 1..n (single-precision float as the original)
  static int wrapidx(int i, int n) { return i - static_cast<int>(std::floor(static_cast<float>(i - 1) / static_cast<float>(n))) * n; }
  static std::vector<Vec3> interior_points(const B& b) {
    std::vector<Vec3> p;
    p.reserve(U(static_cast<long>(b.n_[0]) * b.n_[1] * b.n_[2]));
    interior(b, [&](int i, int j, int k) { p.push_back(xyz(b, i, j, k)); });
    return p;
  }

  // ---------------------------------------------------------------------------------------- setgridforbasin
  static std::string detectboxrho(const Wavefunction& w, double rhocrit, Vec3& org, Vec3& end) {
    const auto& vdwr = table_bohr("element_vdwr_tianlu");
    double ot[3] = {1e300, 1e300, 1e300}, et[3] = {-1e300, -1e300, -1e300};
    for (const Atom& a : w.atoms)
      for (int c = 0; c < 3; ++c) {
        ot[c] = std::min(ot[c], a.xyz_bohr[U(c)] - 1.0 * vdwr[U(a.Z)]);
        et[c] = std::max(et[c], a.xyz_bohr[U(c)] + 1.0 * vdwr[U(a.Z)]);
      }
    const double scanstp = 0.3;
    long ns[3];
    for (int c = 0; c < 3; ++c) ns[c] = std::lround((et[c] - ot[c]) / scanstp) + 1;
    // plane perpendicular to axis c at coordinate v; the two other axes are scanned
    auto any_above = [&](int c, double v) {
      const int a1 = c == 2 ? 0 : (c == 0 ? 1 : 0), a2 = c == 2 ? 1 : 2;
      std::vector<Vec3> pts;
      pts.reserve(U(ns[a1] * ns[a2]));
      for (long i = 1; i <= ns[a1]; ++i)
        for (long j = 1; j <= ns[a2]; ++j) {
          Vec3 p{};
          p[U(c)] = v;
          p[U(a1)] = ot[a1] + (i - 1) * scanstp;
          p[U(a2)] = ot[a2] + (j - 1) * scanstp;
          pts.push_back(p);
        }
      const Eigen::VectorXd r = evaluate(w, Func::Rho, pts);
      for (Eigen::Index q = 0; q < r.size(); ++q)
        if (r(q) > rhocrit) return true;
      return false;
    };
    // order of the original: z low, z high, x low, x high, y low, y high
    const int order[3] = {2, 0, 1};
    for (int c : order) {
      double lo = ot[c];
      while (any_above(c, lo)) lo = lo - 0.2;
      double hi = et[c];
      while (any_above(c, hi)) hi = hi + 0.2;
      org[U(c)] = lo;
      end[U(c)] = hi;
    }
    return " Detecting proper box size...\n";
  }

  /// setgridforbasin; sets the grid of b and returns the screen text.
  static std::string setgrid(B& b, const BasinGridSetup& g) {
    std::ostringstream o;
    const Wavefunction& w = b.w_;
    if (g.mode == 11) {  // setgrid_for_PBC(0.1D0,0), basin.f90:1717
      if (w.cell.dims == 0) throw std::invalid_argument("basin grid mode 11 needs a periodic system");
      const GridSpec gs = grid_pbc(w, 9, g.spacing, g.origin, g.lengths);
      b.org_ = gs.org;
      b.gv_ = gs.gv;
      b.n_ = {gs.nx, gs.ny, gs.nz};
      b.dx_ = gs.gv[0][0];
      b.dy_ = gs.gv[1][1];
      b.dz_ = gs.gv[2][2];
      const Vec3 e = xyz(b, gs.nx, gs.ny, gs.nz);  // getgridend
      o << " Coordinate of origin in X,Y,Z is   " << F(b.org_[0], 12, 6) << F(b.org_[1], 12, 6) << F(b.org_[2], 12, 6) << " Bohr\n";
      o << " Coordinate of end point in X,Y,Z is" << F(e[0], 12, 6) << F(e[1], 12, 6) << F(e[2], 12, 6) << " Bohr\n";
      for (int v = 0; v < 3; ++v) {
        const Vec3& gvv = b.gv_[U(v)];
        o << " Grid vector " << v + 1 << " in X,Y,Z is" << F(gvv[0], 10, 6) << F(gvv[1], 10, 6) << F(gvv[2], 10, 6) << " Bohr, norm:"
          << F(std::sqrt(gvv[0] * gvv[0] + gvv[1] * gvv[1] + gvv[2] * gvv[2]), 10, 6) << "\n";
      }
      o << " Number of points in three directions is" << I(gs.nx, 5) << I(gs.ny, 5) << I(gs.nz, 5) << "  Total:"
        << I(static_cast<long>(gs.nx) * gs.ny * gs.nz, 12) << "\n";
      return o.str();
    }
    Vec3 org{}, end{};
    if (g.extension == 1 || g.extension == 2) {
      const auto& vdwr = table_bohr("element_vdwr_tianlu");
      for (int c = 0; c < 3; ++c) {
        double lo = 1e300, hi = -1e300;
        for (const Atom& a : w.atoms) {
          const double r = g.extension == 1 ? g.ext_distance : g.ext_scale * vdwr[U(a.Z)];
          lo = std::min(lo, a.xyz_bohr[U(c)] - r);
          hi = std::max(hi, a.xyz_bohr[U(c)] + r);
        }
        org[U(c)] = lo;
        end[U(c)] = hi;
      }
    }
    const int mode = g.mode;
    if (mode >= 1 && mode <= 6 && g.extension == 3) o << detectboxrho(w, g.rho_iso, org, end);
    double len[3] = {end[0] - org[0], end[1] - org[1], end[2] - org[2]};
    double dx = 0, dy = 0, dz = 0;
    int nx = 0, ny = 0, nz = 0;
    if (mode >= 1 && mode <= 5) {
      static const double q[5] = {0.2, 0.1, 0.06, 0.04, 0};
      dx = mode == 5 ? g.spacing : q[mode - 1];
      dy = dx;
      dz = dx;
      nx = static_cast<int>(std::lround(len[0] / dx)) + 1;
      ny = static_cast<int>(std::lround(len[1] / dy)) + 1;
      nz = static_cast<int>(std::lround(len[2] / dz)) + 1;
    } else if (mode == 6) {
      nx = g.n[0];
      ny = g.n[1];
      nz = g.n[2];
      dx = len[0] / (nx - 1);
      dy = len[1] / (ny - 1);
      dz = len[2] / (nz - 1);
    } else if (mode == 7) {
      org = g.origin;
      dx = g.step[0];
      dy = g.step[1];
      dz = g.step[2];
      nx = g.n[0];
      ny = g.n[1];
      nz = g.n[2];
    } else if (mode == 8) {
      dx = g.spacing;
      dy = dx;
      dz = dx;
      for (int c = 0; c < 3; ++c) {
        len[c] = g.lengths[U(c)];
        org[U(c)] = g.center[U(c)] - len[c] / 2.0;
        end[U(c)] = org[U(c)] + len[c];
      }
      nx = static_cast<int>(std::lround(len[0] / dx)) + 1;
      ny = static_cast<int>(std::lround(len[1] / dy)) + 1;
      nz = static_cast<int>(std::lround(len[2] / dz)) + 1;
    } else {
      throw std::invalid_argument("basin grid mode must be 1-8");
    }
    if (mode >= 1 && mode <= 6) {  // make the grid symmetric to Cartesian planes the system is symmetric to
      const double d[3] = {dx, dy, dz};
      const int nn[3] = {nx, ny, nz};
      for (int c = 0; c < 3; ++c) {
        if (std::abs(org[U(c)] + end[U(c)]) < 0.05) {
          double dmin = 1e10;
          for (int i = 1; i <= nn[c]; ++i) {
            const double r = org[U(c)] + (i - 1) * d[c];
            if (r >= 0 && r < dmin) dmin = r;
          }
          org[U(c)] = org[U(c)] + (d[c] / 2.0 - dmin);
        }
      }
    }
    b.org_ = org;
    b.gv_ = {Vec3{dx, 0, 0}, Vec3{0, dy, 0}, Vec3{0, 0, dz}};
    b.n_ = {nx, ny, nz};
    b.dx_ = dx;
    b.dy_ = dy;
    b.dz_ = dz;
    const Vec3 e = xyz(b, nx, ny, nz);  // getgridend
    o << " Coordinate of origin in X,Y,Z is   " << F(org[0], 12, 6) << F(org[1], 12, 6) << F(org[2], 12, 6) << " Bohr\n";
    o << " Coordinate of end point in X,Y,Z is" << F(e[0], 12, 6) << F(e[1], 12, 6) << F(e[2], 12, 6) << " Bohr\n";
    o << " Grid spacing in X,Y,Z is" << F(dx, 12, 6) << F(dy, 12, 6) << F(dz, 12, 6) << " Bohr\n";
    o << " Number of points in X,Y,Z is" << I(nx, 5) << I(ny, 5) << I(nz, 5) << "   Total:" << I(static_cast<long>(nx) * ny * nz, 12)
      << "\n";
    return o.str();
  }

  // ---------------------------------------------------------------------------------------- generatebasin
  static std::string generatebasin(B& b, const std::vector<char>& posneg, int igridmethod) {
    std::ostringstream o;
    const int nx = b.n_[0], ny = b.n_[1], nz = b.n_[2];
    std::vector<int>& gb = b.gridbas_;
    const Eigen::VectorXd& cub = b.cub_;
    double len26[26];
    for (int m = 0; m < 26; ++m) {
      double v[3];
      for (int c = 0; c < 3; ++c)
        v[c] = V26[m][0] * b.gv_[0][U(c)] + V26[m][1] * b.gv_[1][U(c)] + V26[m][2] * b.gv_[2][U(c)];
      len26[m] = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
    }
    b.attgrid_.clear();
    o << "   Attractor       X,Y,Z coordinate (Angstrom)                Value\n";
    const int nmaxtrj = 3000;
    const int nsteplimit = std::min(nmaxtrj, static_cast<int>(std::lround(std::sqrt(static_cast<double>(nx * nx + ny * ny + nz * nz)) * 2)));
    const int nstepdiscorr = static_cast<int>(std::lround(nsteplimit / 2.0));
    const int ntime = igridmethod == 3 ? 2 : 1;
    const double dx = b.dx_, dy = b.dy_, dz = b.dz_;
    std::vector<std::array<int, 3>> trj(U(nmaxtrj));
    const bool per = pbc(b);
    // grid index with PBCgrididx applied for periodic systems (basin.f90:927 etc.)
    auto at = [&](int i, int j, int k) {
      if (per) i = wrapidx(i, nx), j = wrapidx(j, ny), k = wrapidx(k, nz);
      return id(b, i, j, k);
    };
    const int lo = per ? 1 : 2, d = per ? 0 : 1;
    for (int itime = 1; itime <= ntime; ++itime) {
      for (int iz = lo; iz <= nz - d; ++iz)
        for (int iy = lo; iy <= ny - d; ++iy)
          for (int ix = lo; ix <= nx - d; ++ix) {
            if (itime == 1) {
              if (gb[at(ix, iy, iz)] != 0) continue;
            } else {
              if (!b.interbas_[at(ix, iy, iz)]) continue;
              if (gb[at(ix, iy, iz)] <= 0) continue;
            }
            int ntrj = 0;
            int ox = ix, oy = iy, oz = iz;
            double corrx = 0, corry = 0, corrz = 0;
            auto assign_trj = [&](int v) {
              for (int t = 0; t < ntrj; ++t) gb[at(trj[U(t)][0], trj[U(t)][1], trj[U(t)][2])] = v;
            };
            while (true) {
              ++ntrj;
              if (ntrj > nsteplimit) break;
              trj[U(ntrj - 1)] = {ox, oy, oz};
              const double valnow = cub(static_cast<Eigen::Index>(at(ox, oy, oz)));
              int igradmax = 0;
              double gradmax = 0;
              for (int m = 0; m < 26; ++m) {
                const double gt = (cub(static_cast<Eigen::Index>(at(ox + V26[m][0], oy + V26[m][1], oz + V26[m][2]))) - valnow) / len26[m];
                if (m == 0 || gt > gradmax) {
                  igradmax = m;
                  gradmax = gt;
                }
              }
              if (gradmax <= 0) {  // attractor
                if (valnow == 0) break;
                const int numatt = static_cast<int>(b.attgrid_.size());
                int iatt;
                bool found = false;
                for (iatt = 1; iatt <= numatt; ++iatt) {
                  const auto& ag = b.attgrid_[U(iatt - 1)];
                  if (ox == ag[0] && oy == ag[1] && oz == ag[2]) {
                    if (itime == 1) assign_trj(iatt);
                    else gb[at(ix, iy, iz)] = iatt;
                    found = true;
                    break;
                  }
                  bool nb = false;
                  for (int m = 0; m < 26; ++m) {
                    int tx = ox + V26[m][0], ty = oy + V26[m][1], tz = oz + V26[m][2];
                    if (per) tx = wrapidx(tx, nx), ty = wrapidx(ty, ny), tz = wrapidx(tz, nz);
                    if (tx == ag[0] && ty == ag[1] && tz == ag[2]) {
                      nb = true;
                      break;
                    }
                  }
                  if (nb) {
                    if (itime == 1) assign_trj(iatt);
                    else gb[at(ix, iy, iz)] = iatt;
                    found = true;
                    break;
                  }
                }
                if (!found) {
                  if (itime == 1) {
                    b.attgrid_.push_back({ox, oy, oz});
                    assign_trj(numatt + 1);
                    const Vec3 r = xyz(b, ox, oy, oz);
                    const double v = posneg[at(ox, oy, oz)] ? cub(static_cast<Eigen::Index>(at(ox, oy, oz)))
                                                            : -cub(static_cast<Eigen::Index>(at(ox, oy, oz)));
                    o << I(numatt + 1, 8) << F(r[0] * kB2A, 14, 8) << F(r[1] * kB2A, 14, 8) << F(r[2] * kB2A, 14, 8) << F(v, 20, 8)
                      << "\n";
                  } else {
                    o << " Warning: Found new attractor at refining process!\n";
                  }
                }
                break;
              }
              if (igridmethod == 1) {  // on-grid
                ox += V26[igradmax][0];
                oy += V26[igradmax][1];
                oz += V26[igradmax][2];
                if (per) ox = wrapidx(ox, nx), oy = wrapidx(oy, ny), oz = wrapidx(oz, nz);
                const int idt = gb[at(ox, oy, oz)];
                if (idt > 0) {
                  assign_trj(idt);
                  break;
                }
              } else {  // near-grid
                if (ntrj < nstepdiscorr && (std::abs(corrx) > (dx / 2.0) || std::abs(corry) > (dy / 2.0) || std::abs(corrz) > (dz / 2.0))) {
                  if (std::abs(corrx) > (dx / 2.0)) {
                    const int ic = static_cast<int>(std::lround(corrx / std::abs(corrx)));
                    ox = wrapidx(ox + ic, nx);  // PBCgrididx1, unconditional (identity within 1..nx)
                    corrx = corrx - ic * dx;
                  }
                  if (std::abs(corry) > (dy / 2.0)) {
                    const int ic = static_cast<int>(std::lround(corry / std::abs(corry)));
                    oy = wrapidx(oy + ic, ny);
                    corry = corry - ic * dy;
                  }
                  if (std::abs(corrz) > (dz / 2.0)) {
                    const int ic = static_cast<int>(std::lround(corrz / std::abs(corrz)));
                    oz = wrapidx(oz + ic, nz);
                    corrz = corrz - ic * dz;
                  }
                } else {
                  const double gx = (cub(static_cast<Eigen::Index>(at(ox + 1, oy, oz))) - cub(static_cast<Eigen::Index>(at(ox - 1, oy, oz)))) / (2 * dx);
                  const double gy = (cub(static_cast<Eigen::Index>(at(ox, oy + 1, oz))) - cub(static_cast<Eigen::Index>(at(ox, oy - 1, oz)))) / (2 * dy);
                  const double gz = (cub(static_cast<Eigen::Index>(at(ox, oy, oz + 1))) - cub(static_cast<Eigen::Index>(at(ox, oy, oz - 1)))) / (2 * dz);
                  double scl = dx / std::abs(gx);
                  const double s2 = dy / std::abs(gy), s3 = dz / std::abs(gz);
                  if (s2 < scl) scl = s2;
                  if (s3 < scl) scl = s3;
                  corrx = corrx + gx * scl - V26[igradmax][0] * dx;
                  corry = corry + gy * scl - V26[igradmax][1] * dy;
                  corrz = corrz + gz * scl - V26[igradmax][2] * dz;
                  ox += V26[igradmax][0];
                  oy += V26[igradmax][1];
                  oz += V26[igradmax][2];
                  if (per) ox = wrapidx(ox, nx), oy = wrapidx(oy, ny), oz = wrapidx(oz, nz);
                }
                const int idt = gb[at(ox, oy, oz)];
                if (idt > 0 && (itime == 1 || (itime == 2 && ntrj > 60))) {
                  int m;
                  for (m = 0; m < 26; ++m)
                    if (gb[at(ox + V26[m][0], oy + V26[m][1], oz + V26[m][2])] != idt) break;
                  if (m == 26) {
                    if (itime == 1) assign_trj(idt);
                    else gb[at(ix, iy, iz)] = idt;
                    break;
                  }
                }
              }
              if (!per && (ox == 1 || ox == nx || oy == 1 || oy == ny || oz == 1 || oz == nz)) {
                assign_trj(-1);
                break;
              }
            }
          }
      if (igridmethod == 3 && itime == 1) {
        o << " Detecting boundary grids...\n";
        detect_interbasin(b);
        long nb = 0;
        for (char c : b.interbas_) nb += c ? 1 : 0;
        o << " There are" << I(nb, 12) << " grids at basin boundary\n";
        o << " Refining basin boundary...\n";
      }
    }
    return o.str();
  }

  static void detect_interbasin(B& b) {  // detectinterbasgrd(6)
    b.interbas_.assign(b.gridbas_.size(), 0);
    interior(b, [&](int i, int j, int k) {
      const int now = b.gridbas_[id(b, i, j, k)];
      for (int m = 0; m < 6; ++m) {
        const int mv = b.gridbas_[id(b, wrapidx(i + V26[m][0], b.n_[0]), wrapidx(j + V26[m][1], b.n_[1]), wrapidx(k + V26[m][2], b.n_[2]))];
        if (mv != now && mv != -2) {
          b.interbas_[id(b, i, j, k)] = 1;
          break;
        }
      }
    });
  }

  static std::string elimlowvalatt(B& b, int imode) {
    if (imode == 1) return "";
    const int numatt = static_cast<int>(b.attgrid_.size());
    std::vector<int> type(U(numatt + 1), 0), high;
    for (int a = 1; a <= numatt; ++a) {
      const auto& g = b.attgrid_[U(a - 1)];
      if (std::abs(b.cub_(static_cast<Eigen::Index>(id(b, g[0], g[1], g[2])))) >= 1e-5) {
        high.push_back(a);
        type[U(a)] = 1;
      }
    }
    const int nlow = numatt - static_cast<int>(high.size());
    if (imode == 2) {
      interior(b, [&](int i, int j, int k) {
        int& v = b.gridbas_[id(b, i, j, k)];
        if (v > 0 && type[U(v)] == 0) v = 0;
      });
    } else if (imode == 3) {
      interior(b, [&](int i, int j, int k) {
        int& v = b.gridbas_[id(b, i, j, k)];
        if (v > 0 && type[U(v)] == 0) {
          const Vec3 r = xyz(b, i, j, k);
          double best = 1e20;
          int ib = 0;
          for (int a = 1; a <= numatt; ++a) {
            if (type[U(a)] != 1) continue;
            const auto& g = b.attgrid_[U(a - 1)];
            const Vec3 ra = xyz(b, g[0], g[1], g[2]);
            const double d2 = (ra[0] - r[0]) * (ra[0] - r[0]) + (ra[1] - r[1]) * (ra[1] - r[1]) + (ra[2] - r[2]) * (ra[2] - r[2]);
            if (d2 < best) {
              ib = a;
              best = d2;
            }
          }
          v = ib;
        }
      });
    }
    std::vector<int> conv(U(numatt + 3), -3);  // att2att(-2:numatt) at offset 2
    conv[0] = -2;
    conv[1] = -1;
    conv[2] = 0;
    int cnt = 0;
    for (int a = 1; a <= numatt; ++a)
      if (type[U(a)] != 0) conv[U(a + 2)] = ++cnt;
    std::vector<std::array<int, 3>> ng;
    for (int a : high) ng.push_back(b.attgrid_[U(a - 1)]);
    b.attgrid_ = ng;
    interior(b, [&](int i, int j, int k) {
      int& v = b.gridbas_[id(b, i, j, k)];
      v = conv[U(v + 2)];
    });
    return I(nlow, 6) + " insignificant attractors have been eliminated\n";
  }

  static void update_realatt(B& b, int numrealatt) {  // updaterealattprop
    const int numatt = static_cast<int>(b.attxyz_.size());
    b.realatt_.assign(U(numrealatt), Vec3{0, 0, 0});
    b.realattval_.assign(U(numrealatt), 0.0);
    b.realtable_.assign(U(numrealatt), {});
    for (int a = 1; a <= numatt; ++a) {
      const int r = b.attconv_[U(a)];
      b.realtable_[U(r - 1)].push_back(a);
      for (int c = 0; c < 3; ++c) b.realatt_[U(r - 1)][U(c)] = b.realatt_[U(r - 1)][U(c)] + b.attxyz_[U(a - 1)][U(c)];
      b.realattval_[U(r - 1)] = b.realattval_[U(r - 1)] + b.attval_[U(a - 1)];
    }
    for (int r = 0; r < numrealatt; ++r) {
      const double n = static_cast<double>(b.realtable_[U(r)].size());
      b.realattval_[U(r)] = b.realattval_[U(r)] / n;
      for (int c = 0; c < 3; ++c) b.realatt_[U(r)][U(c)] = b.realatt_[U(r)][U(c)] / n;
    }
  }

  /// Renumber attconv (values = representative indices) to contiguous real attractors (clusdegenatt label 2).
  static int renumber(B& b) {
    const int numatt = static_cast<int>(b.attxyz_.size());
    int nreal = 0;
    std::vector<char> pass(U(numatt + 1), 0);
    for (int a = 1; a <= numatt; ++a) {
      if (pass[U(a)]) continue;
      ++nreal;
      const int des = b.attconv_[U(a)];
      for (int c = a; c <= numatt; ++c)
        if (b.attconv_[U(c)] == des) {
          pass[U(c)] = 1;
          b.attconv_[U(c)] = nreal;
        }
    }
    return nreal;
  }

  static std::string clusdegenatt(B& b) {  // imode = 0
    std::ostringstream o;
    const int numatt = static_cast<int>(b.attxyz_.size());
    const double distcrit = b.mergeattdist * std::sqrt(b.dx_ * b.dx_ + b.dy_ * b.dy_ + b.dz_ * b.dz_);
    b.attconv_.assign(U(numatt + 1), 0);
    for (int a = 1; a <= numatt; ++a) b.attconv_[U(a)] = a;
    Eigen::MatrixXd dis = Eigen::MatrixXd::Zero(numatt, numatt), val = Eigen::MatrixXd::Zero(numatt, numatt);
    bool refined = false;
    for (int i = 0; i < numatt; ++i)
      for (int j = i + 1; j < numatt; ++j) {
        const Vec3& p = b.attxyz_[U(i)];
        const Vec3& q = b.attxyz_[U(j)];
        const double d = pbc(b) ? nearest_dist(b.w_.cell, pbc_flags(b.w_.cell), p, q)  // basin.f90:1274
                                : std::sqrt((p[0] - q[0]) * (p[0] - q[0]) + (p[1] - q[1]) * (p[1] - q[1]) + (p[2] - q[2]) * (p[2] - q[2]));
        dis(i, j) = d;
        const double vd = std::abs((b.attval_[U(i)] - b.attval_[U(j)]) / b.attval_[U(i)]);
        val(i, j) = vd;
        if (vd < b.valcritclus && d < distcrit) refined = true;
      }
    const Eigen::MatrixXd dt = dis.transpose(), vt = val.transpose();
    dis = dis + dt;
    val = val + vt;
    for (int i = 0; i < numatt; ++i) {
      dis(i, i) = dis(i, i) / 2;
      val(i, i) = val(i, i) / 2;
    }
    if (!refined) {
      update_realatt(b, numatt);
      return "";
    }
    o << " Degenerate attractors detected, clustering them...\n";
    o << " Criterion for clustering: Interval <" << F(distcrit, 8, 5) << " Bohr, value difference <" << F(b.valcritclus * 100, 8, 5)
      << "%\n";
    std::vector<char> pass(U(numatt + 1), 0);
    for (int ia = 1; ia <= numatt; ++ia) {
      if (pass[U(ia)]) continue;
      int nnb = 0;
      for (int j = 0; j < numatt; ++j)
        if (dis(ia - 1, j) < distcrit) ++nnb;
      if (nnb == 1) continue;
      std::vector<int> ele;  // eleatt (1-based attractor indices)
      for (int ja = ia; ja <= numatt; ++ja)
        if (val(ia - 1, ja - 1) < b.valcritclus) {
          ele.push_back(ja);
          pass[U(ja)] = 1;
        }
      const int nele = static_cast<int>(ele.size());
      if (nele == 1) continue;
      std::vector<std::vector<int>> clu(U(nele));  // element indices 1..nele
      for (int c = 0; c < nele; ++c) clu[U(c)] = {c + 1};
      while (true) {
        bool merged = false;
        for (int ic = 1; ic <= nele; ++ic) {
          if (clu[U(ic - 1)].empty()) continue;
          double shortmax = 9999999.0;
          int ish = 0;
          for (int jc = ic + 1; jc <= nele; ++jc) {
            if (clu[U(jc - 1)].empty()) continue;
            double s = 9999999.0;
            for (int ie : clu[U(ic - 1)])
              for (int je : clu[U(jc - 1)]) {
                const double d = dis(ele[U(ie - 1)] - 1, ele[U(je - 1)] - 1);
                if (d < s) s = d;
              }
            if (s < shortmax) {
              shortmax = s;
              ish = jc;
            }
          }
          if (shortmax < distcrit) {
            merged = true;
            auto& dst = clu[U(ic - 1)];
            dst.insert(dst.end(), clu[U(ish - 1)].begin(), clu[U(ish - 1)].end());
            clu[U(ish - 1)].clear();
          }
        }
        if (!merged) break;
      }
      for (int ic = 1; ic <= nele; ++ic) {
        if (clu[U(ic - 1)].empty()) continue;
        for (int e : clu[U(ic - 1)]) b.attconv_[U(ele[U(e - 1)])] = ele[U(ic - 1)];
      }
    }
    const int nreal = renumber(b);
    update_realatt(b, nreal);
    interior(b, [&](int i, int j, int k) {
      int& v = b.gridbas_[id(b, i, j, k)];
      if (v > 0) v = b.attconv_[U(v)];
    });
    o << " The attractors after clustering:\n";
    o << "    Index      Average X,Y,Z coordinate (Angstrom)               Value\n";
    for (int r = 0; r < nreal; ++r)
      o << I(r + 1, 8) << F(b.realatt_[U(r)][0] * kB2A, 15, 8) << F(b.realatt_[U(r)][1] * kB2A, 15, 8)
        << F(b.realatt_[U(r)][2] * kB2A, 15, 8) << F(b.realattval_[U(r)], 20, 8) << "\n";
    return o.str();
  }

  /// generatebasin_wrapper after the grid data are in cub_ (both imode 1 and 2).
  static std::string wrapper(B& b, int igridmethod) {
    std::ostringstream o;
    const size_t np = b.gridbas_.size() ? b.gridbas_.size() : U(static_cast<long>(b.n_[0]) * b.n_[1] * b.n_[2]);
    std::vector<char> posneg(np, 1);
    bool allpos = true;
    for (Eigen::Index q = 0; q < b.cub_.size(); ++q)
      if (!(b.cub_(q) >= 0)) allpos = false;
    if (allpos && b.locate_minima) {
      o << " \n Note: Since \"ibasinlocmin\" in settings.ini has been set to 1, and all grid data have non-negative value, minima "
           "(repulsors) rather than maxima (attractors) will be located. The attractors reported subsequently in fact correspond "
           "to minima\n";
      b.cub_ = -b.cub_;
      std::fill(posneg.begin(), posneg.end(), 0);
    } else {
      for (Eigen::Index q = 0; q < b.cub_.size(); ++q)
        if (b.cub_(q) < 0) {
          posneg[U(q)] = 0;
          b.cub_(q) = -b.cub_(q);
        }
    }
    const int nx = b.n_[0], ny = b.n_[1], nz = b.n_[2];
    b.gridbas_.assign(np, 0);
    if (!pbc(b))  // box-boundary label -2, isolated systems only (basin.f90:783)
      for (int k = 1; k <= nz; ++k)
        for (int j = 1; j <= ny; ++j)
          for (int i = 1; i <= nx; ++i)
            if (i == 1 || i == nx || j == 1 || j == ny || k == 1 || k == nz) b.gridbas_[id(b, i, j, k)] = -2;
    b.interbas_.assign(np, 0);
    o << " \n Generating basins, please wait...\n";
    o << generatebasin(b, posneg, igridmethod);
    long nun = 0, nbd = 0;
    interior(b, [&](int i, int j, int k) {
      const int v = b.gridbas_[id(b, i, j, k)];
      if (v == 0) ++nun;
      if (v == -1) ++nbd;
    });
    o << " The number of unassigned grids:" << I(nun, 12) << "\n";
    o << " The number of grids travelled to box boundary:" << I(nbd, 12) << "\n";
    for (size_t q = 0; q < np; ++q)
      if (!posneg[q]) b.cub_(static_cast<Eigen::Index>(q)) = -b.cub_(static_cast<Eigen::Index>(q));
    const double thres = 1e-5;
    for (const auto& g : b.attgrid_)
      if (std::abs(b.cub_(static_cast<Eigen::Index>(id(b, g[0], g[1], g[2])))) < thres) {
        o << " Note: There are attractors having very low absolute value (<" << detail::fmt_1PE(thres, 8, 2, 2)
          << ") and thus insignificant, how to deal with them?\n";
        o << elimlowvalatt(b, b.low_value_action);
        break;
      }
    b.attxyz_.clear();
    b.attval_.clear();
    for (const auto& g : b.attgrid_) {
      b.attxyz_.push_back(xyz(b, g[0], g[1], g[2]));
      b.attval_.push_back(b.cub_(static_cast<Eigen::Index>(id(b, g[0], g[1], g[2]))));
    }
    o << clusdegenatt(b);
    detect_interbasin(b);
    long nib = 0;
    for (char c : b.interbas_) nib += c ? 1 : 0;
    o << " The number of interbasin grids:" << I(nib, 12) << "\n";
    return o.str();
  }

  // ---------------------------------------------------------------------------------------- AIM helpers
  static std::vector<int> att2atm(const B& b) {  // calc_att2atm: 1-based atom, 0 = NNA
    std::vector<int> r(b.realatt_.size(), 0);
    for (size_t a = 0; a < b.realatt_.size(); ++a)
      for (int i = 0; i < b.w_.natoms(); ++i) {
        const Vec3& x = b.w_.atoms[U(i)].xyz_bohr;
        const Vec3& p = b.realatt_[a];
        if (std::sqrt((p[0] - x[0]) * (p[0] - x[0]) + (p[1] - x[1]) * (p[1] - x[1]) + (p[2] - x[2]) * (p[2] - x[2])) < 0.3) {
          r[a] = i + 1;
          break;
        }
      }
    return r;
  }
  /// atmidx2attidx: maplist(atom) = basin (1-based, 0 none)
  static std::string atmidx2attidx(const B& b, std::vector<int>& maplist, bool info) {
    std::ostringstream o;
    const int nat = b.w_.natoms(), nreal = static_cast<int>(b.realatt_.size());
    maplist.assign(U(nat), 0);
    if (info) o << " Detecting correspondence between basin and atom indices (criterion: <0.3 Bohr)\n";
    for (int i = 0; i < nat; ++i) {
      const Vec3& x = b.w_.atoms[U(i)].xyz_bohr;
      int ib;
      for (ib = 1; ib <= nreal; ++ib) {
        const Vec3& p = b.realatt_[U(ib - 1)];
        if (std::sqrt((p[0] - x[0]) * (p[0] - x[0]) + (p[1] - x[1]) * (p[1] - x[1]) + (p[2] - x[2]) * (p[2] - x[2])) < 0.3) {
          if (info) o << " Basin" << I(ib, 6) << " corresponds to atom" << I(i + 1, 6) << " (" << A2(b.w_.atoms[U(i)].symbol) << ")\n";
          maplist[U(i)] = ib;
          break;
        }
      }
      if (ib == nreal + 1 && info) o << " Warning: Unable to find basin index that corresponds to atom" << I(i + 1, 6) << "\n";
    }
    return o.str();
  }

  /// Trust spheres of integratebasinmix / genBOM(mixed): NCP refinement, radial/Lebedev points, trust radius.
  struct Sphere {
    std::vector<Vec3> pts;
    std::vector<double> wts;
  };
  static std::string trust_spheres(const B& b, std::vector<int>& a2a, std::vector<Vec3>& cppos, std::vector<double>& trustrad,
                                   std::vector<Sphere>& sph, bool bom_style, bool shubin_radius) {
    std::ostringstream o;
    const Wavefunction& w = b.w_;
    const int nreal = static_cast<int>(b.realatt_.size());
    a2a.assign(U(nreal), 0);
    cppos.clear();
    trustrad.assign(U(nreal), 0.0);
    sph.assign(U(nreal), {});
    std::vector<CriticalPoint> cps;
    const TopoParams tp;
    const auto& covr = table_bohr("element_covr");
    double radrinit = 0;  // the NNA branch sets a misspelt variable (radinit), so radrinit keeps its last value
    for (int ia = 1; ia <= nreal; ++ia) {
      const Vec3& ra = b.realatt_[U(ia - 1)];
      for (int i = 0; i < w.natoms(); ++i) {
        const Vec3& x = w.atoms[U(i)].xyz_bohr;
        if (std::sqrt((ra[0] - x[0]) * (ra[0] - x[0]) + (ra[1] - x[1]) * (ra[1] - x[1]) + (ra[2] - x[2]) * (ra[2] - x[2])) < 0.3) {
          a2a[U(ia - 1)] = i + 1;
          o << " Attractor" << I(ia, 6) << " corresponds to atom" << I(i + 1, 6) << " (" << A2(w.atoms[U(i)].symbol) << ")\n";
          if (!find_cp(w, 1, {}, tp, x, cps)) {
            o << " Note: Unable to locate exact CP position! Use nuclear position\n";
            cps.push_back({x, 0});
          }
          break;
        }
      }
      if (a2a[U(ia - 1)] == 0) {  // non-nuclear attractor (the prompt is answered with ENTER)
        o << (bom_style ? "" : " \n") << " Warning: Unable to determine the attractor" << I(ia, 6) << " belongs to which atom!\n";
        if (!find_cp(w, 1, {}, tp, ra, cps)) {
          o << " Unable to locate exact CP position! Use attractor position instead\n";
          cps.push_back({ra, 0});
        }
      }
      const Vec3 cp = cps.back().r;
      cppos.push_back(cp);
      const int radpot = 200;
      bool isset = false;
      Sphere& s = sph[U(ia - 1)];
      std::vector<Vec3> dirs;
      std::vector<double> lw;
      for (int ish = 1; ish <= radpot; ++ish) {
        const int itmp = radpot + 1 - ish;
        const double radx = std::cos(itmp * kPi / (radpot + 1.0));
        const double radr = (1 + radx) / (1 - radx) * 1.0;
        const double radw = 2 * kPi / (radpot + 1) * 1.0 * std::pow(1 + radx, 2.5) / std::pow(1 - radx, 3.5) * 4 * kPi;
        int sphpot;
        if (a2a[U(ia - 1)] == 0) {
          sphpot = 302;
        } else {
          const double rt = covr[U(w.atoms[U(a2a[U(ia - 1)] - 1)].Z)];
          if (radr < 0.2 * rt) sphpot = 26;
          else if (radr < 0.5 * rt) sphpot = 74;
          else if (radr < 0.8 * rt) sphpot = 146;
          else sphpot = 194;
        }
        lebedev(sphpot, dirs, lw);
        const size_t first = s.pts.size();
        for (int q = 0; q < sphpot; ++q) {
          s.pts.push_back({radr * dirs[U(q)][0] + cp[0], radr * dirs[U(q)][1] + cp[1], radr * dirs[U(q)][2] + cp[2]});
          s.wts.push_back(radw * lw[U(q)]);
        }
        if (a2a[U(ia - 1)] != 0) {
          radrinit = 0.15;
          if (w.atoms[U(a2a[U(ia - 1)] - 1)].Z > 2) radrinit = 0.5;
        }
        if (!isset && radr > radrinit) {
          for (int q = 0; q < sphpot; ++q) {
            const Vec3& p = s.pts[first + U(q)];
            double rho, g[3];
            detail::rho_grad_at(w, p, -40.0, rho, g);
            const double ang = vecang(cp[0] - p[0], cp[1] - p[1], cp[2] - p[2], g[0], g[1], g[2]);
            if (ang > 45) {
              o << " The trust radius of attractor" << I(ia, 6) << " is" << F(trustrad[U(ia - 1)], 10, 3) << " Bohr\n";
              if (bom_style) o << "\n";
              isset = true;
              break;
            }
          }
          if (!isset) trustrad[U(ia - 1)] = radr;
        }
      }
      if (!isset) {
        trustrad[U(ia - 1)] = shubin_radius ? 20 : 1000;
        o << " The trust radius of attractor" << I(ia, 6) << " is" << F(trustrad[U(ia - 1)], 10, 3) << " Bohr\n";
        if (bom_style) o << "\n";
      }
    }
    return o.str();
  }
  static double uniform_switch(const std::vector<Vec3>& cppos, const std::vector<double>& trustrad, int iatt, const Vec3& r,
                               double* rxyz = nullptr) {
    if (iatt <= 0) {
      if (rxyz) rxyz[0] = rxyz[1] = rxyz[2] = 0;
      return 1;  // unassigned / boundary-travelled grid: no attractor (out-of-range access in the original)
    }
    const Vec3& c = cppos[U(iatt - 1)];
    const double rx = r[0] - c[0], ry = r[1] - c[1], rz = r[2] - c[2];
    if (rxyz) {
      rxyz[0] = rx;
      rxyz[1] = ry;
      rxyz[2] = rz;
    }
    return 1 - sphere_switch(std::sqrt(rx * rx + ry * ry + rz * rz), trustrad[U(iatt - 1)]);
  }

  // ---------------------------------------------------------------------------------------- genBOM
  static std::string genbom(B& b, int igridkind) {
    std::ostringstream o;
    const Wavefunction& w = b.w_;
    const int nmo = static_cast<int>(w.occ.size());
    const int wt = static_cast<int>(w.kind);
    const int nreal = static_cast<int>(b.realatt_.size());
    int nmat = 0, nmatb = 0, iendalpha = 0;
    if (wt == 0 || wt == 2 || wt == 3) {
      if (wt == 3) {
        nmat = nmo;
      } else {
        for (nmat = nmo; nmat >= 1; --nmat)
          if (w.occ[U(nmat - 1)] != 0) break;
        if (nmo - nmat > 0) {
          o << " Note: The highest" << I(nmo - nmat, 6) << " virtual orbitals will not be taken into account\n";
          o << " If you hope to consider all orbitals, set \"ispecial\" in settings.ini to 3\n \n";
        }
      }
    } else {
      for (iendalpha = nmo; iendalpha >= 1; --iendalpha)
        if (w.spin[U(iendalpha - 1)] == Spin::Alpha) break;
      if (wt == 4) {
        nmat = iendalpha;
        nmatb = nmo - nmat;
      } else {
        for (nmat = iendalpha; nmat >= 1; --nmat)
          if (w.occ[U(nmat - 1)] != 0) break;
        if (std::lround(w.n_beta()) == 0) {
          nmatb = 0;
        } else {
          for (nmatb = nmo; nmatb >= iendalpha + 1; --nmatb)
            if (w.occ[U(nmatb - 1)] != 0) break;
          nmatb -= iendalpha;
        }
        if (iendalpha - nmat > 0) o << " Note: The highest" << I(iendalpha - nmat, 6) << " alpha virtual orbitals will not be taken into account\n";
        if (nmo - iendalpha - nmatb > 0)
          o << " Note: The highest" << I(nmo - iendalpha - nmatb, 6) << " beta virtual orbitals will not be taken into account\n";
        if (iendalpha - nmat > 0 || nmo - iendalpha - nmatb > 0)
          o << " If you hope to consider all orbitals, set \"ispecial\" in settings.ini to 3\n \n";
      }
    }
    b.bom_.assign(U(nreal), Eigen::MatrixXd::Zero(nmat, nmat));
    b.bomb_.assign(U(nreal), Eigen::MatrixXd::Zero(nmatb, nmatb));
    std::vector<int> orbs_a(U(nmat)), orbs_b(U(nmatb));
    for (int i = 0; i < nmat; ++i) orbs_a[U(i)] = i;
    for (int i = 0; i < nmatb; ++i) orbs_b[U(i)] = iendalpha + i;
    const double dv = dvol(b);
    const EvalOptions opt = eo(b);
    // accumulate phi_i*phi_j (j >= i), point by point, into per-basin matrices
    auto accumulate = [&](const std::vector<Vec3>& pts, const std::vector<int>& basin, const std::vector<double>& fac, bool fac_first,
                          std::vector<Eigen::MatrixXd>& ta, std::vector<Eigen::MatrixXd>& tb) {
      const size_t chunk = 4096;
      for (size_t s0 = 0; s0 < pts.size(); s0 += chunk) {
        const size_t s1 = std::min(pts.size(), s0 + chunk);
        const std::span<const Vec3> sp(pts.data() + s0, s1 - s0);
        const Eigen::MatrixXd va = orbital_values(w, sp, orbs_a, opt);
        Eigen::MatrixXd vb;
        if (nmatb > 0) vb = orbital_values(w, sp, orbs_b, opt);
        for (size_t p = s0; p < s1; ++p) {
          const int bs = basin[p];
          if (bs < 1) continue;
          const Eigen::Index r = static_cast<Eigen::Index>(p - s0);
          Eigen::MatrixXd& A = ta[U(bs - 1)];
          for (int i = 0; i < nmat; ++i) {
            if (fac_first) {  // uniform part of the mixed grid: tmpval = phi_i*sw; += phi_j*tmpval
              const double t = va(r, i) * fac[p];
              for (int j = i; j < nmat; ++j) A(i, j) = A(i, j) + va(r, j) * t;
            } else {  // sphere: += phi_i*phi_j*w*sw ; plain uniform: += phi_i*phi_j (fac = 1, skipped)
              for (int j = i; j < nmat; ++j) A(i, j) = A(i, j) + (fac.empty() ? va(r, i) * va(r, j) : va(r, i) * va(r, j) * fac[p]);
            }
          }
          if (nmatb > 0) {
            Eigen::MatrixXd& Bm = tb[U(bs - 1)];
            for (int i = 0; i < nmatb; ++i) {
              if (fac_first) {
                const double t = vb(r, i) * fac[p];
                for (int j = i; j < nmatb; ++j) Bm(i, j) = Bm(i, j) + vb(r, j) * t;
              } else {
                for (int j = i; j < nmatb; ++j) Bm(i, j) = Bm(i, j) + (fac.empty() ? vb(r, i) * vb(r, j) : vb(r, i) * vb(r, j) * fac[p]);
              }
            }
          }
        }
      }
    };
    std::vector<Eigen::MatrixXd> ta(U(nreal), Eigen::MatrixXd::Zero(nmat, nmat)), tb(U(nreal), Eigen::MatrixXd::Zero(nmatb, nmatb));
    if (igridkind == 1) {
      std::vector<Vec3> pts;
      std::vector<int> bas;
      interior(b, [&](int i, int j, int k) {
        const int v = b.gridbas_[id(b, i, j, k)];
        if (v >= 1) {
          pts.push_back(xyz(b, i, j, k));
          bas.push_back(v);
        }
      });
      for (int ib = 1; ib <= nreal; ++ib) o << " Generating orbital overlap matrix for basin" << I(ib, 6) << "  of" << I(nreal, 6) << " ...\n";
      accumulate(pts, bas, {}, false, ta, tb);
      for (int ib = 0; ib < nreal; ++ib) {
        b.bom_[U(ib)] = b.bom_[U(ib)] + ta[U(ib)] * dv;
        if (nmatb > 0) b.bomb_[U(ib)] = b.bomb_[U(ib)] + tb[U(ib)] * dv;
      }
    } else {
      std::vector<int> a2a;
      std::vector<Vec3> cppos;
      std::vector<double> trustrad;
      std::vector<Sphere> sph;
      o << " Integrating in trust sphere...\n";
      // trust spheres are integrated attractor by attractor (the printout interleaves)
      std::ostringstream so;
      so << trust_spheres(b, a2a, cppos, trustrad, sph, true, false);
      o << so.str();
      for (int ia = 1; ia <= nreal; ++ia) {
        const Sphere& s = sph[U(ia - 1)];
        std::vector<Vec3> pts;
        std::vector<double> pw, psw;
        for (size_t q = 0; q < s.pts.size(); ++q) {
          const Vec3& p = s.pts[q];
          const double rx = p[0] - cppos[U(ia - 1)][0], ry = p[1] - cppos[U(ia - 1)][1], rz = p[2] - cppos[U(ia - 1)][2];
          const double sw = sphere_switch(std::sqrt(rx * rx + ry * ry + rz * rz), trustrad[U(ia - 1)]);
          if (sw < 1e-7) continue;
          pts.push_back(p);
          pw.push_back(s.wts[q]);
          psw.push_back(sw);
        }
        // BOMtmp(i,j) += phi_i*phi_j*w*sw, i.e. (((phi_i*phi_j)*w)*sw)
        Eigen::MatrixXd sa = Eigen::MatrixXd::Zero(nmat, nmat), sb = Eigen::MatrixXd::Zero(nmatb, nmatb);
        const size_t chunk = 4096;
        for (size_t s0 = 0; s0 < pts.size(); s0 += chunk) {
          const size_t s1 = std::min(pts.size(), s0 + chunk);
          const std::span<const Vec3> sp(pts.data() + s0, s1 - s0);
          const Eigen::MatrixXd va = orbital_values(w, sp, orbs_a, opt);
          Eigen::MatrixXd vb;
          if (nmatb > 0) vb = orbital_values(w, sp, orbs_b, opt);
          for (size_t p = s0; p < s1; ++p) {
            const Eigen::Index r = static_cast<Eigen::Index>(p - s0);
            for (int i = 0; i < nmat; ++i)
              for (int j = i; j < nmat; ++j) sa(i, j) = sa(i, j) + va(r, i) * va(r, j) * pw[p] * psw[p];
            for (int i = 0; i < nmatb; ++i)
              for (int j = i; j < nmatb; ++j) sb(i, j) = sb(i, j) + vb(r, i) * vb(r, j) * pw[p] * psw[p];
          }
        }
        b.bom_[U(ia - 1)] = b.bom_[U(ia - 1)] + sa;
        if (nmatb > 0) b.bomb_[U(ia - 1)] = b.bomb_[U(ia - 1)] + sb;
      }
      o << " Integrating uniform grids...\n";
      std::vector<Vec3> pts;
      std::vector<int> bas;
      std::vector<double> fac;
      interior(b, [&](int i, int j, int k) {
        const int v = b.gridbas_[id(b, i, j, k)];
        const Vec3 r = xyz(b, i, j, k);
        const double sw = uniform_switch(cppos, trustrad, v, r);
        if (v < 1 || sw < 1e-7) return;
        pts.push_back(r);
        bas.push_back(v);
        fac.push_back(sw);
      });
      accumulate(pts, bas, fac, true, ta, tb);
      for (int ib = 0; ib < nreal; ++ib) {
        b.bom_[U(ib)] = b.bom_[U(ib)] + ta[U(ib)] * dv;
        if (nmatb > 0) b.bomb_[U(ib)] = b.bomb_[U(ib)] + tb[U(ib)] * dv;
      }
    }
    for (auto& m : b.bom_)
      for (int i = 0; i < nmat; ++i)
        for (int j = i; j < nmat; ++j) m(j, i) = m(i, j);
    for (auto& m : b.bomb_)
      for (int i = 0; i < nmatb; ++i)
        for (int j = i; j < nmatb; ++j) m(j, i) = m(i, j);
    auto identmaterr = [](const Eigen::MatrixXd& m) {
      double e = 0;
      for (Eigen::Index i = 0; i < m.rows(); ++i)
        for (Eigen::Index j = 0; j < m.cols(); ++j) e = e + (i == j ? std::abs(std::abs(m(i, j)) - 1.0) : std::abs(m(i, j)));
      return e;
    };
    o << " \n";
    Eigen::MatrixXd sum = Eigen::MatrixXd::Zero(nmat, nmat);
    for (const auto& m : b.bom_) sum = sum + m;
    if (wt == 0 || wt == 2 || wt == 3) {
      const double err = identmaterr(sum) / nreal;
      o << " Error of BOM is" << F(err, 14, 8) << "\n";
      if (err > 0.02) o << " Warning: The integration is not very accurate\n";
    } else {
      const double ea = identmaterr(sum) / nreal;
      o << " Error of alpha BOM is" << F(ea, 14, 8) << "\n";
      double eb = 0;
      if (nmatb > 0) {
        Eigen::MatrixXd sb = Eigen::MatrixXd::Zero(nmatb, nmatb);
        for (const auto& m : b.bomb_) sb = sb + m;
        eb = identmaterr(sb) / nreal;
        o << " Error of Beta BOM is " << F(eb, 14, 8) << "\n";
      }
      if (ea > 0.02 || eb > 0.02) o << " Warning: The integration is not very accurate\n";
    }
    return o.str();
  }

  /// LIDIbasin: DI/LI matrices from the BOM of genBOM (RHF/R-post-HF, ROHF, UHF/U-post-HF).
  static std::string di_matrices(B& b, Eigen::MatrixXd& DI, Eigen::MatrixXd& DIa, Eigen::MatrixXd& DIb, Eigen::VectorXd& LI,
                                 Eigen::VectorXd& LIa, Eigen::VectorXd& LIb) {
    std::ostringstream o;
    const auto& bom_ = b.bom_;
    const auto& bomb_ = b.bomb_;
  const Wavefunction& w = b.w_;
  const int wt = static_cast<int>(w.kind);
  const int nreal = b.num_attractors();
  const int nmat = bom_.empty() ? 0 : static_cast<int>(bom_[0].rows()), nmatb = bomb_.empty() ? 0 : static_cast<int>(bomb_[0].rows());
  std::vector<double> occ = w.occ;
  bool neg = false;
  for (double& x : occ)
    if (x < 0) {
      x = 0;
      neg = true;
    }
  if (neg) o << " Note: Some orbital occupation numbers are negative. In order to make the calculation feasible, they have been set to zero\n";
  o << " Calculating LI and DI...\n";
  DI = Eigen::MatrixXd::Zero(nreal, nreal);
  DIa = DI;
  DIb = DI;
  LI = Eigen::VectorXd::Zero(nreal);
  LIa = LI;
  LIb = LI;
  auto fold = [&](Eigen::MatrixXd& D) {
    const Eigen::MatrixXd T = D.transpose();
    D = 2 * (D + T);
  };
  auto diag = [&](Eigen::MatrixXd& D) {
    for (int i = 0; i < nreal; ++i) {
      double s = 0;
      for (int j = 0; j < nreal; ++j) s = s + D(i, j);
      D(i, i) = s - D(i, i);
    }
  };
  const int nmo = static_cast<int>(occ.size());
  if (wt == 0 || wt == 3) {
    for (int ib = 0; ib < nreal; ++ib) {
      for (int jb = ib; jb < nreal; ++jb)
        for (int i = 0; i < nmat; ++i)
          for (int j = 0; j < nmat; ++j) DI(ib, jb) = DI(ib, jb) + std::sqrt(occ[U(i)] * occ[U(j)]) * bom_[U(ib)](i, j) * bom_[U(jb)](i, j);
      LI(ib) = DI(ib, ib);
    }
    fold(DI);
    diag(DI);
  } else if (wt == 2) {
    int nclose;
    for (nclose = nmat; nclose >= 1; --nclose)
      if (w.spin[U(nclose - 1)] == Spin::AlphaBeta) break;
    for (int ib = 0; ib < nreal; ++ib) {
      for (int jb = ib; jb < nreal; ++jb) {
        for (int i = 0; i < nmat; ++i) {
          double oi = occ[U(i)];
          if (w.spin[U(i)] == Spin::AlphaBeta) oi = oi / 2.0;
          for (int j = 0; j < nmat; ++j) {
            double oj = occ[U(j)];
            if (w.spin[U(j)] == Spin::AlphaBeta) oj = oj / 2.0;
            DIa(ib, jb) = DIa(ib, jb) + std::sqrt(oi * oj) * bom_[U(ib)](i, j) * bom_[U(jb)](i, j);
          }
        }
        for (int i = 0; i < nclose; ++i)
          for (int j = 0; j < nclose; ++j)
            DIb(ib, jb) = DIb(ib, jb) + std::sqrt(occ[U(i)] / 2.0 * occ[U(j)] / 2.0) * bom_[U(ib)](i, j) * bom_[U(jb)](i, j);
      }
      LIa(ib) = DIa(ib, ib);
      LIb(ib) = DIb(ib, ib);
    }
    fold(DIa);
    fold(DIb);
    diag(DIa);
    diag(DIb);
    DI = DIa + DIb;
    LI = LIa + LIb;
  } else {
    for (int ib = 0; ib < nreal; ++ib) {
      for (int jb = ib; jb < nreal; ++jb)
        for (int i = 0; i < nmat; ++i)
          for (int j = 0; j < nmat; ++j) DIa(ib, jb) = DIa(ib, jb) + std::sqrt(occ[U(i)] * occ[U(j)]) * bom_[U(ib)](i, j) * bom_[U(jb)](i, j);
      LIa(ib) = DIa(ib, ib);
    }
    fold(DIa);
    if (nmatb > 0) {
      int iend;
      for (iend = nmo; iend >= 1; --iend)
        if (w.spin[U(iend - 1)] == Spin::Alpha) break;
      for (int ib = 0; ib < nreal; ++ib) {
        for (int jb = ib; jb < nreal; ++jb)
          for (int i = 0; i < nmatb; ++i)
            for (int j = 0; j < nmatb; ++j)
              DIb(ib, jb) = DIb(ib, jb) + std::sqrt(occ[U(iend + i)] * occ[U(iend + j)]) * bomb_[U(ib)](i, j) * bomb_[U(jb)](i, j);
        LIb(ib) = DIb(ib, ib);
      }
      fold(DIb);
    }
    diag(DIa);
    diag(DIb);
    DI = DIa + DIb;
    LI = LIa + LIb;
  }
    return o.str();
  }
};


// ================================================================================================== Basins
using BI = BasinImpl;

Basins::Basins(const Wavefunction& w, int nthreads) : w_(w), nthreads_(nthreads) {
}

std::string Basins::generate(int func, const BasinGridSetup& grid, const FuncParams& par) {
  std::ostringstream o;
  ifuncbasin_ = func;
  par_ = par;
  from_cube_ = false;
  o << BI::setgrid(*this, grid);
  FuncParams p = par;
  const bool iri = (func == 24 || (func == static_cast<int>(Func::User) && p.user.id == 99)) && p.iri_rhocut != 0;
  if (iri) {
    o << " Note: IRI_rhocut parameter has been temporarily set to 0 during calculating grid data\n";
    p.iri_rhocut = 0;
  }
  GridSpec gs;
  gs.org = org_;
  gs.dx = dx_;
  gs.dy = dy_;
  gs.dz = dz_;
  gs.nx = n_[0];
  gs.ny = n_[1];
  gs.nz = n_[2];
  if (w_.cell.dims > 0) {  // savecubmat of a periodic system: getgridxyz along the grid vectors, gen_neigh_GTF
    gs.vectors = true;
    gs.gv = gv_;
  }
  cub_ = evaluate_grid(w_, static_cast<Func>(func), gs, p, BI::eo(*this));
  if (iri) o << " Note: Original IRI_rhocut parameter has been restored\n";
  gridbas_.clear();
  o << BI::wrapper(*this, method);
  return o.str();
}

std::string Basins::regenerate() {
  if (cub_.size() == 0) throw std::logic_error("no grid data in memory");
  std::ostringstream o;
  for (int r = 0; r < 3; ++r) {
    const Vec3& v = gv_[U(r)];
    o << " Grid vector " << r + 1 << " in X,Y,Z is" << F(v[0], 10, 6) << F(v[1], 10, 6) << F(v[2], 10, 6) << " Bohr, norm:"
      << F(std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]), 10, 6) << "\n";
  }
  o << " Number of points in three directions is" << I(n_[0], 5) << I(n_[1], 5) << I(n_[2], 5) << "  Total:"
    << I(static_cast<long>(n_[0]) * n_[1] * n_[2], 12) << "\n";
  gridbas_.clear();
  o << BI::wrapper(*this, method);
  return o.str();
}

std::string Basins::generate_from_cube(const Cube& c) {
  set_grid(c);
  return regenerate();
}

void Basins::set_grid(const Cube& c) {
  org_ = c.org;
  gv_ = c.axes;
  n_ = {c.nx, c.ny, c.nz};
  dx_ = gv_[0][0];
  dy_ = gv_[1][1];
  dz_ = gv_[2][2];
  cub_ = c.values;
  from_cube_ = true;
  ifuncbasin_ = 0;
}

std::string Basins::cluster(const std::vector<int>& list) {
  const int numatt = static_cast<int>(attxyz_.size());
  const int nrealold = static_cast<int>(realatt_.size());
  if (nrealold < 2) return " Error: At least two attractors must be presented!\n";
  std::vector<int> l = list;
  std::sort(l.begin(), l.end());
  const std::vector<int> old = attconv_;
  const int des = l.front();
  for (size_t t = 1; t < l.size(); ++t)
    for (int a : realtable_[U(l[t] - 1)]) attconv_[U(a)] = des;
  const int nreal = BI::renumber(*this);
  BI::update_realatt(*this, nreal);
  std::vector<int> rconv(U(nrealold + 3), 0);  // realattconv(-2:numrealatt) at offset 2; unset entries are garbage there
  rconv[0] = -2;
  rconv[1] = -1;
  rconv[2] = 0;
  rconv[3] = 1;
  for (int t = 2; t <= numatt; ++t)
    if (old[U(t)] != old[U(t - 1)]) rconv[U(old[U(t)] + 2)] = attconv_[U(t)];
  BI::interior(*this, [&](int i, int j, int k) {
    int& v = gridbas_[BI::id(*this, i, j, k)];
    v = rconv[U(v + 2)];
  });
  BI::detect_interbasin(*this);
  return " Done!\n \n";
}

std::string Basins::attractor_info(bool sorted) const {
  std::ostringstream o;
  const int nreal = num_attractors();
  auto line = [&](int r) {
    o << I(r, 8) << F(realatt_[U(r - 1)][0] * kB2A, 14, 8) << F(realatt_[U(r - 1)][1] * kB2A, 14, 8)
      << F(realatt_[U(r - 1)][2] * kB2A, 14, 8) << E(realattval_[U(r - 1)], 18, 9) << "\n";
  };
  o << "   Attractor       X,Y,Z coordinate (Angstrom)            Value\n";
  for (int r = 1; r <= nreal; ++r) line(r);
  for (int r = 1; r <= nreal; ++r) {
    if (realtable_[U(r - 1)].size() == 1) continue;
    o << " \n The members of degenerate attractor" << I(r, 6) << ":\n";
    for (int a : realtable_[U(r - 1)])
      o << I(a, 8) << "  XYZ:" << F(attxyz_[U(a - 1)][0] * kB2A, 13, 7) << F(attxyz_[U(a - 1)][1] * kB2A, 13, 7)
        << F(attxyz_[U(a - 1)][2] * kB2A, 13, 7) << "  Value:" << E(attval_[U(a - 1)], 18, 9) << "\n";
  }
  if (nreal > 1 && sorted) {
    std::vector<int> idx(U(nreal));
    std::vector<double> v = realattval_;
    for (int r = 0; r < nreal; ++r) idx[U(r)] = r + 1;
    for (int i = 0; i < nreal - 1; ++i)  // sortr8 "val"
      for (int j = i + 1; j < nreal; ++j)
        if (v[U(i)] > v[U(j)]) {
          std::swap(v[U(i)], v[U(j)]);
          std::swap(idx[U(i)], idx[U(j)]);
        }
    o << "   Attractor       X,Y,Z coordinate (Angstrom)            Value\n";
    for (int r : idx) line(r);
  }
  return o.str();
}

std::string Basins::measure(const std::string& spec0) const {
  std::string spec = spec0;
  const size_t a0 = spec.find_first_not_of(' ');
  spec = a0 == std::string::npos ? "" : spec.substr(a0);
  int imeasure = 0, nd = 0;
  const size_t lt = spec.find_last_not_of(' ');
  const std::string tr = lt == std::string::npos ? "" : spec.substr(0, lt + 1);
  for (char c : tr) {
    if (c == ',' || c == ' ') ++imeasure;
    if (c == 'd') ++nd;
  }
  if (nd != 0) {
    if (tr[0] != 'd' || nd > 1) return " Error: \"d\" type of selection can only occur once and must be the first term\n";
    if (imeasure == 3) return " Error: Dihedral angle calculation does not support \"d\" type of selection\n";
  }
  if (imeasure < 1 || imeasure > 3) return " Error: Invalid input!\n";
  std::vector<std::string> t;
  std::string cur;
  for (char c : tr) {
    if (c == ',' || c == ' ') {
      if (!cur.empty()) t.push_back(cur);
      cur.clear();
    } else {
      cur += c;
    }
  }
  if (!cur.empty()) t.push_back(cur);
  auto pos = [&](const std::string& s) -> Vec3 {
    const int k = std::stoi(s.substr(1));
    if (s[0] == 'a') return w_.atoms.at(U(k - 1)).xyz_bohr;
    return realatt_.at(U(k - 1));
  };
  std::ostringstream o;
  const bool dsel = t[0][0] == 'd';
  const int ide = dsel ? std::stoi(t[0].substr(1)) : 0;
  const Vec3 p2 = pos(t[1]);
  if (imeasure == 1) {
    if (!dsel) {
      const Vec3 p1 = pos(t[0]);
      const double d = std::sqrt((p1[0] - p2[0]) * (p1[0] - p2[0]) + (p1[1] - p2[1]) * (p1[1] - p2[1]) + (p1[2] - p2[2]) * (p1[2] - p2[2]));
      o << " The distance is" << F(d, 12, 6) << " Bohr (" << F(d * kB2A, 12, 6) << " Angstrom)\n";
    } else {
      double dmin = 9999999, dmax = -1, davg = 0;
      const auto& mem = realtable_.at(U(ide - 1));
      for (int a : mem) {
        const Vec3& p1 = attxyz_[U(a - 1)];
        const double d = std::sqrt((p1[0] - p2[0]) * (p1[0] - p2[0]) + (p1[1] - p2[1]) * (p1[1] - p2[1]) + (p1[2] - p2[2]) * (p1[2] - p2[2]));
        davg = davg + d;
        if (d < dmin) dmin = d;
        if (d > dmax) dmax = d;
      }
      davg = davg / static_cast<double>(mem.size());
      o << " Note: Attractor" << I(ide, 6) << " has" << I(static_cast<long>(mem.size()), 6) << " members\n";
      o << " The minimum distance is" << F(dmin, 12, 6) << " Bohr (" << F(dmin * kB2A, 12, 6) << " Angstrom)\n";
      o << " The maximum distance is" << F(dmax, 12, 6) << " Bohr (" << F(dmax * kB2A, 12, 6) << " Angstrom)\n";
      o << " The average distance is" << F(davg, 12, 6) << " Bohr (" << F(davg * kB2A, 12, 6) << " Angstrom)\n";
    }
  } else if (imeasure == 2) {
    const Vec3 p3 = pos(t[2]);
    if (!dsel) {
      o << " The angle is" << F(xyz2angle(pos(t[0]), p2, p3), 12, 6) << " degree\n";
    } else {
      double amin = 180, amax = -1, aavg = 0, dmin = 999999, dmax = -1, davg = 0;
      Vec3 prj{0, 0, 0};
      const auto& mem = realtable_.at(U(ide - 1));
      for (int a : mem) {
        const Vec3& p1 = attxyz_[U(a - 1)];
        const double an = xyz2angle(p1, p2, p3);
        aavg = aavg + an;
        if (an < amin) amin = an;
        if (an > amax) amax = an;
        Vec3 pr;
        pointprjline(p1, p2, p3, pr);
        const double d = std::sqrt((p1[0] - pr[0]) * (p1[0] - pr[0]) + (p1[1] - pr[1]) * (p1[1] - pr[1]) + (p1[2] - pr[2]) * (p1[2] - pr[2]));
        davg = davg + d;
        if (d < dmin) dmin = d;
        if (d > dmax) dmax = d;
        for (int c = 0; c < 3; ++c) prj[U(c)] = prj[U(c)] + pr[U(c)];
      }
      const double n = static_cast<double>(mem.size());
      aavg /= n;
      davg /= n;
      for (int c = 0; c < 3; ++c) prj[U(c)] = prj[U(c)] / n;
      o << " Note: Attractor" << I(ide, 6) << " has" << I(static_cast<long>(mem.size()), 6) << " members\n";
      o << " The minimum angle is" << F(amin, 12, 6) << " degree\n";
      o << " The maximum angle is" << F(amax, 12, 6) << " degree\n";
      o << " The average angle is" << F(aavg, 12, 6) << " degree\n";
      o << " The minimum distance is" << F(dmin, 12, 6) << " Bohr (" << F(dmin * kB2A, 12, 6) << " Angstrom)\n";
      o << " The maximum distance is" << F(dmax, 12, 6) << " Bohr (" << F(dmax * kB2A, 12, 6) << " Angstrom)\n";
      o << " The average distance is" << F(davg, 12, 6) << " Bohr (" << F(davg * kB2A, 12, 6) << " Angstrom)\n";
      o << " The average X,Y,Z coordinate by projecting the members of " << t[0] << " to the line linking " << t[1] << " and " << t[2] << "\n";
      o << F(prj[0] * kB2A, 14, 8) << F(prj[1] * kB2A, 14, 8) << F(prj[2] * kB2A, 14, 8) << "   Angstrom\n";
    }
  } else {
    o << " The dihedral angle is" << F(xyz2dih_sign(pos(t[0]), p2, pos(t[2]), pos(t[3])), 12, 6) << " degree\n";
  }
  return o.str();
}

std::string Basins::attractors_file(int kind) const {
  std::ostringstream o;
  const int numatt = static_cast<int>(attxyz_.size());
  if ((kind == 1 || kind == 2) && w_.cell.dims > 0) {  // basin.f90:298 / 311
    const CellParameters c = cell_parameters(w_.cell);
    o << "CRYST1" << F(c.a, 9, 3) << F(c.b, 9, 3) << F(c.c, 9, 3) << F(c.alpha, 7, 2) << F(c.beta, 7, 2) << F(c.gamma, 7, 2) << "\n";
  }
  if (kind == 1 || kind == 2) {
    for (int a = 1; a <= numatt; ++a) {
      const Vec3& r = attxyz_[U(a - 1)];
      o << "HETATM" << I(a, 5) << " " << " C  " << " " << "ATT" << " " << "A" << I(attconv_[U(a)], 4) << "    " << F(r[0] * kB2A, 8, 3)
        << F(r[1] * kB2A, 8, 3) << F(r[2] * kB2A, 8, 3);
      if (kind == 1) o << F(1.0, 6, 2) << F(0.0, 6, 2) << "          " << "C \n";
      else o << Ee(attval_[U(a - 1)], 18, 8, 3) << F(1.0, 5, 2) << " " << "C \n";
    }
  } else if (kind == 3) {
    for (int a = 1; a <= numatt; ++a)
      o << F(attxyz_[U(a - 1)][0], 12, 6) << F(attxyz_[U(a - 1)][1], 12, 6) << F(attxyz_[U(a - 1)][2], 12, 6)
        << detail::fmt_1PE(attval_[U(a - 1)], 18, 8, 3) << "\n";
  } else if (kind == 4) {
    o << "# B3LYP/6-31G* geom=connectivity\n\nGenerated by basin analysis module of Multiwfn\n\n0 1\n";
    for (const Atom& at : w_.atoms)
      o << A2(at.symbol) << F(at.xyz_bohr[0] * kB2A, 12, 6) << F(at.xyz_bohr[1] * kB2A, 12, 6) << F(at.xyz_bohr[2] * kB2A, 12, 6) << " H\n";
    for (int a = 1; a <= numatt; ++a)
      o << "Bq" << F(attxyz_[U(a - 1)][0] * kB2A, 12, 6) << F(attxyz_[U(a - 1)][1] * kB2A, 12, 6) << F(attxyz_[U(a - 1)][2] * kB2A, 12, 6)
        << " L\n";
    const auto& covr = table_bohr("element_covr");
    const int nat = w_.natoms();
    o << " \n";
    for (int i = 0; i < nat; ++i) {  // genconnmat(1,0): bonded if distance < 1.15*(covr_i+covr_j)
      o << I(i + 1, 6);
      for (int j = i + 1; j < nat; ++j) {
        const Vec3& p = w_.atoms[U(i)].xyz_bohr;
        const Vec3& q = w_.atoms[U(j)].xyz_bohr;
        const double d = std::sqrt((p[0] - q[0]) * (p[0] - q[0]) + (p[1] - q[1]) * (p[1] - q[1]) + (p[2] - q[2]) * (p[2] - q[2]));
        if (d < 1.15 * (covr[U(w_.atoms[U(i)].Z)] + covr[U(w_.atoms[U(j)].Z)])) o << I(j + 1, 6) << F(1.0, 4, 1);
      }
      o << " \n";
    }
    for (int a = 1; a <= numatt; ++a) o << I(a + nat, 6) << "\n";
    o << " \n \n";
  }
  return o.str();
}

std::string Basins::basin_cubes(const std::string& sel, std::vector<std::pair<std::string, std::string>>& files, int igrid,
                                const std::vector<int>& list2, double outside) const {
  std::ostringstream o;
  const int nx = n_[0], ny = n_[1], nz = n_[2];
  auto lab = [&](int i, int j, int k) { return gridbas_[BI::id(*this, i, j, k)]; };
  auto val = [&](int i, int j, int k) { return cub_(static_cast<Eigen::Index>(BI::id(*this, i, j, k))); };
  auto parse = [](const std::string& s) {
    std::vector<int> v;
    std::stringstream ss(s);
    std::string t;
    while (std::getline(ss, t, ',')) {
      const size_t d = t.find('-');
      if (d != std::string::npos && d > 0) {
        for (int x = std::stoi(t.substr(0, d)); x <= std::stoi(t.substr(d + 1)); ++x) v.push_back(x);
      } else if (!trim(t).empty()) {
        v.push_back(std::stoi(t));
      }
    }
    return v;
  };
  if (sel.find('a') != std::string::npos) {
    o << " Exporting...\n";
    if (w_.cell.dims > 0) {
      // periodic: all grids 1..n are written; the original still shifts the origin by one diagonal grid step (basin.f90
      // menu -5 "a"), which misplaces the data; openMTF writes the true origin (ledger)
      files.emplace_back("basin.cub", cube_text(w_, nx, ny, nz, org_, gv_,
                                                [&](int i, int j, int k) { return static_cast<double>(lab(i, j, k)); }));
    } else {
      const Vec3 og{org_[0] + gv_[0][0], org_[1] + gv_[1][1], org_[2] + gv_[2][2]};
      files.emplace_back("basin.cub", cube_text(w_, nx - 2, ny - 2, nz - 2, og, gv_,
                                                [&](int i, int j, int k) { return static_cast<double>(lab(i + 1, j + 1, k + 1)); }));
    }
    o << " Done! basin.cub has been outputted to current folder. The grid values correspond to basin index\n";
  } else if (sel.find('b') != std::string::npos) {
    const std::vector<int> di = list2;
    std::vector<double> m(gridbas_.size(), 0.0);
    // in the original the mono list is read after "b"; here sel = "b:LIST"
    const std::vector<int> ml = parse(sel.size() > 2 ? sel.substr(2) : "");
    for (int ib : ml)
      for (size_t q = 0; q < m.size(); ++q)
        if (gridbas_[q] == ib) m[q] = -1;
    for (int ib : di)
      for (size_t q = 0; q < m.size(); ++q)
        if (gridbas_[q] == ib) m[q] = 1;
    o << " Exporting cube file containing basin type index to basinsyn.cub in current folder...\n";
    files.emplace_back("basinsyn.cub", cube_text(w_, nx, ny, nz, org_, gv_, [&](int i, int j, int k) { return m[BI::id(*this, i, j, k)]; }));
    o << " Finished! In this file the values within the monosynaptic and disynaptic basin regions are -1 and 1, respectively, all "
         "other regions have value of 0. All other regions have value of 0\n";
    o << " Exporting the real space function used to generate basins to basinfunc.cub...\n";
    files.emplace_back("basinfunc.cub", cube_text(w_, nx, ny, nz, org_, gv_, val));
    o << " Finished! This file records value of the function used to generate basins\n";
    o << " Now you can use \"examples\\scripts\\basinsyn.tcl\" in Multiwfn package to draw basin type colored isosurface map in VMD\n";
  } else if (sel.find('c') != std::string::npos) {
    const std::vector<int> l = list2;
    std::vector<double> m(gridbas_.size(), outside);
    BI::interior(*this, [&](int i, int j, int k) {
      if (std::find(l.begin(), l.end(), lab(i, j, k)) != l.end()) m[BI::id(*this, i, j, k)] = val(i, j, k);
    });
    o << " Exporting cube file of selected basins to basinsel.cub in current folder...\n";
    files.emplace_back("basinsel.cub", cube_text(w_, nx, ny, nz, org_, gv_, [&](int i, int j, int k) { return m[BI::id(*this, i, j, k)]; }));
    o << " Finished!\n";
  } else {
    const std::vector<int> l = parse(sel);
    for (int ib : l)
      if (ib <= 0 || ib > num_attractors()) return " Error: One or more basin indices exceeded valid range!\n";
    for (int ib : l) {
      char name[32];
      std::snprintf(name, sizeof name, "basin%04d.cub", ib);
      o << " Outputting basin" << I(ib, 8) << " as " << name << "\n";
      files.emplace_back(name, cube_text(w_, nx, ny, nz, org_, gv_, [&](int i, int j, int k) -> double {
        const size_t q = BI::id(*this, i, j, k);
        if (igrid == 0) return gridbas_[q] != ib ? 0.0 : cub_(static_cast<Eigen::Index>(q));
        if (gridbas_[q] != ib) return 0.0;
        if (igrid == 2 && !interbas_[q]) return 0.0;
        if (igrid == 3) {
          if (ifuncbasin_ != 1) throw Unsupported("-5 with option 3 needs rho grid data (saverhocub) for non-rho basins");
          if (cub_(static_cast<Eigen::Index>(q)) < 0.001) return 0.0;
        }
        return 1.0;
      }));
    }
    o << " Done! Cube files for the selected basins have been outputted to current folder\n";
    if (igrid == 2) o << " You can plot isosurface with isovalue=0.5 to visualize the basin boundary surface\n";
    else if (igrid == 1 || igrid == 3)
      o << " Values 1 and 0 in these files indicate that the corresponding point belongs and not belongs to the basin, respectively. "
           "You can plot isosurface with isovalue=0.5 to visualize basin region\n";
  }
  return o.str();
}

std::string Basins::export_basinana(std::string* txt, std::string* cub) const {
  std::ostringstream o, t;
  o << " Exporting present grid data to basinana.cub in current folder...\n";
  if (cub) *cub = cube_text(w_, n_[0], n_[1], n_[2], org_, gv_, [&](int i, int j, int k) { return cub_(static_cast<Eigen::Index>(BI::id(*this, i, j, k))); });
  o << " Done!\n Exporting attractors to basinana.txt in current folder...\n";
  const int numatt = static_cast<int>(attxyz_.size()), nreal = num_attractors();
  t << "ifuncbasin" << I(ifuncbasin_, 5) << "\n";
  t << "numatt" << I(numatt, 10) << "\n";
  t << "numrealatt" << I(nreal, 10) << "\n";
  t << " #Pristine attractors (ix,iy,iz,x,y,z,value)\n";
  for (int a = 1; a <= numatt; ++a) {
    const auto& g = attgrid_[U(a - 1)];
    t << I(g[0], 5) << I(g[1], 5) << I(g[2], 5) << E(attxyz_[U(a - 1)][0], 16, 8) << E(attxyz_[U(a - 1)][1], 16, 8)
      << E(attxyz_[U(a - 1)][2], 16, 8) << E(attval_[U(a - 1)], 16, 8) << "\n";
  }
  t << " #Real attractors (x,y,z,value)\n";
  for (int r = 0; r < nreal; ++r)
    t << E(realatt_[U(r)][0], 16, 8) << E(realatt_[U(r)][1], 16, 8) << E(realatt_[U(r)][2], 16, 8) << E(realattval_[U(r)], 16, 8) << "\n";
  t << " #Number of pristine attractors that each real attractor has\n";
  for (int r = 0; r < nreal; ++r) t << I(static_cast<long>(realtable_[U(r)].size()), 6) << "\n";
  t << " #Conversion table from real attractors to pristine attractors\n";
  for (int r = 0; r < nreal; ++r) {
    const auto& m = realtable_[U(r)];
    for (size_t q = 0; q < m.size(); ++q) {
      t << I(m[q], 6);
      if (q % 12 == 11 || q + 1 == m.size()) t << "\n";
    }
  }
  t << " #Conversion table from pristine attractors to real attractors\n";
  for (int a = 1; a <= numatt; ++a) t << I(attconv_[U(a)], 6) << "\n";
  t << " #Correspondence between every grid and basin index (gridbas)\n";
  std::string line;
  size_t c = 0;
  const size_t ntot = gridbas_.size();
  std::string out;
  out.reserve(ntot * 5 + ntot / 15 + 16);
  for (size_t q = 0; q < ntot; ++q) {
    out += I(gridbas_[q], 5);
    if (++c % 15 == 0 || q + 1 == ntot) out += "\n";
  }
  t << out;
  t << " #If grid is interbasin (interbasgrid)\n";
  out.clear();
  c = 0;
  for (size_t q = 0; q < ntot; ++q) {
    out += interbas_[q] ? " T" : " F";
    if (++c % 30 == 0 || q + 1 == ntot) out += "\n";
  }
  t << out;
  if (txt) *txt = t.str();
  o << " Done!\n";
  return o.str();
}

std::string Basins::load_basinana(const std::string& txt, const Cube& c) {
  // readcube(...,ionlygrid=0) replaces the atoms (Z, charge, coordinates rounded to f12.6) by those of the cube;
  // the GTFs follow their atoms
  if (c.atoms.size() == w_.atoms.size())
    for (size_t i = 0; i < c.atoms.size(); ++i) {
      w_.atoms[i].xyz_bohr = c.atoms[i].xyz_bohr;
      w_.atoms[i].nuclear_charge = c.atoms[i].nuclear_charge;
    }
  org_ = c.org;
  gv_ = c.axes;
  n_ = {c.nx, c.ny, c.nz};
  dx_ = gv_[0][0];
  dy_ = gv_[1][1];
  dz_ = gv_[2][2];
  cub_ = c.values;
  std::istringstream in(txt);
  std::string key, line;
  int numatt = 0, nreal = 0;
  in >> key >> ifuncbasin_ >> key >> numatt >> key >> nreal;
  std::getline(in, line);
  std::getline(in, line);
  attgrid_.assign(U(numatt), {});
  attxyz_.assign(U(numatt), {});
  attval_.assign(U(numatt), 0);
  auto fixed = [](const std::string& l, size_t p, size_t w) { return l.substr(p, w); };
  for (int a = 0; a < numatt; ++a) {  // (3i5,4E16.8)
    std::getline(in, line);
    for (int q = 0; q < 3; ++q) attgrid_[U(a)][U(q)] = std::stoi(fixed(line, U(5 * q), 5));
    for (int q = 0; q < 3; ++q) attxyz_[U(a)][U(q)] = std::stod(fixed(line, U(15 + 16 * q), 16));
    attval_[U(a)] = std::stod(fixed(line, 63, 16));
  }
  std::getline(in, line);
  realatt_.assign(U(nreal), {});
  realattval_.assign(U(nreal), 0);
  for (int r = 0; r < nreal; ++r) {
    std::getline(in, line);
    for (int q = 0; q < 3; ++q) realatt_[U(r)][U(q)] = std::stod(fixed(line, U(16 * q), 16));
    realattval_[U(r)] = std::stod(fixed(line, 48, 16));
  }
  std::getline(in, line);
  std::vector<int> nhas(U(nreal));
  for (auto& v : nhas) in >> v;
  std::getline(in, line);
  std::getline(in, line);
  realtable_.assign(U(nreal), {});
  for (int r = 0; r < nreal; ++r) {  // list-directed reads: each read starts a new record
    std::vector<int> m;
    while (static_cast<int>(m.size()) < nhas[U(r)]) {
      std::getline(in, line);
      std::istringstream ls(line);
      int v;
      while (ls >> v) m.push_back(v);
    }
    m.resize(U(nhas[U(r)]));
    realtable_[U(r)] = m;
  }
  std::getline(in, line);
  attconv_.assign(U(numatt + 1), 0);
  for (int a = 1; a <= numatt; ++a) in >> attconv_[U(a)];
  std::getline(in, line);
  std::getline(in, line);
  const size_t ntot = U(static_cast<long>(n_[0]) * n_[1] * n_[2]);
  gridbas_.assign(ntot, 0);
  for (size_t q = 0; q < ntot; ++q) in >> gridbas_[q];
  std::getline(in, line);
  std::getline(in, line);
  interbas_.assign(ntot, 0);
  for (size_t q = 0; q < ntot; ++q) {
    std::string tok;
    in >> tok;
    interbas_[q] = (tok == "T" || tok == ".TRUE." || tok == "T,") ? 1 : 0;
  }
  return " Loading grid data from basinana.cub...\n Loading finished!\n Loading attractors and basins information from basinana.txt...\n Loading finished!\n";
}

std::string Basins::integrate(int func, const FuncParams& par, const Eigen::VectorXd* external) const {
  std::ostringstream o;
  if (ifuncbasin_ == 1 && w_.cell.dims == 0)  // basin.f90:1937
    o << " IMPORTANT NOTE: To integrate AIM basins, it is much better to use option 7 to integrate the basins based on uniform + "
         "atomic center grid, the accuracy is significantly better than using the present function!\n";
  o << " Integrating, please wait...\n";
  const int nreal = num_attractors();
  std::vector<double> intval(U(nreal + 2), 0.0), vol(U(nreal + 2), 0.0), vdw(U(nreal + 2), 0.0);  // index +1 (from -1)
  const std::vector<Vec3> pts = BI::interior_points(*this);
  Eigen::VectorXd fv;
  if (func > 0) fv = evaluate(w_, static_cast<Func>(func), pts, par, BI::eo(*this));
  size_t q = 0;
  bool any0 = false, anym1 = false;
  BI::interior(*this, [&](int i, int j, int k) {
    const size_t g = BI::id(*this, i, j, k);
    double t;
    if (func == -1) t = (*external)(static_cast<Eigen::Index>(g));
    else if (func == 0) t = cub_(static_cast<Eigen::Index>(g));
    else t = fv(static_cast<Eigen::Index>(q));
    ++q;
    const int ir = gridbas_[g];
    if (ir == 0) any0 = true;
    if (ir == -1) anym1 = true;
    intval[U(ir + 1)] = intval[U(ir + 1)] + t;
    vol[U(ir + 1)] = vol[U(ir + 1)] + 1;
    if (t >= 0.001) vdw[U(ir + 1)] = vdw[U(ir + 1)] + 1;
  });
  const double dv = BI::dvol(*this);
  for (auto* v : {&intval, &vol, &vdw})
    for (auto& x : *v) x = x * dv;
  o << "   #Basin        Integral(a.u.)      Volume(a.u.^3)\n";
  double sum = 0;
  for (int r = 1; r <= nreal; ++r) {
    o << I(r, 8) << F(intval[U(r + 1)], 22, 10) << F(vol[U(r + 1)], 20, 8) << "\n";
    sum = sum + intval[U(r + 1)];
  }
  o << " Sum of above values:" << F(sum, 20, 8) << "\n";
  if (any0) o << " Integral of unassigned grids:" << F(intval[1], 20, 8) << "\n";
  if (anym1) o << " Integral of the grids travelled to box boundary:" << F(intval[0], 20, 8) << "\n";
  if (ifuncbasin_ == 1 && (func == -1 || func == 0 || func == 1)) {
    std::vector<int> a2a(U(nreal), 0);
    for (int r = 0; r < nreal; ++r)
      for (int i = 0; i < w_.natoms(); ++i) {  // the last atom within 0.3 Bohr
        const Vec3& x = w_.atoms[U(i)].xyz_bohr;
        const Vec3& p = realatt_[U(r)];
        const double d = w_.cell.dims > 0 ? nearest_dist(w_.cell, pbc_flags(w_.cell), p, x)  // basin.f90:2032
                                          : std::sqrt((p[0] - x[0]) * (p[0] - x[0]) + (p[1] - x[1]) * (p[1] - x[1]) + (p[2] - x[2]) * (p[2] - x[2]));
        if (d < 0.3) a2a[U(r)] = i + 1;
      }
    o << " \n Because the basins are partitioned based on electron density, and the integrand is electron density, atomic charges "
         "together with basin volumes and the atomic vdW volumes (within rho=0.001 a.u. isosurface) are printed below\n \n";
    o << "     Atom      Basin       Charge (e)     Volume (Bohr^3)   vdW Volume (Bohr^3)\n";
    const bool edf = !w_.edf_core_electrons.empty() && nedf_electrons(w_) != 0;
    for (int ia = 0; ia <= w_.natoms(); ++ia)
      for (int r = 1; r <= nreal; ++r) {
        if (a2a[U(r - 1)] != ia) continue;
        if (ia == 0) {
          o << "       (NNA)" << I(r, 7) << "    " << F(-intval[U(r + 1)], 14, 8) << F(vol[U(r + 1)], 16, 3) << "   " << F(vdw[U(r + 1)], 16, 3) << "\n";
        } else {
          const Atom& at = w_.atoms[U(ia - 1)];
          const double z = edf ? static_cast<double>(at.Z) : at.nuclear_charge;
          o << I(ia, 7) << " (" << A2(at.symbol) << ")" << I(r, 7) << "    " << F(z - intval[U(r + 1)], 14, 8) << F(vol[U(r + 1)], 16, 3)
            << "   " << F(vdw[U(r + 1)], 16, 3) << "\n";
        }
      }
  }
  return o.str();
}

std::string Basins::multipoles(int ibasin, std::string* file, bool note) const {
  std::ostringstream o, f;
  const int nreal = num_attractors();
  const bool all = ibasin == -1 || ibasin == -2;
  const int ib0 = all ? 1 : ibasin, ib1 = all ? nreal : ibasin;
  if (note && ifuncbasin_ == 1 && w_.cell.dims == 0)  // basin.f90:2314
    o << " IMPORTANT NOTE: To calculate multipole moments for AIM basins, it is much better to use option 8 to employ uniform + "
         "atomic center grid, the accuracy is significantly better than the present function!\n";
  o << " Calculating, please wait...\n";
  std::ostringstream& out = ibasin == -2 ? f : o;
  out << " Note: All data shown below are in a.u.!\n \n";
  const double dv = BI::dvol(*this);
  Eigen::VectorXd rho;
  std::vector<Vec3> pts;
  if (ifuncbasin_ != 1) {
    pts = BI::interior_points(*this);
    rho = evaluate(w_, Func::Rho, pts, {}, BI::eo(*this));
  }
  double eletot = 0, dxt = 0, dyt = 0, dzt = 0;
  for (int ib = ib0; ib <= ib1; ++ib) {
    const Vec3 c = mp_centers_.empty() ? realatt_.at(U(ib - 1)) : mp_centers_.at(U(ib - 1));
    double ele = 0, x = 0, y = 0, z = 0, xx = 0, yy = 0, zz = 0, xy = 0, yz = 0, xz = 0;
    size_t q = 0;
    BI::interior(*this, [&](int i, int j, int k) {
      const size_t g = BI::id(*this, i, j, k);
      const size_t qq = q++;
      if (gridbas_[g] != ib) return;
      const Vec3 r = BI::xyz(*this, i, j, k);
      const double t = ifuncbasin_ == 1 ? dv * cub_(static_cast<Eigen::Index>(g)) : dv * rho(static_cast<Eigen::Index>(qq));
      const double rx = r[0] - c[0], ry = r[1] - c[1], rz = r[2] - c[2];
      ele = ele + t;
      x = x + rx * t;
      y = y + ry * t;
      z = z + rz * t;
      xx = xx + rx * rx * t;
      yy = yy + ry * ry * t;
      zz = zz + rz * rz * t;
      xy = xy + rx * ry * t;
      yz = yz + ry * rz * t;
      xz = xz + rx * rz * t;
    });
    if (all) out << " \n ***** Basin" << I(ib, 8) << "\n";
    if (ibasin == -2) o << " Outputting basin" << I(ib, 8) << "\n";
    out << " Basin monopole moment:" << F(-ele, 12, 6) << "\n";
    out << " Basin dipole moment:\n";
    out << " X=" << F(-x, 12, 6) << "  Y=" << F(-y, 12, 6) << "  Z=" << F(-z, 12, 6) << "  Norm=" << F(std::sqrt(x * x + y * y + z * z), 12, 6) << "\n";
    eletot = eletot + ele;
    const double dex = -ele * c[0] + (-x), dey = -ele * c[1] + (-y), dez = -ele * c[2] + (-z);
    dxt = dxt + dex;
    dyt = dyt + dey;
    dzt = dzt + dez;
    out << " Basin electron contribution to molecular dipole moment:\n";
    out << " X=" << F(dex, 12, 6) << "  Y=" << F(dey, 12, 6) << "  Z=" << F(dez, 12, 6) << "  Norm=" << F(std::sqrt(dex * dex + dey * dey + dez * dez), 12, 6) << "\n";
    out << " Basin quadrupole moment (Traceless Cartesian form):\n";
    const double rr = xx + yy + zz;
    const double qxx = -(3 * xx - rr) / 2, qyy = -(3 * yy - rr) / 2, qzz = -(3 * zz - rr) / 2;
    out << " XX=" << F(qxx, 12, 6) << "  XY=" << F(-(3 * xy) / 2, 12, 6) << "  XZ=" << F(-(3 * xz) / 2, 12, 6) << "\n";
    out << " YX=" << F(-(3 * xy) / 2, 12, 6) << "  YY=" << F(qyy, 12, 6) << "  YZ=" << F(-(3 * yz) / 2, 12, 6) << "\n";
    out << " ZX=" << F(-(3 * xz) / 2, 12, 6) << "  ZY=" << F(-(3 * yz) / 2, 12, 6) << "  ZZ=" << F(qzz, 12, 6) << "\n";
    out << " Magnitude of the traceless quadrupole moment tensor:" << F(std::sqrt(2.0 / 3.0 * (qxx * qxx + qyy * qyy + qzz * qzz)), 12, 6) << "\n";
    const double r20 = -(3 * zz - rr) / 2.0, r2n1 = -std::sqrt(3.0) * yz, r2p1 = -std::sqrt(3.0) * xz, r2n2 = -std::sqrt(3.0) * xy,
                 r2p2 = -std::sqrt(3.0) / 2.0 * (xx - yy);
    out << " Basin quadrupole moments (Spherical harmonic form):\n";
    out << " Q_2,0 =" << F(r20, 11, 6) << "   Q_2,-1=" << F(r2n1, 11, 6) << "   Q_2,1=" << F(r2p1, 11, 6) << "\n";
    out << " Q_2,-2=" << F(r2n2, 11, 6) << "   Q_2,2 =" << F(r2p2, 11, 6) << "\n";
    out << " Magnitude: |Q_2|=" << F(std::sqrt(r20 * r20 + r2n1 * r2n1 + r2p1 * r2p1 + r2n2 * r2n2 + r2p2 * r2p2), 12, 6) << "\n";
    out << " Basin electronic spatial extent <r^2>:" << F(xx + yy + zz, 16, 6) << "\n";
    out << " Components of <r^2>:  X=" << F(xx, 15, 6) << "  Y=" << F(yy, 15, 6) << "  Z=" << F(zz, 15, 6) << "\n";
  }
  if (all) {
    double nx = 0, ny = 0, nz = 0, chg = 0;
    for (const Atom& a : w_.atoms) {
      nx = nx + a.xyz_bohr[0] * a.nuclear_charge;
      ny = ny + a.xyz_bohr[1] * a.nuclear_charge;
      nz = nz + a.xyz_bohr[2] * a.nuclear_charge;
      chg = chg + a.nuclear_charge;
    }
    out << " \n Molecular net charge:" << F(chg - eletot, 12, 6) << "\n";
    out << " Nuclear contribution to molecular dipole moment:\n";
    out << " X=" << F(nx, 14, 6) << "  Y=" << F(ny, 14, 6) << "  Z=" << F(nz, 14, 6) << "  Norm=" << F(std::sqrt(nx * nx + ny * ny + nz * nz), 14, 6) << "\n";
    out << " Electron contribution to molecular dipole moment:\n";
    out << " X=" << F(dxt, 14, 6) << "  Y=" << F(dyt, 14, 6) << "  Z=" << F(dzt, 14, 6) << "  Norm=" << F(std::sqrt(dxt * dxt + dyt * dyt + dzt * dzt), 14, 6) << "\n";
    const double mx = nx + dxt, my = ny + dyt, mz = nz + dzt;
    out << " Molecular dipole moment:\n";
    out << " X=" << F(mx, 14, 6) << "  Y=" << F(my, 14, 6) << "  Z=" << F(mz, 14, 6) << "  Norm=" << F(std::sqrt(mx * mx + my * my + mz * mz), 14, 6) << "\n";
  }
  if (ibasin == -2) {
    if (file) *file = f.str();
    o << " Outputting finished!\n";
  }
  return o.str();
}

void Basins::set_multipole_centers_from(const std::string& txt) {
  mp_centers_.clear();
  if (txt.empty()) return;
  std::istringstream in(txt);
  std::string key, line;
  int numatt = 0, nreal = 0, ifb = 0;
  in >> key >> ifb >> key >> numatt >> key >> nreal;
  std::getline(in, line);
  std::getline(in, line);
  std::vector<std::array<int, 3>> ag(U(numatt));
  for (int a = 0; a < numatt; ++a) {
    std::getline(in, line);
    for (int q = 0; q < 3; ++q) ag[U(a)][U(q)] = std::stoi(line.substr(U(5 * q), 5));
  }
  while (std::getline(in, line) && line.find("#Conversion table from pristine attractors to real attractors") == std::string::npos) {
  }
  std::vector<int> conv(U(numatt));
  for (auto& v : conv) in >> v;
  std::vector<Vec3> c(U(nreal), Vec3{0, 0, 0});
  std::vector<int> cnt(U(nreal), 0);
  for (int a = 0; a < numatt; ++a) {  // updaterealattprop: sum in pristine order, then divide
    const Vec3 r = BI::xyz(*this, ag[U(a)][0], ag[U(a)][1], ag[U(a)][2]);
    for (int q = 0; q < 3; ++q) c[U(conv[U(a)] - 1)][U(q)] = c[U(conv[U(a)] - 1)][U(q)] + r[U(q)];
    ++cnt[U(conv[U(a)] - 1)];
  }
  for (int r = 0; r < nreal; ++r)
    for (int q = 0; q < 3; ++q) c[U(r)][U(q)] = c[U(r)][U(q)] / cnt[U(r)];
  mp_centers_ = c;
}

std::string Basins::lidi(int grid_kind, std::string* lidi_txt) {
  std::ostringstream o;
  o << " Generating basin overlap matrix (BOM)...\n";
  o << BI::genbom(*this, ifuncbasin_ == 1 ? grid_kind : 1);
  const Wavefunction& w = w_;
  const int wt = static_cast<int>(w.kind);
  const int nreal = num_attractors();
  Eigen::MatrixXd DI, DIa, DIb;
  Eigen::VectorXd LI, LIa, LIb;
  o << BI::di_matrices(*this, DI, DIa, DIb, LI, LIa, LIb);
  const bool open = wt == 1 || wt == 2 || wt == 4;
  const std::string label = ifuncbasin_ == 1 ? " (basin index)" : "";
  auto lilines = [&](const Eigen::VectorXd& L, std::ostringstream& s) {
    for (int ib = 1; ib <= nreal; ++ib) {
      s << I(ib, 5) << ":" << F(L(ib - 1), 9, 5);
      if (ib % 5 == 0) s << "\n";
    }
    if (nreal % 5 != 0) s << "\n";
  };
  std::ostringstream r;
  r << " Note: Diagonal terms of the following matrices are the sum of corresponding row or column elements\n";
  if (open) {
    r << " \n" << showmatgau(DIa, "Delocalization index matrix" + label + " for alpha spin", 0, true);
    r << " \n Localization index" << label << " for alpha spin:\n";
    lilines(LIa, r);
    r << " \n" << showmatgau(DIb, "Delocalization index matrix" + label + " for beta spin", 0, true);
    r << " \n Localization index" << label << " for beta spin:\n";
    lilines(LIb, r);
  }
  r << " \n" << showmatgau(DI, "Total delocalization index matrix" + label, 0, true);
  r << " \n Total localization index" << label << ":\n";
  lilines(LI, r);
  if (ifuncbasin_ == 1) {
    std::vector<int> map;
    r << " \n" << BI::atmidx2attidx(*this, map, true);
    const int nat = w.natoms();
    auto atmmat = [&](const Eigen::MatrixXd& D) {
      Eigen::MatrixXd A = Eigen::MatrixXd::Zero(nat, nat);
      for (int i = 0; i < nat; ++i)
        for (int j = 0; j < nat; ++j)
          if (map[U(i)] != 0 && map[U(j)] != 0) A(i, j) = D(map[U(i)] - 1, map[U(j)] - 1);
      return A;
    };
    auto atmli = [&](const Eigen::VectorXd& L) {
      for (int i = 1; i <= nat; ++i) {
        if (map[U(i - 1)] == 0) continue;
        r << I(i, 5) << ":" << F(L(map[U(i - 1)] - 1), 9, 5);
        if (i % 5 == 0) r << "\n";
      }
      if (nat % 5 != 0) r << "\n";
    };
    if (open) {
      r << " \n" << showmatgau(atmmat(DIa), "Delocalization index matrix (atom index) for alpha spin", 0, true);
      r << " \n Localization index (atom index) for alpha spin:\n";
      atmli(LIa);
      r << " \n" << showmatgau(atmmat(DIb), "Delocalization index matrix (atom index) for beta spin", 0, true);
      r << " \n Localization index (atom index) for beta spin:\n";
      atmli(LIb);
    }
    r << " \n" << showmatgau(atmmat(DI), "Total delocalization index matrix (atom index)", 0, true);
    r << " \n Total localization index (atom index):\n";
    atmli(LI);
  }
  o << " \n" << r.str();
  if (lidi_txt) {
    *lidi_txt = r.str();
    o << " \n Done!\n";
  }
  return o.str();
}

std::string Basins::bom_txt(int grid_kind, std::string* file) {
  std::ostringstream o, f;
  o << " Generating basin overlap matrix (BOM)...\n";
  o << BI::genbom(*this, ifuncbasin_ == 1 ? grid_kind : 1);
  const int wt = static_cast<int>(w_.kind);
  for (int ib = 1; ib <= num_attractors(); ++ib) {
    if (wt == 0 || wt == 2 || wt == 3) {
      f << "Orbital overlap matrix of basin" << I(ib, 6) << "\n" << showmatgau(bom_[U(ib - 1)], "", 1, false) << " \n";
    } else {
      f << "Alpha part of orbital overlap matrix of basin" << I(ib, 6) << "\n" << showmatgau(bom_[U(ib - 1)], "", 1, false);
      if (bomb_[U(ib - 1)].rows() > 0)
        f << "Beta part of orbital overlap matrix of basin" << I(ib, 6) << "\n" << showmatgau(bomb_[U(ib - 1)], "", 1, false);
      f << " \n";
    }
  }
  if (file) *file = f.str();
  o << " \n Done, the matrices have been exported to BOM.txt in current folder\n";
  return o.str();
}

std::string Basins::aom_txt(int grid_kind, std::string* file) {
  std::ostringstream o, f;
  o << " Generating basin overlap matrix (BOM)...\n";
  o << BI::genbom(*this, ifuncbasin_ == 1 ? grid_kind : 1);
  std::vector<int> map;
  o << " \n" << BI::atmidx2attidx(*this, map, true);
  const int wt = static_cast<int>(w_.kind);
  for (int i = 1; i <= w_.natoms(); ++i) {
    const int ib = map[U(i - 1)];
    const std::string nm = A2(w_.atoms[U(i - 1)].symbol);
    // an atom without basin reads BOM(:,:,0) in the original (out of range); zeros here
    const Eigen::MatrixXd A = ib > 0 ? bom_[U(ib - 1)] : Eigen::MatrixXd::Zero(bom_[0].rows(), bom_[0].cols());
    if (wt == 0 || wt == 2 || wt == 3) {
      f << "Atomic overlap matrix of" << I(i, 6) << "(" << nm << ")\n" << showmatgau(A, "", 1, false) << " \n";
    } else {
      f << "Alpha part of atomic overlap matrix of" << I(i, 6) << "(" << nm << ")\n" << showmatgau(A, "", 1, false);
      if (!bomb_.empty() && bomb_[0].rows() > 0) {
        const Eigen::MatrixXd Bm = ib > 0 ? bomb_[U(ib - 1)] : Eigen::MatrixXd::Zero(bomb_[0].rows(), bomb_[0].cols());
        f << "Beta part of atomic overlap matrix of" << I(i, 6) << "(" << nm << ")\n" << showmatgau(Bm, "", 1, false);
      }
      f << " \n";
    }
  }
  if (file) *file = f.str();
  o << " \n Done, the matrices have been exported to AOM.txt in current folder\n";
  return o.str();
}

// ------------------------------------------------------------------------------------------------ mixed grids (7, 8)
namespace {

/// Trilinear interpolation of a 3-vector grid (linintp3dvec, function.f90:5950; isolated, orthogonal or not).
struct GradGrid {
  int nx = 0, ny = 0, nz = 0;
  Vec3 org{};
  double B[3][3]{};  // invmat_3x3(Amat), Amat(:,c) = gridv_c * n_c
  std::vector<double> g;  // 3 per point, index i + nx*(j + ny*k) (0-based)
  void interp(double x, double y, double z, double v[3]) const {
    const double r[3] = {x - org[0], y - org[1], z - org[2]};
    double f[3];
    for (int i = 0; i < 3; ++i) f[i] = B[i][0] * r[0] + B[i][1] * r[1] + B[i][2] * r[2];
    const double d1 = 1.0 / nx, d2 = 1.0 / ny, d3 = 1.0 / nz;
    int i1, i2, i3;
    double l1 = 0, h1 = 0, l2 = 0, h2 = 0, l3 = 0, h3 = 0;
    for (i1 = 1; i1 <= nx; ++i1) {
      l1 = (i1 - 1) * d1;
      h1 = l1 + d1;
      if (f[0] >= l1 && f[0] < h1) break;
    }
    for (i2 = 1; i2 <= ny; ++i2) {
      l2 = (i2 - 1) * d2;
      h2 = l2 + d2;
      if (f[1] >= l2 && f[1] < h2) break;
    }
    for (i3 = 1; i3 <= nz; ++i3) {
      l3 = (i3 - 1) * d3;
      h3 = l3 + d3;
      if (f[2] >= l3 && f[2] < h3) break;
    }
    if (!(i1 < nx && i2 < ny && i3 < nz)) {
      v[0] = v[1] = v[2] = 0;
      return;
    }
    auto c = [&](int i, int j, int k, int comp) { return g[3 * (U(i - 1) + U(nx) * (U(j - 1) + U(ny) * U(k - 1))) + U(comp)]; };
    for (int q = 0; q < 3; ++q) {
      const double lo = (c(i1, i2, i3, q) * (h1 - f[0]) * (h2 - f[1]) + c(i1 + 1, i2, i3, q) * (f[0] - l1) * (h2 - f[1]) +
                         c(i1, i2 + 1, i3, q) * (h1 - f[0]) * (f[1] - l2) + c(i1 + 1, i2 + 1, i3, q) * (f[0] - l1) * (f[1] - l2)) /
                        (d1 * d2);
      const double hi = (c(i1, i2, i3 + 1, q) * (h1 - f[0]) * (h2 - f[1]) + c(i1 + 1, i2, i3 + 1, q) * (f[0] - l1) * (h2 - f[1]) +
                         c(i1, i2 + 1, i3 + 1, q) * (h1 - f[0]) * (f[1] - l2) + c(i1 + 1, i2 + 1, i3 + 1, q) * (f[0] - l1) * (f[1] - l2)) /
                        (d1 * d2);
      v[q] = lo + (f[2] - l3) * (hi - lo) / d3;
    }
  }
};

}  // namespace

std::string Basins::integrate_mixed(int type, int func, const FuncParams& par, Eigen::VectorXd* charges) {
  std::ostringstream o;
  const Wavefunction& w = w_;
  const int nreal = num_attractors(), nat = w.natoms();
  const int ifuncint = type == -2 ? 1 : func;
  if (type != 10 && ifuncint == -1) throw Unsupported("deformation density integration (7 -> -1) needs atomic wavefunctions");
  if (type == 10)
    o << " Note: Atomic dipole/multipole moments will be calculated with respect to attractor of electron density rather than "
         "nuclear position, the discrepancy is usually very small\n";
  const bool isint = type == 1 || type == 2 || type == -2 || type == 3;
  const bool refine = type == 2 || type == -2 || type == 3;
  std::vector<double> intval(U(nreal + 2), 0.0), vol(U(nreal + 2), 0.0), vdw(U(nreal + 2), 0.0);  // offset +1
  std::vector<std::array<double, 10>> mom(U(nreal + 2));
  for (auto& m : mom) m.fill(0.0);
  o << " \n Integrating in trust sphere...\n";
  std::vector<int> a2a;
  std::vector<Vec3> cppos;
  std::vector<double> trustrad;
  std::vector<BI::Sphere> sph;
  o << BI::trust_spheres(*this, a2a, cppos, trustrad, sph, false, false);
  const EvalOptions opt = BI::eo(*this);
  for (int ia = 1; ia <= nreal; ++ia) {
    const BI::Sphere& s = sph[U(ia - 1)];
    std::vector<Vec3> pts;
    std::vector<double> pw, psw;
    std::vector<std::array<double, 3>> rr;
    for (size_t q = 0; q < s.pts.size(); ++q) {
      const Vec3& p = s.pts[q];
      const double rx = p[0] - cppos[U(ia - 1)][0], ry = p[1] - cppos[U(ia - 1)][1], rz = p[2] - cppos[U(ia - 1)][2];
      const double sw = sphere_switch(std::sqrt(rx * rx + ry * ry + rz * rz), trustrad[U(ia - 1)]);
      if (sw < 1e-7) continue;
      pts.push_back(p);
      pw.push_back(s.wts[q]);
      psw.push_back(sw);
      rr.push_back({rx, ry, rz});
    }
    const Eigen::VectorXd v = evaluate(w, type == 10 ? Func::Rho : static_cast<Func>(ifuncint), pts, par, opt);
    double acc = 0;
    auto& m = mom[U(ia + 1)];
    for (size_t q = 0; q < pts.size(); ++q) {
      if (isint) {
        acc = acc + pw[q] * v(static_cast<Eigen::Index>(q)) * psw[q];
      } else {
        const double t = pw[q] * v(static_cast<Eigen::Index>(q)) * psw[q];
        const double rx = rr[q][0], ry = rr[q][1], rz = rr[q][2];
        m[0] = m[0] + t;
        m[1] = m[1] + rx * t;
        m[2] = m[2] + ry * t;
        m[3] = m[3] + rz * t;
        m[4] = m[4] + rx * rx * t;
        m[5] = m[5] + ry * ry * t;
        m[6] = m[6] + rz * rz * t;
        m[7] = m[7] + rx * ry * t;
        m[8] = m[8] + ry * rz * t;
        m[9] = m[9] + rx * rz * t;
      }
    }
    intval[U(ia + 1)] = intval[U(ia + 1)] + acc;
  }
  if (isint) {
    o << " \n Integration result inside trust spheres\n";
    o << "  #Sphere       Integral(a.u.)\n";
    double sum = 0;
    for (int ia = 1; ia <= nreal; ++ia) {
      o << I(ia, 8) << F(intval[U(ia + 1)], 22, 10) << "\n";
      sum = sum + intval[U(ia + 1)];
    }
    o << " Sum of above values:" << F(sum, 20, 8) << "\n";
  }
  const double dv = BI::dvol(*this);
  // ---- uniform grids
  o << " \n Integrating uniform grids...\n";
  {
    std::vector<double> ip(U(nreal + 2), 0.0), vp(U(nreal + 2), 0.0), wp(U(nreal + 2), 0.0);
    std::vector<std::array<double, 10>> mp(U(nreal + 2));
    for (auto& m : mp) m.fill(0.0);
    std::vector<Vec3> fpts;  // function values needed (not from the grid)
    std::vector<int> fbas;
    std::vector<double> fsw;
    BI::interior(*this, [&](int i, int j, int k) {
      const size_t g = BI::id(*this, i, j, k);
      if (refine && interbas_[g]) return;
      const Vec3 r = BI::xyz(*this, i, j, k);
      const int ia = gridbas_[g];
      double rv[3];
      const double sw = BI::uniform_switch(cppos, trustrad, ia, r, rv);
      vp[U(ia + 1)] = vp[U(ia + 1)] + 1;
      if (cub_(static_cast<Eigen::Index>(g)) > 0.001) wp[U(ia + 1)] = wp[U(ia + 1)] + 1;
      if (sw < 1e-7) return;
      if (isint) {
        if (ifuncint == 1) {
          ip[U(ia + 1)] = ip[U(ia + 1)] + cub_(static_cast<Eigen::Index>(g)) * sw;
        } else {
          fpts.push_back(r);
          fbas.push_back(ia);
          fsw.push_back(sw);
        }
      } else {
        auto& m = mp[U(ia + 1)];
        const double t = cub_(static_cast<Eigen::Index>(g)) * sw;
        m[0] = m[0] + t;
        m[1] = m[1] + rv[0] * t;
        m[2] = m[2] + rv[1] * t;
        m[3] = m[3] + rv[2] * t;
        m[4] = m[4] + rv[0] * rv[0] * t;
        m[5] = m[5] + rv[1] * rv[1] * t;
        m[6] = m[6] + rv[2] * rv[2] * t;
        m[7] = m[7] + rv[0] * rv[1] * t;
        m[8] = m[8] + rv[1] * rv[2] * t;
        m[9] = m[9] + rv[0] * rv[2] * t;
      }
    });
    if (!fpts.empty()) {
      const Eigen::VectorXd fv = evaluate(w, static_cast<Func>(ifuncint), fpts, par, opt);
      for (size_t q = 0; q < fpts.size(); ++q) ip[U(fbas[q] + 1)] = ip[U(fbas[q] + 1)] + fv(static_cast<Eigen::Index>(q)) * fsw[q];
    }
    for (size_t t = 0; t < ip.size(); ++t) {
      intval[t] = intval[t] + ip[t] * dv;
      vol[t] = vol[t] + vp[t] * dv;
      vdw[t] = vdw[t] + wp[t] * dv;
      for (int c = 0; c < 10; ++c) mom[t][U(c)] = mom[t][U(c)] + mp[t][U(c)] * dv;
    }
  }
  // ---- boundary refinement
  if (refine) {
    GradGrid gg;
    if (type == 3) {
      o << " Generating grid data of gradient of electron density...\n";
      gg.nx = n_[0];
      gg.ny = n_[1];
      gg.nz = n_[2];
      gg.org = org_;
      double A[3][3];
      const int nn[3] = {n_[0], n_[1], n_[2]};
      for (int r = 0; r < 3; ++r)
        for (int c = 0; c < 3; ++c) A[r][c] = gv_[U(c)][U(r)] * nn[c];
      double Bm[3][3];  // invmat_3x3
      Bm[0][0] = A[1][1] * A[2][2] - A[1][2] * A[2][1];
      Bm[1][0] = A[1][2] * A[2][0] - A[1][0] * A[2][2];
      Bm[2][0] = A[1][0] * A[2][1] - A[1][1] * A[2][0];
      Bm[0][1] = A[0][2] * A[2][1] - A[0][1] * A[2][2];
      Bm[1][1] = A[0][0] * A[2][2] - A[0][2] * A[2][0];
      Bm[2][1] = A[0][1] * A[2][0] - A[0][0] * A[2][1];
      Bm[0][2] = A[0][1] * A[1][2] - A[0][2] * A[1][1];
      Bm[1][2] = A[0][2] * A[1][0] - A[0][0] * A[1][2];
      Bm[2][2] = A[0][0] * A[1][1] - A[0][1] * A[1][0];
      const double det = A[0][0] * Bm[0][0] + A[0][1] * Bm[1][0] + A[0][2] * Bm[2][0];
      for (int r = 0; r < 3; ++r)
        for (int c = 0; c < 3; ++c) gg.B[r][c] = std::abs(det) < 1e-12 ? 0.0 : Bm[r][c] / det;
      std::vector<Vec3> all;
      all.reserve(gridbas_.size());
      for (int k = 1; k <= n_[2]; ++k)
        for (int j = 1; j <= n_[1]; ++j)
          for (int i = 1; i <= n_[0]; ++i) all.push_back(BI::xyz(*this, i, j, k));
      const DensityResult d = density(w, all, 1, opt);
      gg.g.resize(3 * all.size());
      for (size_t q = 0; q < all.size(); ++q)
        for (int c = 0; c < 3; ++c) gg.g[3 * q + U(c)] = d.grad(static_cast<Eigen::Index>(q), c);
    }
    o << " Integrating grids at basin boundary...\n";
    const int nrk4lim = 100, nrk4gradswitch = 40;
    const double hsizeinit = 0.25;
    const double gd1 = std::sqrt(gv_[0][0] * gv_[0][0] + gv_[0][1] * gv_[0][1] + gv_[0][2] * gv_[0][2]);
    const double gd2 = std::sqrt(gv_[1][0] * gv_[1][0] + gv_[1][1] * gv_[1][1] + gv_[1][2] * gv_[1][2]);
    const double gd3 = std::sqrt(gv_[2][0] * gv_[2][0] + gv_[2][1] * gv_[2][1] + gv_[2][2] * gv_[2][2]);
    std::vector<double> xarr(U(n_[0])), yarr(U(n_[1])), zarr(U(n_[2]));
    for (int i = 1; i <= n_[0]; ++i) xarr[U(i - 1)] = org_[0] + (i - 1) * dx_;
    for (int j = 1; j <= n_[1]; ++j) yarr[U(j - 1)] = org_[1] + (j - 1) * dy_;
    for (int k = 1; k <= n_[2]; ++k) zarr[U(k - 1)] = org_[2] + (k - 1) * dz_;
    std::vector<double> ip(U(nreal + 2), 0.0), vp(U(nreal + 2), 0.0), wp(U(nreal + 2), 0.0);
    std::vector<Vec3> fpts;
    std::vector<int> fbas;
    std::vector<double> fsw;
    auto grad_exact = [&](double x, double y, double z, double& dens, double g[3]) { detail::rho_grad_at(w, {x, y, z}, -40.0, dens, g); };
    BI::interior(*this, [&](int ix, int iy, int iz) {
      const size_t gidx = BI::id(*this, ix, iy, iz);
      if (!interbas_[gidx]) return;
      const Vec3 r = BI::xyz(*this, ix, iy, iz);
      const int nrefine = 1;
      const double ndiv = nrefine * nrefine * nrefine;
      const double oxr = r[0] - dx_ / 2, oyr = r[1] - dy_ / 2, ozr = r[2] - dz_ / 2;
      const double dxr = dx_ / nrefine, dyr = dy_ / nrefine, dzr = dz_ / nrefine;
      const double px = oxr + (1 - 0.5) * dxr, py = oyr + (1 - 0.5) * dyr, pz = ozr + (1 - 0.5) * dzr;
      int iattref;
      if (cub_(static_cast<Eigen::Index>(gidx)) <= 0.001) {
        iattref = gridbas_[gidx];
      } else {
        double x = px, y = py, z = pz, hsize = hsizeinit;
        const double densold = 0;  // never updated in the original (the update writes a misspelt "denshold")
        int irk4;
        bool done = false;
        iattref = 0;
        for (irk4 = 1; irk4 <= nrk4lim; ++irk4) {
          double k1[3], k2[3], k3[3], k4[3], g[3], dens;
          auto unit = [](const double v[3], double k[3]) {
            const double n = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
            for (int c = 0; c < 3; ++c) k[c] = v[c] / n;
          };
          if (type == 2 || type == -2 || irk4 == 1 || irk4 == 2 || irk4 > nrk4gradswitch) {
            if (type == 3 && irk4 == nrk4gradswitch + 1) {
              x = px;
              y = py;
              z = pz;
              hsize = hsizeinit;
            }
            grad_exact(x, y, z, dens, g);
            if (dens < densold - 1e-10) hsize = hsize * 0.75;
            else if (dens > densold + 1e-10) hsize = hsizeinit;
            unit(g, k1);
            grad_exact(x + hsize / 2 * k1[0], y + hsize / 2 * k1[1], z + hsize / 2 * k1[2], dens, g);
            unit(g, k2);
            grad_exact(x + hsize / 2 * k2[0], y + hsize / 2 * k2[1], z + hsize / 2 * k2[2], dens, g);
            unit(g, k3);
            grad_exact(x + hsize * k3[0], y + hsize * k3[1], z + hsize * k3[2], dens, g);
            unit(g, k4);
          } else {
            gg.interp(x, y, z, g);
            unit(g, k1);
            gg.interp(x + hsize / 2 * k1[0], y + hsize / 2 * k1[1], z + hsize / 2 * k1[2], g);
            unit(g, k2);
            gg.interp(x + hsize / 2 * k2[0], y + hsize / 2 * k2[1], z + hsize / 2 * k2[2], g);
            unit(g, k3);
            gg.interp(x + hsize * k3[0], y + hsize * k3[1], z + hsize * k3[2], g);
            unit(g, k4);
          }
          x = x + hsize / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]);
          y = y + hsize / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]);
          z = z + hsize / 6 * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2]);
          for (int it = 1; it <= nreal; ++it) {
            const Vec3& c = cppos[U(it - 1)];
            if (std::sqrt((x - c[0]) * (x - c[0]) + (y - c[1]) * (y - c[1]) + (z - c[2]) * (z - c[2])) < trustrad[U(it - 1)]) {
              iattref = it;
              done = true;
              break;
            }
          }
          if (done) break;
          int tx, ty, tz;
          for (tx = 2; tx <= n_[0] - 1; ++tx)
            if (std::abs(x - xarr[U(tx - 1)]) < 1.01 * gd1 / 2.0) break;
          for (ty = 2; ty <= n_[1] - 1; ++ty)
            if (std::abs(y - yarr[U(ty - 1)]) < 1.01 * gd2 / 2.0) break;
          for (tz = 2; tz <= n_[2] - 1; ++tz)
            if (std::abs(z - zarr[U(tz - 1)]) < 1.01 * gd3 / 2.0) break;
          if (tx == n_[0] || ty == n_[1] || tz == n_[2]) continue;
          iattref = gridbas_[BI::id(*this, tx, ty, tz)];
          int m;
          for (m = 0; m < 26; ++m)
            if (gridbas_[BI::id(*this, tx + V26[m][0], ty + V26[m][1], tz + V26[m][2])] != iattref) break;
          if (m == 26) break;
        }
        if (irk4 == nrk4lim + 1) iattref = gridbas_[gidx];
      }
      gridbas_[gidx] = iattref;
      const double sw = BI::uniform_switch(cppos, trustrad, iattref, {px, py, pz});
      vp[U(iattref + 1)] = vp[U(iattref + 1)] + 1.0 / ndiv;
      if (cub_(static_cast<Eigen::Index>(gidx)) > 0.001) wp[U(iattref + 1)] = wp[U(iattref + 1)] + 1.0 / ndiv;
      fpts.push_back({px, py, pz});
      fbas.push_back(iattref);
      fsw.push_back(sw);
    });
    const Eigen::VectorXd fv = evaluate(w, static_cast<Func>(ifuncint), fpts, par, opt);
    for (size_t q = 0; q < fpts.size(); ++q) ip[U(fbas[q] + 1)] = ip[U(fbas[q] + 1)] + fv(static_cast<Eigen::Index>(q)) * fsw[q] / 1.0;
    for (size_t t = 0; t < ip.size(); ++t) {
      intval[t] = intval[t] + ip[t] * dv;
      vol[t] = vol[t] + vp[t] * dv;
      vdw[t] = vdw[t] + wp[t] * dv;
    }
    BI::detect_interbasin(*this);
    long nib = 0;
    for (char c : interbas_) nib += c ? 1 : 0;
    o << " Basin boundary has been updated\n";
    o << " The number of interbasin grids:" << I(nib, 12) << "\n";
  }
  // ---- summary
  bool any0 = false, anym1 = false;
  BI::interior(*this, [&](int i, int j, int k) {
    const int v = gridbas_[BI::id(*this, i, j, k)];
    if (v == 0) any0 = true;
    if (v == -1) anym1 = true;
  });
  const bool edf = nedf_electrons(w) != 0;
  const double nel = w.n_electrons() + nedf_electrons(w);
  auto zval = [&](int ia) { return edf ? static_cast<double>(w.atoms[U(ia - 1)].Z) : w.atoms[U(ia - 1)].nuclear_charge; };
  double sumint = 0, sumvdw = 0;
  for (int ia = 1; ia <= nreal; ++ia) {
    sumint = sumint + intval[U(ia + 1)];
    sumvdw = sumvdw + vdw[U(ia + 1)];
  }
  if (type == 1 || type == 2 || type == 3) {
    o << " \n";
    if (ifuncint == 1) {
      o << " Total result:\n";
      o << "   #Basin        Integral(a.u.)      Vol(Bohr^3)    Vol(rho>0.001)\n";
      for (int ia = 1; ia <= nreal; ++ia)
        o << I(ia, 8) << F(intval[U(ia + 1)], 22, 10) << F(vol[U(ia + 1)], 16, 3) << F(vdw[U(ia + 1)], 16, 3) << "\n";
      o << " Sum of above integrals:" << F(sumint, 20, 8) << "\n";
      o << " Sum of basin volumes (rho>0.001):" << F(sumvdw, 12, 3) << " Bohr^3\n";
      if (any0) o << " Integral of unassigned grids:" << F(intval[1], 20, 8) << "\n";
      if (anym1) o << " Integral of the grids travelled to box boundary:" << F(intval[0], 20, 8) << "\n";
      const double rn = sumint / nel;
      o << " \n Normalization factor of the integral of electron density is" << F(rn, 12, 6) << "\n";
      o << " The atomic charges after normalization and atomic volumes:\n";
      for (int ia = 0; ia <= nat; ++ia)
        for (int r = 1; r <= nreal; ++r) {
          if (a2a[U(r - 1)] != ia) continue;
          if (ia == 0) o << I(r, 7) << " (NNA)   Charge:" << F(-intval[U(r + 1)] / rn, 12, 6) << "     Volume:" << F(vdw[U(r + 1)], 10, 3) << " Bohr^3\n";
          else
            o << I(ia, 7) << " (" << A2(w.atoms[U(ia - 1)].symbol) << ")    Charge:" << F(zval(ia) - intval[U(r + 1)] / rn, 12, 6)
              << "     Volume:" << F(vdw[U(r + 1)], 10, 3) << " Bohr^3\n";
        }
    } else {
      o << " Total result:\n";
      o << "     Atom       Basin       Integral(a.u.)   Vol(Bohr^3)   Vol(rho>0.001)\n";
      for (int ia = 0; ia <= nat; ++ia)
        for (int r = 1; r <= nreal; ++r) {
          if (a2a[U(r - 1)] != ia) continue;
          if (ia == 0) o << "      NNA   " << I(r, 8) << F(intval[U(r + 1)], 20, 8) << F(vol[U(r + 1)], 14, 3) << F(vdw[U(r + 1)], 14, 3) << "\n";
          else
            o << I(ia, 7) << " (" << A2(w.atoms[U(ia - 1)].symbol) << ")" << I(r, 8) << F(intval[U(r + 1)], 20, 8) << F(vol[U(r + 1)], 14, 3)
              << F(vdw[U(r + 1)], 14, 3) << "\n";
        }
      o << " Sum of above integrals:" << F(sumint, 23, 8) << "\n";
      o << " Sum of basin volumes (rho>0.001):" << F(sumvdw, 12, 3) << " Bohr^3\n";
      if (any0) o << " Integral of unassigned grids:" << F(intval[1], 20, 8) << "\n";
      if (anym1) o << " Integral of the grids travelled to box boundary:" << F(intval[0], 20, 8) << "\n";
    }
  } else if (type == -2) {
    const double rn = sumint / nel;
    o << " \n Normalization factor of the integral of electron density is" << F(rn, 12, 6) << "\n";
    bool nna = false;
    for (int v : a2a) nna = nna || v == 0;
    if (nna) o << " \n The following non-nuclear attractor(s) is found:\n";
    Eigen::VectorXd q = Eigen::VectorXd::Zero(nat);  // atoms without attractor keep an undefined value in the original
    for (int ia = 0; ia <= nat; ++ia)
      for (int r = 1; r <= nreal; ++r) {
        if (a2a[U(r - 1)] != ia) continue;
        if (ia == 0) o << " Charge:" << F(-intval[U(r + 1)] / rn, 12, 6) << "     Volume:" << F(vdw[U(r + 1)], 10, 3) << " Bohr^3\n";
        else q(ia - 1) = zval(ia) - intval[U(r + 1)] / rn;
      }
    o << " \n Final atomic charges:\n";
    for (int ia = 1; ia <= nat; ++ia)
      o << " Atom" << I(ia, 5) << "(" << A2(w.atoms[U(ia - 1)].symbol) << ")" << ": " << F(q(ia - 1), 14, 8) << "\n";
    if (charges) *charges = q;
  } else if (type == 10) {
    mixed_moments_ = mom;
    mixed_cppos_ = cppos;
    mixed_a2a_ = a2a;
    o << multipoles_mixed_text(nullptr, false);
  }
  return o.str();
}

std::string Basins::multipoles_mixed_text(std::string* atom_moment, bool file) const {
  std::ostringstream o, am;
  const Wavefunction& w = w_;
  const int nreal = num_attractors(), nat = w.natoms();
  const bool edf = nedf_electrons(w) != 0;
  if (!file) o << " \n";
  o << " Note: All data shown below are in a.u.!\n \n";
  double eletot = 0, dxt = 0, dyt = 0, dzt = 0;
  for (int ia = 0; ia <= nat; ++ia)
    for (int r = 1; r <= nreal; ++r) {
      if (mixed_a2a_[U(r - 1)] != ia) continue;
      const auto& m = mixed_moments_[U(r + 1)];
      const double ele = m[0], x = m[1], y = m[2], z = m[3], xx = m[4], yy = m[5], zz = m[6], xy = m[7], yz = m[8], xz = m[9];
      if (ia == 0) o << " *****  Result of NNA" << I(r, 6) << "\n";
      else o << " *****  Result of atom" << I(ia, 6) << " (" << A2(w.atoms[U(ia - 1)].symbol) << "), corresponding to basin" << I(r, 6) << "\n";
      o << " Basin monopole moments (from electrons):" << F(-ele, 12, 6) << "\n";
      if (ia != 0) {
        const double zc = edf ? static_cast<double>(w.atoms[U(ia - 1)].Z) : w.atoms[U(ia - 1)].nuclear_charge;
        o << " Atomic charge:" << F(zc - ele, 12, 6) << "\n";
      }
      o << " Basin dipole moments:\n";
      o << " X=" << F(-x, 12, 6) << "  Y=" << F(-y, 12, 6) << "  Z=" << F(-z, 12, 6) << "  Norm=" << F(std::sqrt(x * x + y * y + z * z), 12, 6) << "\n";
      eletot = eletot + ele;
      const Vec3& c = mixed_cppos_[U(r - 1)];
      const double dex = -ele * c[0] + (-x), dey = -ele * c[1] + (-y), dez = -ele * c[2] + (-z);
      dxt = dxt + dex;
      dyt = dyt + dey;
      dzt = dzt + dez;
      o << " Basin electron contribution to molecular dipole moment:\n";
      o << " X=" << F(dex, 12, 6) << "  Y=" << F(dey, 12, 6) << "  Z=" << F(dez, 12, 6) << "  Norm=" << F(std::sqrt(dex * dex + dey * dey + dez * dez), 12, 6) << "\n";
      o << " Basin quadrupole moments (Traceless Cartesian form):\n";
      const double rr = xx + yy + zz;
      const double qxx = -(3 * xx - rr) / 2, qyy = -(3 * yy - rr) / 2, qzz = -(3 * zz - rr) / 2;
      const double Q[3][3] = {{qxx, (-3 * xy) / 2, (-3 * xz) / 2}, {(-3 * xy) / 2, qyy, (-3 * yz) / 2}, {(-3 * xz) / 2, (-3 * yz) / 2, qzz}};
      o << " XX=" << F(Q[0][0], 12, 6) << "  XY=" << F(Q[0][1], 12, 6) << "  XZ=" << F(Q[0][2], 12, 6) << "\n";
      o << " YX=" << F(Q[1][0], 12, 6) << "  YY=" << F(Q[1][1], 12, 6) << "  YZ=" << F(Q[1][2], 12, 6) << "\n";
      o << " ZX=" << F(Q[2][0], 12, 6) << "  ZY=" << F(Q[2][1], 12, 6) << "  ZZ=" << F(Q[2][2], 12, 6) << "\n";
      o << " Magnitude of the traceless quadrupole moment tensor:" << F(std::sqrt(2.0 / 3.0 * (qxx * qxx + qyy * qyy + qzz * qzz)), 12, 6) << "\n";
      const double r20 = -(3 * zz - rr) / 2.0, r2n1 = -std::sqrt(3.0) * yz, r2p1 = -std::sqrt(3.0) * xz, r2n2 = -std::sqrt(3.0) * xy,
                   r2p2 = -std::sqrt(3.0) / 2.0 * (xx - yy);
      o << " Basin quadrupole moments (Spherical harmonic form):\n";
      o << " Q_2,0 =" << F(r20, 11, 6) << "   Q_2,-1=" << F(r2n1, 11, 6) << "   Q_2,1=" << F(r2p1, 11, 6) << "\n";
      o << " Q_2,-2=" << F(r2n2, 11, 6) << "   Q_2,2 =" << F(r2p2, 11, 6) << "\n";
      o << " Magnitude: |Q_2|=" << F(std::sqrt(r20 * r20 + r2n1 * r2n1 + r2p1 * r2p1 + r2n2 * r2n2 + r2p2 * r2p2), 12, 6) << "\n";
      o << " Basin electronic spatial extent <r^2>:" << F(xx + yy + zz, 16, 6) << "\n";
      o << " Components of <r^2>:  X=" << F(xx, 15, 6) << "  Y=" << F(yy, 15, 6) << "  Z=" << F(zz, 15, 6) << "\n \n";
      if (file && ia != 0) {
        am << " Atom" << I(ia, 6) << " (" << A2(w.atoms[U(ia - 1)].symbol) << ")\n";
        am << " Atomic dipole moment:" << F(-x, 12, 6) << F(-y, 12, 6) << F(-z, 12, 6) << "\n";
        double a[9];
        for (int i = 0; i < 3; ++i)
          for (int j = 0; j < 3; ++j) a[i + 3 * j] = Q[i][j];
        double ev[3];
        LAPACKE_dsyev(102, 'V', 'U', 3, a, 3, ev);
        am << " Information of atomic quadrupole moment (Traceless Cartesian):\n";
        for (int k = 0; k < 3; ++k)
          am << " Eigenvalue " << k + 1 << ":" << F(ev[k], 12, 6) << "  Eigenvector:" << F(a[0 + 3 * k], 12, 6) << F(a[1 + 3 * k], 12, 6)
             << F(a[2 + 3 * k], 12, 6) << "\n";
        am << " \n";
      }
    }
  double nx = 0, ny = 0, nz = 0, chg = 0;
  for (const Atom& a : w.atoms) {
    nx = nx + a.xyz_bohr[0] * a.nuclear_charge;
    ny = ny + a.xyz_bohr[1] * a.nuclear_charge;
    nz = nz + a.xyz_bohr[2] * a.nuclear_charge;
    chg = chg + a.nuclear_charge;
  }
  o << " Molecular net charge:" << F(chg - eletot, 12, 6) << "\n";
  o << " Nuclear contribution to molecular dipole moment:\n";
  o << " X=" << F(nx, 12, 6) << " Y=" << F(ny, 12, 6) << " Z=" << F(nz, 12, 6) << " Norm=" << F(std::sqrt(nx * nx + ny * ny + nz * nz), 12, 6) << "\n";
  o << " Electron contribution to molecular dipole moment:\n";
  o << " X=" << F(dxt, 12, 6) << " Y=" << F(dyt, 12, 6) << " Z=" << F(dzt, 12, 6) << " Norm=" << F(std::sqrt(dxt * dxt + dyt * dyt + dzt * dzt), 12, 6) << "\n";
  const double mx = nx + dxt, my = ny + dyt, mz = nz + dzt;
  o << " Molecular dipole moment:\n";
  o << " X=" << F(mx, 12, 6) << " Y=" << F(my, 12, 6) << " Z=" << F(mz, 12, 6) << " Norm=" << F(std::sqrt(mx * mx + my * my + mz * mz), 12, 6) << "\n";
  if (atom_moment) *atom_moment = am.str();
  return o.str();
}

std::string Basins::multipoles_mixed(std::string* multipole_txt, std::string* atom_moment_txt) {
  std::string s = integrate_mixed(10, 1);
  if (multipole_txt) {
    *multipole_txt = multipoles_mixed_text(atom_moment_txt, true);
    s += " Outputting finished!\n";
  }
  return s;
}

std::string Basins::external_basin(const Cube& c, const std::vector<std::pair<int, int>>& queries) const {
  std::ostringstream o;
  o << " Loading basin.cub in current folder...\n";
  double dmax = 0;
  for (int r = 0; r < 3; ++r)
    for (int q = 0; q < 3; ++q) dmax = std::max(dmax, std::abs(gv_[U(r)][U(q)] - c.axes[U(r)][U(q)]));
  if (c.nx != n_[0] || c.ny != n_[1] || c.nz != n_[2] || dmax > 0.005) {
    o << " Error: The grid setting of this cube file is inconsistent with that of the grid data stored in memory!\n";
    o << " Error: The grid setting of basin.cub is inconsistent with present grid data\n";
    return o.str();
  }
  const double dv = BI::dvol(*this);
  for (const auto& [att, ext] : queries) {
    double pop = 0;
    BI::interior(*this, [&](int i, int j, int k) {
      const size_t g = BI::id(*this, i, j, k);
      if (std::lround(c.values(static_cast<Eigen::Index>(g))) == ext && gridbas_[g] == att) pop = pop + cub_(static_cast<Eigen::Index>(g));
    });
    pop = pop * dv;
    o << " Population of attractor" << I(att, 4) << " in external basin" << I(ext, 4) << " is" << F(pop, 12, 5) << "\n";
  }
  return o.str();
}

std::string Basins::help_helv(const std::vector<int>& basins, double elf_thres, double rho_thres) const {
  std::ostringstream o;
  o << " Integrating, please wait patiently...\n";
  const std::vector<Vec3> pts = BI::interior_points(*this);
  const Eigen::VectorXd rho = evaluate(w_, Func::Rho, pts, {}, BI::eo(*this));
  const Eigen::VectorXd elf = evaluate(w_, Func::ELF, pts, {}, BI::eo(*this));
  const double dv = BI::dvol(*this);
  for (int ib : basins) {
    double help = 0, helv = 0, pop = 0, vol = 0;
    size_t q = 0;
    BI::interior(*this, [&](int i, int j, int k) {
      const size_t qq = q++;
      if (gridbas_[BI::id(*this, i, j, k)] != ib) return;
      const double r = rho(static_cast<Eigen::Index>(qq)), e = elf(static_cast<Eigen::Index>(qq));
      if (r > rho_thres && e > elf_thres) {
        help = help + r;
        helv = helv + 1;
      }
      pop = pop + r;
      vol = vol + 1;
    });
    help *= dv;
    helv *= dv;
    pop *= dv;
    vol *= dv;
    o << " \n";
    if (basins.size() > 1) o << " ------ Information of basin" << I(ib, 6) << "\n";
    o << " Basin information: (constraints are not taken into account)\n";
    o << " Population:" << F(pop, 8, 4) << "   Volume:" << F(vol, 10, 4) << " Bohr^3\n \n";
    o << " High ELF localization domain population (HELP):" << F(help, 10, 4) << "\n";
    o << " High ELF localization domain volume (HELV):    " << F(helv, 10, 4) << " Bohr^3\n";
  }
  return o.str();
}

std::string Basins::orbital_composition(const std::vector<std::string>& queries, std::string* orbcomp_txt) {
  std::ostringstream o;
  const Wavefunction& w = w_;
  const int nreal = num_attractors(), nat = w.natoms(), nmo = static_cast<int>(w.occ.size());
  std::vector<int> a2a(U(nreal), 0), atm2att(U(nat + 1), 0);
  if (ifuncbasin_ == 1) {
    a2a = BI::att2atm(*this);
    for (int r = 1; r <= nreal; ++r) atm2att[U(a2a[U(r - 1)])] = r;
  }
  const double dv = BI::dvol(*this);
  const std::vector<Vec3> pts = BI::interior_points(*this);
  std::vector<int> bas;
  BI::interior(*this, [&](int i, int j, int k) { bas.push_back(gridbas_[BI::id(*this, i, j, k)]); });
  for (const std::string& q0 : queries) {
    const std::string q = trim(q0);
    if (q == "-1") {
      for (int i = 0; i < nmo; ++i)
        o << " Orbital:" << I(i + 1, 5) << " Energy(a.u.):" << F(w.energy[U(i)], 14, 8) << " Occ:" << F(w.occ[U(i)], 14, 8)
          << " Type: " << orbtypename(w.spin[U(i)]) << "\n";
    } else if (q == "-4") {
      if (ifuncbasin_ != 1) {
        o << " Error: This option is meaningful only when the function used to partition the basins is electron density!\n";
        continue;
      }
      std::vector<int> all(U(nmo));
      for (int i = 0; i < nmo; ++i) all[U(i)] = i;
      Eigen::MatrixXd comp = Eigen::MatrixXd::Zero(nmo, nreal);
      const size_t chunk = 2048;
      for (size_t s0 = 0; s0 < pts.size(); s0 += chunk) {
        const size_t s1 = std::min(pts.size(), s0 + chunk);
        const Eigen::MatrixXd v = orbital_values(w, std::span<const Vec3>(pts.data() + s0, s1 - s0), all, BI::eo(*this));
        for (size_t p = s0; p < s1; ++p) {
          const int r = bas[p];
          if (r < 1) continue;
          for (int i = 0; i < nmo; ++i) comp(i, r - 1) = comp(i, r - 1) + v(static_cast<Eigen::Index>(p - s0), i) * v(static_cast<Eigen::Index>(p - s0), i);
        }
      }
      comp *= dv;
      std::ostringstream f;
      for (int i = 0; i < nmo; ++i) {
        f << " Orbital" << I(i + 1, 6) << "\n";
        double norm = 0;
        for (int r = 0; r < nreal; ++r) norm = norm + comp(i, r);
        for (int a = 1; a <= nat; ++a) {
          // an atom without attractor reads comparr(imo,0) in the original (out of range); zero here
          const double c = atm2att[U(a)] > 0 ? comp(i, atm2att[U(a)] - 1) : 0.0;
          f << I(a, 6) << F(c / norm * 100, 11, 3) << " %\n";
        }
      }
      if (orbcomp_txt) *orbcomp_txt = f.str();
      o << " Done! orbcomp.txt has been exported to current folder\n";
      if (nreal != nat)
        o << " Note: The number of attractors is unequal to number of atoms, therefore the sum of atom contributions is not equal to 100 %\n";
    } else if (q.rfind("-9", 0) == 0) {
      if (ifuncbasin_ != 1) {
        o << " Error: This option is meaningful only when the function used to partition the basins is electron density!\n";
        continue;
      }
      const std::string l = q.size() > 3 ? q.substr(3) : "";
      frag_.clear();
      std::stringstream ss(l);
      std::string t;
      while (std::getline(ss, t, ',')) {
        const size_t d = t.find('-');
        if (d != std::string::npos && d > 0)
          for (int x = std::stoi(t.substr(0, d)); x <= std::stoi(t.substr(d + 1)); ++x) frag_.push_back(x);
        else if (!trim(t).empty()) frag_.push_back(std::stoi(t));
      }
    } else {
      int imo = 0;
      if (q.find('b') != std::string::npos && q.find('h') == std::string::npos && q.find('l') == std::string::npos) {
        int istart;
        for (istart = 1; istart <= nmo; ++istart)
          if (w.spin[U(istart - 1)] == Spin::Beta) break;
        imo = istart - 1 + std::stoi(q.substr(0, q.find('b')));
      } else if (q.find('h') != std::string::npos || q.find('l') != std::string::npos) {
        throw Unsupported("orbital labels (h/l) in basin orbital composition");
      } else {
        imo = std::stoi(q);
      }
      o << " Orbital:" << I(imo, 5) << "  Energy(a.u.):" << F(w.energy.at(U(imo - 1)), 14, 6) << "  Occ:" << F(w.occ[U(imo - 1)], 10, 5)
        << "  Type: " << orbtypename(w.spin[U(imo - 1)]) << "\n";
      const std::vector<int> one{imo - 1};
      std::vector<double> iv(U(nreal + 2), 0.0);
      const size_t chunk = 8192;
      for (size_t s0 = 0; s0 < pts.size(); s0 += chunk) {
        const size_t s1 = std::min(pts.size(), s0 + chunk);
        const Eigen::MatrixXd v = orbital_values(w, std::span<const Vec3>(pts.data() + s0, s1 - s0), one, BI::eo(*this));
        for (size_t p = s0; p < s1; ++p) {
          const double x = v(static_cast<Eigen::Index>(p - s0), 0);
          iv[U(bas[p] + 1)] = iv[U(bas[p] + 1)] + x * x;
        }
      }
      for (auto& x : iv) x = x * dv;
      double sum = 0;
      for (int r = 1; r <= nreal; ++r) sum = sum + iv[U(r + 1)];
      o << " Sum of raw contributions:" << F(sum * 100, 18, 3) << " %\n";
      for (auto& x : iv) x = x / sum;
      o << " \n Final data after normalization:\n";
      for (int r = 1; r <= nreal; ++r) o << " Basin:" << I(r, 8) << "   Contribution:" << F(iv[U(r + 1)] * 100, 10, 3) << " %\n";
      if (ifuncbasin_ == 1) {
        o << " \n Contributions from atoms:\n";
        for (int a = 0; a <= nat; ++a)
          for (int r = 1; r <= nreal; ++r) {
            if (a2a[U(r - 1)] != a) continue;
            if (a == 0) o << I(r, 7) << " (NNA)   Contribution:" << F(iv[U(r + 1)] * 100, 8, 3) << " %\n";
            else o << I(a, 7) << " (" << A2(w.atoms[U(a - 1)].symbol) << ")    Contribution:" << F(iv[U(r + 1)] * 100, 8, 3) << " %\n";
          }
        double odi = 0;
        for (int r = 1; r <= nreal; ++r) odi = odi + (iv[U(r + 1)] * 100) * (iv[U(r + 1)] * 100);
        o << " \n Orbital delocalization index:" << F(odi / 100, 8, 2) << "\n";
        if (!frag_.empty()) {
          double cf = 0;
          for (int a : frag_) cf = cf + (atm2att[U(a)] > 0 ? iv[U(atm2att[U(a)] + 1)] : 0.0);
          o << " \n Composition of the fragment:" << F(cf * 100, 8, 3) << " %\n";
          double od = 0;
          for (int a : frag_) {
            const double v = (atm2att[U(a)] > 0 ? iv[U(atm2att[U(a)] + 1)] : 0.0) * 100 / cf;
            od = od + v * v;
          }
          o << " Orbital delocalization index of the fragment:" << F(od / 100, 8, 2) << "\n";
        }
      }
    }
  }
  return o.str();
}

std::string Basins::elf_labels() const {
  std::ostringstream o;
  const Wavefunction& w = w_;
  for (const Atom& a : w.atoms)
    if (a.Z > 103) return " \n Error: There are atom(s) with element index larger than 103, this function is unable to use in this case\n";
  static const double core_r[104] = {0, 0, 1, 1.512, 1.012, 0.726, 0.57, 0.468, 0.392, 0.338, 0.296, 2.102, 1.674, 1.386, 1.174, 1.018,
                                     0.904, 0.81, 0.732, 3.028, 2.498, 2.382, 2.290, 2.200, 2.356, 2.052, 1.988, 1.940, 1.884, 2.134,
                                     1.786, 1.524, 1.376, 1.252, 1.158, 1.076, 1.002, 3.396, 2.878, 2.668, 2.574, 2.746, 2.940, 2.462,
                                     2.852, 2.876, 2.819, 2.762, 2.298, 1.974, 1.766, 1.618, 1.512, 1.416, 1.330, 3.906, 3.330, 2.998,
                                     2.938, 3.084, 3.036, 2.990, 2.948, 2.912, 2.682, 2.830, 2.794, 2.760, 2.730, 2.700, 2.672, 2.412,
                                     2.368, 2.338, 2.344, 2.364, 2.370, 2.442, 2.513, 2.513, 2.584, 2.310, 1.942, 1.736, 1.634, 1.540,
                                     1.454, 4.112, 3.402, 3.182, 2.990, 3.036, 3.088, 3.036, 3.136, 3.086, 2.750, 2.994, 2.956, 2.916,
                                     2.874, 2.836, 2.802, 2.448};
  const int nreal = num_attractors(), nat = w.natoms();
  std::vector<int> nmem(U(nreal), 0);
  std::vector<std::vector<int>> mem(U(nreal), std::vector<int>(20, 0));
  o << " Assigning labels for core basins...\n";
  for (int r = 0; r < nreal; ++r) {
    bool done = false;
    for (int a : realtable_[U(r)]) {
      const Vec3& p = attxyz_[U(a - 1)];
      for (int i = 0; i < nat; ++i) {
        const Vec3& x = w.atoms[U(i)].xyz_bohr;
        if (std::sqrt((p[0] - x[0]) * (p[0] - x[0]) + (p[1] - x[1]) * (p[1] - x[1]) + (p[2] - x[2]) * (p[2] - x[2])) < core_r[w.atoms[U(i)].Z]) {
          nmem[U(r)] = -1;
          mem[U(r)][0] = i + 1;
          done = true;
          break;
        }
      }
      if (done) break;
    }
  }
  o << " Assigning labels for valence basins...\n";
  // rho at the boundary grid points (evaluated once; the original evaluates them per attractor)
  std::vector<Vec3> bp;
  std::vector<size_t> bidx;
  BI::interior(*this, [&](int i, int j, int k) {
    const size_t g = BI::id(*this, i, j, k);
    if (interbas_[g] && gridbas_[g] >= 1) {
      bp.push_back(BI::xyz(*this, i, j, k));
      bidx.push_back(g);
    }
  });
  const Eigen::VectorXd brho = evaluate(w, Func::Rho, bp, {}, BI::eo(*this));
  std::map<size_t, double> rhoat;
  for (size_t q = 0; q < bidx.size(); ++q) rhoat[bidx[q]] = brho(static_cast<Eigen::Index>(q));
  const int nx = n_[0], ny = n_[1], nz = n_[2];
  for (int r = 1; r <= nreal; ++r) {
    if (nmem[U(r - 1)] == -1) continue;
    if (realtable_[U(r - 1)].size() == 1)
      for (int i = 0; i < nat; ++i)
        if (w.atoms[U(i)].Z <= 2) {
          const Vec3& p = realatt_[U(r - 1)];
          const Vec3& x = w.atoms[U(i)].xyz_bohr;
          if (std::sqrt((p[0] - x[0]) * (p[0] - x[0]) + (p[1] - x[1]) * (p[1] - x[1]) + (p[2] - x[2]) * (p[2] - x[2])) < 0.2) {
            nmem[U(r - 1)] = 1;
            mem[U(r - 1)][0] = i + 1;
            break;
          }
        }
    BI::interior(*this, [&](int ix, int iy, int iz) {
      const size_t g = BI::id(*this, ix, iy, iz);
      if (!(interbas_[g] && gridbas_[g] == r)) return;
      if (rhoat[g] < 0.001) return;
      for (int k = iz - 2; k <= iz + 2; ++k) {
        bool next_k = false;
        for (int j = iy - 2; j <= iy + 2 && !next_k; ++j)
          for (int i = ix - 2; i <= ix + 2; ++i) {
            if (i < 1 || i > nx || j < 1 || j > ny || k < 1 || k > nz) continue;
            const int nei = gridbas_[BI::id(*this, i, j, k)];
            if (nei <= 0) {  // "cycle cycsurr" continues the outermost (k) loop
              next_k = true;
              break;
            }
            if (nmem[U(nei - 1)] == -1) {
              const int jatm = mem[U(nei - 1)][0];
              const int nm = nmem[U(r - 1)];
              bool have = false;
              for (int t = 0; t < nm; ++t) have = have || mem[U(r - 1)][U(t)] == jatm;
              if (!have) {
                nmem[U(r - 1)] = nm + 1;
                mem[U(r - 1)][U(nm)] = jatm;
              }
              return;  // exit cycsurr
            }
          }
      }
    });
  }
  for (int r = 0; r < nreal; ++r) {
    const int nm = nmem[U(r)];
    if (nm >= 2)
      for (int i = 0; i < nm; ++i)
        for (int j = i + 1; j < nm; ++j)
          if (mem[U(r)][U(i)] > mem[U(r)][U(j)]) std::swap(mem[U(r)][U(i)], mem[U(r)][U(j)]);
  }
  std::vector<std::string> lab(U(nreal));
  for (int r = 0; r < nreal; ++r) {
    if (nmem[U(r)] == -1) {
      const int a = mem[U(r)][0];
      lab[U(r)] = "C(" + trim(A2(w.atoms[U(a - 1)].symbol)) + std::to_string(a) + ")";
    } else {
      std::string s;
      for (int t = 0; t < nmem[U(r)]; ++t) {
        const int a = mem[U(r)][U(t)];
        s += (t ? "," : "") + trim(A2(w.atoms[U(a - 1)].symbol)) + std::to_string(a);
      }
      lab[U(r)] = "V(" + s + ")";
    }
  }
  o << " Evaluating basin populations and volumes, please wait...\n";
  const std::vector<Vec3> pts = BI::interior_points(*this);
  const Eigen::VectorXd rho = evaluate(w, Func::Rho, pts, {}, BI::eo(*this));
  std::vector<double> pop(U(nreal + 2), 0.0), vol(U(nreal + 2), 0.0);
  size_t q = 0;
  BI::interior(*this, [&](int i, int j, int k) {
    const int r = gridbas_[BI::id(*this, i, j, k)];
    pop[U(r + 1)] = pop[U(r + 1)] + rho(static_cast<Eigen::Index>(q++));
    vol[U(r + 1)] = vol[U(r + 1)] + 1;
  });
  const double dv = BI::dvol(*this);
  for (auto& x : pop) x = x * dv;
  for (auto& x : vol) x = x * dv;
  const double b3 = kB2A * kB2A * kB2A;
  o << " \n The following information is printed according to basin indices\n";
  o << " Basin indices, populations (e), volumes (Angstrom^3) and assigned labels:\n";
  double score = 0, sval = 0;
  for (int r = 1; r <= nreal; ++r) {
    o << " Basin" << I(r, 5) << "  Pop.:" << F(pop[U(r + 1)], 8, 4) << "  Vol.:" << F(vol[U(r + 1)] * b3, 9, 3) << "  Label: " << lab[U(r - 1)] << "\n";
    if (nmem[U(r - 1)] == -1) score = score + pop[U(r + 1)];
    else sval = sval + pop[U(r + 1)];
  }
  o << " \n Sum of core basin populations:   " << F(score, 12, 4) << "\n";
  o << " Sum of valence basin populations:" << F(sval, 12, 4) << "\n";
  o << " Sum of all basin populations:    " << F(score + sval, 12, 4) << "\n";
  o << " \n Sorting basins according to labels...\n";
  std::vector<int> idx(U(nreal));
  for (int r = 0; r < nreal; ++r) idx[U(r)] = r + 1;
  for (int i = 0; i < nreal; ++i)
    for (int j = i + 1; j < nreal; ++j)
      if (nmem[U(idx[U(i)] - 1)] > nmem[U(idx[U(j)] - 1)]) std::swap(idx[U(i)], idx[U(j)]);
  for (int nm = -1; nm <= 20; ++nm) {
    int cnt = 0;
    for (int r = 0; r < nreal; ++r) cnt += nmem[U(r)] == nm;
    if (cnt <= 1) continue;
    int ib, ie;
    for (ib = 1; ib <= nreal; ++ib)
      if (nmem[U(idx[U(ib - 1)] - 1)] == nm) break;
    for (ie = nreal; ie >= 1; --ie)
      if (nmem[U(idx[U(ie - 1)] - 1)] == nm) break;
    for (int im = 1; im <= std::abs(nm); ++im)
      for (int i = ib; i <= ie; ++i) {
        const int ia = idx[U(i - 1)];  // read once before the j loop, as the original (stale after a swap)
        for (int j = i + 1; j <= ie; ++j) {
          const int ja = idx[U(j - 1)];
          if (mem[U(ia - 1)][U(im - 1)] > mem[U(ja - 1)][U(im - 1)]) {
            if (im >= 2 && mem[U(ia - 1)][U(im - 2)] < mem[U(ja - 1)][U(im - 2)]) continue;
            std::swap(idx[U(i - 1)], idx[U(j - 1)]);
          }
        }
      }
  }
  o << " The following information is printed according to order of basin labels\n";
  o << " Basin indices, populations (e), volumes (Angstrom^3) and assigned labels\n";
  for (int t = 1; t <= nreal; ++t) {
    const int r = idx[U(t - 1)];
    o << " #" << I(t, 5) << "  Basin" << I(r, 5) << "  Pop.:" << F(pop[U(r + 1)], 8, 4) << "  Vol.:" << F(vol[U(r + 1)] * b3, 9, 3)
      << "  Label: " << lab[U(r - 1)] << "\n";
  }
  o << " \n";
  for (int nm = -1; nm <= 20; ++nm) {
    if (nm == 0) continue;
    std::vector<int> l;
    for (int t = 0; t < nreal; ++t)
      if (nmem[U(idx[U(t)] - 1)] == nm) l.push_back(idx[U(t)]);
    if (l.empty()) continue;
    if (nm == -1) o << " Number of core basins is" << I(static_cast<long>(l.size()), 6) << ", their indices:\n";
    else o << " Number of " << I(nm, 2) << "-synaptic basins is" << I(static_cast<long>(l.size()), 6) << ", their indices:\n";
    o << " " << arr2str_2(l) << "\n";
  }
  return o.str();
}

// ------------------------------------------------------------------------------------------------ P3 entries
namespace {
BasinGridSetup quality_grid(int quality) {
  BasinGridSetup g;
  g.mode = quality;
  return g;
}
}  // namespace

std::string aim_charges(const Wavefunction& w, int quality, Eigen::VectorXd* charges, std::string* chg_text, int nthreads) {
  Basins b(w, nthreads);
  b.method = 3;
  std::string s = b.generate(1, quality_grid(quality));
  b.ifuncbasin_ = 0;  // generatebasin_wrapper(2, ...) does not set ifuncbasin
  Eigen::VectorXd q;
  s += b.integrate_mixed(-2, 1, {}, &q);
  if (charges) *charges = q;
  if (chg_text) *chg_text = chg_file_text(w, q);
  return s;
}

std::string aim_di(const Wavefunction& w, int quality, double bndordthres, Eigen::MatrixXd* di, int nthreads) {
  Basins b(w, nthreads);
  b.method = 3;
  std::ostringstream o;
  o << b.generate(1, quality_grid(quality));
  b.ifuncbasin_ = 0;  // generatebasin_wrapper(2, ...) does not set ifuncbasin, so genBOM(3) uses the uniform grid
  o << " Generating basin overlap matrix (BOM)...\n";
  o << BasinImpl::genbom(b, 1);
  Eigen::MatrixXd DI, DIa, DIb;
  Eigen::VectorXd LI, LIa, LIb;
  o << BasinImpl::di_matrices(b, DI, DIa, DIb, LI, LIa, LIb);
  std::vector<int> map;
  BasinImpl::atmidx2attidx(b, map, false);
  const int nat = w.natoms(), wt = static_cast<int>(w.kind);
  const bool open = wt == 1 || wt == 2 || wt == 4;
  Eigen::MatrixXd A = Eigen::MatrixXd::Zero(nat, nat), Aa = A, Ab = A;  // unmapped atoms are uninitialized in the original
  for (int i = 0; i < nat; ++i)
    for (int j = 0; j < nat; ++j) {
      if (map[U(i)] == 0 || map[U(j)] == 0) continue;
      A(i, j) = DI(map[U(i)] - 1, map[U(j)] - 1);
      if (open) {
        Aa(i, j) = DIa(map[U(i)] - 1, map[U(j)] - 1);
        Ab(i, j) = DIb(map[U(i)] - 1, map[U(j)] - 1);
      }
    }
  o << " \n DI with absolute value >=" << F(bndordthres, 10, 6) << "\n";
  int cnt = 0;
  for (int i = 1; i <= nat; ++i)
    for (int j = i + 1; j <= nat; ++j) {
      if (!(A(i - 1, j - 1) >= bndordthres)) continue;
      ++cnt;
      const std::string ni = "(" + A2(w.atoms[U(i - 1)].symbol) + ")", nj = "(" + A2(w.atoms[U(j - 1)].symbol) + ")";
      if (!open)
        o << " #" << I(cnt, 5) << ":     " << I(i, 5) << ni << I(j, 5) << nj << F(A(i - 1, j - 1), 14, 8) << "\n";
      else
        o << " #" << I(cnt, 5) << ":" << I(i, 5) << ni << I(j, 5) << nj << " Alpha: " << F(Aa(i - 1, j - 1), 10, 6) << " Beta:"
          << F(Ab(i - 1, j - 1), 10, 6) << " Total:" << F(A(i - 1, j - 1), 10, 6) << "\n";
    }
  if (di) *di = A;
  return o.str();
}

}  // namespace openmtf

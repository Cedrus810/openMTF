// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#include <cstdarg>
#include "openmtf/grids.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <limits>
#include <optional>

#include <Eigen/SVD>
#include <sstream>
#include <stdexcept>

#include "fortran_fmt.hpp"
#include "linalg3.hpp"

extern "C" int LAPACKE_dgesvd(int matrix_layout, char jobu, char jobvt, int m, int n, double* a, int lda,
                               double* s, double* u, int ldu, double* vt, int ldvt, double* superb);
#include "esp_old.hpp"
#include "libreta.hpp"

namespace openmtf {

namespace {
constexpr double kPi = 3.141592653589793;
constexpr double kB2A = 0.529177210903;

std::FILE* open_w(const std::string& path) {
  std::FILE* f = std::fopen(path.c_str(), "w");
  if (!f) throw std::runtime_error("cannot write " + path);
  return f;
}
double minc(const Wavefunction& w, int c) {
  double m = std::numeric_limits<double>::infinity();
  for (const auto& a : w.atoms) m = std::min(m, a.xyz_bohr[static_cast<size_t>(c)]);
  return m;
}
double maxc(const Wavefunction& w, int c) {
  double m = -std::numeric_limits<double>::infinity();
  for (const auto& a : w.atoms) m = std::max(m, a.xyz_bohr[static_cast<size_t>(c)]);
  return m;
}
}  // namespace

// ---------------------------------------------------------------- line
namespace {
void finish_line(LineSpec& s) {
  for (int c = 0; c < 3; ++c) s.trans[static_cast<size_t>(c)] = (s.end[static_cast<size_t>(c)] - s.org[static_cast<size_t>(c)]) / s.npts;
  s.transr = std::sqrt(s.trans[0] * s.trans[0] + s.trans[1] * s.trans[1] + s.trans[2] * s.trans[2]);
}
}  // namespace

LineSpec line_from_atoms(const Wavefunction& w, int a1, int a2, int npts, double aug1D) {
  if (a1 == a2 || a1 < 0 || a2 < 0 || a1 >= w.natoms() || a2 >= w.natoms())
    throw std::invalid_argument("line: invalid atom indices");
  const Vec3& o = w.atoms[static_cast<size_t>(a1)].xyz_bohr;
  const Vec3& e = w.atoms[static_cast<size_t>(a2)].xyz_bohr;
  const double ratio =
      std::sqrt((e[0] - o[0]) * (e[0] - o[0]) + (e[1] - o[1]) * (e[1] - o[1]) + (e[2] - o[2]) * (e[2] - o[2])) / aug1D;
  LineSpec s;
  s.npts = npts;
  for (size_t c = 0; c < 3; ++c) {
    s.org[c] = o[c] - (e[c] - o[c]) / ratio;
    s.end[c] = e[c] + (e[c] - o[c]) / ratio;
  }
  finish_line(s);
  return s;
}

LineSpec line_from_points(const Vec3& p1, const Vec3& p2, int npts) {
  LineSpec s;
  s.npts = npts;
  s.org = p1;
  s.end = p2;
  finish_line(s);
  return s;
}

std::vector<Vec3> line_points(const LineSpec& s) {
  std::vector<Vec3> p(static_cast<size_t>(s.npts));
  for (int ipt = 1; ipt <= s.npts; ++ipt)
    for (size_t c = 0; c < 3; ++c) p[static_cast<size_t>(ipt - 1)][c] = s.org[c] + (ipt - 1) * s.trans[c];
  return p;
}

LineStats line_stats(const LineSpec& s, const Eigen::VectorXd& v) {
  LineStats r;
  r.min = v.minCoeff();
  r.max = v.maxCoeff();
  double sum = 0;
  for (Eigen::Index i = 0; i < v.size(); ++i) sum += v(i);
  r.sum = sum;
  r.integral = sum * s.transr;
  return r;
}

std::string line_txt(const LineSpec& s, const Eigen::VectorXd& v) {
  std::string out;
  for (int ipt = 1; ipt <= s.npts; ++ipt) {
    std::string line;
    for (size_t c = 0; c < 3; ++c) line += detail::fmt_F((s.org[c] + (ipt - 1) * s.trans[c]) * kB2A, 12, 6);
    line += detail::fmt_F(ipt * s.transr * kB2A, 12, 6);
    line += detail::fmt_1PE(v(ipt - 1), 20, 10, 3);
    out += line + "\n";
  }
  return out;
}

void write_line_txt(const std::string& path, const LineSpec& s, const Eigen::VectorXd& v) {
  std::FILE* f = open_w(path);
  const std::string text = line_txt(s, v);
  std::fwrite(text.data(), 1, text.size(), f);
  std::fclose(f);
}

// ---------------------------------------------------------------- plane
PlaneSpec plane_axis(const Wavefunction& w, int type, double fixed, int n1, int n2, double aug2D) {
  if (type < 1 || type > 3) throw std::invalid_argument("plane_axis: type must be 1, 2 or 3");
  if (w.natoms() == 0) throw std::invalid_argument("plane_axis: no atoms");
  PlaneSpec s;
  s.type = type;
  s.n1 = n1;
  s.n2 = n2;
  const double aug2D2 = aug2D;
  const int c1 = type == 3 ? 1 : 0;  // XY: x,y | XZ: x,z | YZ: y,z
  const int c2 = type == 1 ? 1 : 2;
  const int cf = type == 1 ? 2 : (type == 2 ? 1 : 0);
  s.org[static_cast<size_t>(c1)] = minc(w, c1) - aug2D;
  s.org[static_cast<size_t>(c2)] = minc(w, c2) - aug2D2;
  s.org[static_cast<size_t>(cf)] = fixed;
  s.v1[static_cast<size_t>(c1)] = (maxc(w, c1) + aug2D - s.org[static_cast<size_t>(c1)]) / n1;
  s.v2[static_cast<size_t>(c2)] = (maxc(w, c2) + aug2D2 - s.org[static_cast<size_t>(c2)]) / n2;
  s.d1 = s.v1[static_cast<size_t>(c1)];
  s.d2 = s.v2[static_cast<size_t>(c2)];
  return s;
}

PlaneSpec plane_three_points(const Vec3& a1, const Vec3& a2, const Vec3& a3, int n1, int n2, double aug2D,
                             double transd1, double transd2, double rotplane_deg, int type) {
  const double aug2D2 = aug2D;
  double v1x = a1[0] - a2[0], v1y = a1[1] - a2[1], v1z = a1[2] - a2[2];
  double v2x = a3[0] - a2[0], v2y = a3[1] - a2[1], v2z = a3[2] - a2[2];
  const double rnorm1 = std::sqrt(v1x * v1x + v1y * v1y + v1z * v1z);
  double rnorm2 = std::sqrt(v2x * v2x + v2y * v2y + v2z * v2z);
  if (std::abs(v1x * v2x + v1y * v2y + v1z * v2z) / (rnorm1 * rnorm2) > 0.999)
    throw std::invalid_argument("plane: the three points lie (nearly) on one line");
  const double rangle = std::acos(std::abs(v1x * v2x + v1y * v2y + v1z * v2z) / (rnorm1 * rnorm2));
  const double dist1 = rnorm1 + 2 * aug2D;
  const double dist2 = rnorm2 * std::cos(kPi / 2 - rangle) + 2 * aug2D2;
  const double d1 = dist1 / n1, d2 = dist2 / n2;
  v1x = v1x * d1 / rnorm1;
  v1y = v1y * d1 / rnorm1;
  v1z = v1z * d1 / rnorm1;
  const double schmit = (v1x * v2x + v1y * v2y + v1z * v2z) / (v1x * v1x + v1y * v1y + v1z * v1z);
  v2x = v2x - schmit * v1x;
  v2y = v2y - schmit * v1y;
  v2z = v2z - schmit * v1z;
  rnorm2 = std::sqrt(v2x * v2x + v2y * v2y + v2z * v2z);
  v2x = v2x * d2 / rnorm2;
  v2y = v2y * d2 / rnorm2;
  v2z = v2z * d2 / rnorm2;
  double ox = a2[0] - aug2D / d1 * v1x - aug2D2 / d2 * v2x;
  double oy = a2[1] - aug2D / d1 * v1y - aug2D2 / d2 * v2y;
  double oz = a2[2] - aug2D / d1 * v1z - aug2D2 / d2 * v2z;
  if (transd1 != 0 || transd2 != 0) {
    ox = ox - transd1 * v1x / d1 - transd2 * v2x / d2;
    oy = oy - transd1 * v1y / d1 - transd2 * v2y / d2;
    oz = oz - transd1 * v1z / d1 - transd2 * v2z / d2;
  }
  if (rotplane_deg != 0) {
    const double xc = ox + dist1 / 2.0 * v1x / d1 + dist2 / 2.0 * v2x / d2;
    const double yc = oy + dist1 / 2.0 * v1y / d1 + dist2 / 2.0 * v2y / d2;
    const double zc = oz + dist1 / 2.0 * v1z / d1 + dist2 / 2.0 * v2z / d2;
    double e1[3] = {v1x, v1y, v1z}, e2[3] = {v2x, v2y, v2z};
    const double n1n = std::sqrt(e1[0] * e1[0] + e1[1] * e1[1] + e1[2] * e1[2]);
    const double n2n = std::sqrt(e2[0] * e2[0] + e2[1] * e2[1] + e2[2] * e2[2]);
    for (int c = 0; c < 3; ++c) {
      e1[c] /= n1n;
      e2[c] /= n2n;
    }
    const double rot = -rotplane_deg / 180 * kPi;
    double r1[3], r2[3];
    for (int c = 0; c < 3; ++c) {
      r1[c] = (std::cos(rot) * e1[c] - std::sin(rot) * e2[c]) * d1;
      r2[c] = (std::cos(rot) * e2[c] + std::sin(rot) * e1[c]) * d2;
    }
    v1x = r1[0]; v1y = r1[1]; v1z = r1[2];
    v2x = r2[0]; v2y = r2[1]; v2z = r2[2];
    ox = xc - dist1 / 2.0 * v1x / d1 - dist2 / 2.0 * v2x / d2;
    oy = yc - dist1 / 2.0 * v1y / d1 - dist2 / 2.0 * v2y / d2;
    oz = zc - dist1 / 2.0 * v1z / d1 - dist2 / 2.0 * v2z / d2;
  }
  PlaneSpec s;
  s.type = type;
  s.n1 = n1;
  s.n2 = n2;
  s.d1 = d1;
  s.d2 = d2;
  s.org = {ox, oy, oz};
  s.v1 = {v1x, v1y, v1z};
  s.v2 = {v2x, v2y, v2z};
  return s;
}

PlaneSpec plane_vectors(const Vec3& org, const Vec3& v1, const Vec3& v2, int n1, int n2) {
  PlaneSpec s;
  s.type = 6;
  s.n1 = n1;
  s.n2 = n2;
  s.org = org;
  s.v1 = v1;
  s.v2 = v2;
  s.d1 = std::sqrt(v1[0] * v1[0] + v1[1] * v1[1] + v1[2] * v1[2]);
  s.d2 = std::sqrt(v2[0] * v2[0] + v2[1] * v2[1] + v2[2] * v2[2]);
  return s;
}

PlaneSpec plane_bond(const Wavefunction& w, int i1, int i2, int j1, int j2, int j3, double dist1, double dist2, int n1,
                     int n2) {
  auto A = [&](int i) -> const Vec3& { return w.atoms.at(static_cast<size_t>(i)).xyz_bohr; };
  double v1x = A(i2)[0] - A(i1)[0], v1y = A(i2)[1] - A(i1)[1], v1z = A(i2)[2] - A(i1)[2];
  // pointABCD: normal of the plane (j1, j2, j3)
  const double u1x = A(j2)[0] - A(j1)[0], u1y = A(j2)[1] - A(j1)[1], u1z = A(j2)[2] - A(j1)[2];
  const double u2x = A(j3)[0] - A(j1)[0], u2y = A(j3)[1] - A(j1)[1], u2z = A(j3)[2] - A(j1)[2];
  double v2x = u1y * u2z - u1z * u2y, v2y = -(u1x * u2z - u1z * u2x), v2z = u1x * u2y - u1y * u2x;
  const double schmit = (v1x * v2x + v1y * v2y + v1z * v2z) / (v1x * v1x + v1y * v1y + v1z * v1z);
  v2x = v2x - schmit * v1x;
  v2y = v2y - schmit * v1y;
  v2z = v2z - schmit * v1z;
  const double d1 = dist1 / (n1 - 1), d2 = dist2 / (n2 - 1);
  const double r1 = std::sqrt(v1x * v1x + v1y * v1y + v1z * v1z);
  v1x = v1x / r1 * d1;
  v1y = v1y / r1 * d1;
  v1z = v1z / r1 * d1;
  const double r2 = std::sqrt(v2x * v2x + v2y * v2y + v2z * v2z);
  v2x = v2x / r2 * d2;
  v2y = v2y / r2 * d2;
  v2z = v2z / r2 * d2;
  PlaneSpec s;
  s.type = 7;
  s.n1 = n1;
  s.n2 = n2;
  s.d1 = d1;
  s.d2 = d2;
  s.org = {(A(i1)[0] + A(i2)[0]) / 2 - v1x * n1 / 2 - v2x * n2 / 2,
           (A(i1)[1] + A(i2)[1]) / 2 - v1y * n1 / 2 - v2y * n2 / 2,
           (A(i1)[2] + A(i2)[2]) / 2 - v1z * n1 / 2 - v2z * n2 / 2};
  s.v1 = {v1x, v1y, v1z};
  s.v2 = {v2x, v2y, v2z};
  return s;
}

PlaneSpec plane_parallel(const Wavefunction& w, const std::vector<int>& atoms, double distance_angstrom,
                         double length_angstrom, int n1, int n2) {
  if (atoms.size() < 2) throw std::invalid_argument("plane type 8 needs at least two atoms");
  Vec3 cen{0, 0, 0};
  for (int i : atoms) {
    if (i < 0 || i >= w.natoms()) throw std::invalid_argument("plane type 8: atom index out of range");
    for (int c = 0; c < 3; ++c) cen[static_cast<size_t>(c)] += w.atoms[static_cast<size_t>(i)].xyz_bohr[static_cast<size_t>(c)];
  }
  for (double& x : cen) x /= static_cast<double>(atoms.size());
  const int n = static_cast<int>(atoms.size());
  Eigen::MatrixXd xm(3, n);
  for (int j = 0; j < n; ++j)
    for (int c = 0; c < 3; ++c)
      xm(c,j) = w.atoms[static_cast<size_t>(atoms[static_cast<size_t>(j)])].xyz_bohr[static_cast<size_t>(c)] - cen[static_cast<size_t>(c)];
  const Eigen::JacobiSVD<Eigen::MatrixXd> svd(xm, Eigen::ComputeFullU);
  const Eigen::Vector3d nv = svd.matrixU().col(2);
  Vec3 normal{nv[0], nv[1], nv[2]};
  if (n == 2) {
    // DGESVD completes the rank-one left singular basis with x_axis cross bond for the common
    // z-oriented two-atom case; Eigen's JacobiSVD chooses the opposite completion.
    const Vec3& a = w.atoms[static_cast<size_t>(atoms[0])].xyz_bohr;
    const Vec3& b = w.atoms[static_cast<size_t>(atoms[1])].xyz_bohr;
    const Vec3 bond{b[0]-a[0], b[1]-a[1], b[2]-a[2]};
    const double r = std::sqrt(bond[0]*bond[0] + bond[1]*bond[1] + bond[2]*bond[2]);
    normal = {0.0, -bond[2]/r, bond[1]/r};  // x_axis cross bond
    if (std::sqrt(normal[0]*normal[0] + normal[1]*normal[1] + normal[2]*normal[2]) < 1e-14)
      normal = {bond[2]/r, 0.0, -bond[0]/r};  // y_axis cross bond
  } else {
    // OpenBLAS DGESVD can return an invalid completion for exactly rank-deficient input. Use a tiny
    // deterministic perturbation only to recover the sign convention of the original MKL DGESVD.
    std::vector<double> xp(static_cast<size_t>(3*n));
    for (int j = 0; j < n; ++j)
      for (int c = 0; c < 3; ++c) xp[static_cast<size_t>(c*n+j)] = xm(c,j);
    xp[static_cast<size_t>(n-1)] += 1e-7;
    xp[static_cast<size_t>(2*n-1)] += 2e-7;
    xp[static_cast<size_t>(3*n-1)] += 3e-7;
    double s[3], u[9], superb[2];
    const int info = LAPACKE_dgesvd(102, 'A', 'N', 3, n, xp.data(), 3, s, u, 3, nullptr, 1, superb);
    if (info != 0) throw std::runtime_error("plane type 8: SVD failed");
    if (normal[0]*u[6] + normal[1]*u[7] + normal[2]*u[8] < 0)
      normal = {-normal[0], -normal[1], -normal[2]};
  }
  auto project = [&](Vec3 p) {
    const double t = (normal[0] * p[0] + normal[1] * p[1] + normal[2] * p[2]) /
                     (normal[0] * normal[0] + normal[1] * normal[1] + normal[2] * normal[2]);
    for (int c = 0; c < 3; ++c) p[static_cast<size_t>(c)] -= t * normal[static_cast<size_t>(c)];
    return p;
  };
  const Vec3 p1 = project({3.5, 1.2, -5.2});
  const Vec3 p2 = project({2.5, 0.7, -3.3});
  const Vec3 p3 = project({6.5, -1.2, 2.7});
  Vec3 v1{p2[0]-p1[0], p2[1]-p1[1], p2[2]-p1[2]};
  Vec3 v2{p3[0]-p1[0], p3[1]-p1[1], p3[2]-p1[2]};
  const double dot = v1[0]*v2[0] + v1[1]*v2[1] + v1[2]*v2[2];
  const double n1sq = v1[0]*v1[0] + v1[1]*v1[1] + v1[2]*v1[2];
  const double schmit = dot / n1sq;
  for (int c = 0; c < 3; ++c) v2[static_cast<size_t>(c)] -= schmit * v1[static_cast<size_t>(c)];
  const double len = length_angstrom / kB2A;
  auto normalize = [&](Vec3& v) {
    const double r = std::sqrt(v[0]*v[0] + v[1]*v[1] + v[2]*v[2]);
    for (double& x : v) x = x / r * len;
  };
  normalize(v1); normalize(v2);
  const double nn = std::sqrt(normal[0]*normal[0] + normal[1]*normal[1] + normal[2]*normal[2]);
  for (int c = 0; c < 3; ++c) cen[static_cast<size_t>(c)] += distance_angstrom / kB2A * normal[static_cast<size_t>(c)] / nn;
  Vec3 corner{cen[0] + (-v1[0]-v2[0])/2, cen[1] + (-v1[1]-v2[1])/2, cen[2] + (-v1[2]-v2[2])/2};
  const Vec3 q2{corner[0]+v1[0], corner[1]+v1[1], corner[2]+v1[2]};
  const Vec3 q3{corner[0]+v2[0], corner[1]+v2[1], corner[2]+v2[2]};
  return plane_three_points(corner, q2, q3, n1, n2, 0.0, 0.0, 0.0, 0.0, 5);
}

std::vector<Vec3> plane_points(const PlaneSpec& s) {
  std::vector<Vec3> p(static_cast<size_t>(s.n1) * static_cast<size_t>(s.n2));
  for (int i = 1; i <= s.n1; ++i)
    for (int j = 1; j <= s.n2; ++j)
      for (size_t c = 0; c < 3; ++c)
        p[static_cast<size_t>(i - 1) * static_cast<size_t>(s.n2) + static_cast<size_t>(j - 1)][c] =
            s.org[c] + (i - 1) * s.v1[c] + (j - 1) * s.v2[c];
  return p;
}

Eigen::VectorXd evaluate_plane_esp(const Wavefunction& w, const PlaneSpec& s, EspCode code, const EvalOptions& opt) {
  const std::vector<Vec3> pts = plane_points(s);
  Eigen::VectorXd out(static_cast<Eigen::Index>(pts.size()));
  std::optional<detail::OldEsp> old;
  std::optional<detail::LibretaEsp> libreta;
  if (code == EspCode::Old) old.emplace(w);
  else libreta.emplace(w);
#pragma omp parallel for num_threads(opt.nthreads) schedule(dynamic, 16)
  for (Eigen::Index k = 0; k < out.size(); ++k) {
    const Vec3& p = pts[static_cast<size_t>(k)];
    double nuclear = 0;
    for (const Atom& a : w.atoms) {
      const double dx = p[0] - a.xyz_bohr[0], dy = p[1] - a.xyz_bohr[1], dz = p[2] - a.xyz_bohr[2];
      const double d2 = dx*dx + dy*dy + dz*dz;
      if (d2 == 0.0) { nuclear = 1e3; break; }
      nuclear += a.nuclear_charge / std::sqrt(d2);
    }
    out(k) = (old ? (*old)(p) : (*libreta)(p)) + nuclear;
  }
  return out;
}

std::string plane_txt(const PlaneSpec& s, const Eigen::VectorXd& v) {
  std::string out;
  const std::vector<Vec3> p = plane_points(s);
  for (int i = 1; i <= s.n1; ++i)
    for (int j = 1; j <= s.n2; ++j) {
      const size_t k = static_cast<size_t>(i - 1) * static_cast<size_t>(s.n2) + static_cast<size_t>(j - 1);
      std::string line;
      for (size_t c = 0; c < 3; ++c) line += detail::fmt_F(p[k][c] * kB2A, 10, 5);
      if (s.type >= 4) {
        line += detail::fmt_F(i * s.d1 * kB2A, 10, 5);
        line += detail::fmt_F(j * s.d2 * kB2A, 10, 5);
      }
      line += detail::fmt_1PE(v(static_cast<Eigen::Index>(k)), 20, 10, 3);
      out += line + "\n";
    }
  return out;
}

void write_plane_txt(const std::string& path, const PlaneSpec& s, const Eigen::VectorXd& v) {
  std::FILE* f = open_w(path);
  const std::string text = plane_txt(s, v);
  std::fwrite(text.data(), 1, text.size(), f);
  std::fclose(f);
}

// ---------------------------------------------------------------- 3D grid
namespace {
void mol_lengths(const Wavefunction& w, double aug3D, double& lx, double& ly, double& lz) {
  lx = (maxc(w, 0) - minc(w, 0)) + 2 * aug3D;
  ly = (maxc(w, 1) - minc(w, 1)) + 2 * aug3D;
  lz = (maxc(w, 2) - minc(w, 2)) + 2 * aug3D;
  if (lx == 0.0 || ly == 0.0 || lz == 0.0) {  // only the first zero axis is fixed (else-if chain)
    if (lx == 0.0) lx = 3.0;
    else if (ly == 0.0) ly = 3.0;
    else if (lz == 0.0) lz = 3.0;
  }
}
}  // namespace

GridSpec grid_quality(const Wavefunction& w, int quality, double aug3D) {
  static const int ntot[4] = {0, 125000, 512000, 1728000};
  if (quality < 1 || quality > 3) throw std::invalid_argument("grid quality must be 1, 2 or 3");
  double lx, ly, lz;
  mol_lengths(w, aug3D, lx, ly, lz);
  GridSpec g;
  g.dx = std::pow(lx * ly * lz / static_cast<double>(ntot[quality]), 1.0 / 3.0);
  g.dy = g.dx;
  g.dz = g.dx;
  g.nx = static_cast<int>(std::lround(lx / g.dx)) + 1;
  g.ny = static_cast<int>(std::lround(ly / g.dy)) + 1;
  g.nz = static_cast<int>(std::lround(lz / g.dz)) + 1;
  g.org = {minc(w, 0) - aug3D, minc(w, 1) - aug3D, minc(w, 2) - aug3D};
  return g;
}

GridSpec grid_counts(const Wavefunction& w, int nx, int ny, int nz, double aug3D) {
  double lx, ly, lz;
  mol_lengths(w, aug3D, lx, ly, lz);
  GridSpec g;
  g.nx = nx;
  g.ny = ny;
  g.nz = nz;
  g.dx = lx / (nx - 1);
  g.dy = ly / (ny - 1);
  g.dz = lz / (nz - 1);
  g.org = {minc(w, 0) - aug3D, minc(w, 1) - aug3D, minc(w, 2) - aug3D};
  return g;
}

GridSpec grid_spacing(const Wavefunction& w, double dx, double dy, double dz, double aug3D) {
  double lx, ly, lz;
  mol_lengths(w, aug3D, lx, ly, lz);
  GridSpec g;
  g.dx = dx;
  g.dy = dy;
  g.dz = dz;
  g.nx = static_cast<int>(lx / dx + 1);  // integer assignment truncates
  g.ny = static_cast<int>(ly / dy + 1);
  g.nz = static_cast<int>(lz / dz + 1);
  g.org = {minc(w, 0) - aug3D, minc(w, 1) - aug3D, minc(w, 2) - aug3D};
  return g;
}

GridSpec grid_box(const Vec3& org, double dx, double dy, double dz, int nx, int ny, int nz) {
  GridSpec g;
  g.org = org;
  g.dx = dx;
  g.dy = dy;
  g.dz = dz;
  g.nx = nx;
  g.ny = ny;
  g.nz = nz;
  return g;
}

GridSpec grid_center(const Vec3& c, int nx, int ny, int nz, double ax, double ay, double az) {
  GridSpec g;
  g.org = {c[0] - ax, c[1] - ay, c[2] - az};
  g.nx = nx;
  g.ny = ny;
  g.nz = nz;
  g.dx = ax * 2.0 / (nx - 1);
  g.dy = ay * 2.0 / (ny - 1);
  g.dz = az * 2.0 / (nz - 1);
  return g;
}

Vec3 GridSpec::point(int i, int j, int k) const {
  if (!vectors) return {org[0] + dx * i, org[1] + dy * j, org[2] + dz * k};
  Vec3 p;
  for (size_t c = 0; c < 3; ++c) p[c] = org[c] + gv[0][c] * i + gv[1][c] * j + gv[2][c] * k;
  return p;
}

std::array<Vec3, 3> GridSpec::axes() const {
  if (vectors) return gv;
  return {Vec3{dx, 0, 0}, Vec3{0, dy, 0}, Vec3{0, 0, dz}};
}

GridSpec grid_pbc(const Wavefunction& w, int option, double spacing, const Vec3& org, const Vec3& lengths) {
  if (w.cell.dims == 0) throw std::invalid_argument("grid along the cell needs a periodic system");
  GridSpec g;
  g.vectors = true;
  double spc = 0.25;
  if (option == 1) spc = 0.4;
  else if (option == 2) spc = 0.25;
  else if (option == 3) spc = 0.15;
  else if (option == 4 || option == 9) spc = spacing != 0 ? spacing : 0.25;
  else throw std::invalid_argument("periodic grid option must be 1, 2, 3, 4 or 9");
  g.org = option == 9 ? org : Vec3{0, 0, 0};
  int* n[3] = {&g.nx, &g.ny, &g.nz};
  for (size_t d = 0; d < 3; ++d) {
    const Vec3& cv = w.cell.v[d];
    const double norm = std::sqrt(cv[0] * cv[0] + cv[1] * cv[1] + cv[2] * cv[2]);
    double len = norm;
    if (option == 9 && lengths[d] != 0) len = lengths[d];
    *n[d] = static_cast<int>(std::lround(len / spc));
    const double s = len / *n[d];
    // gridv(:)=cellv(:)/dsqrt(sum(cellv**2))*grdspc: the original binary evaluates it as cellv*(grdspc/norm), which
    // decides on which side of a cell boundary the boundary grid points fall (graphene option 9)
    const double f = s / norm;
    for (size_t c = 0; c < 3; ++c) g.gv[d][c] = cv[c] * f;
  }
  g.dx = g.gv[0][0];
  g.dy = g.gv[1][1];
  g.dz = g.gv[2][2];
  return g;
}

std::string grid_setup_text(const GridSpec& g) {
  using detail::fmt_F;
  const Vec3 e = g.point(g.nx - 1, g.ny - 1, g.nz - 1);  // getgridend
  std::string o = " Coordinate of origin in X,Y,Z is   " + fmt_F(g.org[0], 12, 6) + fmt_F(g.org[1], 12, 6) + fmt_F(g.org[2], 12, 6) + " Bohr\n";
  o += " Coordinate of end point in X,Y,Z is" + fmt_F(e[0], 12, 6) + fmt_F(e[1], 12, 6) + fmt_F(e[2], 12, 6) + " Bohr\n";
  char b[160];
  if (g.vectors) {
    for (int d = 0; d < 3; ++d) {
      const Vec3& v = g.gv[static_cast<size_t>(d)];
      o += " Grid vector " + std::to_string(d + 1) + " in X,Y,Z is" + fmt_F(v[0], 10, 6) + fmt_F(v[1], 10, 6) + fmt_F(v[2], 10, 6) +
           " Bohr, norm:" + fmt_F(std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]), 10, 6) + "\n";
    }
    std::snprintf(b, sizeof b, " Number of points in three directions is%5d%5d%5d  Total:%12lld\n", g.nx, g.ny, g.nz,
                  static_cast<long long>(g.size()));
  } else {
    o += " Grid spacing in X,Y,Z is" + fmt_F(g.dx, 12, 6) + fmt_F(g.dy, 12, 6) + fmt_F(g.dz, 12, 6) + " Bohr\n";
    std::snprintf(b, sizeof b, " Number of points in X,Y,Z is%5d%5d%5d   Total:%12lld\n", g.nx, g.ny, g.nz,
                  static_cast<long long>(g.size()));
  }
  return o + b;
}

Eigen::VectorXd evaluate_grid(const Wavefunction& w, Func f, const GridSpec& g, const FuncParams& par,
                              const EvalOptions& opt) {
  if (w.cell.dims > 0) {  // savecubmat: getgridxyz without the D20.13 rounding; gen_neigh_GTF
    w.pbc_neigh = true;
    std::vector<Vec3> pts(g.size());
    for (int k = 0; k < g.nz; ++k)
      for (int j = 0; j < g.ny; ++j)
        for (int i = 0; i < g.nx; ++i)
          pts[static_cast<size_t>(i) + static_cast<size_t>(g.nx) * (static_cast<size_t>(j) + static_cast<size_t>(g.ny) * static_cast<size_t>(k))] =
              g.point(i, j, k);
    return evaluate(w, f, pts, par, opt);
  }
  std::vector<double> xa(static_cast<size_t>(g.nx)), ya(static_cast<size_t>(g.ny)), za(static_cast<size_t>(g.nz));
  for (int k = 0; k < g.nz; ++k) za[static_cast<size_t>(k)] = detail::round_D20_13(g.org[2] + k * g.dz);
  for (int j = 0; j < g.ny; ++j) ya[static_cast<size_t>(j)] = detail::round_D20_13(g.org[1] + j * g.dy);
  for (int i = 0; i < g.nx; ++i) xa[static_cast<size_t>(i)] = detail::round_D20_13(g.org[0] + i * g.dx);
  std::vector<Vec3> pts(g.size());
  for (int k = 0; k < g.nz; ++k)
    for (int j = 0; j < g.ny; ++j)
      for (int i = 0; i < g.nx; ++i)
        pts[static_cast<size_t>(i) + static_cast<size_t>(g.nx) * (static_cast<size_t>(j) + static_cast<size_t>(g.ny) * static_cast<size_t>(k))] =
            {xa[static_cast<size_t>(i)], ya[static_cast<size_t>(j)], za[static_cast<size_t>(k)]};
  return evaluate(w, f, pts, par, opt);
}

GridStats grid_stats(const GridSpec& g, const Eigen::VectorXd& v) {
  GridStats s;
  s.min = v.minCoeff();
  s.max = v.maxCoeff();
  double dvol = std::abs(g.dx * g.dy * g.dz);  // |det diag(dx,dy,dz)|
  if (g.vectors) {  // calc_dvol: |detmat| of the grid vectors as columns
    detail::Mat3 m{};
    for (size_t r = 0; r < 3; ++r)
      for (size_t c = 0; c < 3; ++c) m[r][c] = g.gv[c][r];
    dvol = std::abs(detail::detmat3(m));
  }
  auto at = [&](double val) {  // findvalincub: i outer, j, k inner, last match
    Vec3 p{};
    for (int i = 0; i < g.nx; ++i)
      for (int j = 0; j < g.ny; ++j)
        for (int k = 0; k < g.nz; ++k)
          if (v(static_cast<Eigen::Index>(i + g.nx * (j + g.ny * k))) == val)
            p = g.point(i, j, k);  // getgridxyz
    return p;
  };
  s.min_at = at(s.min);
  s.max_at = at(s.max);
  double a = 0, pz = 0, ng = 0;
  for (Eigen::Index i = 0; i < v.size(); ++i) {
    a += v(i);
    if (v(i) > 0) pz += v(i);
    if (v(i) < 0) ng += v(i);
  }
  s.sum = a * dvol;
  s.sum_pos = pz * dvol;
  s.sum_neg = ng * dvol;
  return s;
}

namespace {
std::string cat(char* buf, size_t n, const char* fmt, ...) __attribute__((format(printf, 3, 4)));
std::string cat(char* buf, size_t n, const char* fmt, ...) {
  va_list ap;
  va_start(ap, fmt);
  std::vsnprintf(buf, n, fmt, ap);
  va_end(ap);
  return buf;
}
}  // namespace

std::string cube_text(const Wavefunction& w, const GridSpec& g, const Eigen::VectorXd& v) {
  std::string o;
  char buf[256];
  o += cat(buf, sizeof buf, " Generated by Multiwfn\n");
  o += cat(buf, sizeof buf, " Totally %12lld grid points\n", static_cast<long long>(g.size()));
  const int nat = std::max(1, w.natoms());
  o += cat(buf, sizeof buf, "%5d%s%s%s\n", nat, detail::fmt_F(g.org[0], 12, 6).c_str(), detail::fmt_F(g.org[1], 12, 6).c_str(),
               detail::fmt_F(g.org[2], 12, 6).c_str());
  const std::array<Vec3, 3> ax = g.axes();
  const int n[3] = {g.nx, g.ny, g.nz};
  for (int r = 0; r < 3; ++r)
    o += cat(buf, sizeof buf, "%5d%s%s%s\n", n[r], detail::fmt_F(ax[r][0], 12, 6).c_str(), detail::fmt_F(ax[r][1], 12, 6).c_str(),
                 detail::fmt_F(ax[r][2], 12, 6).c_str());
  if (w.natoms() == 0) {
    o += cat(buf, sizeof buf, "%5d%s%s%s%s\n", 1, detail::fmt_F(1.0, 12, 6).c_str(), detail::fmt_F(0, 12, 6).c_str(),
                 detail::fmt_F(0, 12, 6).c_str(), detail::fmt_F(0, 12, 6).c_str());
  }
  for (const Atom& a : w.atoms)
    o += cat(buf, sizeof buf, "%5d%s%s%s%s\n", a.Z, detail::fmt_F(a.nuclear_charge, 12, 6).c_str(),
                 detail::fmt_F(a.xyz_bohr[0], 12, 6).c_str(), detail::fmt_F(a.xyz_bohr[1], 12, 6).c_str(),
                 detail::fmt_F(a.xyz_bohr[2], 12, 6).c_str());
  std::string line;
  for (int i = 0; i < g.nx; ++i)
    for (int j = 0; j < g.ny; ++j) {
      line.clear();
      for (int k = 0; k < g.nz; ++k) {
        line += detail::fmt_1PE(v(static_cast<Eigen::Index>(i + g.nx * (j + g.ny * k))), 14, 5, 3);
        if (k % 6 == 5 || k == g.nz - 1) {
          o += cat(buf, sizeof buf, "%s\n", line.c_str());
          line.clear();
        }
      }
    }
  return o;
}

void write_cube(const std::string& path, const Wavefunction& w, const GridSpec& g, const Eigen::VectorXd& v) {
  std::FILE* f = open_w(path);
  const std::string t = cube_text(w, g, v);
  std::fwrite(t.data(), 1, t.size(), f);
  std::fclose(f);
}

namespace {

// Fortran list-directed real: accepts E/D exponents and a signed exponent without letter ("1.23-100").
bool parse_fortran_real(const std::string& tok, double& v) {
  std::string t = tok;
  for (char& c : t)
    if (c == 'D' || c == 'd') c = 'E';
  if (t.find_first_of("Ee") == std::string::npos) {
    const size_t p = t.find_last_of("+-");
    if (p != std::string::npos && p > 0 && (std::isdigit(static_cast<unsigned char>(t[p - 1])) || t[p - 1] == '.'))
      t.insert(p, "E");
  }
  char* end = nullptr;
  v = std::strtod(t.c_str(), &end);
  return !t.empty() && end == t.c_str() + t.size();
}

// Records of a text file and a Fortran-like list-directed cursor over them.
struct Records {
  std::vector<std::string> lines;
  size_t rec = 0;  // next record for an advancing read
  static std::vector<std::string> split(const std::string& s) {
    std::vector<std::string> t;
    std::string cur;
    for (char c : s) {
      if (c == ' ' || c == '\t' || c == ',' || c == '\r') {
        if (!cur.empty()) t.push_back(cur), cur.clear();
      } else cur += c;
    }
    if (!cur.empty()) t.push_back(cur);
    return t;
  }
  // read(unit,*) n values consumes one record and ignores any fields after the n-th value. In particular, extra
  // Gaussian header columns must not shift the following records.
  bool record(size_t n, std::vector<double>& out, size_t start_col = 0) {
    out.clear();
    if (rec >= lines.size()) return false;
    const std::string& line = lines[rec++];
    const auto t = split(line.substr(std::min(start_col, line.size())));
    if (t.size() < n) return false;
    for (size_t i = 0; i < n; ++i) {
      double v;
      if (!parse_fortran_real(t[i], v)) return false;
      out.push_back(v);
    }
    return true;
  }
  // read(unit,*) array: a list-directed array read may continue over as many records as necessary.
  bool list(size_t n, std::vector<double>& out) {
    out.clear();
    while (out.size() < n) {
      if (rec >= lines.size()) return false;
      for (const auto& t : split(lines[rec++])) {
        if (out.size() == n) break;
        double v;
        if (!parse_fortran_real(t, v)) return false;
        out.push_back(v);
      }
    }
    return true;
  }
  std::string text() { return rec < lines.size() ? lines[rec++] : std::string(); }  // read(unit,"(a)")
};

}  // namespace

Cube read_cube(const std::string& path, int mo_select) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("cannot read " + path);
  std::stringstream ss;
  ss << in.rdbuf();
  return parse_cube(ss.str(), path, mo_select);
}

Cube parse_cube(const std::string& text, const std::string& path, int mo_select) {
  Records R;
  {
    std::istringstream in(text);
    for (std::string l; std::getline(in, l);) R.lines.push_back(l);
  }
  auto fail = [&](const std::string& m) { throw std::runtime_error("read_cube " + path + ": " + m); };
  Cube c;
  c.title1 = R.text().substr(0, 79);
  c.title2 = R.text().substr(0, 79);
  std::vector<double> v;
  if (!R.record(4, v)) fail("bad atom-count/origin line");
  int nat = static_cast<int>(v[0]);
  c.org = {v[1], v[2], v[3]};
  int n[3];
  for (int r = 0; r < 3; ++r) {
    if (!R.record(4, v)) fail("bad axis line");
    n[r] = static_cast<int>(v[0]);
    c.axes[static_cast<size_t>(r)] = {v[1], v[2], v[3]};
  }
  c.nx = n[0];
  c.ny = n[1];
  c.nz = n[2];
  int mo_number = 0;
  if (nat < 0) {
    mo_number = 1;
    nat = -nat;
  }
  for (int a = 0; a < nat; ++a) {
    if (!R.record(5, v)) fail("bad atom line");
    Atom at;
    at.Z = static_cast<int>(v[0]);
    at.nuclear_charge = v[1];
    at.xyz_bohr = {v[2], v[3], v[4]};
    c.atoms.push_back(at);
  }
  const size_t nxyz = static_cast<size_t>(c.nx) * static_cast<size_t>(c.ny) * static_cast<size_t>(c.nz);
  c.values.setZero(static_cast<Eigen::Index>(nxyz));
  auto store = [&](int i, int j, int k, double x) { c.values(static_cast<Eigen::Index>(i + c.nx * (j + c.ny * k))) = x; };
  if (mo_number == 1) {  // read(10,"(i5)",advance="no") mo_number
    const std::string line = R.lines.at(R.rec);
    mo_number = std::stoi(line.substr(0, std::min<size_t>(5, line.size())));
    if (mo_number > 1) {
      if (!R.record(static_cast<size_t>(mo_number), v, std::min<size_t>(5, line.size()))) fail("bad MO serial list");
      if (mo_select < 1 || mo_select > mo_number) fail("mo_select out of range");
      for (int i = 0; i < c.nx; ++i)
        for (int j = 0; j < c.ny; ++j) {
          if (!R.record(static_cast<size_t>(c.nz) * static_cast<size_t>(mo_number), v)) fail("bad MO data");
          for (int k = 0; k < c.nz; ++k) store(i, j, k, v[static_cast<size_t>(k * mo_number + mo_select - 1)]);
        }
      return c;
    }
    R.text();  // only one MO: skip the serial line
  }
  const size_t data_rec = R.rec;
  if (R.list(nxyz, v)) {  // read(10,*,iostat=ierror) tmpreadcub(nz,ny,nx)
    size_t q = 0;
    for (int i = 0; i < c.nx; ++i)
      for (int j = 0; j < c.ny; ++j)
        for (int k = 0; k < c.nz; ++k) store(i, j, k, v[q++]);
    return c;
  }
  // CP2K fallback: rewind, skip ncenter+6 records, read (6E13.5E3) per (i,j)
  (void)data_rec;
  R.rec = static_cast<size_t>(nat) + 6;
  for (int i = 0; i < c.nx; ++i)
    for (int j = 0; j < c.ny; ++j) {
      if (R.rec >= R.lines.size()) fail("unexpected end of data (6E13.5E3)");
      const std::string& l = R.lines[R.rec++];
      // One read(10,"(6E13.5E3)") per (i,j); blank fixed-width fields are zero, as in list-directed input.
      for (int k = 0; k < c.nz && k < 6; ++k) {
        const size_t p = static_cast<size_t>(k) * 13;
        std::string field = p < l.size() ? l.substr(p, 13) : std::string();
        field.erase(0, field.find_first_not_of(' '));
        while (!field.empty() && field.back() == ' ') field.pop_back();
        double x = 0;
        if (!field.empty() && !parse_fortran_real(field, x)) fail("bad (6E13.5E3) field '" + field + "'");
        store(i, j, k, x);
      }
    }
  return c;
}

}  // namespace openmtf

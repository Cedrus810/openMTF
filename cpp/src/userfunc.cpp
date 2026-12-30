// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161,
// 082503 (2024).
//
// Each case names the original routine. The finite-difference steps of the original are kept, since they define what
// the "force" and "charge" functions return. Corrected bugs of the original are marked "bug".
#include "userfunc.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "dftxc.hpp"
#include "esp_old.hpp"
#include "fortran_fmt.hpp"
#include "fortran_pow.hpp"
#include "ked.hpp"
#include "libreta.hpp"
#include "mwfn_linalg.hpp"
#include "openmtf/errors.hpp"
#include "openmtf/grids.hpp"
#include "openmtf/gtf.hpp"
#include "openmtf/intgrid.hpp"
#include "openmtf/io.hpp"
#include "openmtf/tables.hpp"
#include "orbeval.hpp"
#include "pbc.hpp"
#include "promol.hpp"
#include "str2arr.hpp"

namespace openmtf {
namespace detail {
namespace {

using Eigen::Matrix3d;
using Eigen::Vector3d;
using std::numbers::pi;

size_t U(int i) {
  return static_cast<size_t>(i);
}

Vec3 moved(Vec3 p, int axis, double step) {
  p[U(axis)] += step;
  return p;
}

Matrix3d symmetric(const double h[6]) {  // xx yy zz xy xz yz
  Matrix3d m;
  m << h[0], h[3], h[4], h[3], h[1], h[5], h[4], h[5], h[2];
  return m;
}

/// Density with derivatives; `valence` leaves the EDF core density out
struct Rho {
  double v = 0;
  Vector3d g = Vector3d::Zero();
  Matrix3d h = Matrix3d::Zero();
  double laplacian() const {
    return h.trace();
  }
};

/// Cubic spline through 10 equidistant values (not-a-knot): weights of the values at u in [0, 9] (db3ink/db3val, order
/// 4)
Eigen::Matrix<double, 10, 1> spline_weights(double u) {
  using Mat = Eigen::Matrix<double, 10, 10>;
  using Vec = Eigen::Matrix<double, 10, 1>;
  auto basis = [](double x) {
    Vec b;
    x -= 4.5;
    b << 1, x, x * x, x * x * x, 0, 0, 0, 0, 0, 0;
    for (int k = 2; k <= 7; ++k)
      b[k + 2] = std::pow(std::max(x - (k - 4.5), 0.0), 3);
    return b;
  };
  static const Mat inverse = [&] {
    Mat m;
    for (int i = 0; i < 10; ++i)
      m.row(i) = basis(i).transpose();
    return Mat(m.inverse());
  }();
  return inverse.transpose() * basis(u);
}

}  // namespace

double fractional_integral(int n, double x, double delta) {
  if (delta == 0)
    return std::exp(x);
  // Gauss-Legendre where the integrand is smooth, then s = (1-t)^delta with double-exponential quadrature, which
  // removes the singularity at t = 1. (The original evaluates 2F2(n+1, n+2; n+1+delta, n+2+delta; x), which is not this
  // integral: the parameters have to be halved. Bug.)
  struct Rule {
    std::vector<double> x, w;
  };
  static const Rule legendre = [] {
    constexpr int m = 48;
    Rule r;
    for (int i = 1; i <= m; ++i) {
      double z = std::cos(pi * (i - 0.25) / (m + 0.5)), d = 0;
      for (int it = 0; it < 100; ++it) {
        double a = 1, b = 0;
        for (int j = 1; j <= m; ++j) {
          const double c = b;
          b = a;
          a = ((2 * j - 1) * z * b - (j - 1) * c) / j;
        }
        d = m * (z * a - b) / (z * z - 1);
        const double dz = a / d;
        z -= dz;
        if (std::abs(dz) < 1e-15)
          break;
      }
      r.x.push_back((1 - z) / 2);
      r.w.push_back(1 / ((1 - z * z) * d * d));
    }
    return r;
  }();
  static const Rule de = [] {
    Rule r;
    constexpr double h = 1.0 / 16;
    for (int k = -64; k <= 64; ++k) {
      const double t = k * h, s = pi / 2 * std::sinh(t);
      const double u = 1 / (1 + std::exp(-2 * s));
      const double c = std::cosh(s);
      r.x.push_back(u);
      r.w.push_back(h * pi / 4 * std::cosh(t) / (c * c));
    }
    return r;
  }();
  const double cut = std::min(0.5, 7 / std::sqrt(std::max(-x, 1e-300)));
  double sum = 0;
  for (size_t i = 0; i < legendre.x.size(); ++i) {
    const double t = cut * legendre.x[i];
    sum += cut * legendre.w[i] * std::pow(1 - t, delta - 1) * powr8i4(t, n) * std::exp(x * t * t);
  }
  sum /= std::tgamma(delta);
  const double smax = std::pow(1 - cut, delta);
  double tail = 0;
  for (size_t i = 0; i < de.x.size(); ++i) {
    const double t = 1 - std::pow(smax * de.x[i], 1 / delta);
    tail += smax * de.w[i] * powr8i4(t, n) * std::exp(x * t * t);
  }
  return sum + tail / std::tgamma(delta + 1);
}

struct UserFunction::Shared {
  const Wavefunction& w;
  FuncParams par;
  double expcutoff;
  double nelec;
  int id;
  std::optional<LibretaEsp> esp;
  std::optional<OldEsp> esp_old;
  std::optional<XcFunctional> xc;
  std::vector<Wavefunction> atoms;    // 49, 57-59: element wavefunctions at the atoms
  std::optional<Cube> grid;           // -1, -3
  Matrix3d grid_inverse;              // Cartesian -> fraction of the grid box
  std::vector<int> frag1, frag2;      // 91
  std::optional<BeckeWeights> becke;  // 911, 912
  std::vector<int> fractional_of;     // 1303: index of the unique (exponent, l) of every GTF

  Shared(const Wavefunction& wfn, const FuncParams& p, const EvalOptions& opt)
      : w(wfn), par(p), expcutoff(opt.expcutoff), nelec(wfn.n_electrons()), id(p.user.id) {}
};

std::vector<Wavefunction> element_wavefunctions(const Wavefunction& w, const std::string& dir) {
  std::vector<Wavefunction> atoms;
  for (const Atom& a : w.atoms) {
    const std::string symbol = a.symbol.size() == 1 ? a.symbol + " " : a.symbol;
    Wavefunction e = read_wavefunction(dir + "/" + symbol + ".wfn");
    if (e.natoms() != 1)
      throw std::invalid_argument("not the wavefunction of one atom: " + e.source_path);
    for (size_t c = 0; c < 3; ++c)  // outwfn writes the coordinates with f12.8
      e.atoms[0].xyz_bohr[c] = std::strtod(fmt_F(a.xyz_bohr[c], 12, 8).c_str(), nullptr);
    atoms.push_back(std::move(e));
  }
  return atoms;
}

UserFunction::~UserFunction() = default;

UserFunction::UserFunction(const Wavefunction& w, const FuncParams& par, const EvalOptions& opt)
    : s_(std::make_unique<Shared>(w, par, opt)) {
  Shared& s = *s_;
  const UserFunctionParams& u = par.user;
  const int id = u.id;
  if (!is_user_function(id))
    throw std::invalid_argument("unknown user-defined function " + std::to_string(id));
  const bool closed = w.kind == WfnKind::RestrictedSD || w.kind == WfnKind::RestrictedMC;
  auto need = [&](bool ok, const char* what) {
    if (!ok)
      throw std::invalid_argument("user-defined function " + std::to_string(id) + " " + what);
  };
  const bool geometry_only =
      id == -3 || id == -2 || id == -1 || (id >= 92 && id <= 94) || id == 200 || (id >= 900 && id <= 914) || id > 10000;
  need(geometry_only || w.nprims() > 0, "needs a wavefunction");
  if (w.cell.dims > 0)
    need(id != 911 && id != 912, "does not support periodic systems");
  // Numerical derivatives of the ESP use the old code, since that of LIBRETA has noise (sub.f90:4801)
  const bool old = (id >= 61 && id <= 67) || id == 112 || id == 113 || par.esp_code == EspCode::Old;
  const bool with_esp = id == 8 || id == 14 || id == 34 || id == 39 || (id >= 60 && id <= 68) ||
                        (id >= 101 && id <= 103) || (id >= 110 && id <= 113) || id == 10012;
  if (with_esp) {
    if (old)
      s.esp_old.emplace(w);
    else
      s.esp.emplace(w);
  }
  if (id == 33 || id == 999)
    s.esp_old.emplace(w);  // integrals between the GTFs
  const bool xc = id == 34 || (id >= 60 && id <= 62) || id == 69 || id == -69 || id == 110 || id == 1000 ||
                  (id >= 1100 && id <= 1102) ||
                  (u.special == 1 && ((id >= 63 && id <= 65) || (id >= 111 && id <= 113)));
  if (xc) {
    need(is_xc_functional(u.xc), "needs a valid functional (xc=0..3, 30..34, 70, 71, 80..85)");
    s.xc.emplace(u.xc);
  }
  if (id == 34 || id == 1100 || (id >= 60 && id <= 62) ||
      (u.special == 1 && ((id >= 63 && id <= 65) || (id >= 111 && id <= 113))))
    need(closed, "is defined for closed-shell systems only");
  if (id == 1101 || id == 1102)
    need(!closed, "is defined for open-shell systems only");
  if (id == 24 || (id >= 95 && id <= 98))
    need(w.kind == WfnKind::RestrictedSD, "is defined for closed-shell single-determinant wavefunctions only");
  if (id == 114 || (id >= 1200 && id <= 1204))
    need(u.ked >= 1 && u.ked <= 24, "needs a kinetic energy density (ked=1..24)");
  if (id == 1210 || (u.special == 1 && ((id >= 60 && id <= 65) || (id >= 111 && id <= 113))))
    need(u.ked == 3 || u.ked == 5 || u.ked == 7, "needs ked=3, 5 or 7");
  if (id == 38)
    need(u.plane[0] != 0 || u.plane[1] != 0 || u.plane[2] != 0, "needs the plane (plane=A,B,C)");
  if (id == 1303)
    need(u.p == 0 || u.p == 1, "needs p=0 or 1"), need(u.alpha <= u.p, "needs alpha <= p");
  if (id >= 910 && id <= 914)
    need(u.uservar >= 1 && u.uservar <= w.natoms(), "needs the atom index (uservar=1..natoms)");
  if (id == 911)
    s.becke.emplace(w, covr_tianlu_table(), 3);
  if (id == 912) {
    std::vector<double> r;
    for (const auto& row : data_table("element_covr"))
      r.push_back(row.at(1) / 0.529177210903);
    s.becke.emplace(w, r, 3);
  }
  if (id == 91) {
    for (int k : str2arr(u.frag1))
      s.frag1.push_back(k - 1);
    for (int k : str2arr(u.frag2))
      s.frag2.push_back(k - 1);
    need(!s.frag1.empty() && !s.frag2.empty(), "needs two fragments (frag1=, frag2=)");
    for (const auto* f : {&s.frag1, &s.frag2})
      for (int k : *f)
        need(k >= 0 && k < w.natoms(), "has an atom index out of range");
  }
  if (id == 49 || (id >= 57 && id <= 59)) {
    need(!u.atomwfn.empty(), "needs the folder of element wavefunctions (atomwfn=DIR)");
    s.atoms = element_wavefunctions(w, u.atomwfn);
  }
  if (id == -1 || id == -3) {
    need(!u.grid.empty(), "needs a grid data file (grid=FILE)");
    s.grid = read_grid_file(u.grid);
    Matrix3d m;
    const int n[3] = {s.grid->nx, s.grid->ny, s.grid->nz};
    for (int k = 0; k < 3; ++k)
      for (int c = 0; c < 3; ++c)
        m(c, k) = s.grid->axes[U(k)][U(c)] * n[k];
    s.grid_inverse = m.inverse();
  }
  if (id == 1303) {
    s.fractional_of.resize(w.gtf.prims.size());
    for (size_t j = 0; j < w.gtf.prims.size(); ++j) {
      const Primitive& g = w.gtf.prims[j];
      s.fractional_of[j] = static_cast<int>(j);
      for (size_t k = j; k-- > 0;) {
        const Primitive& q = w.gtf.prims[k];
        if (q.center != g.center)
          break;
        if (q.exp == g.exp && gtf_l(q.type) == gtf_l(g.type)) {
          s.fractional_of[j] = s.fractional_of[k];
          break;
        }
      }
    }
  }
}

struct UserFunction::Point::Impl {
  const Shared& s;
  const Wavefunction& w;
  const UserFunctionParams& u;
  StandardPoint standard;
  OccupiedOrbitals occupied;
  Eigen::MatrixXd G, Phi, tmp, V;

  explicit Impl(const Shared& shared)
      : s(shared),
        w(shared.w),
        u(shared.par.user),
        standard(shared.w, shared.par, shared.expcutoff),
        occupied(shared.w) {}

  double occ(int i) const {
    return w.occ[U(i)];
  }
  bool closed() const {
    return w.kind == WfnKind::RestrictedSD || w.kind == WfnKind::RestrictedMC;
  }

  // ---- orbitals and densities

  void orbitals(const Vec3& p, int deriv) {  // rows of unoccupied orbitals are zero
    if (deriv < 3)
      gtf_block(w, p, deriv, s.expcutoff, G);
    else
      gtf_block3(w, p, s.expcutoff, G);
    occupied.eval(w, G, Phi, tmp);
  }
  Eigen::VectorXd all_orbitals(const Vec3& p) {
    gtf_block(w, p, 0, s.expcutoff, G);
    return w.gtf.coef * G.col(0);
  }

  Rho density(const Vec3& p, int deriv, bool core = true) {
    orbitals(p, deriv);
    return density_of_phi(p, deriv, core);
  }
  Rho density_of_phi(const Vec3& p, int deriv, bool core) const {
    Rho r;
    double h[6] = {0, 0, 0, 0, 0, 0};
    for (int i = 0; i < w.nmo(); ++i) {
      const double o = occ(i), v = Phi(i, 0);
      if (o == 0)
        continue;
      r.v += o * v * v;
      if (deriv < 1)
        continue;
      const double g[3] = {Phi(i, 1), Phi(i, 2), Phi(i, 3)};
      for (int c = 0; c < 3; ++c)
        r.g[c] += 2 * o * v * g[c];
      if (deriv < 2)
        continue;
      constexpr int A[6] = {0, 1, 2, 0, 0, 1}, B[6] = {0, 1, 2, 1, 2, 2};
      for (int c = 0; c < 6; ++c)
        h[c] += 2 * o * (g[A[c]] * g[B[c]] + v * Phi(i, 4 + c));
    }
    if (core && w.has_edf()) {
      const EdfValue e = edf_at(w, p, deriv);
      r.v += e.v;
      for (int c = 0; c < 3; ++c)
        r.g[c] += e.g[c];
      for (int c = 0; c < 6; ++c)
        h[c] += e.h[c];
    }
    r.h = symmetric(h);
    return r;
  }

  /// Alpha and beta densities of the orbitals (no EDF)
  std::array<Rho, 2> spin_densities(const Vec3& p, int deriv) {
    orbitals(p, deriv);
    std::array<Rho, 2> r;
    std::array<std::array<double, 6>, 2> h{};
    for (int i = 0; i < w.nmo(); ++i) {
      if (occ(i) == 0)
        continue;
      const Spin spin = w.spin[U(i)];
      for (int b = 0; b < 2; ++b) {
        if (spin == (b ? Spin::Alpha : Spin::Beta))
          continue;
        const double o = spin == Spin::AlphaBeta ? occ(i) / 2 : occ(i), v = Phi(i, 0);
        r[U(b)].v += o * v * v;
        if (deriv < 1)
          continue;
        const double g[3] = {Phi(i, 1), Phi(i, 2), Phi(i, 3)};
        for (int c = 0; c < 3; ++c)
          r[U(b)].g[c] += 2 * o * v * g[c];
        if (deriv < 2)
          continue;
        constexpr int A[6] = {0, 1, 2, 0, 0, 1}, B[6] = {0, 1, 2, 1, 2, 2};
        for (int c = 0; c < 6; ++c)
          h[U(b)][U(c)] += 2 * o * (g[A[c]] * g[B[c]] + v * Phi(i, 4 + c));
      }
    }
    for (size_t b = 0; b < 2; ++b)
      r[b].h = symmetric(h[b].data());
    return r;
  }

  double rho(const Vec3& p) {
    return standard(Func::Rho, p);
  }
  double gradient_norm(const Vec3& p) {
    return density(p, 1).g.norm();
  }
  double laplacian(const Vec3& p) {
    return standard(Func::Laplacian, p);
  }

  // ---- kinetic energy densities

  double lagrangian(const Vec3& p, int axis = 0) {  // Lagkin; axis 0 = total
    orbitals(p, 1);
    double t = 0;
    for (int i = 0; i < w.nmo(); ++i)
      for (int c = 1; c <= 3; ++c)
        if (axis == 0 || axis == c)
          t += occ(i) * Phi(i, c) * Phi(i, c);
    return t / 2;
  }
  double hamiltonian(const Vec3& p, int axis = 0) {  // Hamkin
    orbitals(p, 2);
    double t = 0;
    for (int c = 1; c <= 3; ++c)
      if (axis == 0 || axis == c) {
        double k = 0;
        for (int i = 0; i < w.nmo(); ++i)
          k += occ(i) * Phi(i, 3 + c) * Phi(i, 0);
        t += k;
      }
    return -t / 2;
  }
  double weizsacker(const Vec3& p) {
    const Rho r = density(p, 1, false);
    return r.v < 1e-30 ? 0 : r.g.squaredNorm() / 8 / r.v;
  }
  double ked(const Vec3& p, int form, int minus = 0) {  // KED, KEDdiff
    const bool second = form == 1 || form == 24 || u.uservar != 0;
    orbitals(p, second ? 2 : 1);
    const auto k = kinetic_energy_densities(w, p, Phi, s.nelec, second, u.uservar);
    return minus ? k[U(form)] - k[U(minus)] : k[U(form)];
  }
  double ked_potential(const Vec3& p) {  // KEDpot
    constexpr double ctf = 2.871234;
    const Rho r = density(p, 2);
    const double g2 = r.g.squaredNorm(), tf = 5.0 / 3.0 * ctf * std::pow(r.v, 2.0 / 3.0);
    const double w0 = g2 / (r.v * r.v) / 8 - r.laplacian() / r.v / 4;  // potential of the Weizsacker term
    return u.ked == 3 ? tf : u.ked == 5 ? tf + w0 / 9 : tf + w0;
  }

  // ---- ESP

  double esp_electrons(const Vec3& p) const {
    return s.esp ? (*s.esp)(p) : (*s.esp_old)(p);
  }
  double esp(const Vec3& p) {
    return esp_electrons(p) + standard(Func::EspNuclear, p);
  }

  // ---- steric quantities

  double weizsacker_potential(const Vec3& p) {  // weizpot, without EDF
    const Rho r = density(p, 2, false);
    return r.g.squaredNorm() / 8 / (r.v * r.v) - r.laplacian() / 4 / r.v;
  }
  double steric_potential(const Vec3& p) {
    const Rho r = density(p, 2);
    if (r.v < u.steric_cutrho)
      return u.steric_const;
    const double d = r.v + u.steric_add;
    return r.g.squaredNorm() / (d * d) / 8 - r.laplacian() / d / 4;
  }
  Vector3d steric_gradient(const Vec3& p, double add) {  // stericderv
    orbitals(p, 3);
    const Rho r = density_of_phi(p, 2, true);
    // third derivatives: 10 xxx 11 yyy 12 zzz 13 xxy 14 xxz 15 yyz 16 xyy 17 xzz 18 yzz
    constexpr int T[3][3] = {{10, 16, 17}, {13, 11, 18}, {14, 15, 12}};  // T[i][k]: d_i d_k d_k
    constexpr int H[3][3] = {{4, 7, 8}, {7, 5, 9}, {8, 9, 6}};
    Vector3d dl = Vector3d::Zero();  // gradient of the Laplacian
    for (int m = 0; m < w.nmo(); ++m) {
      if (occ(m) == 0)
        continue;
      for (int i = 0; i < 3; ++i)
        for (int k = 0; k < 3; ++k)
          dl[i] +=
              2 * occ(m) *
              (2 * Phi(m, 1 + k) * Phi(m, H[k][i]) + Phi(m, 1 + i) * Phi(m, H[k][k]) + Phi(m, 0) * Phi(m, T[i][k]));
    }
    if (w.has_edf()) {
      const EdfValue3 e = edf_at3(w, p);
      for (int i = 0; i < 3; ++i)
        for (int k = 0; k < 3; ++k)
          dl[i] += e.t[T[i][k] - 10];
    }
    const double d = r.v + add, g2 = r.g.squaredNorm();
    return ((r.h * r.g) / (d * d) - g2 / (d * d * d) * r.g - dl / d + r.laplacian() / (d * d) * r.g) / 4;
  }
  double steric_charge(const Vec3& p, double add) {
    if (rho(p) < u.steric_cutrho)
      return 0;
    constexpr double step = 2e-5;
    double t = 0;
    for (int c = 0; c < 3; ++c)
      t += (steric_gradient(moved(p, c, step), add)[c] - steric_gradient(moved(p, c, -step), add)[c]) / (2 * step);
    return -t / 4 / pi;
  }
  /// Weight of the original value; steric_cutrho is the logarithm of the density here
  double damping(double density) const {
    double t = -(std::log(density) - u.steric_cutrho) / 2;
    if (t < -1)
      return 1;
    if (t > 1)
      return 0;
    for (int k = 0; k < 2; ++k)
      t = 1.5 * t - 0.5 * t * t * t;
    return 0.5 * (1 - t);
  }
  double damped_steric_potential(const Vec3& p) {
    const Rho r = density(p, 2);
    const double v = r.g.squaredNorm() / (r.v * r.v) / 8 - r.laplacian() / r.v / 4, f = damping(r.v);
    return v * f + u.steric_const * (1 - f);
  }

  // ---- finite differences as in the original

  using Field = std::function<double(const Vec3&)>;
  static Vector3d gradient(const Field& f, const Vec3& p, double step) {
    Vector3d g;
    for (int c = 0; c < 3; ++c)
      g[c] = (f(moved(p, c, step)) - f(moved(p, c, -step))) / (2 * step);
    return g;
  }
  static double charge(const Field& f, const Vec3& p) {  // Laplacian / (-4 pi)
    constexpr double step = 2 * 2e-4;
    const double v = f(p);
    double t = 0;
    for (int c = 0; c < 3; ++c)
      t += (f(moved(p, c, step)) - 2 * v + f(moved(p, c, -step))) / (step * step);
    return t / (-4 * pi);
  }

  // ---- exchange-correlation

  static XcInput xc_input(const std::array<Rho, 2>& r) {
    return {r[0].v, r[1].v, r[0].g.squaredNorm(), r[1].g.squaredNorm(), r[0].g.dot(r[1].g)};
  }
  /// Closed-shell wavefunctions use half of the total density for each spin, also when their orbitals carry spins (a
  /// promolecular wavefunction in place of the orbitals)
  std::array<Rho, 2> xc_densities(const Vec3& p, int deriv) {
    std::array<Rho, 2> r = spin_densities(p, deriv);
    if (closed()) {
      r[0].v = (r[0].v + r[1].v) / 2, r[0].g = (r[0].g + r[1].g) / 2, r[0].h = (r[0].h + r[1].h) / 2;
      r[1] = r[0];
    }
    return r;
  }
  double xc_energy(const Vec3& p) {
    return s.xc->energy_density(xc_input(xc_densities(p, 1)));
  }
  /// Exchange-correlation potential of alpha (0) or beta (1) electrons, analytically (the original differentiates the
  /// open-shell case numerically)
  double xc_potential(const Vec3& p, int spin) {
    const auto r = xc_densities(p, 2);
    const XcDerivatives e = s.xc->derivatives(xc_input(r));
    const size_t a = U(spin), b = 1 - a, saa = 2 + a;
    constexpr size_t sab = 4;
    const Rho &ra = r[a], &rb = r[b];
    const std::array<Vector3d, 5> grad{r[0].g, r[1].g, 2 * r[0].h * r[0].g, 2 * r[1].h * r[1].g,
                                       r[0].h * r[1].g + r[1].h * r[0].g};
    Vector3d d_saa = Vector3d::Zero(), d_sab = Vector3d::Zero();
    for (size_t k = 0; k < 5; ++k)
      d_saa += e.dd[saa][k] * grad[k], d_sab += e.dd[sab][k] * grad[k];
    return e.d[a] - 2 * (d_saa.dot(ra.g) + e.d[saa] * ra.laplacian()) - (d_sab.dot(rb.g) + e.d[sab] * rb.laplacian());
  }

  double pauli_potential(const Vec3& p) {
    if (u.special == 1)
      return ked_potential(p) - weizsacker_potential(p);
    return esp(p) - xc_potential(p, 0) - weizsacker_potential(p);
  }
  double quantum_potential(const Vec3& p) {
    if (u.special == 1)
      return pauli_potential(p) + xc_potential(p, 0);
    return esp(p) - weizsacker_potential(p);
  }

  // ---- others

  double ellipticity(const Vec3& p, int type) {  // densellip
    Eigen::MatrixXd h = density(p, 2).h, vec;
    Eigen::VectorXd e;
    diagmat(h, vec, e, 300, 1e-12);
    sort_ascending(e);
    return type == 1 ? e[0] / e[1] - 1 : std::abs(e[type == 2 ? 0 : 1]) / e[2];
  }
  Vector3d stress_eigenvalues(const Vec3& p) {
    orbitals(p, 2);
    double m[6] = {0, 0, 0, 0, 0, 0};
    constexpr int A[6] = {1, 2, 3, 1, 1, 2}, B[6] = {1, 2, 3, 2, 3, 3};
    for (int i = 0; i < w.nmo(); ++i)
      for (int c = 0; c < 6; ++c)
        m[c] -= occ(i) * (Phi(i, A[c]) * Phi(i, B[c]) - Phi(i, 4 + c) * Phi(i, 0)) / 2;
    return Eigen::SelfAdjointEigenSolver<Matrix3d>(symmetric(m)).eigenvalues();
  }
  /// |rho (H g) - g |g|^2|^2, common to SEDD and DORI
  static double decay_term(const Rho& r) {
    return (r.v * (r.h * r.g) - r.g.squaredNorm() * r.g).squaredNorm();
  }

  Vector3d momentum(const Vec3& p) {  // elemomdens
    orbitals(p, 1);
    Vector3d m = Vector3d::Zero();
    for (int i = 0; i < w.nmo(); ++i)
      for (int c = 0; c < 3; ++c)
        m[c] -= occ(i) * Phi(i, 0) * Phi(i, 1 + c);
    return m;
  }
  Vector3d energy_density_gradient(const Vec3& p) {
    orbitals(p, 3);
    constexpr int T[3][3] = {{10, 16, 17}, {13, 11, 18}, {14, 15, 12}};
    Vector3d g = Vector3d::Zero();
    for (int m = 0; m < w.nmo(); ++m) {
      const double l = Phi(m, 4) + Phi(m, 5) + Phi(m, 6);
      for (int i = 0; i < 3; ++i)
        g[i] += occ(m) / 2 * (Phi(m, 1 + i) * l + Phi(m, 0) * (Phi(m, T[i][0]) + Phi(m, T[i][1]) + Phi(m, T[i][2])));
    }
    return g;
  }
  double electron_affinity(const Vec3& p) {  // loceleaff
    const Eigen::VectorXd v = all_orbitals(p);
    double e = 0, r = 0;
    for (int i = 0; i < w.nmo(); ++i)
      if (occ(i) == 0)
        e -= w.energy[U(i)] * v[i] * v[i], r += v[i] * v[i];
    return r == 0 ? 0 : e / r;
  }
  double attachment_energy(const Vec3& p) {  // loceleatt
    const Eigen::VectorXd v = all_orbitals(p);
    double e = 0, r = 0;
    for (int i = 0; i < w.nmo(); ++i) {
      r += occ(i) * v[i] * v[i];
      if (occ(i) == 0 && w.energy[U(i)] < 0)
        e += w.energy[U(i)] * v[i] * v[i];
    }
    if (w.kind == WfnKind::RestrictedSD)
      e *= 2;
    return r == 0 ? 0 : e / r;
  }
  double linear_response(const Vec3& p) {
    const Eigen::VectorXd a = all_orbitals(s.par.ref), b = all_orbitals(p);
    double t = 0;
    for (int i = 0; i < w.nmo(); ++i)
      if (std::lround(occ(i)) == 2)
        for (int j = 0; j < w.nmo(); ++j)
          if (std::lround(occ(j)) == 0)
            t += a[i] * a[j] * b[j] * b[i] / (w.energy[U(i)] - w.energy[U(j)]);
    return 4 * t;
  }
  double orbital_weighted_fukui(const Vec3& p, int type) {
    const int homo = static_cast<int>(std::lround(w.n_alpha())) - 1, lumo = homo + 1;
    if (homo < 0 || lumo >= w.nmo())
      throw std::invalid_argument("orbital-weighted functions need virtual orbitals");
    const Eigen::VectorXd v = all_orbitals(p);
    const double mu = (w.energy[U(homo)] + w.energy[U(lumo)]) / 2;
    // orbitals from the frontier on until the weight drops below 0.001 (all of them if it never does)
    auto part = [&](int first, int step) {
      double sum = 0, norm = 0;
      for (int i = first; i >= 0 && i < w.nmo(); i += step) {
        const double x = (mu - w.energy[U(i)]) / u.orbwei_delta, e = std::exp(-x * x);
        if (e < 0.001)
          break;
        sum += e * v[i] * v[i];
        norm += e;
      }
      return sum / norm;
    };
    const double plus = type == 2 ? 0 : part(lumo, 1), minus = type == 1 ? 0 : part(homo, -1);
    return type == 1 ? plus : type == 2 ? minus : type == 3 ? (plus + minus) / 2 : plus - minus;
  }
  double paem(const Vec3& p) {  // potential acting on one electron, Muller approximation
    s.esp_old->integrals(p, V);
    orbitals(p, 0);
    double r = 0, coulomb = 0;
    for (int i = 0; i < w.nmo(); ++i) {
      if (occ(i) == 0)
        continue;
      r += occ(i) * Phi(i, 0) * Phi(i, 0);
      coulomb += occ(i) * w.gtf.coef.row(i).dot(V * w.gtf.coef.row(i).transpose());
    }
    auto exchange = [&](const std::function<double(int)>& n) {
      Eigen::VectorXd c = Eigen::VectorXd::Zero(w.nprims());
      for (int i = 0; i < w.nmo(); ++i)
        if (n(i) != 0)
          c += std::sqrt(n(i)) * Phi(i, 0) * w.gtf.coef.row(i).transpose();
      return c.dot(V * c);
    };
    double x = 0;
    if (closed())
      x = exchange([&](int i) { return occ(i); });
    else if (w.kind == WfnKind::RestrictedOpenShell)
      x = exchange([&](int i) { return occ(i) != 0 ? 1.0 : 0.0; }) +
          exchange([&](int i) { return occ(i) == 2 ? 1.0 : 0.0; });
    else
      for (Spin sp : {Spin::Alpha, Spin::Beta})
        x += exchange([&](int i) { return w.spin[U(i)] == sp ? occ(i) : 0.0; });
    return -standard(Func::EspNuclear, p) + coulomb - x / r;
  }
  double hartree_fock_exchange(const Vec3& p) {  // locHFexc
    s.esp_old->integrals(p, V);
    orbitals(p, 0);
    double t = 0;
    for (int b = 0; b < 2; ++b) {
      Eigen::VectorXd c = Eigen::VectorXd::Zero(w.nprims());
      for (int i = 0; i < w.nmo(); ++i) {
        const Spin sp = w.spin[U(i)];
        if (occ(i) == 0 || sp == (b ? Spin::Alpha : Spin::Beta))
          continue;
        const double o = sp != Spin::AlphaBeta ? occ(i) : closed() ? occ(i) / 2 : 1.0;
        c += o * Phi(i, 0) * w.gtf.coef.row(i).transpose();
      }
      t -= c.dot(V * c) / 2;
    }
    return t;
  }
  double local_correlation(const Vec3& p, int type) {
    if (w.kind != WfnKind::RestrictedMC && w.kind != WfnKind::UnrestrictedMC)
      return 0;
    const bool restricted = w.kind == WfnKind::RestrictedMC;
    orbitals(p, 0);
    double t = 0;
    for (int i = 0; i < w.nmo(); ++i) {
      const double n = std::clamp(restricted ? occ(i) / 2 : occ(i), 0.0, 1.0), q = n * (1 - n);
      t += (type == 1 ? std::sqrt(q) / 4 : type == 2 ? (std::sqrt(q) - 2 * q) / 4 : q / 2) * Phi(i, 0) * Phi(i, 0);
    }
    return restricted ? 2 * t : t;
  }
  double fractional_occupation_density(const Vec3& p) {
    if (w.kind != WfnKind::RestrictedMC && w.kind != WfnKind::UnrestrictedMC)
      return 0;
    const Eigen::VectorXd v = all_orbitals(p);
    const bool restricted = w.kind == WfnKind::RestrictedMC;
    const double full = restricted ? 2 : 1;
    double t = 0;
    int left[2] = {static_cast<int>(std::lround(restricted ? s.nelec / 2 : w.n_alpha())),
                   static_cast<int>(std::lround(w.n_beta()))};
    for (int i = 0; i < w.nmo(); ++i) {
      int& n = left[!restricted && w.spin[U(i)] == Spin::Beta];
      t += (n-- > 0 ? full - occ(i) : occ(i)) * v[i] * v[i];
    }
    return t;
  }
  double delta_g_inter(const Vec3& p) {  // delta_g_inter_Hirsh
    const Rho r = density(p, 1);
    std::vector<double> a(w.atoms.size());
    std::vector<Vector3d> g(w.atoms.size());
    double pro = 0;
    Vector3d dpro = Vector3d::Zero();
    for (int i = 0; i < w.natoms(); ++i) {
      promol_atom(w, i, p, 1, a[U(i)], g[U(i)].data());
      pro += a[U(i)];
      dpro += g[U(i)];
    }
    if (pro == 0)
      return 0;
    auto fragment = [&](const std::vector<int>& atoms) {
      Vector3d t = Vector3d::Zero();
      for (int i : atoms)
        t += a[U(i)] / pro * r.g - r.v / pro * g[U(i)] + r.v * a[U(i)] / (pro * pro) * dpro;
      return t;
    };
    const Vector3d g1 = fragment(s.frag1), g2 = fragment(s.frag2);
    return g1.norm() + g2.norm() - (g1 + g2).norm();
  }
  Rho promolecule(const Vec3& p, int deriv) const {
    Rho r;
    for (const Wavefunction& a : s.atoms) {
      const DensityResult d = openmtf::density(a, std::span<const Vec3>(&p, 1), deriv, EvalOptions{s.expcutoff, 1});
      r.v += d.rho[0];
      if (deriv > 0)
        r.g += d.grad.row(0).transpose();
      if (deriv > 1)
        r.h += d.hess[0];
    }
    return r;
  }
  double atomic_weight(const Vec3& p) const {
    const int atom = static_cast<int>(std::lround(u.uservar)) - 1;
    if (s.becke) {
      std::vector<double> weights;
      (*s.becke)(p, weights);
      return weights[U(atom)];
    }
    static const std::vector<double> covr = [] {
      std::vector<double> r;
      for (const auto& row : data_table("element_covr"))
        r.push_back(row.at(1) / 0.529177210903);
      return r;
    }();
    double total = 0, self = 0, closest = 1e300;
    int nearest = 0;
    for_cell_images(w, p, [&](const Vec3& t) {
      for (int i = 0; i < w.natoms(); ++i) {
        const Atom& a = w.atoms[U(i)];
        double d2 = 0;
        for (size_t c = 0; c < 3; ++c)
          d2 += (a.xyz_bohr[c] + t[c] - p[c]) * (a.xyz_bohr[c] + t[c] - p[c]);
        const double r = std::sqrt(d2);
        double f = 0;
        if (s.id == 910) {
          f = interp_radial_density(a.Z, r);
        } else if (s.id == 913) {  // switch_erf
          f = 1 - (0.5 * std::erf((r - covr[U(a.Z)]) / 0.85) + 0.5);
        } else {  // switch_Gauss with the covalent diameter as full width at half maximum
          const double c = 2 * covr[U(a.Z)] / 2.35482;
          f = std::exp(-r * r / (2 * c * c));
        }
        total += f;
        if (i == atom)
          self += f;
        if (r < closest)
          closest = r, nearest = i;
      }
    });
    if (total == 0)
      return s.id != 910 && nearest == atom ? 1 : 0;
    return self / total;
  }
  /// Trilinear (linintp3d) or local cubic spline interpolation (splineintp3D) of the grid data; 0 outside
  double interpolate(Vec3 p, bool spline) const {
    const Cube& g = *s.grid;
    const bool periodic = w.cell.dims > 0;
    if (w.cell.dims == 3)
      p = move_to_cell(w.cell, pbc_flags(w.cell), p);
    const Vector3d f = s.grid_inverse * Vector3d(p[0] - g.org[0], p[1] - g.org[1], p[2] - g.org[2]);
    const int n[3] = {g.nx, g.ny, g.nz}, margin = spline ? 4 : 0;
    int low[3];
    Eigen::Matrix<double, 10, 1> weight[3];
    for (int c = 0; c < 3; ++c) {
      const double x = f[c] * n[c];
      const int i = static_cast<int>(std::floor(x));
      if (periodic ? i < 0 || i >= n[c] : i < margin || i + 1 + margin >= n[c])
        return 0;
      low[c] = i - margin;
      if (spline)
        weight[c] = spline_weights(x - low[c]);
      else
        weight[c].setZero(), weight[c][0] = 1 - (x - i), weight[c][1] = x - i;
    }
    const int m = 2 + 2 * margin;
    double v = 0;
    for (int k = 0; k < m; ++k)
      for (int j = 0; j < m; ++j)
        for (int i = 0; i < m; ++i) {
          int q[3] = {low[0] + i, low[1] + j, low[2] + k};
          for (int c = 0; c < 3; ++c)
            q[c] = ((q[c] % n[c]) + n[c]) % n[c];
          v += weight[0][i] * weight[1][j] * weight[2][k] *
               g.values[q[0] + static_cast<Eigen::Index>(n[0]) * (q[1] + static_cast<Eigen::Index>(n[1]) * q[2])];
        }
    return v;
  }
  double fractional_derivative(const Vec3& p) {  // fracderiv
    const double delta = u.p - u.alpha;
    Eigen::MatrixXd g = Eigen::MatrixXd::Zero(w.nprims(), u.p ? 3 : 1);
    std::vector<std::array<double, 2>> radial(U(w.nprims()));
    for_cell_images(w, p, [&](const Vec3& t) {
      for (int j = 0; j < w.nprims(); ++j) {
        const Primitive& q = w.gtf.prims[U(j)];
        const Vec3& c = w.atoms[U(q.center)].xyz_bohr;
        const double r[3] = {p[0] - c[0] - t[0], p[1] - c[1] - t[1], p[2] - c[2] - t[2]};
        const double x = -q.exp * (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
        const GtfPowers pw = gtf_powers(q.type);
        const int n[3] = {pw.ix, pw.iy, pw.iz}, l = pw.l();
        auto& f = radial[U(j)];
        if (s.fractional_of[U(j)] != j)
          f = radial[U(s.fractional_of[U(j)])];
        else
          f = {fractional_integral(l, x, delta), u.p ? fractional_integral(l + 2, x, delta) : 0};
        const double m[3] = {powr8i4(r[0], n[0]), powr8i4(r[1], n[1]), powr8i4(r[2], n[2])};
        if (u.p == 0) {
          g(j, 0) += m[0] * m[1] * m[2] * f[0];
          continue;
        }
        for (int a = 0; a < 3; ++a) {
          const double d =
              (n[a] ? n[a] * powr8i4(r[a], n[a] - 1) * f[0] : 0) - 2 * q.exp * powr8i4(r[a], n[a] + 1) * f[1];
          g(j, a) += d * m[(a + 1) % 3] * m[(a + 2) % 3];
        }
      }
    });
    const Eigen::MatrixXd phi = w.gtf.coef * g;
    double t = 0;
    for (int i = 0; i < w.nmo(); ++i)
      t += occ(i) * phi.row(i).squaredNorm();
    return t / 2;
  }
  /// Kinetic energy density (KED ked=, or the exact one) minus the Weizsacker term, and that of the uniform gas
  std::array<double, 2> pauli_kinetic(const Vec3& p) {
    const std::array<Rho, 2> r = spin_densities(p, 1);
    const double tau = u.ked ? ked(p, u.ked) : lagrangian(p);
    if (closed()) {
      const double t = r[0].v + r[1].v;
      return {tau - (t != 0 ? (r[0].g + r[1].g).squaredNorm() / t / 8 : 0), 2.871234 * std::pow(t, 5.0 / 3.0)};
    }
    double tw = 0;
    for (const Rho& q : r)
      if (q.v != 0)
        tw += q.g.squaredNorm() / q.v / 8;
    return {tau - tw, 4.557799872 * (std::pow(r[0].v, 5.0 / 3.0) + std::pow(r[1].v, 5.0 / 3.0))};
  }
  double strong_covalent_interaction(const Vec3& p) {  // ELF_LOL "SCI"
    const auto [d, uniform] = pauli_kinetic(p);
    return uniform / (d + (s.par.elf_addminimal ? 1e-5 : 0));
  }
  double lsb(const Vec3& p, int slot) {  // valaryyLSB
    const std::array<Rho, 2> r = spin_densities(p, 2);
    Rho t;
    t.v = r[0].v + r[1].v;
    t.g = r[0].g + r[1].g;
    t.h = r[0].h + r[1].h;
    const double g2 = t.g.squaredNorm();
    switch (slot) {
      case 2:
        return std::sqrt(g2) / std::pow(t.v, 4.0 / 3.0);
      case 3:
        return t.laplacian() / std::pow(t.v, 5.0 / 3.0);
      case 4: {
        const auto [d, uniform] = pauli_kinetic(p);
        return d / uniform;
      }
      case 5:
        return 4 / std::pow(t.v, 8) * decay_term(t);
      case 6:
        return 4 / (g2 * g2 * g2) * decay_term(t);
      default:
        return r[0].v - r[1].v;
    }
  }

  double value(const Vec3& p);
};

double UserFunction::Point::Impl::value(const Vec3& p) {
  const int id = s.id;
  const double r2 = p[0] * p[0] + p[1] * p[1] + p[2] * p[2];
  if (id > 10000) {
    const Func f = static_cast<Func>(id - 10000);
    return f == Func::EspTotal ? esp(p) : standard(f, p);
  }
  switch (id) {
    case -3:
      return interpolate(p, true);
    case -2:
      return calcprodens(w, p);
    case -1:
      return interpolate(p, false);
    case 1:
      return spin_densities(p, 0)[0].v;
    case 2:
      return spin_densities(p, 0)[1].v;
    case 3:
      return r2 * rho(p);
    case 4:
      return weizsacker_potential(p);
    case 5:
      return ked(p, 4);
    case 6:
      return 4 * pi * rho(p) * r2;
    case 7: {
      const double d = rho(p);
      return d > u.uservar ? 2.0 / 3.0 * lagrangian(p) / d : 0;
    }
    case 8:
      return esp(p) / rho(p);
    case 9:
      return rho(p) / s.nelec;
    case 10:
      return -hamiltonian(p) - lagrangian(p);
    case 11:
      return -hamiltonian(p);
    case -11:
      return -hamiltonian(p) * (w.virial_ratio - 1);
    case 12:
      return -standard(Func::EspNuclear, p) * rho(p);
    case 13:
      return lagrangian(p) / rho(p);
    case 14:
      return esp_electrons(p);
    case 15:
      return rho(p) / laplacian(p);
    case 16:
      return 36 * std::pow(3 * pi * pi, 2.0 / 3.0) / 5 * std::pow(rho(p), 5.0 / 3.0) / laplacian(p);
    case 17:
      return -hamiltonian(p) / rho(p);
    case 18: {  // RoSE
      const double d = rho(p);
      double uniform;
      if (closed()) {
        uniform = 2.871234 * std::pow(d, 5.0 / 3.0);
      } else {
        const auto sp = spin_densities(p, 0);
        const double m = sp[0].v - sp[1].v;
        uniform = 4.557799872 * (std::pow((m + d) / 2, 5.0 / 3.0) + std::pow((d - m) / 2, 5.0 / 3.0));
      }
      const double g = lagrangian(p);
      return (uniform - g) / (uniform + g);
    }
    case 19: {
      const Rho r = density(p, 2);
      return std::log(1 + 4 / std::pow(r.v, 8) * decay_term(r));
    }
    case 20: {
      const Rho r = density(p, 2);
      const double theta = 4 / std::pow(r.g.squaredNorm(), 3) * decay_term(r);
      return theta / (1 + theta);
    }
    case 21:
    case 22:
    case 23:
      return -p[U(id - 21)] * rho(p);
    case 24:
      return linear_response(p);
    case 25:
      return gradient_norm(p) / rho(p) / 2;
    case 26:
      return ked(p, 3);
    case 27:
      return electron_affinity(p);
    case -27:
      return attachment_energy(p);
    case 28:
      return (standard(Func::ALIE, p) + electron_affinity(p)) / 2;
    case 29:
      return (standard(Func::ALIE, p) - electron_affinity(p)) / 2;
    case 30:
      return ellipticity(p, 1);
    case 31:
      return ellipticity(p, 2);
    case 32:
      return ellipticity(p, 2) - 1;
    case 33:
      return paem(p);
    case 34:
      return -esp(p) + xc_potential(p, 0);
    case 35: {
      const double g = lagrangian(p);
      return std::abs(-hamiltonian(p) - g) / g;
    }
    case 36:
      return standard.pair_function(p, p, 12);
    case 37:
      return strong_covalent_interaction(p);
    case 38: {
      Eigen::MatrixXd h = density(p, 2).h, vec;
      Eigen::VectorXd e, sorted;
      diagmat(h, vec, e, 100, 1e-10);
      sorted = e;
      sort_ascending(sorted);
      int k = 0;
      while (k < 2 && e[k] != sorted[1])
        ++k;
      const Vector3d n(u.plane[0], u.plane[1], u.plane[2]);
      return std::acos(std::clamp(vec.col(k).dot(n) / vec.col(k).norm() / n.norm(), -1.0, 1.0)) / pi * 180;
    }
    case 39: {
      double v = 0;
      for (int i = 0; i < w.natoms(); ++i) {
        if (i + 1 == u.skipnuc)
          continue;
        const Vec3& a = w.atoms[U(i)].xyz_bohr;
        v += w.atoms[U(i)].nuclear_charge / std::hypot(p[0] - a[0], p[1] - a[1], p[2] - a[2]);
      }
      return v + esp_electrons(p);
    }
    case 40:
      return weizsacker(p);
    case 41:
      return steric_potential(p);
    case 42:
      return steric_charge(p, u.steric_add);
    case 43:
      return steric_gradient(p, u.steric_add).norm();
    case 44:
      return damped_steric_potential(p);
    case 45:
      return gradient([&](const Vec3& q) { return damped_steric_potential(q); }, p, 2e-5).norm();
    case 46:
      return steric_gradient(p, 0).norm() * damping(rho(p));
    case 47:
      return steric_charge(p, 0) * damping(rho(p));
    case 49: {
      const double d = rho(p);
      return d * std::log(d / promolecule(p, 0).v);
    }
    case 50: {
      const double d = rho(p);
      return d <= 1e-100 ? 0 : -d * std::log(d);
    }
    case 51: {
      const double d = rho(p), g = gradient_norm(p);
      return d <= 1e-30 ? 0 : g * g / d;
    }
    case 52: {
      const double d = rho(p);
      return d <= 1e-30 ? 0 : -laplacian(p) * std::log(d);
    }
    case 53:
    case 54: {  // Ghosh entropy density
      const Rho r = density(p, 2, false);
      constexpr double ck = 2.871234;
      const double t = lagrangian(p) - (id == 54 ? r.laplacian() / 8 : 0);
      const double lambda = 5.0 / 3.0 + std::log(4 * pi * ck / 3);
      return 1.5 * r.v * (lambda + (t < 0 ? 0 : std::log(t / (ck * std::pow(r.v, 5.0 / 3.0)))));
    }
    case 55:
    case 100:
      return std::pow(rho(p), 2);
    case 56:
      return std::pow(rho(p), 3);
    case 57:
    case 58:
    case 59: {  // g1, g2, g3 (LSB.f90)
      const Rho r = density(p, 2), r0 = promolecule(p, 2);
      if (id == 57)
        return r.laplacian() * std::log(r.v / r0.v);
      if (id == 58)
        return r.v * (r.laplacian() / r.v - r0.laplacian() / r0.v);
      return r.v * (r.g / r.v - r0.g / r0.v).squaredNorm();
    }
    case 60:
      return pauli_potential(p);
    case 61:
      return gradient([&](const Vec3& q) { return pauli_potential(q); }, p, 2e-5).norm();
    case 62:
      return charge([&](const Vec3& q) { return pauli_potential(q); }, p);
    case 63:
      return quantum_potential(p);
    case 64:
      return gradient([&](const Vec3& q) { return quantum_potential(q); }, p, 2e-5).norm();
    case 65:
      return charge([&](const Vec3& q) { return quantum_potential(q); }, p);
    case 66:
      return gradient([&](const Vec3& q) { return esp(q); }, p, 2e-5).norm();
    case 67:
      return charge([&](const Vec3& q) { return -esp(q); }, p);
    case 68:
      return -rho(p) * esp(p);
    case 69:
      return hamiltonian(p) - weizsacker(p) + xc_energy(p);
    case -69:
      return lagrangian(p) - weizsacker(p) + xc_energy(p);
    case 70:
      return 4.5 * std::pow(rho(p), 2) / lagrangian(p);
    case 71:
    case 72:
    case 73:
      return momentum(p)[id - 71];
    case 74:
      return momentum(p).norm();  // bug: the original returns the square of the magnitude
    case 75:
    case 76:
    case 77:
    case 78: {
      const Vector3d m = Vector3d(p[0], p[1], p[2]).cross(momentum(p));
      return id == 78 ? m.norm() : m[id - 75];  // bug: as for 74
    }
    case 79:
      return energy_density_gradient(p).norm();
    case 80: {
      constexpr double step = 1e-5;
      double t = 0;
      for (int c = 0; c < 3; ++c)
        t += (energy_density_gradient(moved(p, c, step))[c] - energy_density_gradient(moved(p, c, -step))[c]) /
             (2 * step);
      return t;
    }
    case 81:
    case 82:
    case 83:
      return hamiltonian(p, id - 80);
    case 84:
    case 85:
    case 86:
      return lagrangian(p, id - 83);
    case 87:
    case 88:
    case 89:
      return local_correlation(p, id - 86);
    case 90:
      return fractional_occupation_density(p);
    case 91:
      return delta_g_inter(p);
    case 92:
    case 93:
    case 94: {
      double repulsion, dispersion;
      vdw_potential_parts(w, p, s.par.vdw_probe, repulsion, dispersion);
      return id == 92 ? repulsion + dispersion : id == 93 ? repulsion : dispersion;
    }
    case 95:
    case 96:
    case 97:
    case 98:
      return orbital_weighted_fukui(p, id - 94);
    case 99:
      return standard(Func::IRI, p);
    case 101:
      return std::max(esp(p), 0.0);
    case 102:
      return std::min(esp(p), 0.0);
    case 103:
      return gradient([&](const Vec3& q) { return esp(q); }, p, 8e-4).norm();
    case 110:
      return -rho(p) * esp(p) + hamiltonian(p) + xc_energy(p);
    case 111:
      return steric_potential(p) - esp(p) + quantum_potential(p);
    case 112:
      return (-steric_gradient(p, u.steric_add) + gradient([&](const Vec3& q) { return esp(q); }, p, 2e-5) -
              gradient([&](const Vec3& q) { return quantum_potential(q); }, p, 2e-5))
          .norm();
    case 113:
      return steric_charge(p, u.steric_add) + charge([&](const Vec3& q) { return -esp(q); }, p) +
             charge([&](const Vec3& q) { return quantum_potential(q); }, p);
    case 114:
      return ked(p, u.ked) - weizsacker(p);
    case 115:
      return ellipticity(p, 3);
    case 116:
    case 117: {
      const Vector3d e = stress_eigenvalues(p);
      const double t = std::abs(e[0]) / std::abs(e[2]);
      return id == 116 ? t : 1 / t;
    }
    case 118: {
      const Vector3d e = stress_eigenvalues(p);
      return std::abs(e[0]) / std::abs(e[1]) - 1;
    }
    case 819:
      return laplacian(p) / std::pow(rho(p), 5.0 / 3.0);
    case 820: {
      const double t = weizsacker(p);
      return (lagrangian(p) - t) / t;
    }
    case 821:
      return std::pow(rho(p), 4.0 / 3.0) / gradient_norm(p);
    case 900:
    case 901:
    case 902:
      return p[U(id - 900)];
    case 910:
    case 911:
    case 912:
    case 913:
    case 914:
      return atomic_weight(p);
    case 999:
      return hartree_fock_exchange(p);
    case 1000:
      return xc_energy(p);
    case 1100:
    case 1101:
      return xc_potential(p, 0);
    case 1102:
      return xc_potential(p, 1);
    case 1200:
      return ked(p, u.ked);
    case 1201:
      return ked(p, u.ked, 4);
    case 1202:
      return ked(p, u.ked, 2);
    case 1203:
      return std::abs(ked(p, u.ked, 2));
    case 1204: {
      const double d = rho(p);
      return d > u.uservar ? 2.0 / 3.0 * ked(p, u.ked) / d : 0;
    }
    case 1210:
      return ked_potential(p);
    case 1303:
      return fractional_derivative(p);
    default:
      break;
  }
  if (id >= 802 && id <= 807)
    return lsb(p, id - 800);
  if (id >= 812 && id <= 817)
    return 1 / lsb(p, id - 810);
  throw std::invalid_argument("unknown user-defined function " + std::to_string(id));
}

UserFunction::Point::Point(const UserFunction& shared) : impl_(std::make_unique<Impl>(*shared.s_)) {}
UserFunction::Point::~Point() = default;
double UserFunction::Point::operator()(const Vec3& p) {
  return impl_->value(p);
}

}  // namespace detail

bool is_user_function(int id) {
  if (id > 10000)
    return is_standard_func(id - 10000);
  static const std::vector<std::array<int, 2>> ranges{
      {-69, -69},  {-27, -27},   {-11, -11},   {-3, -1},     {1, 47},     {49, 103},
      {110, 118},  {802, 807},   {812, 817},   {819, 821},   {900, 902},  {910, 914},
      {999, 1000}, {1100, 1102}, {1200, 1204}, {1210, 1210}, {1303, 1303}};
  return std::any_of(ranges.begin(), ranges.end(), [&](const auto& r) { return id >= r[0] && id <= r[1]; });
}

void set_user_parameter(FuncParams& par, const std::string& assignment) {
  const auto eq = assignment.find('=');
  if (eq == std::string::npos)
    throw std::invalid_argument("expected NAME=VALUE: " + assignment);
  const std::string key = assignment.substr(0, eq), text = assignment.substr(eq + 1);
  UserFunctionParams& u = par.user;
  auto number = [&](const std::string& t) {
    size_t used = 0;
    double v = 0;
    try {
      v = std::stod(t, &used);
    } catch (const std::exception&) {
      used = std::string::npos;
    }
    if (used != t.size())
      throw std::invalid_argument("not a number in " + assignment);
    return v;
  };
  auto integer = [&] { return static_cast<int>(std::lround(number(text))); };
  if (key == "uservar")
    u.uservar = number(text);
  else if (key == "ked")
    u.ked = integer();
  else if (key == "xc")
    u.xc = integer();
  else if (key == "skipnuc")
    u.skipnuc = integer();
  else if (key == "special")
    u.special = integer();
  else if (key == "steric-add")
    u.steric_add = number(text);
  else if (key == "steric-cutrho")
    u.steric_cutrho = number(text);
  else if (key == "steric-const")
    u.steric_const = number(text);
  else if (key == "orbwei-delta")
    u.orbwei_delta = number(text);
  else if (key == "alpha")
    u.alpha = number(text);
  else if (key == "p")
    u.p = integer();
  else if (key == "probe")
    par.vdw_probe = integer();
  else if (key == "atomwfn")
    u.atomwfn = text;
  else if (key == "grid")
    u.grid = text;
  else if (key == "frag1")
    u.frag1 = text;
  else if (key == "frag2")
    u.frag2 = text;
  else if (key == "plane") {
    size_t begin = 0;
    for (double& x : u.plane) {
      const size_t end = text.find(',', begin);
      x = number(text.substr(begin, end - begin));
      begin = end == std::string::npos ? text.size() : end + 1;
    }
  } else {
    throw std::invalid_argument("unknown parameter of the user-defined functions: " + key);
  }
}

}  // namespace openmtf

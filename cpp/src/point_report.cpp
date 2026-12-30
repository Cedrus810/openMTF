// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#include "openmtf/point_report.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <sstream>
#include <stdexcept>

#include "openmtf/density.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/tables.hpp"
#include "esp_old.hpp"
#include "userfunc.hpp"
#include "orbeval.hpp"
#include "promol.hpp"

extern "C" int LAPACKE_dsyev(int matrix_layout, char jobz, char uplo, int n, double* a, int lda, double* w);

namespace openmtf {
namespace {

constexpr double kAu2Ev = 27.2113838;
constexpr double kAu2Kcal = 627.51;

Eigen::Matrix3d matrix6(const double h[6]) {
  Eigen::Matrix3d m;
  m << h[0], h[3], h[4], h[3], h[1], h[5], h[4], h[5], h[2];
  return m;
}

double value_at(const Wavefunction& w, Func f, const Vec3& p, const FuncParams& par);

struct Rho3 {
  double rho = 0;
  Eigen::Vector3d g{Eigen::Vector3d::Zero()};
  Eigen::Matrix3d h{Eigen::Matrix3d::Zero()};
  double t[10] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0};  // xxx yyy zzz xxy xxz yyz xyy xzz yzz xyz
  double third(int i, int j, int k) const {
    if (i == j && j == k) return t[i];
    const int c[3] = {(i == 0) + (j == 0) + (k == 0), (i == 1) + (j == 1) + (k == 1), (i == 2) + (j == 2) + (k == 2)};
    if (c[0] == 2 && c[1] == 1) return t[3];
    if (c[0] == 2 && c[2] == 1) return t[4];
    if (c[1] == 2 && c[2] == 1) return t[5];
    if (c[1] == 2 && c[0] == 1) return t[6];
    if (c[2] == 2 && c[0] == 1) return t[7];
    if (c[2] == 2 && c[1] == 1) return t[8];
    return t[9];
  }
};

Rho3 rho3(const Wavefunction& w, const Vec3& p) {
  Eigen::MatrixXd G;
  detail::gtf_block3(w, p, -40.0, G);
  const Eigen::MatrixXd phi = w.gtf.coef * G;
  Rho3 r;
  for (int i = 0; i < w.nmo(); ++i) {
    const double occ = w.occ[static_cast<size_t>(i)], v = phi(i, 0);
    const Eigen::Vector3d g(phi(i, 1), phi(i, 2), phi(i, 3));
    auto h = [&](int a, int b) {
      if (a == b) return phi(i, 4 + a);
      if (a > b) std::swap(a, b);
      return a == 0 ? (b == 1 ? phi(i, 7) : phi(i, 8)) : phi(i, 9);
    };
    r.rho += occ * v * v;
    r.g += 2 * occ * v * g;
    for (int a = 0; a < 3; ++a)
      for (int b = 0; b < 3; ++b) r.h(a, b) += 2 * occ * (g[a] * g[b] + v * h(a, b));
    const int ij[10][2] = {{0,0},{1,1},{2,2},{0,0},{0,0},{1,1},{1,1},{2,2},{2,2},{0,1}};
    const int kk[10] = {0,1,2,1,2,2,0,0,1,2};
    for (int q = 0; q < 10; ++q) {
      const int a = ij[q][0], b = ij[q][1], c = kk[q];
      r.t[q] += 2 * occ * (h(a,b) * g[c] + h(a,c) * g[b] + h(b,c) * g[a] + v * phi(i, 10 + q));
    }
  }
  if (w.has_edf()) {
    const auto e = detail::edf_at3(w, p);
    r.rho += e.v;
    for (int a = 0; a < 3; ++a) r.g[a] += e.g[a];
    r.h = matrix6(e.h) + r.h;
    for (int q = 0; q < 10; ++q) r.t[q] += e.t[q];
  }
  return r;
}

Eigen::Vector3d laplacian_gradient(const Wavefunction& w, const Vec3& p, double laplfac) {
  const Rho3 r = rho3(w, p);
  return laplfac * Eigen::Vector3d(r.t[0] + r.t[6] + r.t[7], r.t[3] + r.t[1] + r.t[8],
                                   r.t[4] + r.t[5] + r.t[2]);
}

FunctionDerivatives rho_grad_derivatives(const Wavefunction& w, const Vec3& p, bool iri, const FuncParams& par) {
  const Rho3 r = rho3(w, p);
  const double cfac = iri ? 1.0 : 0.161620459673995;
  const double afac = iri ? par.iri_exponent : 4.0 / 3.0;
  const double rho = r.rho, g2 = r.g.squaredNorm(), gn = std::sqrt(g2);
  FunctionDerivatives d;
  d.value = cfac * gn / std::pow(rho, afac);
  Eigen::Vector3d gng = Eigen::Vector3d::Zero();
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) gng[i] += r.g[j] * r.h(i,j);
  gng /= gn;
  d.grad = cfac * (-afac * gn / std::pow(rho, afac + 1) * r.g + gng / std::pow(rho, afac));
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) {
      double tmp = 0, tmp2 = 0;
      for (int k = 0; k < 3; ++k) {
        tmp += r.g[k] * r.h(k,i);
        tmp2 += r.h(k,i) * r.h(k,j) + r.g[k] * r.third(k, i, j);
      }
      const double gnh = -tmp * gng[j] / g2 + tmp2 / gn;
      const double t1 = -(afac + 1) / std::pow(rho, afac + 2) * r.g[j] * gn * r.g[i] +
                        gng[j] * r.g[i] / std::pow(rho, afac + 1) + gn * r.h(i,j) / std::pow(rho, afac + 1);
      const double t2 = -afac / std::pow(rho, afac + 1) * r.g[j] * gng[i];
      d.hess(i,j) = cfac * (-afac * t1 + t2 + gnh / std::pow(rho, afac));
    }
  return d;
}

FunctionDerivatives laplacian_derivatives(const Wavefunction& w, const Vec3& p, const FuncParams& par) {
  constexpr double diff = 8e-4, denom = 2 * diff;
  FunctionDerivatives d;
  d.value = value_at(w, Func::Laplacian, p, par);
  d.grad = laplacian_gradient(w, p, par.laplfac);
  for (int i = 0; i < 3; ++i) {
    Vec3 pp = p, pm = p;
    pp[static_cast<size_t>(i)] += diff; pm[static_cast<size_t>(i)] -= diff;
    d.hess.col(i) = (laplacian_gradient(w, pp, par.laplfac) - laplacian_gradient(w, pm, par.laplfac)) / denom;
  }
  d.hess(1,0) = d.hess(0,1); d.hess(2,0) = d.hess(0,2); d.hess(2,1) = d.hess(1,2);
  return d;
}

double value_at(const Wavefunction& w, Func f, const Vec3& p, const FuncParams& par) {
  return evaluate(w, f, std::span<const Vec3>(&p, 1), par)(0);
}

Eigen::Matrix3d diagonalize(const Eigen::Matrix3d& input, Eigen::Vector3d& values) {
  Eigen::Matrix3d a = input;
  const int n = 3;
  const int info = LAPACKE_dsyev(102, 'V', 'U', n, a.data(), n, values.data());  // LAPACK_COL_MAJOR
  if (info != 0) throw std::runtime_error("DSYEV failed in point_report");
  return a;
}

FunctionDerivatives numeric_derivatives(const Wavefunction& w, Func f, const Vec3& p, const FuncParams& par) {
  constexpr double diff = 8e-4;
  constexpr double denom = 2 * diff;
  std::vector<Vec3> pts{p};  // all points in one call: the user-defined functions have data to prepare
  auto add = [&](int i, double si, int j = 0, double sj = 0) {
    Vec3 q = p;
    q[static_cast<size_t>(i)] += si;
    if (sj != 0) q[static_cast<size_t>(j)] += sj;
    pts.push_back(q);
  };
  for (int i = 0; i < 3; ++i) add(i, diff), add(i, -diff), add(i, 2 * diff), add(i, -2 * diff);
  for (int i = 0; i < 3; ++i)
    for (int j = i + 1; j < 3; ++j) add(i, diff, j, diff), add(i, -diff, j, diff), add(i, diff, j, -diff), add(i, -diff, j, -diff);
  const Eigen::VectorXd v = evaluate(w, f, pts, par);
  FunctionDerivatives d;
  d.value = v(0);
  for (int i = 0; i < 3; ++i) {
    d.grad[i] = (v(1 + 4 * i) - v(2 + 4 * i)) / denom;
    d.hess(i, i) = (v(3 + 4 * i) - 2 * d.value + v(4 + 4 * i)) / (denom * denom);
  }
  int k = 13;
  for (int i = 0; i < 3; ++i)
    for (int j = i + 1; j < 3; ++j, k += 4)
      d.hess(i, j) = d.hess(j, i) = ((v(k) - v(k + 1)) / denom - (v(k + 2) - v(k + 3)) / denom) / denom;
  return d;
}

bool open_shell(const Wavefunction& w) {
  return w.kind == WfnKind::UnrestrictedSD || w.kind == WfnKind::RestrictedOpenShell ||
         w.kind == WfnKind::UnrestrictedMC;
}

FunctionDerivatives elf_lol_derivatives(const Wavefunction& w, const Vec3& p, bool elf, const FuncParams&) {
  Eigen::MatrixXd G;
  detail::gtf_block(w, p, 2, -40.0, G);
  const Eigen::MatrixXd phi = w.gtf.coef * G;
  const bool closed = !open_shell(w);
  constexpr double fc = 2.871234000, fcp = 4.557799872;
  double rho = 0, ra = 0, rb = 0, ts = 0;
  Eigen::Vector3d gr = Eigen::Vector3d::Zero(), ga = Eigen::Vector3d::Zero(), gb = Eigen::Vector3d::Zero();
  Eigen::Matrix3d ha = Eigen::Matrix3d::Zero(), hb = Eigen::Matrix3d::Zero(), h = Eigen::Matrix3d::Zero();
  Eigen::Vector3d gts = Eigen::Vector3d::Zero();
  for (int i = 0; i < w.nmo(); ++i) {
    const double occ = w.occ[static_cast<size_t>(i)], v = phi(i, 0);
    const Eigen::Vector3d g(phi(i,1), phi(i,2), phi(i,3));
    auto phih = [&](int a, int b) {
      if (a == b) return phi(i, 4 + a);
      if (a > b) std::swap(a, b);
      return a == 0 ? (b == 1 ? phi(i,7) : phi(i,8)) : phi(i,9);
    };
    for (int a = 0; a < 3; ++a)
      for (int b = 0; b < 3; ++b) {
        const double hv = 2 * (g[a] * g[b] + v * phih(a,b));
        h(a,b) += occ * hv;
        const double ow = w.spin[static_cast<size_t>(i)] == Spin::AlphaBeta ? occ / 2 : occ;
        if (w.spin[static_cast<size_t>(i)] != Spin::Beta) ha(a,b) += ow * hv;
        if (w.spin[static_cast<size_t>(i)] != Spin::Alpha) hb(a,b) += ow * hv;
      }
    rho += occ * v * v;
    gr += 2 * occ * v * g;
    ts += occ * g.squaredNorm();
    if (w.spin[static_cast<size_t>(i)] != Spin::Beta) { ra += (w.spin[static_cast<size_t>(i)] == Spin::AlphaBeta ? occ/2 : occ) * v*v; ga += 2 * (w.spin[static_cast<size_t>(i)] == Spin::AlphaBeta ? occ/2 : occ) * v*g; }
    if (w.spin[static_cast<size_t>(i)] != Spin::Alpha) { rb += (w.spin[static_cast<size_t>(i)] == Spin::AlphaBeta ? occ/2 : occ) * v*v; gb += 2 * (w.spin[static_cast<size_t>(i)] == Spin::AlphaBeta ? occ/2 : occ) * v*g; }
    for (int a = 0; a < 3; ++a)
      for (int b = 0; b < 3; ++b) gts[a] += occ * g[b] * phih(a,b);
  }
  ts /= 2;
  FunctionDerivatives d;
  auto wei_grad = [](const Eigen::Vector3d& g, const Eigen::Matrix3d& H, double rho) {
    const double wei = g.squaredNorm() / (8 * rho);
    Eigen::Vector3d out;
    for (int i = 0; i < 3; ++i) out[i] = 0.25 / rho * (g.transpose() * H.col(i))(0) - wei / rho * g[i];
    return out;
  };
  if (closed) {
    const double dh = fc * std::pow(rho, 5.0/3.0);
    const Eigen::Vector3d gdh = (5.0/3.0) * fc * std::pow(rho, 2.0/3.0) * gr;
    if (elf) {
      const double wei = gr.squaredNorm() / (8 * rho), D = ts - wei + 1e-5, chi = D / dh;
      d.value = 1 / (1 + chi * chi);
      const Eigen::Vector3d gw = wei_grad(gr, h, rho);
      d.grad = -2 * chi / std::pow(1 + chi*chi, 2) * ((gts - gw) / dh - gdh / (dh*dh) * D);
    } else {
      d.value = 1 / (1 + ts / dh);
      d.grad = -1 / dh / std::pow(1 + ts/dh, 2) * (gts - ts/dh * gdh);
    }
  } else {
    const double dha = fcp * std::pow(ra, 5.0/3.0), dhb = fcp * std::pow(rb, 5.0/3.0), dh = dha + dhb;
    const Eigen::Vector3d gdh = (5.0/3.0) * fcp * (std::pow(ra,2.0/3.0)*ga + std::pow(rb,2.0/3.0)*gb);
    if (elf) {
      const double D = ts - (ga.squaredNorm()/(8*ra) + gb.squaredNorm()/(8*rb)) + 1e-5, chi = D / dh;
      d.value = 1 / (1 + chi*chi);
      const Eigen::Vector3d gw = wei_grad(ga, ha, ra) + wei_grad(gb, hb, rb);
      d.grad = -2 * chi / std::pow(1 + chi*chi, 2) * ((gts - gw) / dh - gdh / (dh*dh) * D);
    } else {
      d.value = 1 / (1 + ts/dh);
      d.grad = -1 / dh / std::pow(1 + ts/dh, 2) * (gts - ts/dh * gdh);
    }
  }
  return d;
}

FunctionDerivatives vdw_derivatives(const Wavefunction& w, const Vec3& p, const FuncParams& par) {
  const auto& uff = data_table("element_UFF");
  auto parm = [&](int Z, int col) { return uff.at(static_cast<size_t>(Z - 1)).at(static_cast<size_t>(col)); };
  const double Aj = parm(par.vdw_probe, 1), Bj = parm(par.vdw_probe, 2);
  FunctionDerivatives d;
  for (const Atom& a : w.atoms) {
    Eigen::Vector3d dv(a.xyz_bohr[0]-p[0], a.xyz_bohr[1]-p[1], a.xyz_bohr[2]-p[2]);
    dv *= kBohrToAngstrom;
    double dist = dv.norm();
    if (dist > 25) continue;
    if (dist == 0) dist = static_cast<double>(1e-10f);
    const double eps = std::sqrt(parm(a.Z,1)*Aj), r0 = std::sqrt(parm(a.Z,2)*Bj);
    const double r06 = std::pow(r0,6), r012 = r06*r06;
    d.value += eps * (r012 * std::pow(dist,-12) - 2*r06 * std::pow(dist,-6));
    const Eigen::Vector3d dg = -dv / dist;
    const double t1 = r06 * std::pow(dist,-7) - r012 * std::pow(dist,-13);
    d.grad += eps * dg * t1;
    const double t2 = -7*r06*std::pow(dist,-8) + 13*r012*std::pow(dist,-14);
    Eigen::Matrix3d dh;
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        dh(i,j) = (i==j ? 1.0/dist : 0.0) - dv[i]*dv[j]/std::pow(dist,3);
    d.hess += eps * (dh*t1 + dg*dg.transpose()*t2);
  }
  return d;
}

/// calchessmat_Shannon: -(rho/n) ln(rho/n)
FunctionDerivatives entropy_derivatives(double rho, const Eigen::Vector3d& g, const Eigen::Matrix3d& h, double n) {
  const double l = std::log(rho / n);
  FunctionDerivatives d;
  d.value = -rho / n * l;
  d.grad = -g / n * (l + 1);
  d.hess = -h / n * (l + 1) - g * g.transpose() / (n * rho);
  return d;
}

/// calchessmat_relShannon: rho ln(rho/rho0), rho0 of the promolecule
FunctionDerivatives relative_entropy_derivatives(const Wavefunction& w, const Vec3& p, const FuncParams& par, const DensityResult& dens) {
  double r0 = 0;
  Eigen::Vector3d g0 = Eigen::Vector3d::Zero();
  Eigen::Matrix3d h0 = Eigen::Matrix3d::Zero();
  for (const Wavefunction& a : detail::element_wavefunctions(w, par.user.atomwfn)) {
    const DensityResult x = density(a, std::span<const Vec3>(&p, 1), 2);
    r0 += x.rho(0), g0 += x.grad.row(0).transpose(), h0 += x.hess[0];
  }
  const double r = dens.rho(0), l = std::log(r / r0);
  const Eigen::Vector3d g = dens.grad.row(0).transpose();
  FunctionDerivatives d;
  d.value = r * l;
  d.grad = g * (l + 1) - r / r0 * g0;
  d.hess = (l + 1) * dens.hess[0] - r / r0 * h0 + g * g.transpose() / r + r / (r0 * r0) * g0 * g0.transpose() -
           (g * g0.transpose() + g0 * g.transpose()) / r0;
  return d;
}

/// calchessmat_Fisherinfo: |grad rho|^2 / rho
FunctionDerivatives fisher_derivatives(const Wavefunction& w, const Vec3& p) {
  const Rho3 r = rho3(w, p);
  const Eigen::Vector3d hg = r.h * r.g;
  const double g2 = r.g.squaredNorm(), n = r.rho;
  FunctionDerivatives d;
  d.value = g2 / n;
  d.grad = 2 / n * hg - g2 / (n * n) * r.g;
  Eigen::Matrix3d t = r.h * r.h;
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      for (int k = 0; k < 3; ++k) t(i, j) += r.g[k] * r.third(k, i, j);
  d.hess = 2 * g2 / (n * n * n) * r.g * r.g.transpose() - 2 / (n * n) * (r.g * hg.transpose() + hg * r.g.transpose()) -
           g2 / (n * n) * r.h + 2 / n * t;
  return d;
}

/// calchessmat_second_Fisherinfo: -lapl(rho) ln(rho); the Hessian is the numerical derivative of the gradient
FunctionDerivatives second_fisher_derivatives(const Wavefunction& w, const Vec3& p) {
  constexpr double diff = 8e-4;
  auto gradient = [&](const Vec3& q, double* value) {
    const Rho3 r = rho3(w, q);
    const double lapl = r.h.trace(), l = std::log(r.rho);
    if (value) *value = -lapl * l;
    const Eigen::Vector3d gl(r.t[0] + r.t[6] + r.t[7], r.t[3] + r.t[1] + r.t[8], r.t[4] + r.t[5] + r.t[2]);
    return Eigen::Vector3d(-gl * l - lapl / r.rho * r.g);
  };
  FunctionDerivatives d;
  d.grad = gradient(p, &d.value);
  for (int i = 0; i < 3; ++i) {
    Vec3 pp = p, pm = p;
    pp[static_cast<size_t>(i)] += diff, pm[static_cast<size_t>(i)] -= diff;
    d.hess.col(i) = (gradient(pp, nullptr) - gradient(pm, nullptr)) / (2 * diff);
  }
  d.hess(1, 0) = d.hess(0, 1), d.hess(2, 0) = d.hess(0, 2), d.hess(2, 1) = d.hess(1, 2);
  return d;
}

FunctionDerivatives selected_derivatives(const Wavefunction& w, Func f, const Vec3& p, const FuncParams& par,
                                         const DensityResult& dens) {
  if (f == Func::Rho) {
    FunctionDerivatives d;
    d.value = dens.rho(0);
    d.grad = dens.grad.row(0).transpose();
    d.hess = dens.hess[0];
    return d;
  }
  if (f == Func::OrbitalValue || f == Func::OrbitalDensity) {
    if (par.orbital < 0 || par.orbital >= w.nmo()) throw std::invalid_argument("point-report orbital out of range");
    Eigen::MatrixXd G;
    detail::gtf_block(w, p, 2, -40.0, G);
    const Eigen::RowVectorXd phi = w.gtf.coef.row(par.orbital) * G;
    FunctionDerivatives d;
    d.value = f == Func::OrbitalValue ? phi(0) : phi(0) * phi(0);
    if (f == Func::OrbitalValue) {
      d.grad << phi(1), phi(2), phi(3);
      double h[6] = {phi(4), phi(5), phi(6), phi(7), phi(8), phi(9)};
      d.hess = matrix6(h);
    } else {
      const Eigen::Vector3d g(phi(1), phi(2), phi(3));
      d.grad = 2 * phi(0) * g;
      const Eigen::Matrix3d H = matrix6(std::array<double, 6>{phi(4), phi(5), phi(6), phi(7), phi(8), phi(9)}.data());
      d.hess = 2 * g * g.transpose() + 2 * phi(0) * H;
    }
    return d;
  }
  if (f == Func::InfoEntropy) {
    const double rho = dens.rho(0), ne = w.n_electrons();
    if (rho <= 0 || ne == 0) {
      FunctionDerivatives d;
      d.value = 0;
      return d;
    }
    return entropy_derivatives(rho, dens.grad.row(0).transpose(), dens.hess[0], ne);
  }
  if (f == Func::GradNorm) {
    const Rho3 r = rho3(w, p);
    const double g2 = r.g.squaredNorm(), gn = std::sqrt(g2);
    FunctionDerivatives d;
    d.value = gn;
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) d.grad[i] += r.g[j] * r.h(i,j);
    d.grad /= gn;
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) {
        double tmp = 0, tmp2 = 0;
        for (int k = 0; k < 3; ++k) { tmp += r.g[k]*r.h(k,i); tmp2 += r.h(k,i)*r.h(k,j)+r.g[k]*r.third(k, i, j); }
        d.hess(i,j) = -d.grad[j]*tmp/g2 + tmp2/gn;
      }
    return d;
  }
  if (f == Func::User) {
    switch (par.user.id) {
      case 49:
        if (!par.user.atomwfn.empty()) return relative_entropy_derivatives(w, p, par, dens);
        break;
      case 50: return entropy_derivatives(dens.rho(0), dens.grad.row(0).transpose(), dens.hess[0], 1);
      case 51: return fisher_derivatives(w, p);
      case 52: return second_fisher_derivatives(w, p);
      case 99: return rho_grad_derivatives(w, p, true, par);
      default: break;
    }
  }
  if (f == Func::Laplacian) return laplacian_derivatives(w, p, par);
  if (f == Func::RDG) return rho_grad_derivatives(w, p, false, par);
  if (f == Func::IRI) return rho_grad_derivatives(w, p, true, par);
  if (f == Func::VdwPotential) return vdw_derivatives(w, p, par);
  if ((f == Func::ELF || f == Func::LOL) && par.elflol_type == 0) {
    constexpr double diff = 8e-4, denom = 2*diff;
    FunctionDerivatives d = elf_lol_derivatives(w, p, f == Func::ELF, par);
    for (int i = 0; i < 3; ++i) {
      Vec3 pp = p, pm = p;
      pp[static_cast<size_t>(i)] += diff; pm[static_cast<size_t>(i)] -= diff;
      d.hess.col(i) = (elf_lol_derivatives(w, pp, f == Func::ELF, par).grad -
                       elf_lol_derivatives(w, pm, f == Func::ELF, par).grad) / denom;
    }
    d.hess(1,0)=d.hess(0,1); d.hess(2,0)=d.hess(0,2); d.hess(2,1)=d.hess(1,2);
    return d;
  }
  return numeric_derivatives(w, f, p, par);
}

Eigen::Matrix3d stress_tensor(const Wavefunction& w, const Vec3& p) {
  Eigen::MatrixXd G;
  detail::gtf_block(w, p, 2, -40.0, G);
  const Eigen::MatrixXd phi = w.gtf.coef * G;
  Eigen::Matrix3d m = Eigen::Matrix3d::Zero();
  for (int i = 0; i < w.nmo(); ++i) {
    const double occ = w.occ[static_cast<size_t>(i)];
    if (occ == 0) continue;
    const double v = phi(i, 0);
    const Eigen::Vector3d g(phi(i, 1), phi(i, 2), phi(i, 3));
    double h[6] = {phi(i, 4), phi(i, 5), phi(i, 6), phi(i, 7), phi(i, 8), phi(i, 9)};
    const Eigen::Matrix3d H = matrix6(h);
    for (int a = 0; a < 3; ++a)
      for (int b = a; b < 3; ++b) m(a, b) += occ * (2 * g[a] * g[b] - 2 * H(a, b) * v);
  }
  m(1, 0) = m(0, 1); m(2, 0) = m(0, 2); m(2, 1) = m(1, 2);
  return -m / 4.0;
}

std::string fortran_e(double x, int width, int decimals) {
  char b[64], eb[16];
  std::string m;
  int e = 0;
  if (std::isnan(x)) return std::string(static_cast<size_t>(std::max(0, width - 3)), ' ') + "NaN";
  if (std::isinf(x)) return std::string(static_cast<size_t>(std::max(0, width - (x < 0 ? 4 : 3))), ' ') +
                           (x < 0 ? "-Infinity" : "Infinity");
  if (x == 0.0) {
    m = "0." + std::string(static_cast<size_t>(decimals), '0');
  } else {
    std::snprintf(b, sizeof b, "%.*E", decimals - 1, std::abs(x));
    std::string s = b;
    const size_t ep = s.find('E');
    e = std::stoi(s.substr(ep + 1)) + 1;
    m = "0." + s.substr(0, 1) + s.substr(2, ep - 2);
  }
  if (std::abs(e) < 100) std::snprintf(eb, sizeof eb, "E%c%02d", e < 0 ? '-' : '+', std::abs(e));
  else std::snprintf(eb, sizeof eb, "%c%03d", e < 0 ? '-' : '+', std::abs(e));
  std::string out = (x < 0 ? "-" : "") + m + eb;
  if (static_cast<int>(out.size()) < width) out = std::string(static_cast<size_t>(width) - out.size(), ' ') + out;
  return out;
}

std::string fixed(double x, int width, int decimals) {
  if (std::isnan(x)) return std::string(static_cast<size_t>(std::max(0, width - 3)), ' ') + "NaN";  // Fortran F edit
  if (std::isinf(x)) return std::string(static_cast<size_t>(std::max(0, width - (x < 0 ? 9 : 8))), ' ') + (x < 0 ? "-Infinity" : "Infinity");
  char b[96];
  std::snprintf(b, sizeof b, "%*.*f", width, decimals, x);
  return b;
}

std::string f12(double x) { return fixed(x, 12, 6); }

void line_e(std::ostringstream& o, const std::string& label, double x, int w = 18) {
  o << label << fortran_e(x, w, 10) << "\n";
}

void line_e_units(std::ostringstream& o, const std::string& label, double x, const std::string& units) {
  o << label << fortran_e(x, 18, 10) << units << "\n";
}

void line_3e(std::ostringstream& o, const std::string& label, const Eigen::Vector3d& v) {
  o << label << fortran_e(v[0], 18, 10) << fortran_e(v[1], 18, 10) << fortran_e(v[2], 18, 10) << "\n";
}

void vector_3e(std::ostringstream& o, const std::string& label, const Eigen::Vector3d& v) {
  o << label << fortran_e(v[0], 18, 10) << fortran_e(v[1], 18, 10) << fortran_e(v[2], 18, 10) << "\n";
}

void matrix_3e(std::ostringstream& o, const Eigen::Matrix3d& m) {
  for (int r = 0; r < 3; ++r)
    o << fortran_e(m(r, 0), 18, 10) << fortran_e(m(r, 1), 18, 10) << fortran_e(m(r, 2), 18, 10) << "\n";
}

std::string note_for(int f) {
  if (f == 1) return "Note: The following information is for electron density";
  if (f == 3) return "Note: The following information is for Laplacian of electron density";
  if (f == 4) return "Note: The following information is for value of orbital wavefunction";
  if (f == 9) return "Note: The following information is for electron localization function";
  if (f == 10) return "Note: The following information is for localized orbital locator";
  if (f == 12) return "Note: The following information is for total ESP";
  return " Note: The following information is for real space function" + std::string(4 - std::to_string(f).size(), ' ') + std::to_string(f);
}

}  // namespace

FunctionDerivatives function_derivatives(const Wavefunction& w, Func f, const Vec3& p, const FuncParams& par) {
  const DensityResult dens = density(w, std::span<const Vec3>(&p, 1), 2);
  return selected_derivatives(w, f, p, par, dens);
}

PointReport point_report(const Wavefunction& w, const Vec3& p, const PointReportOptions& opt) {
  PointReport r;
  r.has_wavefunction = w.nprims() != 0;
  PointReportOptions o = opt;
  if (o.orbital > 0) o.par.orbital = o.orbital - 1;
  if (!is_real_space_func(o.iprintfunc)) throw std::invalid_argument("point-report --func must be 1..25, 44 or 100");
  const auto one = std::span<const Vec3>(&p, 1);
  DensityResult dens;
  if (r.has_wavefunction) dens = density(w, one, 2);
  if (o.par.user.id != 0) r.user_function = value_at(w, Func::User, p, o.par);

  if (r.has_wavefunction) {
    r.rho = dens.rho(0);
    r.spin = value_at(w, Func::SpinDensity, p, o.par);
    r.rho_alpha = (r.rho + r.spin) / 2.0;
    r.rho_beta = (r.rho - r.spin) / 2.0;
    r.kinetic_g = value_at(w, Func::KineticG, p, o.par);
    Eigen::MatrixXd G;
    detail::gtf_block(w, p, 1, -40.0, G);
    const Eigen::MatrixXd phi = w.gtf.coef * G;
    for (int c = 0; c < 3; ++c) {
      double s = 0;
      for (int i = 0; i < w.nmo(); ++i)
        s += w.occ[static_cast<size_t>(i)] * phi(i, 1 + c) * phi(i, 1 + c);
      r.kinetic_g_xyz[static_cast<size_t>(c)] = s / 2.0;
    }
    r.kinetic_k = value_at(w, Func::KineticK, p, o.par);
    r.potential_energy = -r.kinetic_k - r.kinetic_g;
    r.energy_density = -r.kinetic_k;
    r.laplacian = o.par.laplfac * dens.hess[0].trace();
    r.elf = value_at(w, Func::ELF, p, o.par);
    r.lol = value_at(w, Func::LOL, p, o.par);
    r.info_entropy = value_at(w, Func::InfoEntropy, p, o.par);
    r.iri = value_at(w, Func::IRI, p, o.par);
    r.rdg = value_at(w, Func::RDG, p, o.par);
    r.rdg_promol = value_at(w, Func::RDGPromol, p, o.par);
    r.sign_l2_rho = value_at(w, Func::SignL2Rho, p, o.par);
    r.sign_l2_rho_promol = value_at(w, Func::SignL2RhoPromol, p, o.par);
    r.pair = value_at(w, Func::PairFunction, p, o.par);
    r.source = value_at(w, Func::SourceFunction, p, o.par);
    if (w.nmo() != 0) r.orbital_value = value_at(w, Func::OrbitalValue, p, o.par);
    r.alie = value_at(w, Func::ALIE, p, o.par);
    if (o.alie_decompose) {
      Eigen::MatrixXd G;
      detail::gtf_block(w, p, 0, -40.0, G);
      const Eigen::VectorXd phi = w.gtf.coef * G.col(0);
      double rho = 0;
      for (int i = 0; i < w.nmo(); ++i) rho += w.occ[static_cast<size_t>(i)] * phi(i) * phi(i);
      for (int i = 0; i < w.nmo(); ++i) {
        const double num = std::abs(w.energy[static_cast<size_t>(i)]) * w.occ[static_cast<size_t>(i)] * phi(i) * phi(i);
        r.alie_orbitals.push_back({i + 1, w.energy[static_cast<size_t>(i)], w.occ[static_cast<size_t>(i)], num / rho,
                                   static_cast<int>(w.spin[static_cast<size_t>(i)])});
      }
    }
    r.vdw = value_at(w, Func::VdwPotential, p, o.par);
    r.delta_g_promol = value_at(w, Func::DeltaGPromol, p, o.par);
    r.delta_g_hirshfeld = value_at(w, Func::DeltaGHirshfeld, p, o.par);
    if (o.show_esp && w.cell.dims == 0) r.esp_electrons = detail::OldEsp(w)(p);  // no ESP for periodic systems
    r.selected = selected_derivatives(w, static_cast<Func>(o.iprintfunc), p, o.par, dens);
    if (o.iprintfunc == 1) {
      r.stress = stress_tensor(w, p);
      r.stress_eigenvalues.setZero();
      r.stress_eigenvectors = diagonalize(r.stress, r.stress_eigenvalues);
    }
  } else {
    double grad[3], h[6];
    detail::promol_density(w, p, r.rho, grad, h);
    r.rdg_promol = value_at(w, Func::RDGPromol, p, o.par);
    r.sign_l2_rho_promol = value_at(w, Func::SignL2RhoPromol, p, o.par);
    r.vdw = value_at(w, Func::VdwPotential, p, o.par);
    r.selected.value = r.rho;
    r.selected.grad = Eigen::Map<Eigen::Vector3d>(grad);
    r.selected.hess = matrix6(h);
    if (o.iprintfunc == 1) {  // the stress tensor stays zero; its eigenvectors are the unit vectors
      r.stress.setZero();
      r.stress_eigenvalues.setZero();
      r.stress_eigenvectors = diagonalize(r.stress, r.stress_eigenvalues);
    }
  }

  r.periodic = w.cell.dims > 0;
  r.esp_nuclear = value_at(w, Func::EspNuclear, p, o.par);  // nucesp has no image sum: unused for periodic wavefunctions
  r.esp_total = r.esp_nuclear + r.esp_electrons;
  if (o.skip_nucleus > 0 && !(r.periodic && r.has_wavefunction)) {
    double skip = r.esp_electrons;
    for (int i = 0; i < w.natoms(); ++i) {
      if (i + 1 == o.skip_nucleus) continue;
      const double dx = p[0] - w.atoms[static_cast<size_t>(i)].xyz_bohr[0];
      const double dy = p[1] - w.atoms[static_cast<size_t>(i)].xyz_bohr[1];
      const double dz = p[2] - w.atoms[static_cast<size_t>(i)].xyz_bohr[2];
      skip += w.atoms[static_cast<size_t>(i)].nuclear_charge / std::sqrt(dx * dx + dy * dy + dz * dz);
    }
    r.esp_total_skip = skip;
    r.has_esp_skip = true;
  }

  r.hessian_eigenvalues.setZero();
  r.hessian_eigenvectors = diagonalize(r.selected.hess, r.hessian_eigenvalues);
  r.hessian_determinant = r.selected.hess.determinant();
  if (o.iprintfunc == 1) {
    Eigen::Vector3d ev = r.hessian_eigenvalues;
    std::sort(ev.data(), ev.data() + 3);
    r.ellipticity = ev[0] / ev[1] - 1.0;
    r.eta = std::abs(ev[0]) / ev[2];
    r.stiffness = std::abs(ev[1]) / ev[2];
    ev = r.stress_eigenvalues;
    std::sort(ev.data(), ev.data() + 3);
    r.stress_stiffness = std::abs(ev[0]) / std::abs(ev[2]);
    r.stress_polarizability = std::abs(ev[2]) / std::abs(ev[0]);
  }
  return r;
}

std::string format_point_report(const PointReport& r, const PointReportOptions& opt) {
  std::ostringstream o;
  if (!r.has_wavefunction) {
    o << "\n Note: The input file does not contain wavefunction information, so the following quantities that related to electron density are evaluated based on promolecular density, which is constructed by the built-in free-state atomic densities described in Appendix 3 of Multiwfn manual\n\n";
    line_e(o, " Density of electrons:", r.rho);
    line_e(o, " Reduced density gradient:", r.rdg_promol);
    line_e(o, " Sign(lambda2)*rho:", r.sign_l2_rho_promol);
    line_e(o, opt.atomic_charges ? " ESP from atomic charges:" : " ESP from nuclear charges:", r.esp_nuclear);
    std::string probe = std::string(element_symbol(opt.par.vdw_probe));
    if (probe.size() < 2) probe += ' ';
    line_e_units(o, " van der Waals potential (probe atom: " + probe + "):", r.vdw, " kcal/mol");
    o << " User-defined real space function:" << fortran_e(r.user_function, 18, 10) << "\n";
  } else {
    line_e(o, " Density of all electrons:", r.rho);
    if (opt.par.spin_polarization) {
      line_e(o, " Spin polarization parameter function:", r.spin);
    } else {
      line_e(o, " Density of Alpha electrons:", r.rho_alpha);
      line_e(o, " Density of Beta electrons:", r.rho_beta);
      line_e(o, " Spin density of electrons:", r.spin);
    }
    line_e(o, " Lagrangian kinetic energy G(r):", r.kinetic_g);
    line_3e(o, " G(r) in X,Y,Z:", Eigen::Vector3d(r.kinetic_g_xyz[0], r.kinetic_g_xyz[1], r.kinetic_g_xyz[2]));
    line_e(o, " Hamiltonian kinetic energy K(r):", r.kinetic_k);
    line_e(o, " Potential energy density V(r):", r.potential_energy);
    line_e(o, " Energy density E(r) or H(r):", r.energy_density);
    line_e(o, " Laplacian of electron density:", r.laplacian);
    line_e(o, " Electron localization function (ELF):", r.elf);
    line_e(o, " Localized orbital locator (LOL):", r.lol);
    line_e(o, " Local information entropy:", r.info_entropy);
    line_e(o, " Interaction region indicator (IRI):", r.iri);
    line_e(o, " Reduced density gradient (RDG):", r.rdg);
    line_e(o, " Reduced density gradient with promolecular approximation:", r.rdg_promol);
    line_e(o, " Sign(lambda2)*rho:", r.sign_l2_rho);
    line_e(o, " Sign(lambda2)*rho with promolecular approximation:", r.sign_l2_rho_promol);
    std::string pair_label;
    switch (opt.par.pairfunctype) {
      case 1: pair_label = " Corr. hole for alpha, ref.:"; break;
      case 2: pair_label = " Corr. hole for beta, ref.:"; break;
      case 4: pair_label = " Corr. fac. for alpha, ref.:"; break;
      case 5: pair_label = " Corr. fac. for beta, ref.:"; break;
      case 7: pair_label = " Exc.-corr. dens. for alpha, ref:"; break;
      case 8: pair_label = " Exc.-corr. dens. for beta, ref:"; break;
      case 10: pair_label = " Pair density for alpha, ref. point:"; break;
      case 11: pair_label = " Pair density for beta, ref. point:"; break;
      case 12: pair_label = " Pair density for all electrons, ref. point:"; break;
      default: pair_label.clear(); break;
    }
    if (!pair_label.empty()) {
      auto ff = [](double x) { char b[32]; std::snprintf(b, sizeof b, "%10.5f", x); return std::string(b); };
      o << pair_label << ff(opt.par.ref[0]) << ff(opt.par.ref[1]) << ff(opt.par.ref[2]) << " :"
        << fortran_e(r.pair, 18, 10) << "\n";
    }
    auto ff = [](double x) { char b[32]; std::snprintf(b, sizeof b, "%10.5f", x); return std::string(b); };
    o << " Source function, ref.:" << ff(opt.par.ref[0]) << ff(opt.par.ref[1]) << ff(opt.par.ref[2]) << " :"
      << fortran_e(r.source, 18, 10) << "\n";
    if (opt.orbital > 0 || opt.par.orbital >= 0) {
      char b[96];
      std::snprintf(b, sizeof b, " Wavefunction value for orbital%8d :", opt.par.orbital + 1);
      o << b << fortran_e(r.orbital_value, 18, 10) << "\n";
    }
    if (opt.alie_decompose) {
      o << " Average local ionization energy:" << fixed(r.alie, 16, 10) << " a.u.\n";
      o << " \nContribution of each orbital to average local ionization energy (a.u.):\n";
      for (const auto& v : r.alie_orbitals) {
        const char* type = v.spin == 1 ? "A " : (v.spin == 2 ? "B " : "AB");
        o << " Orbital" << std::string(static_cast<size_t>(std::max(0, 6 - static_cast<int>(std::to_string(v.orbital).size()))), ' ')
          << v.orbital << "  Ene:" << fixed(v.energy, 12, 6) << "  Occ:" << fixed(v.occupation, 5, 2)
          << "  Type:" << type << "  Contribution:" << fixed(v.contribution, 12, 6) << "\n";
      }
    } else {
      line_e(o, " Average local ionization energy (ALIE):", r.alie);
    }
    std::string probe = std::string(element_symbol(opt.par.vdw_probe));
    if (probe.size() < 2) probe += ' ';
    line_e_units(o, " van der Waals potential (probe atom: " + probe + "):", r.vdw, " kcal/mol");
    line_e(o, " Delta-g (under promolecular approximation):", r.delta_g_promol);
    line_e(o, " Delta-g (under Hirshfeld partition):", r.delta_g_hirshfeld);
    line_e(o, " User-defined real space function:", r.user_function);
    if (r.periodic) {
      o << " Electrostatic potential (ESP) information is not shown because it cannot be calculated for periodic systems currently\n";
    } else {
    line_e(o, opt.atomic_charges ? " ESP from atomic charges:" : " ESP from nuclear charges:", r.esp_nuclear);
    if (opt.show_esp) {
    line_e(o, " ESP from electrons:", r.esp_electrons);
    o << " Total ESP:" << fortran_e(r.esp_total, 18, 10) << " a.u. (" << fortran_e(r.esp_total * kAu2Ev, 14, 7)
      << " eV," << fortran_e(r.esp_total * kAu2Kcal, 14, 7) << " kcal/mol)\n";
    }
    if (opt.show_esp && r.has_esp_skip) {
      char b[128];
      std::snprintf(b, sizeof b, " Total ESP without contribution from nuclear charge of atom%6d:\n", opt.skip_nucleus);
      o << b << fortran_e(r.esp_total_skip, 18, 10) << " a.u. ("
        << fortran_e(r.esp_total_skip * kAu2Ev, 15, 7) << " eV,"
        << fortran_e(r.esp_total_skip * kAu2Kcal, 15, 7) << " kcal/mol)\n";
    }
    }
  }
  o << " \n " << note_for(opt.iprintfunc) << "\n \n";
  o << "Components of gradient in x/y/z are:\n";
  vector_3e(o, "", r.selected.grad);
  line_e(o, "Norm of gradient is:", r.selected.grad.norm());
  o << " \nComponents of Laplacian in x/y/z are:\n";
  o << fortran_e(r.selected.hess(0, 0), 18, 10) << fortran_e(r.selected.hess(1, 1), 18, 10)
    << fortran_e(r.selected.hess(2, 2), 18, 10) << "\n";
  line_e(o, "Total:", r.selected.hess.trace());
  o << " \nHessian matrix:\n";
  matrix_3e(o, r.selected.hess);
  line_3e(o, "Eigenvalues of Hessian:", r.hessian_eigenvalues);
  o << "Eigenvectors (columns) of Hessian:\n";
  matrix_3e(o, r.hessian_eigenvectors);
  line_e(o, "Determinant of Hessian:", r.hessian_determinant);
  if (opt.iprintfunc == 1) {
    o << " Ellipticity of electron density:" << f12(r.ellipticity) << "\n";
    o << " eta index:" << f12(r.eta) << "\n";
    o << " Stiffness:" << f12(r.stiffness) << "\n \nStress tensor:\n";
    matrix_3e(o, r.stress);
    line_3e(o, "Eigenvalues of stress tensor:", r.stress_eigenvalues);
    o << "Eigenvectors (columns) of stress tensor:\n";
    matrix_3e(o, r.stress_eigenvectors);
    o << " Stress tensor stiffness:" << f12(r.stress_stiffness) << "\n";
    o << " Stress tensor polarizability:" << f12(r.stress_polarizability) << "\n";
  }
  return o.str();
}

PointDecomposition decompose_point(const Wavefunction& w, const Vec3& p, Func func,
                                   const std::vector<int>& orbitals, const FuncParams& par) {
  if (w.nprims() == 0) throw std::invalid_argument("orbital decomposition requires a wavefunction");
  PointDecomposition out;
  out.total = value_at(w, func, p, par);
  Wavefunction one = w;
  one.occ.assign(static_cast<size_t>(w.nmo()), 0.0);
  for (int idx1 : orbitals) {
    if (idx1 < 1 || idx1 > w.nmo()) throw std::invalid_argument("decomposition orbital out of range");
    one.occ.assign(static_cast<size_t>(w.nmo()), 0.0);
    one.occ[static_cast<size_t>(idx1 - 1)] = w.occ[static_cast<size_t>(idx1 - 1)];
    out.contributions.push_back({idx1, w.occ[static_cast<size_t>(idx1 - 1)], value_at(one, func, p, par)});
  }
  std::sort(out.contributions.begin(), out.contributions.end(), [](const auto& a, const auto& b) {
    return std::abs(a.value) > std::abs(b.value);
  });
  return out;
}

}  // namespace openmtf

// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// GTF / orbital / density evaluation. Mirrors Multiwfn function.f90:
//   orbderv          : GTF values and derivatives; a GTF is skipped when -a r^2 <= expcutoff (unless expcutoff > 0)
//   fdens, fspindens : rho = sum occ phi^2; Alpha+Beta orbitals give occ/2 to each spin
//   calchessmat_dens : grad = 2 sum occ phi dphi; hess = 2 sum occ (dphi dphi^T + phi d2phi)
//   EDFrho           : EDF core density sum c exp(-a r^2) (no expcutoff screening) added after the orbital sum to
//                      rho, grad and hess only; fspindens (alpha/beta) has no EDF term
// Each GTF x^l y^m z^n exp(-a r^2) factorizes per axis, so derivatives use 1D factors
//   p0 = x^l,  p1 = l x^(l-1) - 2a x^(l+1),  p2 = l(l-1) x^(l-2) - 2a(2l+1) x^l + 4a^2 x^(l+2).
#include "openmtf/density.hpp"

#include <cmath>
#include <stdexcept>

#include "openmtf/gtf.hpp"
#include "orbeval.hpp"
#include "pbc.hpp"

namespace openmtf {

namespace {

inline double ipow(double x, int n) {
  double r = 1.0;
  for (int i = 0; i < n; ++i) r *= x;
  return r;
}

struct Axis {
  double p0, p1, p2, p3;
};

inline Axis axis_factors(double x, int l, double a, int deriv) {
  Axis f{ipow(x, l), 0.0, 0.0, 0.0};
  if (deriv >= 1) {
    const double xl1 = f.p0 * x;  // x^(l+1)
    f.p1 = -2.0 * a * xl1 + (l >= 1 ? l * ipow(x, l - 1) : 0.0);
    if (deriv >= 2) {
      f.p2 = 4.0 * a * a * xl1 * x - 2.0 * a * (2 * l + 1) * f.p0 + (l >= 2 ? l * (l - 1) * ipow(x, l - 2) : 0.0);
      if (deriv >= 3) {
        f.p3 = -8.0 * a * a * a * xl1 * x * x + (4.0 * a * a * (l + 2) + 4.0 * a * a * (2 * l + 1)) * xl1 -
               (l >= 1 ? (2.0 * a * (2 * l + 1) * l + 2.0 * a * l * (l - 1)) * ipow(x, l - 1) : 0.0) +
               (l >= 3 ? l * (l - 1) * (l - 2) * ipow(x, l - 3) : 0.0);
      }
    }
  }
  return f;
}

// Columns of one GTF (polynomial factors times e) added to row j of G; ncol 1, 4, 10 or 20 (see orbeval.hpp).
inline void add_gtf_cols(Eigen::MatrixXd& G, int j, double dx, double dy, double dz, double a, int type, double e, int ncol) {
  const int deriv = ncol == 1 ? 0 : ncol == 4 ? 1 : ncol == 10 ? 2 : 3;
  const GtfPowers pw = gtf_powers(type);
  const Axis X = axis_factors(dx, pw.ix, a, deriv);
  const Axis Y = axis_factors(dy, pw.iy, a, deriv);
  const Axis Z = axis_factors(dz, pw.iz, a, deriv);
  const double x[4] = {X.p0, X.p1, X.p2, X.p3}, y[4] = {Y.p0, Y.p1, Y.p2, Y.p3}, z[4] = {Z.p0, Z.p1, Z.p2, Z.p3};
  static constexpr int kPow[20][3] = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {2, 0, 0}, {0, 2, 0}, {0, 0, 2},
                                      {1, 1, 0}, {1, 0, 1}, {0, 1, 1}, {3, 0, 0}, {0, 3, 0}, {0, 0, 3}, {2, 1, 0},
                                      {2, 0, 1}, {0, 2, 1}, {1, 2, 0}, {1, 0, 2}, {0, 1, 2}, {1, 1, 1}};
  for (int c = 0; c < ncol; ++c) G(j, c) += x[kPow[c][0]] * y[kPow[c][1]] * z[kPow[c][2]] * e;
}

// orbderv_PBC (function.f90:843) at k = 0: each GTF summed over its images in the cells centre +- PBCnxnynz (cells
// outer, GTFs inner, as the original), a term skipped when -a r^2 <= expcutoff_PBC (unless expcutoff_PBC > 0).
void gtf_block_pbc(const Wavefunction& w, const Vec3& p, int ncol, Eigen::MatrixXd& G) {
  const int np = w.nprims();
  G.setZero(np, ncol);
  const std::array<int, 3> ce = pbc_image_centre(w.cell, p, w.pbc_neigh);
  const PbcFlags f = pbc_flags(w.cell);
  const int nx = f.x ? w.pbc_n[0] : 0, ny = f.y ? w.pbc_n[1] : 0, nz = f.z ? w.pbc_n[2] : 0;
  const double cut = w.expcutoff_pbc;
  for (int ic = ce[0] - nx; ic <= ce[0] + nx; ++ic)
    for (int jc = ce[1] - ny; jc <= ce[1] + ny; ++jc)
      for (int kc = ce[2] - nz; kc <= ce[2] + nz; ++kc) {
        const Vec3 t = tvec_pbc(w.cell, ic, jc, kc);
        for (int j = 0; j < np; ++j) {
          const Primitive& g = w.gtf.prims[static_cast<size_t>(j)];
          const Vec3& c = w.atoms[static_cast<size_t>(g.center)].xyz_bohr;
          const double dx = p[0] - (c[0] + t[0]), dy = p[1] - (c[1] + t[1]), dz = p[2] - (c[2] + t[2]);
          const double rr = dx * dx + dy * dy + dz * dz;
          const double tv = -g.exp * rr;
          if (!(tv > cut || cut > 0)) continue;
          add_gtf_cols(G, j, dx, dy, dz, g.exp, g.type, std::exp(tv), ncol);
        }
      }
}

}  // namespace

namespace detail {

void gtf_block(const Wavefunction& w, const Vec3& p, int deriv, double expcutoff, Eigen::MatrixXd& G) {
  if (w.cell.dims > 0) return gtf_block_pbc(w, p, kNcol[deriv], G);
  const int np = w.nprims();
  G.setZero(np, kNcol[deriv]);
  int last = -1;
  double dx = 0, dy = 0, dz = 0, rr = 0;
  for (int j = 0; j < np; ++j) {
    const Primitive& g = w.gtf.prims[static_cast<size_t>(j)];
    if (g.center != last) {
      const Vec3& c = w.atoms[static_cast<size_t>(g.center)].xyz_bohr;
      dx = p[0] - c[0];
      dy = p[1] - c[1];
      dz = p[2] - c[2];
      rr = dx * dx + dy * dy + dz * dz;
      last = g.center;
    }
    const double t = -g.exp * rr;
    if (!(t > expcutoff || expcutoff > 0)) continue;
    const double e = std::exp(t);
    const GtfPowers pw = gtf_powers(g.type);
    // exp(-a r^2) is shared, so axis factors are polynomial parts only
    const Axis X = axis_factors(dx, pw.ix, g.exp, deriv);
    const Axis Y = axis_factors(dy, pw.iy, g.exp, deriv);
    const Axis Z = axis_factors(dz, pw.iz, g.exp, deriv);
    G(j, 0) = X.p0 * Y.p0 * Z.p0 * e;
    if (deriv >= 1) {
      G(j, 1) = X.p1 * Y.p0 * Z.p0 * e;
      G(j, 2) = X.p0 * Y.p1 * Z.p0 * e;
      G(j, 3) = X.p0 * Y.p0 * Z.p1 * e;
    }
    if (deriv >= 2) {
      G(j, 4) = X.p2 * Y.p0 * Z.p0 * e;
      G(j, 5) = X.p0 * Y.p2 * Z.p0 * e;
      G(j, 6) = X.p0 * Y.p0 * Z.p2 * e;
      G(j, 7) = X.p1 * Y.p1 * Z.p0 * e;
      G(j, 8) = X.p1 * Y.p0 * Z.p1 * e;
      G(j, 9) = X.p0 * Y.p1 * Z.p1 * e;
    }
  }
}

void gtf_block3(const Wavefunction& w, const Vec3& p, double expcutoff, Eigen::MatrixXd& G) {
  if (w.cell.dims > 0) return gtf_block_pbc(w, p, kNcol3, G);
  const int np = w.nprims();
  G.setZero(np, kNcol3);
  int last = -1;
  double dx = 0, dy = 0, dz = 0, rr = 0;
  for (int j = 0; j < np; ++j) {
    const Primitive& g = w.gtf.prims[static_cast<size_t>(j)];
    if (g.center != last) {
      const Vec3& c = w.atoms[static_cast<size_t>(g.center)].xyz_bohr;
      dx = p[0] - c[0]; dy = p[1] - c[1]; dz = p[2] - c[2];
      rr = dx * dx + dy * dy + dz * dz;
      last = g.center;
    }
    const double t = -g.exp * rr;
    if (!(t > expcutoff || expcutoff > 0)) continue;
    const double e = std::exp(t);
    const GtfPowers pw = gtf_powers(g.type);
    const Axis X = axis_factors(dx, pw.ix, g.exp, 3);
    const Axis Y = axis_factors(dy, pw.iy, g.exp, 3);
    const Axis Z = axis_factors(dz, pw.iz, g.exp, 3);
    const double a[4] = {X.p0, X.p1, X.p2, X.p3};
    const double b[4] = {Y.p0, Y.p1, Y.p2, Y.p3};
    const double c[4] = {Z.p0, Z.p1, Z.p2, Z.p3};
    G(j, 0) = a[0] * b[0] * c[0] * e;
    G(j, 1) = a[1] * b[0] * c[0] * e; G(j, 2) = a[0] * b[1] * c[0] * e; G(j, 3) = a[0] * b[0] * c[1] * e;
    G(j, 4) = a[2] * b[0] * c[0] * e; G(j, 5) = a[0] * b[2] * c[0] * e; G(j, 6) = a[0] * b[0] * c[2] * e;
    G(j, 7) = a[1] * b[1] * c[0] * e; G(j, 8) = a[1] * b[0] * c[1] * e; G(j, 9) = a[0] * b[1] * c[1] * e;
    G(j, 10) = a[3] * b[0] * c[0] * e; G(j, 11) = a[0] * b[3] * c[0] * e; G(j, 12) = a[0] * b[0] * c[3] * e;
    G(j, 13) = a[2] * b[1] * c[0] * e; G(j, 14) = a[2] * b[0] * c[1] * e; G(j, 15) = a[0] * b[2] * c[1] * e;
    G(j, 16) = a[1] * b[2] * c[0] * e; G(j, 17) = a[1] * b[0] * c[2] * e; G(j, 18) = a[0] * b[1] * c[2] * e;
    G(j, 19) = a[1] * b[1] * c[1] * e;
  }
}

// EDFrho_PBC (function.f90:1990): image cells around the point's own cell, terms with -a r^2 <= expcutoff_PBC skipped.
// Isolated systems: a single image, no screening (EDFrho).
template <class F>
void edf_images(const Wavefunction& w, const Vec3& pt, F&& add) {
  if (w.cell.dims == 0) {
    for (const EdfPrimitive& e : w.edf) {
      const Vec3& c = w.atoms[static_cast<size_t>(e.center)].xyz_bohr;
      add(e, pt[0] - c[0], pt[1] - c[1], pt[2] - c[2]);
    }
    return;
  }
  const std::array<int, 3> ce = getpointcell(w.cell, pt);
  const PbcFlags f = pbc_flags(w.cell);
  const int nx = f.x ? w.pbc_n[0] : 0, ny = f.y ? w.pbc_n[1] : 0, nz = f.z ? w.pbc_n[2] : 0;
  for (int ic = ce[0] - nx; ic <= ce[0] + nx; ++ic)
    for (int jc = ce[1] - ny; jc <= ce[1] + ny; ++jc)
      for (int kc = ce[2] - nz; kc <= ce[2] + nz; ++kc) {
        const Vec3 t = tvec_pbc(w.cell, ic, jc, kc);
        for (const EdfPrimitive& e : w.edf) {
          const Vec3& c = w.atoms[static_cast<size_t>(e.center)].xyz_bohr;
          const double sx = pt[0] - (c[0] + t[0]), sy = pt[1] - (c[1] + t[1]), sz = pt[2] - (c[2] + t[2]);
          if (!(-e.exp * (sx * sx + sy * sy + sz * sz) > w.expcutoff_pbc || w.expcutoff_pbc > 0)) continue;
          add(e, sx, sy, sz);
        }
      }
}

EdfValue edf_at(const Wavefunction& w, const Vec3& pt, int deriv) {
  EdfValue r;
  edf_images(w, pt, [&](const EdfPrimitive& e, double sx, double sy, double sz) {
    const double sx2 = sx * sx, sy2 = sy * sy, sz2 = sz * sz;
    const double ep = e.exp;
    const double et = std::exp(-ep * (sx2 + sy2 + sz2));
    r.v += e.coef * et;
    if (deriv >= 1) {
      const double t = 2 * e.coef * et * ep;
      r.g[0] -= t * sx;
      r.g[1] -= t * sy;
      r.g[2] -= t * sz;
      if (deriv >= 2) {
        r.h[0] += t * (2 * ep * sx2 - 1);
        r.h[1] += t * (2 * ep * sy2 - 1);
        r.h[2] += t * (2 * ep * sz2 - 1);
        const double t2 = e.coef * (ep * ep * 4) * et;
        r.h[3] += t2 * sx * sy;
        r.h[4] += t2 * sx * sz;
        r.h[5] += t2 * sy * sz;
      }
    }
  });
  return r;
}

EdfValue3 edf_at3(const Wavefunction& w, const Vec3& pt) {
  EdfValue3 r;
  edf_images(w, pt, [&](const EdfPrimitive& e, double x, double y, double z) {
    const double a = e.exp, ce = e.coef * std::exp(-a * (x * x + y * y + z * z));
    r.v += ce;
    r.g[0] -= 2 * a * x * ce; r.g[1] -= 2 * a * y * ce; r.g[2] -= 2 * a * z * ce;
    r.h[0] += ce * (4 * a * a * x * x - 2 * a);
    r.h[1] += ce * (4 * a * a * y * y - 2 * a);
    r.h[2] += ce * (4 * a * a * z * z - 2 * a);
    r.h[3] += 4 * a * a * ce * x * y; r.h[4] += 4 * a * a * ce * x * z; r.h[5] += 4 * a * a * ce * y * z;
    r.t[0] += ce * (12 * a * a * x - 8 * a * a * a * x * x * x);
    r.t[1] += ce * (12 * a * a * y - 8 * a * a * a * y * y * y);
    r.t[2] += ce * (12 * a * a * z - 8 * a * a * a * z * z * z);
    r.t[3] += -4 * a * a * ce * y * (2 * a * x * x - 1);
    r.t[4] += -4 * a * a * ce * z * (2 * a * x * x - 1);
    r.t[5] += -4 * a * a * ce * z * (2 * a * y * y - 1);
    r.t[6] += -4 * a * a * ce * x * (2 * a * y * y - 1);
    r.t[7] += -4 * a * a * ce * x * (2 * a * z * z - 1);
    r.t[8] += -4 * a * a * ce * y * (2 * a * z * z - 1);
    r.t[9] += -8 * a * a * a * ce * x * y * z;
  });
  return r;
}

}  // namespace detail

using detail::gtf_block;
using detail::kNcol;

Eigen::MatrixXd orbital_values(const Wavefunction& w, std::span<const Vec3> points, std::span<const int> orbitals,
                               const EvalOptions& opt, Eigen::MatrixXd* abs_scale) {
  for (int k : orbitals)
    if (k < 0 || k >= w.nmo()) throw std::out_of_range("orbital index out of range");
  const auto npts = static_cast<Eigen::Index>(points.size());
  Eigen::MatrixXd out(npts, static_cast<Eigen::Index>(orbitals.size()));
  if (abs_scale) abs_scale->resize(npts, static_cast<Eigen::Index>(orbitals.size()));
#pragma omp parallel num_threads(opt.nthreads)
  {
    Eigen::MatrixXd G;
#pragma omp for schedule(dynamic, 16)
    for (Eigen::Index p = 0; p < npts; ++p) {
      gtf_block(w, points[static_cast<size_t>(p)], 0, opt.expcutoff, G);
      for (size_t k = 0; k < orbitals.size(); ++k) {
        out(p, static_cast<Eigen::Index>(k)) = w.gtf.coef.row(orbitals[k]).dot(G.col(0));
        if (abs_scale)
          (*abs_scale)(p, static_cast<Eigen::Index>(k)) = w.gtf.coef.row(orbitals[k]).cwiseAbs().dot(G.col(0).cwiseAbs());
      }
    }
  }
  return out;
}

DensityResult density(const Wavefunction& w, std::span<const Vec3> points, int deriv, const EvalOptions& opt) {
  if (deriv < 0 || deriv > 2) throw std::invalid_argument("deriv must be 0, 1 or 2");
  const auto npts = static_cast<Eigen::Index>(points.size());
  DensityResult R;
  R.rho.resize(npts);
  R.rho_alpha.resize(npts);
  R.rho_beta.resize(npts);
  if (deriv >= 1) R.grad.resize(npts, 3);
  if (deriv >= 2) R.hess.resize(static_cast<size_t>(npts));
  const int nmo = w.nmo();
  const detail::OccupiedOrbitals occorb(w);
#pragma omp parallel num_threads(opt.nthreads)
  {
    Eigen::MatrixXd G, Phi, tmp;
#pragma omp for schedule(dynamic, 16)
    for (Eigen::Index p = 0; p < npts; ++p) {
      gtf_block(w, points[static_cast<size_t>(p)], deriv, opt.expcutoff, G);
      occorb.eval(w, G, Phi, tmp);  // nmo x ncol; unoccupied rows 0
      double rho = 0, ra = 0, rb = 0;
      double g[3] = {0, 0, 0};
      double h[6] = {0, 0, 0, 0, 0, 0};  // xx yy zz xy xz yz
      for (int i = 0; i < nmo; ++i) {
        const double occ = w.occ[static_cast<size_t>(i)];
        const double v = Phi(i, 0);
        const double d = occ * v * v;
        rho += d;
        switch (w.spin[static_cast<size_t>(i)]) {
          case Spin::Alpha: ra += d; break;
          case Spin::Beta: rb += d; break;
          case Spin::AlphaBeta:
            ra += occ / 2.0 * v * v;
            rb += occ / 2.0 * v * v;
            break;
        }
        if (deriv >= 1) {
          for (int c = 0; c < 3; ++c) g[c] += occ * v * Phi(i, 1 + c);
        }
        if (deriv >= 2) {
          const double gx = Phi(i, 1), gy = Phi(i, 2), gz = Phi(i, 3);
          h[0] += occ * (gx * gx + v * Phi(i, 4));
          h[1] += occ * (gy * gy + v * Phi(i, 5));
          h[2] += occ * (gz * gz + v * Phi(i, 6));
          h[3] += occ * (gx * gy + Phi(i, 7) * v);
          h[4] += occ * (gx * gz + Phi(i, 8) * v);
          h[5] += occ * (gy * gz + Phi(i, 9) * v);
        }
      }
      R.rho_alpha(p) = ra;
      R.rho_beta(p) = rb;
      Eigen::Vector3d G3(2.0 * g[0], 2.0 * g[1], 2.0 * g[2]);
      Eigen::Matrix3d H;
      H << h[0], h[3], h[4], h[3], h[1], h[5], h[4], h[5], h[2];
      H *= 2.0;
      if (!w.edf.empty()) {  // Multiwfn EDFrho, runtype 4 (value, gradient, full Hessian)
        const detail::EdfValue e = detail::edf_at(w, points[static_cast<size_t>(p)], deriv);
        rho += e.v;
        for (int c = 0; c < 3; ++c) G3(c) += e.g[c];
        Eigen::Matrix3d EH;
        EH << e.h[0], e.h[3], e.h[4], e.h[3], e.h[1], e.h[5], e.h[4], e.h[5], e.h[2];
        H += EH;
      }
      R.rho(p) = rho;
      if (deriv >= 1)
        for (int c = 0; c < 3; ++c) R.grad(p, c) = G3(c);
      if (deriv >= 2) R.hess[static_cast<size_t>(p)] = H;
    }
  }
  return R;
}

}  // namespace openmtf

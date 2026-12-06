// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Port of the one-electron integral routines of Multiwfn integral.f90 (see gtf_integrals.hpp).
#include "gtf_integrals.hpp"

#include <cmath>
#include <stdexcept>

#include "basis_tools.hpp"
#include "fortran_pow.hpp"
#include "openmtf/errors.hpp"
#include "openmtf/gtf.hpp"
#include "pbc.hpp"

namespace openmtf::detail {

namespace {

#include "gauss_hermite_table.inc"

struct Pair {
  double x1, y1, z1, x2, y2, z2, sqrtep, px, py, pz, expterm;
  int ix1, iy1, iz1, ix2, iy2, iz2;
};

Pair pair(const Wavefunction& w, int i, int j, int ix1p, int iy1p, int iz1p, int ix2p, int iy2p, int iz2p,
          const Vec3* disp = nullptr) {
  const Primitive& a = w.gtf.prims[static_cast<size_t>(i)];
  const Primitive& b = w.gtf.prims[static_cast<size_t>(j)];
  const Vec3& r1 = w.atoms[static_cast<size_t>(a.center)].xyz_bohr;
  const Vec3& r2 = w.atoms[static_cast<size_t>(b.center)].xyz_bohr;
  Pair p;
  p.x1 = r1[0]; p.y1 = r1[1]; p.z1 = r1[2];
  p.x2 = r2[0]; p.y2 = r2[1]; p.z2 = r2[2];
  if (disp) {  // doSintactual_disp: x2 = a%x + dispvec
    p.x2 = r2[0] + (*disp)[0]; p.y2 = r2[1] + (*disp)[1]; p.z2 = r2[2] + (*disp)[2];
  }
  const double ee1 = a.exp, ee2 = b.exp, ep = ee1 + ee2;
  p.sqrtep = std::sqrt(ep);
  p.px = (ee1 * p.x1 + ee2 * p.x2) / ep;
  p.py = (ee1 * p.y1 + ee2 * p.y2) / ep;
  p.pz = (ee1 * p.z1 + ee2 * p.z2) / ep;
  const double dx = p.x1 - p.x2, dy = p.y1 - p.y2, dz = p.z1 - p.z2;
  p.expterm = std::exp(-ee1 * ee2 * ((dx * dx + dy * dy) + dz * dz) / ep);
  const GtfPowers g1 = gtf_powers(a.type), g2 = gtf_powers(b.type);
  p.ix1 = g1.ix + ix1p; p.iy1 = g1.iy + iy1p; p.iz1 = g1.iz + iz1p;
  p.ix2 = g2.ix + ix2p; p.iy2 = g2.iy + iy2p; p.iz2 = g2.iz + iz2p;
  return p;
}

inline double ipow(double x, int n) { return powr8i4(x, n); }  // Fortran x**n, n a variable: ifort __powr8i4

/// One direction: sum_i W(num,i) (t-c1)^n1 (t-c2)^n2 t^order, t = R(num,i)/sqrtep + pc; num = ceiling((n1+n2+1+order)/2)
inline double dir1(double c1, double c2, double pc, double sqrtep, int n1, int n2, int order) {
  const int num = static_cast<int>(std::ceil((n1 + n2 + 1 + order) / 2.0));
  double s = 0;
  for (int i = 1; i <= num; ++i) {
    const double t = kRhm[num][i] / sqrtep + pc;
    const double term1 = ipow(t - c1, n1), term2 = ipow(t - c2, n2);
    if (order == 0) s = s + kWhm[num][i] * term1 * term2;
    else s = s + kWhm[num][i] * term1 * term2 * ipow(t, order);
  }
  return s;
}

}  // namespace

double gtf_overlap(const Wavefunction& w, int i, int j, int ix1p, int iy1p, int iz1p, int ix2p, int iy2p, int iz2p) {
  const Pair p = pair(w, i, j, ix1p, iy1p, iz1p, ix2p, iy2p, iz2p);
  const double sx = dir1(p.x1, p.x2, p.px, p.sqrtep, p.ix1, p.ix2, 0) / p.sqrtep;
  const double sy = dir1(p.y1, p.y2, p.py, p.sqrtep, p.iy1, p.iy2, 0) / p.sqrtep;
  const double sz = dir1(p.z1, p.z2, p.pz, p.sqrtep, p.iz1, p.iz2, 0) / p.sqrtep;
  return sx * sy * sz * p.expterm;
}

double gtf_overlap_disp(const Wavefunction& w, int i, int j, const Vec3& disp) {
  const Pair p = pair(w, i, j, 0, 0, 0, 0, 0, 0, &disp);
  const double sx = dir1(p.x1, p.x2, p.px, p.sqrtep, p.ix1, p.ix2, 0) / p.sqrtep;
  const double sy = dir1(p.y1, p.y2, p.py, p.sqrtep, p.iy1, p.iy2, 0) / p.sqrtep;
  const double sz = dir1(p.z1, p.z2, p.pz, p.sqrtep, p.iz1, p.iz2, 0) / p.sqrtep;
  return sx * sy * sz * p.expterm;
}

std::array<double, 3> gtf_dipole(const Wavefunction& w, int i, int j, int ix1p, int iy1p, int iz1p, int ix2p, int iy2p, int iz2p) {
  const Pair p = pair(w, i, j, ix1p, iy1p, iz1p, ix2p, iy2p, iz2p);
  const double sx = dir1(p.x1, p.x2, p.px, p.sqrtep, p.ix1, p.ix2, 0) / p.sqrtep;
  const double sy = dir1(p.y1, p.y2, p.py, p.sqrtep, p.iy1, p.iy2, 0) / p.sqrtep;
  const double sz = dir1(p.z1, p.z2, p.pz, p.sqrtep, p.iz1, p.iz2, 0) / p.sqrtep;
  const double sxx = dir1(p.x1, p.x2, p.px, p.sqrtep, p.ix1, p.ix2, 1) / p.sqrtep;
  const double syy = dir1(p.y1, p.y2, p.py, p.sqrtep, p.iy1, p.iy2, 1) / p.sqrtep;
  const double szz = dir1(p.z1, p.z2, p.pz, p.sqrtep, p.iz1, p.iz2, 1) / p.sqrtep;
  return {-sxx * sy * sz * p.expterm, -sx * syy * sz * p.expterm, -sx * sy * szz * p.expterm};
}

namespace {
double dipcomp(const Wavefunction& w, int c, int i, int j, int ix2p, int iy2p, int iz2p) { return gtf_dipole(w, i, j, 0, 0, 0, ix2p, iy2p, iz2p)[static_cast<size_t>(c)]; }
double sum4(const double t[4]) { return ((t[0] + t[1]) + t[2]) + t[3]; }
}  // namespace

std::array<double, 3> gtf_magnetic(const Wavefunction& w, int i, int j) {
  const double ee2 = w.gtf.prims[static_cast<size_t>(j)].exp;
  const GtfPowers g2 = gtf_powers(w.gtf.prims[static_cast<size_t>(j)].type);
  std::array<double, 3> r{};
  double t[4] = {0, 0, 0, 0};
  if (g2.iz > 0) t[0] = g2.iz * dipcomp(w, 1, i, j, 0, 0, -1);
  t[1] = -2 * ee2 * dipcomp(w, 1, i, j, 0, 0, 1);
  if (g2.iy > 0) t[2] = -g2.iy * dipcomp(w, 2, i, j, 0, -1, 0);
  t[3] = 2 * ee2 * dipcomp(w, 2, i, j, 0, 1, 0);
  r[0] = -sum4(t);
  t[0] = t[1] = t[2] = t[3] = 0;
  if (g2.ix > 0) t[0] = g2.ix * dipcomp(w, 2, i, j, -1, 0, 0);
  t[1] = -2 * ee2 * dipcomp(w, 2, i, j, 1, 0, 0);
  if (g2.iz > 0) t[2] = -g2.iz * dipcomp(w, 0, i, j, 0, 0, -1);
  t[3] = 2 * ee2 * dipcomp(w, 0, i, j, 0, 0, 1);
  r[1] = -sum4(t);
  t[0] = t[1] = t[2] = t[3] = 0;
  if (g2.iy > 0) t[0] = g2.iy * dipcomp(w, 0, i, j, 0, -1, 0);
  t[1] = -2 * ee2 * dipcomp(w, 0, i, j, 0, 1, 0);
  if (g2.ix > 0) t[2] = -g2.ix * dipcomp(w, 1, i, j, -1, 0, 0);
  t[3] = 2 * ee2 * dipcomp(w, 1, i, j, 1, 0, 0);
  r[2] = -sum4(t);
  return r;
}

std::array<double, 3> gtf_velocity(const Wavefunction& w, int i, int j) {
  const double ee2 = w.gtf.prims[static_cast<size_t>(j)].exp;
  const GtfPowers g2 = gtf_powers(w.gtf.prims[static_cast<size_t>(j)].type);
  std::array<double, 3> r{};
  double t1 = 0, t2;
  if (g2.ix > 0) t1 = g2.ix * gtf_overlap(w, i, j, 0, 0, 0, -1, 0, 0);
  t2 = -2 * ee2 * gtf_overlap(w, i, j, 0, 0, 0, 1, 0, 0);
  r[0] = t1 + t2;
  t1 = 0;
  if (g2.iy > 0) t1 = g2.iy * gtf_overlap(w, i, j, 0, 0, 0, 0, -1, 0);
  t2 = -2 * ee2 * gtf_overlap(w, i, j, 0, 0, 0, 0, 1, 0);
  r[1] = t1 + t2;
  t1 = 0;
  if (g2.iz > 0) t1 = g2.iz * gtf_overlap(w, i, j, 0, 0, 0, 0, 0, -1);
  t2 = -2 * ee2 * gtf_overlap(w, i, j, 0, 0, 0, 0, 0, 1);
  r[2] = t1 + t2;
  return r;
}

double gtf_kinetic(const Wavefunction& w, int i, int j) {
  const double ee1 = w.gtf.prims[static_cast<size_t>(i)].exp, ee2 = w.gtf.prims[static_cast<size_t>(j)].exp;
  const GtfPowers g1 = gtf_powers(w.gtf.prims[static_cast<size_t>(i)].type), g2 = gtf_powers(w.gtf.prims[static_cast<size_t>(j)].type);
  double t[4];
  t[0] = t[1] = t[2] = t[3] = 0;
  if (g1.ix > 0 && g2.ix > 0) t[0] = g1.ix * g2.ix * gtf_overlap(w, i, j, -1, 0, 0, -1, 0, 0);
  if (g1.ix > 0) t[1] = -2 * ee2 * g1.ix * gtf_overlap(w, i, j, -1, 0, 0, 1, 0, 0);
  if (g2.ix > 0) t[2] = -2 * ee1 * g2.ix * gtf_overlap(w, i, j, 1, 0, 0, -1, 0, 0);
  t[3] = 4 * ee1 * ee2 * gtf_overlap(w, i, j, 1, 0, 0, 1, 0, 0);
  const double Tx = sum4(t);
  t[0] = t[1] = t[2] = t[3] = 0;
  if (g1.iy > 0 && g2.iy > 0) t[0] = g1.iy * g2.iy * gtf_overlap(w, i, j, 0, -1, 0, 0, -1, 0);
  if (g1.iy > 0) t[1] = -2 * ee2 * g1.iy * gtf_overlap(w, i, j, 0, -1, 0, 0, 1, 0);
  if (g2.iy > 0) t[2] = -2 * ee1 * g2.iy * gtf_overlap(w, i, j, 0, 1, 0, 0, -1, 0);
  t[3] = 4 * ee1 * ee2 * gtf_overlap(w, i, j, 0, 1, 0, 0, 1, 0);
  const double Ty = sum4(t);
  t[0] = t[1] = t[2] = t[3] = 0;
  if (g1.iz > 0 && g2.iz > 0) t[0] = g1.iz * g2.iz * gtf_overlap(w, i, j, 0, 0, -1, 0, 0, -1);
  if (g1.iz > 0) t[1] = -2 * ee2 * g1.iz * gtf_overlap(w, i, j, 0, 0, -1, 0, 0, 1);
  if (g2.iz > 0) t[2] = -2 * ee1 * g2.iz * gtf_overlap(w, i, j, 0, 0, 1, 0, 0, -1);
  t[3] = 4 * ee1 * ee2 * gtf_overlap(w, i, j, 0, 0, 1, 0, 0, 1);
  const double Tz = sum4(t);
  return (Tx + Ty + Tz) / 2;
}

void gtf_multipole(const Wavefunction& w, int i, int j, double D[3], double Q[6], double O[10], double H[15]) {
  const Pair p = pair(w, i, j, 0, 0, 0, 0, 0, 0);
  double sx[5], sy[5], sz[5];
  for (int o = 0; o <= 4; ++o) {
    sx[o] = dir1(p.x1, p.x2, p.px, p.sqrtep, p.ix1, p.ix2, o);
    sy[o] = dir1(p.y1, p.y2, p.py, p.sqrtep, p.iy1, p.iy2, o);
    sz[o] = dir1(p.z1, p.z2, p.pz, p.sqrtep, p.iz1, p.iz2, o);
  }
  for (int o = 0; o <= 4; ++o) {
    sx[o] = sx[o] / p.sqrtep;
    sy[o] = sy[o] / p.sqrtep;
    sz[o] = sz[o] / p.sqrtep;
  }
  const double e = p.expterm;
  auto m = [&](int a, int b, int c) { return -sx[a] * sy[b] * sz[c] * e; };  // (-sx*sy*sz) then *expterm
  D[0] = m(1, 0, 0); D[1] = m(0, 1, 0); D[2] = m(0, 0, 1);
  Q[0] = m(2, 0, 0); Q[1] = m(0, 2, 0); Q[2] = m(0, 0, 2); Q[3] = m(1, 1, 0); Q[4] = m(0, 1, 1); Q[5] = m(1, 0, 1);
  O[0] = m(3, 0, 0); O[1] = m(0, 3, 0); O[2] = m(0, 0, 3); O[3] = m(0, 1, 2); O[4] = m(1, 0, 2);
  O[5] = m(2, 0, 1); O[6] = m(0, 2, 1); O[7] = m(2, 1, 0); O[8] = m(1, 2, 0); O[9] = m(1, 1, 1);
  H[0] = m(4, 0, 0); H[1] = m(0, 4, 0); H[2] = m(0, 0, 4); H[3] = m(3, 1, 0); H[4] = m(3, 0, 1);
  H[5] = m(1, 3, 0); H[6] = m(0, 3, 1); H[7] = m(1, 0, 3); H[8] = m(0, 1, 3); H[9] = m(2, 2, 0);
  H[10] = m(2, 0, 2); H[11] = m(0, 2, 2); H[12] = m(2, 1, 1); H[13] = m(1, 2, 1); H[14] = m(1, 1, 2);
}

CartBasis cart_basis(const Wavefunction& w) {
  if (!w.basis) throw std::invalid_argument("This function works only when input file contains basis function information");
  const BasisSet& B = *w.basis;
  CartBasis cb;
  cb.sph_prog = B.sph_prog;
  cb.primconnorm.assign(static_cast<size_t>(w.nprims()), 0.0);
  int k = 0;
  for (const auto& s : B.shells) {
    if (s.pure) cb.spherical = true;
    const int ncart = (s.l + 1) * (s.l + 2) / 2;
    const int ncon = static_cast<int>(s.exps.size());
    for (int c = 0; c < ncart; ++c) {
      cb.start.push_back(k);
      for (int p = 0; p < ncon; ++p, ++k) {
        if (k >= w.nprims()) throw std::runtime_error("cart_basis: GTF list shorter than the basis layer");
        const Primitive& g = w.gtf.prims[static_cast<size_t>(k)];
        if (g.center != s.center || g.exp != s.exps[static_cast<size_t>(p)] || g.type != s.cart_types[static_cast<size_t>(c)])
          throw std::runtime_error("cart_basis: GTF list does not follow the basis layer (modified wavefunction?)");
        cb.primconnorm[static_cast<size_t>(k)] = s.coefs[static_cast<size_t>(p)] * normgau(g.type, g.exp);
      }
      cb.end.push_back(k);
    }
  }
  cb.ncart = static_cast<int>(cb.start.size());
  return cb;
}

Eigen::MatrixXd mat_cart_to_current(const Wavefunction& w, const CartBasis& cb, Eigen::MatrixXd m) {
  if (!cb.spherical) return m;
  const BasisSet& B = *w.basis;
  int p5 = 0, p6 = 0;
  for (const auto& s : B.shells) {
    const int n6 = (s.l + 1) * (s.l + 2) / 2, n5 = s.size();
    if (!s.pure || s.l < 2) {
      if (p5 != p6) {
        const Eigen::MatrixXd c = m.middleCols(p6, n6);
        m.middleCols(p5, n5) = c;
        const Eigen::MatrixXd r = m.middleRows(p6, n6);
        m.middleRows(p5, n5) = r;
      }
    } else {
      const Eigen::MatrixXd conv = sph_to_cart(s.l, cb.sph_prog);  // ncart x nsph
      Eigen::MatrixXd c(m.rows(), n5);
      for (Eigen::Index r = 0; r < m.rows(); ++r)
        for (int q = 0; q < n5; ++q) {
          double t = 0;
          for (int kk = 0; kk < n6; ++kk) t += m(r, p6 + kk) * conv(kk, q);
          c(r, q) = t;
        }
      m.middleCols(p5, n5) = c;
      Eigen::MatrixXd rr(n5, m.cols());
      for (int q = 0; q < n5; ++q)
        for (Eigen::Index cc = 0; cc < m.cols(); ++cc) {
          double t = 0;
          for (int kk = 0; kk < n6; ++kk) t += conv(kk, q) * m(p6 + kk, cc);
          rr(q, cc) = t;
        }
      m.middleRows(p5, n5) = rr;
    }
    p5 += n5;
    p6 += n6;
  }
  const int nb = B.nbasis();
  return m.topLeftCorner(nb, nb);
}

namespace {
template <int N, class F>
std::array<Eigen::MatrixXd, N> accumulate(const Wavefunction& w, const CartBasis& cb, bool antisym, F f) {
  std::array<Eigen::MatrixXd, N> M;
  for (auto& x : M) x = Eigen::MatrixXd::Zero(cb.ncart, cb.ncart);
#pragma omp parallel for schedule(dynamic)
  for (int i = 0; i < cb.ncart; ++i) {
    for (int j = antisym ? i + 1 : i; j < cb.ncart; ++j) {
      for (int ii = cb.start[static_cast<size_t>(i)]; ii < cb.end[static_cast<size_t>(i)]; ++ii)
        for (int jj = cb.start[static_cast<size_t>(j)]; jj < cb.end[static_cast<size_t>(j)]; ++jj) {
          double v[N];
          f(ii, jj, v);
          const double pp = cb.primconnorm[static_cast<size_t>(ii)] * cb.primconnorm[static_cast<size_t>(jj)];
          for (int c = 0; c < N; ++c) M[static_cast<size_t>(c)](i, j) = M[static_cast<size_t>(c)](i, j) + pp * v[c];
        }
      for (int c = 0; c < N; ++c) M[static_cast<size_t>(c)](j, i) = antisym ? -M[static_cast<size_t>(c)](i, j) : M[static_cast<size_t>(c)](i, j);
    }
  }
  for (auto& x : M) x = mat_cart_to_current(w, cb, x);
  return M;
}
}  // namespace

Eigen::MatrixXd basis_overlap(const Wavefunction& w) {
  const CartBasis cb = cart_basis(w);
  if (w.cell.dims == 0)
    return accumulate<1>(w, cb, false, [&](int i, int j, double* v) { v[0] = gtf_overlap(w, i, j); })[0];
  // genSbas, PBC case (integral.f90:173): sum over the cells -PBCn..PBCn of the periodic directions, k = 0 (the
  // real part factor cos(0) = 1); Sbasadd = sum_ii primconnorm(ii) * sum_jj primconnorm(jj) S(ii, jj + tvec)
  const PbcFlags f = pbc_flags(w.cell);
  const int nx = f.x ? w.pbc_n[0] : 0, ny = f.y ? w.pbc_n[1] : 0, nz = f.z ? w.pbc_n[2] : 0;
  Eigen::MatrixXd M = Eigen::MatrixXd::Zero(cb.ncart, cb.ncart);
#pragma omp parallel for schedule(dynamic)
  for (int i = 0; i < cb.ncart; ++i) {
    for (int ic = -nx; ic <= nx; ++ic)
      for (int jc = -ny; jc <= ny; ++jc)
        for (int kc = -nz; kc <= nz; ++kc) {
          const Vec3 t = tvec_pbc(w.cell, ic, jc, kc);
          const double facreal = 1.0;
          for (int j = i; j < cb.ncart; ++j) {
            double add = 0;
            for (int ii = cb.start[static_cast<size_t>(i)]; ii < cb.end[static_cast<size_t>(i)]; ++ii) {
              double tmp = 0;
              for (int jj = cb.start[static_cast<size_t>(j)]; jj < cb.end[static_cast<size_t>(j)]; ++jj)
                tmp = tmp + cb.primconnorm[static_cast<size_t>(jj)] * gtf_overlap_disp(w, ii, jj, t);
              add = add + cb.primconnorm[static_cast<size_t>(ii)] * tmp;
            }
            M(i, j) = M(i, j) + add * facreal;
          }
        }
  }
  for (int i = 0; i < cb.ncart; ++i)
    for (int j = i; j < cb.ncart; ++j) M(j, i) = M(i, j);
  return mat_cart_to_current(w, cb, M);
}
std::array<Eigen::MatrixXd, 3> basis_dipole(const Wavefunction& w) {
  if (w.cell.dims > 0) throw Unsupported("this basis-function integral is not available for periodic systems");
  const CartBasis cb = cart_basis(w);
  return accumulate<3>(w, cb, false, [&](int i, int j, double* v) {
    const auto d = gtf_dipole(w, i, j);
    v[0] = d[0]; v[1] = d[1]; v[2] = d[2];
  });
}
std::array<Eigen::MatrixXd, 3> basis_magnetic(const Wavefunction& w) {
  if (w.cell.dims > 0) throw Unsupported("this basis-function integral is not available for periodic systems");
  const CartBasis cb = cart_basis(w);
  return accumulate<3>(w, cb, true, [&](int i, int j, double* v) {
    const auto d = gtf_magnetic(w, i, j);
    v[0] = d[0]; v[1] = d[1]; v[2] = d[2];
  });
}
std::array<Eigen::MatrixXd, 3> basis_velocity(const Wavefunction& w) {
  if (w.cell.dims > 0) throw Unsupported("this basis-function integral is not available for periodic systems");
  const CartBasis cb = cart_basis(w);
  return accumulate<3>(w, cb, true, [&](int i, int j, double* v) {
    const auto d = gtf_velocity(w, i, j);
    v[0] = d[0]; v[1] = d[1]; v[2] = d[2];
  });
}
Eigen::MatrixXd basis_kinetic(const Wavefunction& w) {
  if (w.cell.dims > 0) throw Unsupported("this basis-function integral is not available for periodic systems");
  const CartBasis cb = cart_basis(w);
  return accumulate<1>(w, cb, false, [&](int i, int j, double* v) { v[0] = gtf_kinetic(w, i, j); })[0];
}
std::vector<Eigen::MatrixXd> basis_multipoles(const Wavefunction& w) {
  if (w.cell.dims > 0) throw Unsupported("this basis-function integral is not available for periodic systems");
  const CartBasis cb = cart_basis(w);
  const auto a = accumulate<34>(w, cb, false, [&](int i, int j, double* v) { gtf_multipole(w, i, j, v, v + 3, v + 9, v + 19); });
  return std::vector<Eigen::MatrixXd>(a.begin(), a.end());
}

}  // namespace openmtf::detail

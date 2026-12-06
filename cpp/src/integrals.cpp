// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// libcint conventions used here (libcint 6.1.2):
//  * *_cart integrals act on  c_p * x^i y^j z^k exp(-a_p r^2)  with the user's coefficients c_p, times
//    CINTcommon_fac_sp(l) per shell (1/(2 sqrt(pi)) for s, sqrt(3/(4 pi)) for p, 1 otherwise);
//  * Cartesian component order inside a shell: lx = l..0, ly = l-lx..0, lz = l-lx-ly;
//  * output out[i + di*(j + dj*comp)] (column-major).
// Multiwfn's component normalization normgau(type, a) = R_l(a) * K(i,j,k) with R_l(a) = (2a/pi)^(3/4) (8a)^(l/2) and
// K = sqrt(i! j! k! / ((2i)! (2j)! (2k)!)). R_l(a)/fac_sp(l) goes into c_p, K is applied to rows/columns afterwards.
#include "openmtf/integrals.hpp"

#include <cmath>
#include <stdexcept>
#include <string>

#include "basis_tools.hpp"
#include "openmtf/matrix_analysis.hpp"
#include "openmtf/gtf.hpp"

extern "C" {
#include "cint.h"
#include "cint_funcs.h"
extern CINTIntegralFunction int1e_r_cart;
}
#include <omp.h>
#include "fortran_fmt.hpp"

namespace openmtf {

namespace {

constexpr double kPi = 3.141592653589793;

double fac_sp(int l) { return l == 0 ? 0.282094791773878143 : (l == 1 ? 0.488602511902919921 : 1.0); }
long fact(int n) {
  long f = 1;
  for (int i = 2; i <= n; ++i) f *= i;
  return f;
}
double Kfac(const GtfPowers& p) {
  return std::sqrt(static_cast<double>(fact(p.ix) * fact(p.iy) * fact(p.iz)) /
                   static_cast<double>(fact(2 * p.ix) * fact(2 * p.iy) * fact(2 * p.iz)));
}

struct CintData {
  std::vector<int> atm, bas;
  std::vector<double> env;
  // per shell: permutation libcint component -> position in Shell::cart_types, and K factors (Shell order)
  std::vector<std::vector<int>> perm;
  std::vector<std::vector<double>> kf;
};

CintData build(const BasisSet& B, const std::vector<Atom>& atoms) {
  CintData d;
  d.env.assign(PTR_ENV_START, 0.0);
  for (const auto& a : atoms) {
    const int ptr = static_cast<int>(d.env.size());
    d.env.insert(d.env.end(), a.xyz_bohr.begin(), a.xyz_bohr.end());
    d.atm.insert(d.atm.end(), {static_cast<int>(std::lround(a.nuclear_charge)), ptr, POINT_NUC, 0, 0, 0});
  }
  for (const auto& s : B.shells) {
    if (s.center < 0 || s.center >= static_cast<int>(atoms.size())) throw std::out_of_range("shell center");
    const int pe = static_cast<int>(d.env.size());
    d.env.insert(d.env.end(), s.exps.begin(), s.exps.end());
    const int pc = static_cast<int>(d.env.size());
    for (size_t p = 0; p < s.exps.size(); ++p) {
      const double a = s.exps[p];
      d.env.push_back(s.coefs[p] * std::pow(2 * a / kPi, 0.75) * std::pow(8 * a, 0.5 * s.l) / fac_sp(s.l));
    }
    d.bas.insert(d.bas.end(), {s.center, s.l, static_cast<int>(s.exps.size()), 1, 0, pe, pc, 0});
    // libcint Cartesian order -> index in s.cart_types
    std::vector<int> perm;
    for (int lx = s.l; lx >= 0; --lx)
      for (int ly = s.l - lx; ly >= 0; --ly) {
        const int lz = s.l - lx - ly;
        int found = -1;
        for (size_t c = 0; c < s.cart_types.size(); ++c) {
          auto pw = gtf_powers(s.cart_types[c]);
          if (pw.ix == lx && pw.iy == ly && pw.iz == lz) found = static_cast<int>(c);
        }
        if (found < 0) throw std::logic_error("Cartesian component missing in shell");
        perm.push_back(found);
      }
    std::vector<double> kf;
    for (int t : s.cart_types) kf.push_back(Kfac(gtf_powers(t)));
    d.perm.push_back(std::move(perm));
    d.kf.push_back(std::move(kf));
  }
  return d;
}

/// Cartesian -> basis transform of one shell (ncart x nfunc): identity for Cartesian shells, gensphcartab for pure.
Eigen::MatrixXd shell_T(const Shell& s, int prog) {
  const int nc = (s.l + 1) * (s.l + 2) / 2;
  if (!s.pure || s.l < 2) return Eigen::MatrixXd::Identity(nc, nc);
  return detail::sph_to_cart(s.l, prog);
}

template <class Fn>
std::vector<Eigen::MatrixXd> one_e(const BasisSet& B, const std::vector<Atom>& atoms, int ncomp, Fn integral,
                                   const Vec3* origin) {
  CintData d = build(B, atoms);
  if (origin) {
    d.env[PTR_COMMON_ORIG] = (*origin)[0];
    d.env[PTR_COMMON_ORIG + 1] = (*origin)[1];
    d.env[PTR_COMMON_ORIG + 2] = (*origin)[2];
  }
  const int nsh = static_cast<int>(B.shells.size());
  std::vector<int> off(static_cast<size_t>(nsh) + 1, 0);
  for (int i = 0; i < nsh; ++i) off[static_cast<size_t>(i) + 1] = off[static_cast<size_t>(i)] + B.shells[static_cast<size_t>(i)].size();
  const int nb = off.back();
  std::vector<Eigen::MatrixXd> R(static_cast<size_t>(ncomp), Eigen::MatrixXd::Zero(nb, nb));
  const int natm = static_cast<int>(atoms.size());
  for (int i = 0; i < nsh; ++i)
    for (int j = 0; j <= i; ++j) {
      const Shell& si = B.shells[static_cast<size_t>(i)];
      const Shell& sj = B.shells[static_cast<size_t>(j)];
      const int ci = (si.l + 1) * (si.l + 2) / 2, cj = (sj.l + 1) * (sj.l + 2) / 2;
      std::vector<double> buf(static_cast<size_t>(ci * cj * ncomp));
      int shls[2] = {i, j};
      integral(buf.data(), nullptr, shls, d.atm.data(), natm, d.bas.data(), nsh, d.env.data(), nullptr, nullptr);
      const Eigen::MatrixXd Ti = shell_T(si, B.sph_prog), Tj = shell_T(sj, B.sph_prog);
      for (int c = 0; c < ncomp; ++c) {
        Eigen::MatrixXd blk(ci, cj);  // in Shell::cart_types order, with K factors
        for (int a = 0; a < ci; ++a)
          for (int b = 0; b < cj; ++b) {
            const int pa = d.perm[static_cast<size_t>(i)][static_cast<size_t>(a)];
            const int pb = d.perm[static_cast<size_t>(j)][static_cast<size_t>(b)];
            blk(pa, pb) = buf[static_cast<size_t>(a + ci * (b + cj * c))] * d.kf[static_cast<size_t>(i)][static_cast<size_t>(pa)] *
                          d.kf[static_cast<size_t>(j)][static_cast<size_t>(pb)];
          }
        const Eigen::MatrixXd fb = Ti.transpose() * blk * Tj;
        R[static_cast<size_t>(c)].block(off[static_cast<size_t>(i)], off[static_cast<size_t>(j)], fb.rows(), fb.cols()) = fb;
        if (i != j)
          R[static_cast<size_t>(c)].block(off[static_cast<size_t>(j)], off[static_cast<size_t>(i)], fb.cols(), fb.rows()) =
              fb.transpose();
      }
    }
  return R;
}

}  // namespace

Eigen::MatrixXd overlap(const BasisSet& B, const std::vector<Atom>& atoms) {
  return one_e(B, atoms, 1, int1e_ovlp_cart, nullptr)[0];
}

std::array<Eigen::MatrixXd, 3> dipole(const BasisSet& B, const std::vector<Atom>& atoms, const Vec3& origin) {
  auto R = one_e(B, atoms, 3, int1e_r_cart, &origin);
  return {R[0], R[1], R[2]};
}

Eigen::MatrixXd orbital_overlap(const Wavefunction& w) {
  if (!w.basis) throw std::invalid_argument("orbital_overlap: wavefunction has no basis-function layer");
  const Eigen::MatrixXd S = overlap(*w.basis, w.atoms);
  return w.basis_coef * S * w.basis_coef.transpose();
}

// ---------------------------------------------------------------------------------- two-electron integrals (P6 M2)
namespace {

/// Shells for libcint plus, per shell, the map M (libcint Cartesian components x target functions).
struct EriSet {
  CintData d;
  std::vector<Eigen::MatrixXd> M;
  std::vector<int> off;  // first target function of each shell
  int n = 0;
  int nsh() const { return static_cast<int>(M.size()); }
};

/// Target = the basis-function layer (Multiwfn's current basis: Ptot/Palpha/Pbeta live here).
EriSet eri_from_basis(const BasisSet& B, const std::vector<Atom>& atoms) {
  EriSet e;
  e.d = build(B, atoms);
  for (size_t k = 0; k < B.shells.size(); ++k) {
    const Shell& s = B.shells[k];
    const Eigen::MatrixXd T = shell_T(s, B.sph_prog);
    const int nc = (s.l + 1) * (s.l + 2) / 2;
    Eigen::MatrixXd m(nc, T.cols());
    for (int a = 0; a < nc; ++a) {
      const int pa = e.d.perm[k][static_cast<size_t>(a)];
      m.row(a) = e.d.kf[k][static_cast<size_t>(pa)] * T.row(pa);
    }
    e.off.push_back(e.n);
    e.n += static_cast<int>(T.cols());
    e.M.push_back(std::move(m));
  }
  return e;
}

int lib_comp(int ix, int iy, int iz) {  // position of x^ix y^iy z^iz in libcint's Cartesian order
  const int l = ix + iy + iz;
  int k = 0;
  for (int lx = l; lx >= 0; --lx)
    for (int ly = l - lx; ly >= 0; --ly) {
      if (lx == ix && ly == iy) return k;
      ++k;
    }
  return -1;
}

/// Target = unique unnormalized GTFs grouped into primitive shells (centre, l, exponent); gtf2e[p] = target index of
/// GTF p (identical GTFs share one, as the original's prim_to_ebas). The shells carry coefficient 1/fac_sp(l), so the
/// integrals are over x^i y^j z^k exp(-a r^2) exactly as Multiwfn's GTFs.
EriSet eri_from_gtfs(const Wavefunction& w, const std::vector<int>& gtfs, std::vector<int>* gtf2e, bool dedup = true) {
  EriSet e;
  e.d.env.assign(PTR_ENV_START, 0.0);
  for (const auto& a : w.atoms) {
    const int ptr = static_cast<int>(e.d.env.size());
    e.d.env.insert(e.d.env.end(), a.xyz_bohr.begin(), a.xyz_bohr.end());
    e.d.atm.insert(e.d.atm.end(), {static_cast<int>(std::lround(a.nuclear_charge)), ptr, POINT_NUC, 0, 0, 0});
  }
  struct Key {
    int c, l;
    double ex;
  };
  std::vector<Key> keys;
  if (gtf2e) gtf2e->assign(static_cast<size_t>(w.nprims()), -1);
  for (int p : gtfs) {
    const Primitive& g = w.gtf.prims[static_cast<size_t>(p)];
    const GtfPowers pw = gtf_powers(g.type);
    const int l = pw.ix + pw.iy + pw.iz;
    int sh = -1;
    if (dedup)
      for (size_t k = 0; k < keys.size(); ++k)
        if (keys[k].c == g.center && keys[k].l == l && keys[k].ex == g.exp) sh = static_cast<int>(k);
    if (sh < 0) {
      sh = static_cast<int>(keys.size());
      keys.push_back({g.center, l, g.exp});
      const int pe = static_cast<int>(e.d.env.size());
      e.d.env.push_back(g.exp);
      e.d.env.push_back(1.0 / fac_sp(l));
      e.d.bas.insert(e.d.bas.end(), {g.center, l, 1, 1, 0, pe, pe + 1, 0});
      const int nc = (l + 1) * (l + 2) / 2;
      e.off.push_back(e.n);
      e.n += nc;
      e.M.push_back(Eigen::MatrixXd::Identity(nc, nc));
    }
    if (gtf2e) (*gtf2e)[static_cast<size_t>(p)] = e.off[static_cast<size_t>(sh)] + lib_comp(pw.ix, pw.iy, pw.iz);
  }
  return e;
}

/// (IJ|KL) block in target functions, out[a + na*(b + nb*(c + nc*d))].
void eri_block(const EriSet& e, CINTOpt* opt, int I, int J, int K, int L, std::vector<double>& buf, std::vector<double>& out) {
  const int natm = static_cast<int>(e.d.atm.size() / 6), nbas = e.nsh();
  int shls[4] = {I, J, K, L};
  const Eigen::MatrixXd* m[4] = {&e.M[static_cast<size_t>(I)], &e.M[static_cast<size_t>(J)], &e.M[static_cast<size_t>(K)],
                                 &e.M[static_cast<size_t>(L)]};
  int c[4], f[4];
  for (int q = 0; q < 4; ++q) c[q] = static_cast<int>(m[q]->rows()), f[q] = static_cast<int>(m[q]->cols());
  buf.assign(static_cast<size_t>(c[0] * c[1] * c[2] * c[3]), 0.0);
  int2e_cart(buf.data(), nullptr, shls, const_cast<int*>(e.d.atm.data()), natm, const_cast<int*>(e.d.bas.data()), nbas,
             const_cast<double*>(e.d.env.data()), opt, nullptr);
  // transform index by index: dims d0..d3 change from c to f one at a time
  std::vector<double> cur = buf, nxt;
  int dim[4] = {c[0], c[1], c[2], c[3]};
  for (int q = 0; q < 4; ++q) {
    int nd[4] = {dim[0], dim[1], dim[2], dim[3]};
    nd[q] = f[q];
    nxt.assign(static_cast<size_t>(nd[0] * nd[1] * nd[2] * nd[3]), 0.0);
    const Eigen::MatrixXd& T = *m[q];
    for (int i3 = 0; i3 < dim[3]; ++i3)
      for (int i2 = 0; i2 < dim[2]; ++i2)
        for (int i1 = 0; i1 < dim[1]; ++i1)
          for (int i0 = 0; i0 < dim[0]; ++i0) {
            const double v = cur[static_cast<size_t>(i0 + dim[0] * (i1 + dim[1] * (i2 + dim[2] * i3)))];
            if (v == 0) continue;
            int id[4] = {i0, i1, i2, i3};
            const int src = id[q];
            for (int t = 0; t < f[q]; ++t) {
              const double tv = T(src, t);
              if (tv == 0) continue;
              id[q] = t;
              nxt[static_cast<size_t>(id[0] + nd[0] * (id[1] + nd[1] * (id[2] + nd[2] * id[3])))] += v * tv;
            }
          }
    cur.swap(nxt);
    for (int k = 0; k < 4; ++k) dim[k] = nd[k];
  }
  out.swap(cur);
}

/// Loop over unique shell quartets (I>=J, K>=L, IJ>=KL); fn(a,b,c,d,g*scale) per target element, where summing fn's
/// contributions over the 8 index permutations reproduces the full sum over all quartets.
template <class Fn>
void eri_unique(const EriSet& e, int nthreads, Fn fn) {
  const int ns = e.nsh();
  CINTOpt* opt = nullptr;
  int2e_optimizer(&opt, const_cast<int*>(e.d.atm.data()), static_cast<int>(e.d.atm.size() / 6), const_cast<int*>(e.d.bas.data()), ns,
                  const_cast<double*>(e.d.env.data()));
  std::vector<std::pair<int, int>> pairs;
  for (int I = 0; I < ns; ++I)
    for (int J = 0; J <= I; ++J) pairs.push_back({I, J});
#pragma omp parallel num_threads(nthreads)
  {
    std::vector<double> buf, out;
#pragma omp for schedule(dynamic)
    for (long long ij = 0; ij < static_cast<long long>(pairs.size()); ++ij)
      for (long long kl = 0; kl <= ij; ++kl) {
        const int I = pairs[static_cast<size_t>(ij)].first, J = pairs[static_cast<size_t>(ij)].second;
        const int K = pairs[static_cast<size_t>(kl)].first, L = pairs[static_cast<size_t>(kl)].second;
        const double sc = (I == J ? 0.5 : 1.0) * (K == L ? 0.5 : 1.0) * (ij == kl ? 0.5 : 1.0);
        eri_block(e, opt, I, J, K, L, buf, out);
        const int fa = static_cast<int>(e.M[static_cast<size_t>(I)].cols()), fb = static_cast<int>(e.M[static_cast<size_t>(J)].cols());
        const int fc = static_cast<int>(e.M[static_cast<size_t>(K)].cols()), fd = static_cast<int>(e.M[static_cast<size_t>(L)].cols());
        for (int d = 0; d < fd; ++d)
          for (int c = 0; c < fc; ++c)
            for (int b = 0; b < fb; ++b)
              for (int a = 0; a < fa; ++a) {
                const double g = out[static_cast<size_t>(a + fa * (b + fb * (c + fc * d)))];
                if (g == 0) continue;
                fn(omp_get_thread_num(), e.off[static_cast<size_t>(I)] + a, e.off[static_cast<size_t>(J)] + b, e.off[static_cast<size_t>(K)] + c,
                   e.off[static_cast<size_t>(L)] + d, g * sc);
              }
      }
  }
  CINTdel_optimizer(&opt);
}

/// J (from Pj) and K_s (from each Ps[s]) in the target basis.
void build_jk(const EriSet& e, const Eigen::MatrixXd& Pj, const std::vector<Eigen::MatrixXd>& Ps, Eigen::MatrixXd& Jm,
              std::vector<Eigen::MatrixXd>& Km, int nthreads) {
  const int n = e.n, nt = std::max(1, nthreads), ns = static_cast<int>(Ps.size());
  std::vector<Eigen::MatrixXd> Jt(static_cast<size_t>(nt), Eigen::MatrixXd::Zero(n, n));
  std::vector<std::vector<Eigen::MatrixXd>> Kt(static_cast<size_t>(nt), std::vector<Eigen::MatrixXd>(static_cast<size_t>(ns), Eigen::MatrixXd::Zero(n, n)));
  eri_unique(e, nt, [&](int t, int i, int j, int k, int l, double g) {
    Eigen::MatrixXd& J = Jt[static_cast<size_t>(t)];
    const double gk = 2 * g * Pj(k, l), gi = 2 * g * Pj(i, j);
    J(i, j) += gk, J(j, i) += gk, J(k, l) += gi, J(l, k) += gi;
    for (int s = 0; s < ns; ++s) {
      const Eigen::MatrixXd& P = Ps[static_cast<size_t>(s)];
      Eigen::MatrixXd& K = Kt[static_cast<size_t>(t)][static_cast<size_t>(s)];
      K(i, k) += g * P(j, l), K(j, k) += g * P(i, l), K(i, l) += g * P(j, k), K(j, l) += g * P(i, k);
      K(k, i) += g * P(l, j), K(l, i) += g * P(k, j), K(k, j) += g * P(l, i), K(l, j) += g * P(k, i);
    }
  });
  Jm = Eigen::MatrixXd::Zero(n, n);
  Km.assign(static_cast<size_t>(ns), Eigen::MatrixXd::Zero(n, n));
  for (int t = 0; t < nt; ++t) {
    Jm += Jt[static_cast<size_t>(t)];
    for (int s = 0; s < ns; ++s) Km[static_cast<size_t>(s)] += Kt[static_cast<size_t>(t)][static_cast<size_t>(s)];
  }
}

Eigen::MatrixXd one_e_target(const EriSet& e, CINTIntegralFunction fn) {
  const int ns = e.nsh(), natm = static_cast<int>(e.d.atm.size() / 6);
  Eigen::MatrixXd R = Eigen::MatrixXd::Zero(e.n, e.n);
  for (int i = 0; i < ns; ++i)
    for (int j = 0; j < ns; ++j) {
      const Eigen::MatrixXd &Mi = e.M[static_cast<size_t>(i)], &Mj = e.M[static_cast<size_t>(j)];
      std::vector<double> buf(static_cast<size_t>(Mi.rows() * Mj.rows()));
      int shls[2] = {i, j};
      fn(buf.data(), nullptr, shls, const_cast<int*>(e.d.atm.data()), natm, const_cast<int*>(e.d.bas.data()), ns, const_cast<double*>(e.d.env.data()),
         nullptr, nullptr);
      const Eigen::Map<Eigen::MatrixXd> B(buf.data(), Mi.rows(), Mj.rows());
      R.block(e.off[static_cast<size_t>(i)], e.off[static_cast<size_t>(j)], Mi.cols(), Mj.cols()) = Mi.transpose() * B * Mj;
    }
  return R;
}

double sum_prod(const Eigen::MatrixXd& A, const Eigen::MatrixXd& B) {  // sum(A*B), column-major
  double t = 0;
  for (Eigen::Index j = 0; j < A.cols(); ++j)
    for (Eigen::Index i = 0; i < A.rows(); ++i) t = t + A(i, j) * B(i, j);
  return t;
}

std::vector<int> all_gtfs(const Wavefunction& w) {
  std::vector<int> g(static_cast<size_t>(w.nprims()));
  for (int p = 0; p < w.nprims(); ++p) g[static_cast<size_t>(p)] = p;
  return g;
}

}  // namespace

std::string hf_energy_report(const Wavefunction& w, int nthreads) {
  using detail::fmt_F;
  std::string o;
  if (w.cell.dims != 0) o += " Warning: Periodic boundary conditions (PBC) are not supported in HF energy evaluation!\n";
  bool ecp = false;
  for (const auto& a : w.atoms) ecp = ecp || (std::abs(a.nuclear_charge - a.Z) > 1e-3 && a.Z > 0);
  if (ecp)
    o += " Warning: Effective core potential (ECP) detected (nuclear charge < atomic number).\n"
         " ECP 1e pseudopotential terms are not included, so total energy will differ from ECP reference.\n";
  const int wt = static_cast<int>(w.kind);
  if (wt >= 3) o += " Note: Multiconfiguration / natural orbital wavefunction detected; computing single-determinant-like HF energy expression from 1-RDM.\n";
  if (w.has_edf()) o += " Warning: EDF core density is present; EDF electrons are not included in AO basis ERI energy.\n";
  o += " \n Calculating Hartree-Fock energy using native two-electron integral engine...\n";
  const bool open = wt == 1 || wt == 2 || wt == 4;
  double enn = 0;
  for (size_t i = 0; i < w.atoms.size(); ++i) {
    if (std::abs(w.atoms[i].nuclear_charge) <= 1e-14) continue;
    for (size_t j = i + 1; j < w.atoms.size(); ++j) {
      if (std::abs(w.atoms[j].nuclear_charge) <= 1e-14) continue;
      const Vec3 &a = w.atoms[i].xyz_bohr, &b = w.atoms[j].xyz_bohr;
      const double r = std::sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2]));
      if (r > 1e-12) enn = enn + w.atoms[i].nuclear_charge * w.atoms[j].nuclear_charge / r;
    }
  }
  EriSet e;
  Eigen::MatrixXd Pt, Pa, Pb;
  if (w.basis) {
    e = eri_from_basis(*w.basis, w.atoms);
    Pt = density_matrix(w, Spin::AlphaBeta);
    if (open) Pa = density_matrix(w, Spin::Alpha), Pb = density_matrix(w, Spin::Beta);
  } else {
    std::vector<int> g2e;
    e = eri_from_gtfs(w, all_gtfs(w), &g2e);
    Pt = Pa = Pb = Eigen::MatrixXd::Zero(e.n, e.n);
    for (int k = 0; k < w.nmo(); ++k) {
      const double oc = w.occ[static_cast<size_t>(k)];
      if (std::abs(oc) <= 1e-15) continue;
      Eigen::VectorXd c = Eigen::VectorXd::Zero(e.n);
      for (int p = 0; p < w.nprims(); ++p) c[g2e[static_cast<size_t>(p)]] += w.gtf.coef(k, p);
      const Eigen::MatrixXd cc = c * c.transpose();
      if (!open) Pt += oc * cc;
      else if (w.spin[static_cast<size_t>(k)] == Spin::Alpha) Pa += oc * cc;
      else if (w.spin[static_cast<size_t>(k)] == Spin::Beta) Pb += oc * cc;
      else Pa += 0.5 * oc * cc, Pb += 0.5 * oc * cc;
    }
    if (open) Pt = Pa + Pb;
  }
  o += " Preparing shell pairs and Cauchy-Schwarz bounds...\n Evaluating one-electron integrals (S, T, V_ne)...\n";
  const Eigen::MatrixXd T = one_e_target(e, int1e_kin_cart), V = one_e_target(e, int1e_nuc_cart);
  const double ekin = sum_prod(Pt, T), evne = sum_prod(Pt, V);
  o += " Evaluating two-electron integrals (J, K)...\n";
  Eigen::MatrixXd Jm;
  std::vector<Eigen::MatrixXd> Km;
  double ej, ek;
  if (!open) {
    build_jk(e, Pt, {Pt}, Jm, Km, nthreads);
    ej = 0.5 * sum_prod(Pt, Jm);
    ek = -0.25 * sum_prod(Pt, Km[0]);
  } else {
    build_jk(e, Pt, {Pa, Pb}, Jm, Km, nthreads);
    ej = 0.5 * sum_prod(Pt, Jm);
    ek = -0.5 * (sum_prod(Pa, Km[0]) + sum_prod(Pb, Km[1]));
  }
  const double etot = enn + ekin + evne + ej + ek, e1 = ekin + evne, e2 = ej + ek, epot = enn + evne + e2;
  const double vir = std::abs(ekin) > 1e-12 ? -epot / ekin : 0.0;
  if (w.basis) {
    const Eigen::MatrixXd S = overlap(*w.basis, w.atoms);
    o += " Tr(P*S) / Nelec           :" + fmt_F(sum_prod(S, Pt), 16, 8) + fmt_F(w.n_electrons(), 16, 8) + "\n";
  }
  auto ln = [&](const char* t, double v, bool unit = true) { o += std::string(t) + fmt_F(v, 22, 12) + (unit ? " Hartree\n" : "\n"); };
  ln(" Nuclear repulsion (E_nn)  :", enn);
  ln(" Kinetic energy (E_T)      :", ekin);
  ln(" Nuclear attraction (E_Vne):", evne);
  ln(" One-electron energy (E_1e):", e1);
  ln(" Coulomb energy (E_J)      :", ej);
  ln(" HF Exchange energy (E_K)  :", ek);
  ln(" Two-electron energy (E_2e):", e2);
  ln(" Total HF energy (E_tot)   :", etot);
  ln(" Virial ratio (-V/T)       :", vir, false);
  if (std::abs(w.total_energy) > 1e-8) {
    ln(" Reference total energy    :", w.total_energy);
    o += " E_tot - Reference         :" + detail::fmt_1PE(etot - w.total_energy, 22, 10, 2) + " Hartree\n";
  }
  o += " Calculation took wall time:         0 s\n";
  return o;
}

std::string gtf_eri_report(const Wavefunction& w, const std::vector<std::array<int, 4>>& q) {
  std::string o;
  for (const auto& x : q) {
    o += " \n Input four indices of GTFs, e.g. 3,9,6,10\n Pressing ENTER button directly can return\n";
    const std::vector<int> g{x[0] - 1, x[1] - 1, x[2] - 1, x[3] - 1};
    std::vector<int> g2e;
    const EriSet e = eri_from_gtfs(w, g, &g2e, false);  // one shell per GTF
    std::vector<double> buf, out;
    eri_block(e, nullptr, 0, 1, 2, 3, buf, out);
    const int f0 = static_cast<int>(e.M[0].cols()), f1 = static_cast<int>(e.M[1].cols()), f2 = static_cast<int>(e.M[2].cols());
    int cp[4];  // component of each GTF inside its own one-GTF shell
    for (int m = 0; m < 4; ++m) {
      const GtfPowers pw = gtf_powers(w.gtf.prims[static_cast<size_t>(g[static_cast<size_t>(m)])].type);
      cp[m] = lib_comp(pw.ix, pw.iy, pw.iz);
    }
    const int a = cp[0], b = cp[1], c = cp[2], d = cp[3];
    o += " Two-electron integral is" + detail::fmt_1PE(out[static_cast<size_t>(a + f0 * (b + f1 * (c + f2 * d)))], 16, 8, 2) + " a.u.\n";
  }
  return o;
}

std::string orbital_eri_report(const Wavefunction& w, const std::vector<std::array<int, 4>>& q, int nthreads) {
  std::vector<int> g2e;
  const EriSet e = eri_from_gtfs(w, all_gtfs(w), &g2e);
  const int nq = static_cast<int>(q.size()), nt = std::max(1, nthreads);
  std::vector<std::array<Eigen::VectorXd, 4>> c(static_cast<size_t>(nq));
  for (int k = 0; k < nq; ++k)
    for (int m = 0; m < 4; ++m) {
      Eigen::VectorXd v = Eigen::VectorXd::Zero(e.n);
      for (int p = 0; p < w.nprims(); ++p) v[g2e[static_cast<size_t>(p)]] += w.gtf.coef(q[static_cast<size_t>(k)][static_cast<size_t>(m)] - 1, p);
      c[static_cast<size_t>(k)][static_cast<size_t>(m)] = v;
    }
  std::vector<std::vector<double>> acc(static_cast<size_t>(nt), std::vector<double>(static_cast<size_t>(nq), 0.0));
  eri_unique(e, nt, [&](int t, int i, int j, int k, int l, double g) {
    for (int z = 0; z < nq; ++z) {
      const auto& v = c[static_cast<size_t>(z)];
      auto P = [&](int a, int b, int cc, int d) { return v[0][a] * v[1][b] * v[2][cc] * v[3][d]; };
      acc[static_cast<size_t>(t)][static_cast<size_t>(z)] +=
          g * (P(i, j, k, l) + P(j, i, k, l) + P(i, j, l, k) + P(j, i, l, k) + P(k, l, i, j) + P(l, k, i, j) + P(k, l, j, i) + P(l, k, j, i));
    }
  });
  std::string o = " \n Note: Please note only cite original paper of Multiwfn but also cite LIBRETA library (Jun Zhang, J. Chem. Theory Comput., 14, 572 (2018)), which provides two-electron integral for this function\n";
  for (int z = 0; z < nq; ++z) {
    double v = 0;
    for (int t = 0; t < nt; ++t) v += acc[static_cast<size_t>(t)][static_cast<size_t>(z)];
    o += " \n Input four indices of orbitals, e.g. 3,9,6,10\n Pressing ENTER button directly can return\n Calculating...\n \n";
    o += " Two-electron integral is" + detail::fmt_1PE(v, 16, 8, 2) + " a.u.\n";
  }
  return o;
}

}  // namespace openmtf

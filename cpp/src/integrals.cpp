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
#include "openmtf/gtf.hpp"

extern "C" {
#include "cint.h"
#include "cint_funcs.h"
extern CINTIntegralFunction int1e_r_cart;
}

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

}  // namespace openmtf

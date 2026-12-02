// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#include "esp.hpp"

#include <cmath>
#include <map>
#include <stdexcept>
#include <tuple>

#include <Eigen/Dense>

#include "openmtf/gtf.hpp"

extern "C" {
#include "cint.h"
#include "cint_funcs.h"
extern CINTIntegralFunction int1e_rinv_cart;
}

namespace openmtf::detail {

namespace {
double fac_sp(int l) { return l == 0 ? 0.282094791773878143 : (l == 1 ? 0.488602511902919921 : 1.0); }
int cart_index(const GtfPowers& p) {  // libcint order: lx = l..0, ly = l-lx..0
  const int l = p.l();
  int k = 0;
  for (int lx = l; lx >= 0; --lx)
    for (int ly = l - lx; ly >= 0; --ly) {
      if (lx == p.ix && ly == p.iy) return k;
      ++k;
    }
  throw std::logic_error("cart_index");
}
constexpr double kZeroTol = static_cast<double>(1.e-7f);  // ean.f90: real*8,parameter :: ZeroTol = 1.E-7
}  // namespace

ElectronEsp::ElectronEsp(const Wavefunction& w) {
  // merge GTFs with identical (center, type, exp) -> effective GTFs, first-occurrence order (formshell)
  std::map<std::tuple<int, int, double>, int> eff_of;
  std::vector<Primitive> eff;
  std::vector<int> map_g(static_cast<size_t>(w.nprims()));
  for (int j = 0; j < w.nprims(); ++j) {
    const Primitive& g = w.gtf.prims[static_cast<size_t>(j)];
    auto key = std::make_tuple(g.center, g.type, g.exp);
    auto it = eff_of.find(key);
    if (it == eff_of.end()) {
      it = eff_of.emplace(key, static_cast<int>(eff.size())).first;
      eff.push_back(g);
    }
    map_g[static_cast<size_t>(j)] = it->second;
  }
  const int neff = static_cast<int>(eff.size());
  Eigen::MatrixXd effC = Eigen::MatrixXd::Zero(w.nmo(), neff);
  for (int j = 0; j < w.nprims(); ++j) effC.col(map_g[static_cast<size_t>(j)]) += w.gtf.coef.col(j);
  Eigen::VectorXd occ(w.nmo());
  for (int i = 0; i < w.nmo(); ++i) occ(i) = w.occ[static_cast<size_t>(i)];
  const Eigen::MatrixXd P = effC.transpose() * occ.asDiagonal() * effC;

  // primitive Cartesian shells (center, exp, l)
  std::map<std::tuple<int, double, int>, int> shell_of;
  std::vector<std::vector<int>> comp_eff;  // per shell: libcint component -> effective GTF (-1 if absent)
  env_.assign(PTR_ENV_START, 0.0);
  for (const Atom& a : w.atoms) {
    const int ptr = static_cast<int>(env_.size());
    env_.insert(env_.end(), a.xyz_bohr.begin(), a.xyz_bohr.end());
    atm_.insert(atm_.end(), {0, ptr, POINT_NUC, 0, 0, 0});
  }
  for (int e = 0; e < neff; ++e) {
    const GtfPowers pw = gtf_powers(eff[static_cast<size_t>(e)].type);
    const int l = pw.l();
    auto key = std::make_tuple(eff[static_cast<size_t>(e)].center, eff[static_cast<size_t>(e)].exp, l);
    auto it = shell_of.find(key);
    if (it == shell_of.end()) {
      it = shell_of.emplace(key, static_cast<int>(comp_eff.size())).first;
      comp_eff.emplace_back(static_cast<size_t>((l + 1) * (l + 2) / 2), -1);
      ncart_.push_back((l + 1) * (l + 2) / 2);
      const int pe = static_cast<int>(env_.size());
      env_.push_back(eff[static_cast<size_t>(e)].exp);
      env_.push_back(1.0 / fac_sp(l));  // raw x^i y^j z^k exp(-a r^2), no normalization
      bas_.insert(bas_.end(), {eff[static_cast<size_t>(e)].center, l, 1, 1, 0, pe, pe + 1, 0});
    }
    comp_eff[static_cast<size_t>(it->second)][static_cast<size_t>(cart_index(pw))] = e;
  }
  natm_ = static_cast<int>(w.atoms.size());
  nbas_ = static_cast<int>(comp_eff.size());
  for (int A = 0; A < nbas_; ++A)
    for (int B = 0; B <= A; ++B) {
      const int na = ncart_[static_cast<size_t>(A)], nb = ncart_[static_cast<size_t>(B)];
      Pair pr{A, B, A == B ? 1.0 : 2.0, std::vector<double>(static_cast<size_t>(na * nb), 0.0)};
      double maxD = -1;
      for (int b = 0; b < nb; ++b)
        for (int a = 0; a < na; ++a) {
          const int ea = comp_eff[static_cast<size_t>(A)][static_cast<size_t>(a)];
          const int eb = comp_eff[static_cast<size_t>(B)][static_cast<size_t>(b)];
          if (ea < 0 || eb < 0) continue;
          const double v = P(ea, eb);
          pr.P[static_cast<size_t>(a + na * b)] = v;
          maxD = std::max(maxD, std::abs(v));
        }
      if (maxD > kZeroTol) pairs_.push_back(std::move(pr));
    }
}

double ElectronEsp::operator()(const Vec3& C) const {
  std::vector<double> env = env_;
  env[PTR_RINV_ORIG] = C[0];
  env[PTR_RINV_ORIG + 1] = C[1];
  env[PTR_RINV_ORIG + 2] = C[2];
  std::vector<double> buf(21 * 21);
  double s = 0;
  for (const Pair& pr : pairs_) {
    int shls[2] = {pr.a, pr.b};
    int1e_rinv_cart(buf.data(), nullptr, shls, const_cast<int*>(atm_.data()), natm_, const_cast<int*>(bas_.data()),
                    nbas_, env.data(), nullptr, nullptr);
    double t = 0;
    for (size_t k = 0; k < pr.P.size(); ++k) t += pr.P[k] * buf[k];
    s += pr.factor * t;
  }
  return -s;
}

}  // namespace openmtf::detail

// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#include "gtf_build.hpp"

#include <cstdlib>
#include <stdexcept>
#include <string>

#include "basis_tools.hpp"

namespace openmtf::detail {

int shell_nbas(int t) {
  switch (t) {
    case -5: return 11;
    case -4: return 9;
    case -3: return 7;
    case -2: return 5;
    case -1: return 4;
    case 0: return 1;
    case 1: return 3;
    case 2: return 6;
    case 3: return 10;
    case 4: return 15;
    case 5: return 21;
  }
  throw std::out_of_range("shell type " + std::to_string(t));
}

void expand_shells(Wavefunction& w, const std::vector<RawShell>& shells, int prog) {
  const Eigen::Index nmo = w.basis_coef.rows();
  size_t nprims = 0;
  Eigen::Index nbas = 0;
  for (const auto& s : shells) {
    nprims += static_cast<size_t>(shell_nbas(s.type <= -2 ? -s.type : s.type)) * s.exps.size();
    nbas += shell_nbas(s.type);
  }
  if (nbas != w.basis_coef.cols())
    throw std::runtime_error("basis function count from shells (" + std::to_string(nbas) +
                             ") does not match the orbital coefficient matrix (" +
                             std::to_string(w.basis_coef.cols()) + ")");
  BasisSet B;
  w.gtf.prims.resize(nprims);
  w.gtf.coef = Eigen::MatrixXd::Zero(nmo, static_cast<Eigen::Index>(nprims));
  static const std::vector<int> sp_types = {1, 2, 3, 4};
  size_t k = 0;
  Eigen::Index ibas = 0;
  for (const auto& s : shells) {
    auto cart_of = [&](int l) { return prog == 1 ? fch_cartesian_types(l) : molden_cartesian_types(l); };
    if (s.type == -1) {
      B.shells.push_back({s.center, 0, false, s.exps, s.coefs, {1}});
      B.shells.push_back({s.center, 1, false, s.exps, s.sp_coefs, {2, 3, 4}});
    } else {
      B.shells.push_back({s.center, std::abs(s.type), s.type <= -2, s.exps, s.coefs, cart_of(std::abs(s.type))});
    }
    const int nsph = shell_nbas(s.type);
    Eigen::MatrixXd blk = w.basis_coef.middleCols(ibas, nsph);
    if (s.type <= -2) blk = blk * sph_to_cart(-s.type, prog).transpose();
    const int lc = s.type == -1 ? -1 : std::abs(s.type);
    const std::vector<int>& types =
        lc == -1 ? sp_types : (prog == 1 ? fch_cartesian_types(lc) : molden_cartesian_types(lc));
    for (size_t j = 0; j < types.size(); ++j) {
      for (size_t l = 0; l < s.exps.size(); ++l) {
        const double con = (s.type == -1 && j != 0) ? s.sp_coefs[l] : s.coefs[l];
        const double f = con * normgau(types[j], s.exps[l]);
        w.gtf.prims[k] = {s.center, types[j], s.exps[l]};
        w.gtf.coef.col(static_cast<Eigen::Index>(k)) = blk.col(static_cast<Eigen::Index>(j)) * f;
        ++k;
      }
    }
    ibas += nsph;
  }
  B.sph_prog = prog;
  w.basis = std::move(B);
}

void regenerate_gtf_coef(Wavefunction& w) {
  if (!w.basis) throw std::runtime_error("regenerate_gtf_coef: no basis-function layer");
  const BasisSet& B = *w.basis;
  Eigen::Index ibas = 0, k = 0;
  for (const Shell& s : B.shells) {
    const int nsph = s.size();
    Eigen::MatrixXd blk = w.basis_coef.middleCols(ibas, nsph);
    if (s.pure) blk = blk * sph_to_cart(s.l, B.sph_prog).transpose();
    for (size_t j = 0; j < s.cart_types.size(); ++j)
      for (size_t l = 0; l < s.exps.size(); ++l) {
        const double f = s.coefs[l] * normgau(s.cart_types[j], s.exps[l]);
        w.gtf.coef.col(k) = blk.col(static_cast<Eigen::Index>(j)) * f;
        ++k;
      }
    ibas += nsph;
  }
  if (k != w.gtf.coef.cols()) throw std::runtime_error("regenerate_gtf_coef: GTF count mismatch");
}

}  // namespace openmtf::detail

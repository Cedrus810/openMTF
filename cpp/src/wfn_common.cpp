// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#include "wfn_common.hpp"

#include <algorithm>
#include <cmath>

namespace openmtf::detail {

namespace {
bool is_integer(double x) { return std::trunc(x) == x; }  // Fortran int(x)==x
}

void infer_orbital_types(Wavefunction& w, const std::vector<long>& orbidx, const std::vector<int>& mospin) {
  const size_t nmo = w.occ.size();
  const bool have_mospin = !mospin.empty();
  std::vector<int> t(nmo, 0);
  if (have_mospin) t.assign(mospin.begin(), mospin.end());

  double sum = 0;
  bool all_int = true;
  for (double o : w.occ) {
    sum += o;
    all_int = all_int && is_integer(o);
  }
  auto first_beta = [&](auto discontinuous) {
    size_t i = 1;  // Fortran do i=2,nmo  (0-based: 1..nmo-1); i==nmo after a full loop
    for (; i < nmo; ++i)
      if (discontinuous(i)) break;
    return i;
  };

  if (sum == 2.0 * static_cast<double>(nmo) && all_int) {
    w.kind = WfnKind::RestrictedSD;
    std::fill(t.begin(), t.end(), 0);
  } else if (sum == static_cast<double>(nmo) && all_int) {
    w.kind = WfnKind::UnrestrictedSD;
    if (!have_mospin) {
      std::fill(t.begin(), t.end(), 1);
      if (nmo > 1) {
        size_t i = first_beta([&](size_t k) {
          return w.energy[k] < w.energy[k - 1] || orbidx[k] > orbidx[k - 1] + 1;
        });
        for (size_t k = i; k < nmo; ++k) t[k] = 2;
      }
    }
  } else if (!all_int) {
    double mx = *std::max_element(w.occ.begin(), w.occ.end());
    if (std::lround(mx) == 2) {
      w.kind = WfnKind::RestrictedMC;
      std::fill(t.begin(), t.end(), 0);
    } else {
      if (!have_mospin) {
        std::fill(t.begin(), t.end(), 1);
        if (nmo > 1) {
          size_t i = first_beta([&](size_t k) {
            return w.occ[k] > w.occ[k - 1] || orbidx[k] > orbidx[k - 1] + 1;
          });
          for (size_t k = i; k < nmo; ++k) t[k] = 2;
        }
      }
      w.kind = std::all_of(t.begin(), t.end(), [](int x) { return x == 0; }) ? WfnKind::RestrictedMC
                                                                              : WfnKind::UnrestrictedMC;
    }
  } else {
    w.kind = WfnKind::RestrictedOpenShell;
    for (size_t k = 0; k < nmo; ++k) t[k] = (w.occ[k] == 1.0) ? 1 : 0;
  }

  // Regroup alpha then beta (only with $MOSPIN and kind 4, as in Multiwfn)
  if (have_mospin && w.kind == WfnKind::UnrestrictedMC &&
      std::any_of(t.begin(), t.end(), [](int x) { return x != 0; })) {
    std::vector<size_t> order;
    for (int pass = 1; pass <= 2; ++pass)
      for (size_t k = 0; k < nmo; ++k)
        if (t[k] == pass) order.push_back(k);
    // Note: Multiwfn copies only alpha and beta orbitals; orbitals of type 0 would be dropped there as well.
    Eigen::MatrixXd c(static_cast<Eigen::Index>(order.size()), w.gtf.coef.cols());
    std::vector<double> occ, ene;
    std::vector<int> tt;
    for (size_t n = 0; n < order.size(); ++n) {
      c.row(static_cast<Eigen::Index>(n)) = w.gtf.coef.row(static_cast<Eigen::Index>(order[n]));
      occ.push_back(w.occ[order[n]]);
      ene.push_back(w.energy[order[n]]);
      tt.push_back(t[order[n]]);
    }
    w.gtf.coef = std::move(c);
    w.occ = std::move(occ);
    w.energy = std::move(ene);
    t = std::move(tt);
  }

  w.spin.resize(t.size());
  for (size_t k = 0; k < t.size(); ++k) w.spin[k] = static_cast<Spin>(t[k]);
}

}  // namespace openmtf::detail

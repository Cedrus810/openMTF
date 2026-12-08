// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#include "wfn_common.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "fortran_io.hpp"
#include "pbc.hpp"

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


namespace {
// list-directed internal read of n reals from one record: false if fewer values or a non-number
bool list_reals(std::string_view line, size_t n, double* out) {
  auto t = tokens(line);
  if (t.size() < n) return false;
  for (size_t i = 0; i < n; ++i)
    if (!parse_fortran_real(t[i], out[i])) return false;
  return true;
}
}  // namespace

Cell read_cell_section(const std::vector<std::string>& lines, bool molden, bool bohr) {
  constexpr double b2a = 0.529177210903;
  Cell c;
  if (lines.empty()) return c;
  double p6[6];
  if (molden && list_reals(lines[0], 6, p6)) {
    c = bohr ? abc2cellv(p6[0], p6[1], p6[2], p6[3], p6[4], p6[5])
             : abc2cellv(p6[0] / b2a, p6[1] / b2a, p6[2] / b2a, p6[3], p6[4], p6[5]);
    return c;
  }
  const char lab[3] = {'A', 'B', 'C'};
  for (size_t k = 0; k < 3 && k < lines.size(); ++k) {
    std::string l = lines[k];
    if (molden) {
      const auto pos = l.find(lab[k]);
      if (pos != std::string::npos) l[pos] = ' ';
    }
    double v[3];
    if (!list_reals(l, 3, v)) {
      if (k == 0) throw std::runtime_error("bad [Cell] vector line: " + lines[k]);
      break;
    }
    c.v[k] = {v[0], v[1], v[2]};
    c.dims = static_cast<int>(k) + 1;
  }
  if (!bohr)
    for (auto& v : c.v)
      for (double& x : v) x = x / b2a;
  return c;
}

}  // namespace openmtf::detail

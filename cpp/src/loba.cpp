// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// LOBA / mLOBA oxidation states: orbcomp.f90 LOBA with gen_orbatmcomp_space(itype=1, ibeg=1, iend, info=0, igrid=0),
// isolated systems (atomic-centre grids, iautointgrid=1: radpot=25, sphpot=170, radcut=15).
#include <cmath>
#include <sstream>
#include <stdexcept>

#include "openmtf/density.hpp"
#include "openmtf/intgrid.hpp"
#include "openmtf/matrix_analysis.hpp"

#include "fortran_fmt.hpp"
#include "promol.hpp"

namespace openmtf {

namespace {
std::string I(long v, int w) {
  std::string s = std::to_string(v);
  if (s.size() > static_cast<size_t>(w)) return std::string(static_cast<size_t>(w), '*');
  return std::string(static_cast<size_t>(w) - s.size(), ' ') + s;
}
std::string A2(const std::string& s) { return s.size() >= 2 ? s.substr(0, 2) : s + std::string(2 - s.size(), ' '); }
int nint(double x) { return static_cast<int>(std::lround(x)); }
}  // namespace

LobaResult loba(const Wavefunction& w, const LobaOptions& o) {
  const int n = w.natoms(), nmo = w.nmo();
  const bool closed = w.kind == WfnKind::RestrictedSD;
  const int iend = closed ? nint(w.n_electrons() / 2) : nmo;
  std::ostringstream rep;
  rep << " Calculating atomic contributions to orbitals by Hirshfeld method...\n";
  // gen_orbatmcomp_space, itype=1
  const CentreGrid cg = centre_grid(25, 170, 15.0);
  const size_t i0 = static_cast<size_t>(cg.iradcut) * static_cast<size_t>(cg.sphpot), np = cg.pts.size();
  std::vector<int> orbs(static_cast<size_t>(iend));
  for (int k = 0; k < iend; ++k) orbs[static_cast<size_t>(k)] = k;
  Eigen::MatrixXd comp = Eigen::MatrixXd::Zero(n, iend);
  for (int ia = 0; ia < n; ++ia) {
    const Vec3& c = w.atoms[static_cast<size_t>(ia)].xyz_bohr;
    std::vector<Vec3> pts;
    std::vector<double> wt;
    for (size_t k = i0; k < np; ++k) {
      const Vec3 p{cg.pts[k][0] + c[0], cg.pts[k][1] + c[1], cg.pts[k][2] + c[2]};
      double promol = 0, self = 0;
      for (int j = 0; j < n; ++j) {
        double rho, g[3];
        detail::promol_atom(w, j, p, 1, rho, g);
        promol = promol + rho;
        if (j == ia) self = rho;
      }
      const double hw = promol != 0.0 ? self / promol : 0.0;
      const double wv = hw * cg.w[k];
      if (wv < 1e-9) continue;
      pts.push_back(p);
      wt.push_back(wv);
    }
    if (pts.empty()) continue;
    const Eigen::MatrixXd ov = orbital_values(w, pts, orbs, EvalOptions{.nthreads = o.nthreads});
    for (int m = 0; m < iend; ++m) {
      double s = 0;
      for (size_t q = 0; q < pts.size(); ++q) s = s + ov(static_cast<Eigen::Index>(q), m) * ov(static_cast<Eigen::Index>(q), m) * wt[q];
      comp(ia, m) = comp(ia, m) + s;
    }
  }
  for (int m = 0; m < iend; ++m) {
    double s = 0;
    for (int ia = 0; ia < n; ++ia) s = s + comp(ia, m);
    if (s == 0) continue;
    for (int ia = 0; ia < n; ++ia) comp(ia, m) = comp(ia, m) / s;
  }
  rep << " \n Hint: If you want to make Multiwfn output attribution of LMOs, you can set \"outmedinfo\" in settings.ini to 1 "
         "before booting up Multiwfn\n \n";
  LobaResult r;
  r.atom_composition = comp;
  std::vector<double> ox(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) ox[static_cast<size_t>(i)] = w.atoms[static_cast<size_t>(i)].nuclear_charge;
  auto occ = [&](int m) { return w.occ[static_cast<size_t>(m)]; };
  const double thres = o.threshold_percent / 100;
  if (!o.mloba) {
    for (int i = 0; i < n; ++i) {
      for (int m = 0; m < iend; ++m) {
        if (occ(m) == 0) continue;
        if (comp(i, m) > thres) ox[static_cast<size_t>(i)] = ox[static_cast<size_t>(i)] - occ(m);
      }
      rep << " Oxidation state of atom" << I(i + 1, 4) << "(" << A2(w.atoms[static_cast<size_t>(i)].symbol) << ") :" << I(nint(ox[static_cast<size_t>(i)]), 3) << "\n";
    }
  } else {
    for (int m = 0; m < iend; ++m) {
      if (occ(m) == 0) continue;
      int im = 0;
      for (int i = 1; i < n; ++i)
        if (comp(i, m) > comp(im, m)) im = i;  // maxloc: first maximum
      ox[static_cast<size_t>(im)] = ox[static_cast<size_t>(im)] - occ(m);
    }
    for (int i = 0; i < n; ++i)
      rep << " Oxidation state of atom" << I(i + 1, 4) << "(" << A2(w.atoms[static_cast<size_t>(i)].symbol) << ") :" << I(nint(ox[static_cast<size_t>(i)]), 3) << "\n";
  }
  for (double x : ox) {
    r.oxidation_state.push_back(nint(x));
    r.sum += nint(x);
  }
  rep << " The sum of oxidation states:" << I(r.sum, 6) << "\n";
  if (o.fragment) {
    for (int a : *o.fragment)
      if (a < 1 || a > n) throw std::invalid_argument("LOBA: fragment atom out of range");
    if (!o.mloba) {
      double f = 0;
      for (int a : *o.fragment) f = f + w.atoms[static_cast<size_t>(a - 1)].nuclear_charge;
      for (int m = 0; m < iend; ++m) {  // virtual orbitals (columns beyond iend) carry zero occupation in the original
        double cv = 0;
        for (int a : *o.fragment) cv = cv + comp(a - 1, m);
        if (cv > thres) f = f - occ(m);
      }
      r.fragment_oxidation_state = nint(f);
    } else {
      int s = 0;
      for (int a : *o.fragment) s += nint(ox[static_cast<size_t>(a - 1)]);
      r.fragment_oxidation_state = s;
    }
    rep << " Oxidation state of the fragment:" << I(*r.fragment_oxidation_state, 4) << "\n";
  }
  rep << " \n";
  r.report = rep.str();
  return r;
}

}  // namespace openmtf

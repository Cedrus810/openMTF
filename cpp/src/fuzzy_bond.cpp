// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// FBO / LBO (fuzzy.f90 fuzzyana with iwork=1/2, Becke partition, atomic grids) and IBSI (bondorder.f90 IBSI,
// visweak.f90 calcatmpairdg). Accumulation orders follow the original with nthreads=1.
#include "openmtf/fuzzy_bond.hpp"

#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>

#include "openmtf/density.hpp"
#include "openmtf/intgrid.hpp"
#include "openmtf/modwfn.hpp"
#include "openmtf/realspace.hpp"
#include "openmtf/wfn_write.hpp"

#include "showmat.hpp"
#include "fortran_fmt.hpp"
#include "orbeval.hpp"
#include "promol.hpp"
#include "fuzzy_evengrid.hpp"

extern "C" int LAPACKE_dsyev(int matrix_layout, char jobz, char uplo, int n, double* a, int lda, double* w);

namespace openmtf {

namespace {

constexpr double kB2A = 0.529177210903;  // define.f90 b2a

std::string F(double x, int w, int d) { return detail::fmt_F(x, w, d); }
std::string I(long v, int w) {
  return detail::fmt_I(v, w);
}
std::string A2(const std::string& s) { return s.size() >= 2 ? s.substr(0, 2) : s + std::string(2 - s.size(), ' '); }

// showmatgau(mat, label, 0, "f14.8", fid) (util.f90)
std::string showmatgau(const Eigen::MatrixXd& m, const std::string& label) {
  return detail::showmatgau(m, label, 0, "f14.8");
}

std::string lab(const Wavefunction& w, int i) { return "(" + A2(w.atoms[static_cast<size_t>(i)].symbol) + ")"; }

int wfntype(const Wavefunction& w) { return static_cast<int>(w.kind); }

}  // namespace

// fuzzyana AOM generation for isel=3/4 (Becke partition, atomic grids): orbital ranges, AOM integration and the
// AOM sanity printout. Shared by FBO (9 -> 7) and the AOM.txt export (15 -> 3).
struct AomData {
  std::vector<Eigen::MatrixXd> aom, aomb;
  Eigen::MatrixXd aomsum, aomsumb;
  int nmatsize = 0, nmatsizeb = 0, iendalpha = 0;
  double aom_error = 0, aom_error_beta = 0;
};
AomData compute_aom(const Wavefunction& w, int radpot, int sphpot, double radcut, std::ostringstream& rep, int nthreads,
                    double pbc_spacing) {
  const int n = w.natoms(), nmo = w.nmo(), wt = wfntype(w);
  const std::vector<double>& occ = w.occ;
  AomData d;
  // Orbital ranges (fuzzy.f90:515-575)
  int nmatsize = 0, iendalpha = 0, nmatsizeb = 0;
  if (wt == 0 || wt == 2 || wt == 3) {
    if (wt == 3) {
      nmatsize = nmo;
      rep << " Note: All orbitals are taken into account in AOM calculation\n";
    } else {
      for (nmatsize = nmo; nmatsize >= 1; --nmatsize)
        if (occ[static_cast<size_t>(nmatsize - 1)] != 0) break;
      if (nmo - nmatsize > 0) rep << " Note: The highest" << I(nmo - nmatsize, 6) << " virtual orbitals will not be taken into account\n";
    }
  } else {
    for (iendalpha = nmo; iendalpha >= 1; --iendalpha)
      if (w.spin[static_cast<size_t>(iendalpha - 1)] == Spin::Alpha) break;
    if (wt == 4) {
      nmatsize = iendalpha;
      nmatsizeb = nmo - nmatsize;
      rep << " Note: All orbitals are taken into account in AOM calculation\n";
    } else {
      for (nmatsize = iendalpha; nmatsize >= 1; --nmatsize)
        if (occ[static_cast<size_t>(nmatsize - 1)] != 0) break;
      double nbelec = 0;
      for (int i = iendalpha; i < nmo; ++i) nbelec += occ[static_cast<size_t>(i)];
      if (std::lround(nbelec) == 0) {
        nmatsizeb = 0;
      } else {
        for (nmatsizeb = nmo; nmatsizeb >= iendalpha + 1; --nmatsizeb)
          if (occ[static_cast<size_t>(nmatsizeb - 1)] != 0) break;
        nmatsizeb -= iendalpha;
      }
      const int ntmpa = iendalpha - nmatsize, ntmpb = nmo - iendalpha - nmatsizeb;
      if (ntmpa > 0) rep << " Note: The highest" << I(ntmpa, 6) << " alpha virtual orbitals will not be taken into account\n";
      if (ntmpb > 0) rep << "       The highest" << I(ntmpb, 6) << " beta virtual orbitals will not be taken into account\n";
    }
  }
  rep << " Allocating memory...\n";
  const int na = nmatsize, nb = nmatsizeb;
  std::vector<Eigen::MatrixXd> aom(static_cast<size_t>(n), Eigen::MatrixXd::Zero(na, na));
  std::vector<Eigen::MatrixXd> aomb(static_cast<size_t>(n), Eigen::MatrixXd::Zero(nb, nb));
  const bool periodic = w.cell.dims > 0;
  if (periodic) {  // fuzzy.f90:621 AOMFOM_evengrid, Hirshfeld partition with built-in atomic densities
    rep << detail::evengrid_warning(w);
    detail::aom_evengrid(w, std::vector<bool>(static_cast<size_t>(n), true), na, nb, iendalpha, (wt == 1 || wt == 4) && nb > 0,
                         wt == 0 || wt == 3, pbc_spacing, nthreads, aom, aomb, rep);
  } else {
  rep << " Radial points:" << I(radpot, 5) << "    Angular points:" << I(sphpot, 5) << "   Total:" << I(radpot * sphpot, 10)
      << " per center\n Please wait...\n \n";

  const CentreGrid cg = centre_grid(radpot, sphpot, radcut);
  const BeckeWeights becke(w);
  std::vector<int> orbs_a(static_cast<size_t>(na)), orbs_b(static_cast<size_t>(nb));
  for (int i = 0; i < na; ++i) orbs_a[static_cast<size_t>(i)] = i;
  for (int i = 0; i < nb; ++i) orbs_b[static_cast<size_t>(i)] = iendalpha + i;
  const size_t i0 = static_cast<size_t>(cg.iradcut) * static_cast<size_t>(sphpot);
  std::vector<double> P;
  for (int ia = 0; ia < n; ++ia) {
    const Vec3& c = w.atoms[static_cast<size_t>(ia)].xyz_bohr;
    std::vector<Vec3> pts;
    std::vector<double> wgt, atw;
    for (size_t k = i0; k < cg.pts.size(); ++k) {
      const Vec3 p{cg.pts[k][0] + c[0], cg.pts[k][1] + c[1], cg.pts[k][2] + c[2]};
      becke(p, P);
      pts.push_back(p);
      wgt.push_back(cg.w[k]);
      atw.push_back(P[static_cast<size_t>(ia)]);
    }
    auto accumulate = [&](const std::vector<int>& orbs, Eigen::MatrixXd& A) {
      const int m = static_cast<int>(orbs.size());
      if (m == 0) return;
      const Eigen::MatrixXd ov = orbital_values(w, pts, orbs, EvalOptions{.nthreads = nthreads});  // npts x m
      Eigen::MatrixXd tmp = Eigen::MatrixXd::Zero(m, m);
      for (Eigen::Index q = 0; q < ov.rows(); ++q)
        for (int jmo = 0; jmo < m; ++jmo) {
          const double tv = atw[static_cast<size_t>(q)] * ov(q, jmo) * wgt[static_cast<size_t>(q)];
          for (int imo = jmo; imo < m; ++imo) tmp(imo, jmo) = tmp(imo, jmo) + tv * ov(q, imo);
        }
      A = A + tmp;
      for (int jmo = 0; jmo < m; ++jmo)
        for (int imo = jmo + 1; imo < m; ++imo) A(jmo, imo) = A(imo, jmo);
    };
    accumulate(orbs_a, aom[static_cast<size_t>(ia)]);
    if ((wt == 1 || wt == 4) && nb > 0) accumulate(orbs_b, aomb[static_cast<size_t>(ia)]);
  }
  }
  // AOM sanity (fuzzy.f90:1263)
  auto identerr = [](const Eigen::MatrixXd& m) {
    double e = 0;
    for (Eigen::Index i = 0; i < m.rows(); ++i)
      for (Eigen::Index j = 0; j < m.cols(); ++j) e = e + (i == j ? std::abs(std::abs(m(i, j)) - 1.0) : std::abs(m(i, j)));
    return e;
  };
  bool warn = false;
  Eigen::MatrixXd aomsum = Eigen::MatrixXd::Zero(na, na), aomsumb = Eigen::MatrixXd::Zero(nb, nb);
  for (int ia = 0; ia < n; ++ia) {
    aomsum = aomsum + aom[static_cast<size_t>(ia)];
    if ((wt == 1 || wt == 4) && nb > 0) aomsumb = aomsumb + aomb[static_cast<size_t>(ia)];
  }
  if (wt == 0 || wt == 2 || wt == 3) {
    d.aom_error = identerr(aomsum) / n;
    rep << " Error of AOM is" << F(d.aom_error, 14, 8) << "\n";
    double errdiag = 0, errndiag = 0;
    int idiag = 1, indiag = 1, jndiag = 1;
    for (int i = 0; i < na; ++i)
      for (int j = 0; j < na; ++j) {
        if (i == j) {
          const double d = std::abs(aomsum(i, j) - 1);
          if (d > errdiag) {
            idiag = i + 1;
            errdiag = d;
          }
        } else {
          const double d = std::abs(aomsum(i, j));
          if (d > errndiag) {
            indiag = i + 1;
            jndiag = j + 1;
            errndiag = d;
          }
        }
      }
    rep << " Maximum diagonal deviation to 1:   " << F(errdiag, 10, 6) << " at orbital" << I(idiag, 6) << "\n";
    rep << " Maximum nondiagonal deviation to 0:" << F(errndiag, 10, 6) << " between orbitals" << I(indiag, 6) << I(jndiag, 6) << "\n";
    if (d.aom_error > 0.001) warn = true;
  } else {
    d.aom_error = identerr(aomsum) / n;
    rep << " Error of alpha AOM is" << F(d.aom_error, 14, 8) << "\n";
    if (d.aom_error > 0.001) warn = true;
    if (nb > 0) {
      d.aom_error_beta = identerr(aomsumb) / n;
      rep << " Error of Beta AOM is " << F(d.aom_error_beta, 14, 8) << "\n";
      if (d.aom_error_beta > 0.001) warn = true;
    }
  }
  if (warn && periodic) {
    rep << " \n Warning: The integration is not very accurate\n";
    rep << " To improve accuracy, please reduce grid spacing for integration\n";
  } else if (warn) {
    rep << " \n Warning: The integration is not very accurate\n";
    rep << " To improve accuracy, please try one or some of following treatments:\n";
    rep << " (1) Enlarge \"radpot\" and \"sphpot\" in settings.ini\n";
    rep << " (2) Set \"radcut\" in settings.ini to 0\n";
    rep << " (3) Choose option -6 to change to much more expensive molecular grid\n";
    rep << " (4) If diffuse functions were heavily employed, remove them\n";
  }
  d.aom = std::move(aom);
  d.aomb = std::move(aomb);
  d.aomsum = aomsum;
  d.aomsumb = aomsumb;
  d.nmatsize = nmatsize;
  d.nmatsizeb = nmatsizeb;
  d.iendalpha = iendalpha;
  return d;
}

// ============================================================================================ FBO (fuzzyana iwork=1)
FuzzyBondResult fuzzy_bond_order(const Wavefunction& w, const FuzzyBondOptions& o) {
  const int n = w.natoms(), nmo = w.nmo(), wt = wfntype(w);
  // iautointgrid=1: radpot=45, sphpot=170 for AOM-based tasks
  const int radpot = o.radpot > 0 ? o.radpot : 45, sphpot = o.sphpot > 0 ? o.sphpot : 170;
  std::vector<double> occ = w.occ;
  std::ostringstream rep;
  FuzzyBondResult res;
  if (w.cell.dims > 0) rep << " Note: The fuzzy bond order will be calculated under Hirshfeld partition\n";
  const AomData ad = compute_aom(w, radpot, sphpot, o.radcut, rep, o.nthreads, o.pbc_spacing > 0 ? o.pbc_spacing : 0.35);
  const std::vector<Eigen::MatrixXd>& aom = ad.aom;
  const std::vector<Eigen::MatrixXd>& aomb = ad.aomb;
  const int nmatsize = ad.nmatsize, iendalpha = ad.iendalpha;
  const int na = ad.nmatsize, nb = ad.nmatsizeb;
  res.aom_error = ad.aom_error;
  res.aom_error_beta = ad.aom_error_beta;
  // LI / DI (fuzzy.f90:1316)
  bool negocc = false;
  for (double& x : occ)
    if (x < 0) {
      x = 0;
      negocc = true;
    }
  if (negocc) rep << " Note: Some occupation numbers are negative. In order to make the calculation feasible, they have been set to zero\n";
  rep << " \n Calculating LI and DI from AOM...\n";
  auto finish = [&](Eigen::MatrixXd& D, Eigen::VectorXd& L) {
    L = D.diagonal();
    D = 2 * (D + Eigen::MatrixXd(D.transpose()));
    for (int i = 0; i < n; ++i) {
      D(i, i) = 0;
      double s = 0;
      for (int j = 0; j < n; ++j) s = s + D(i, j);
      D(i, i) = s;
    }
  };
  auto di_block = [&](const std::vector<Eigen::MatrixXd>& A, int m, auto occf) {
    Eigen::MatrixXd D = Eigen::MatrixXd::Zero(n, n);
    for (int ia = 0; ia < n; ++ia)
      for (int ja = ia; ja < n; ++ja) {
        double s = 0;
        for (int io = 0; io < m; ++io)
          for (int jo = 0; jo < m; ++jo)
            s = s + std::sqrt(occf(io) * occf(jo)) * A[static_cast<size_t>(ia)](io, jo) * A[static_cast<size_t>(ja)](io, jo);
        D(ia, ja) = s;
      }
    return D;
  };
  if (wt == 0 || wt == 3) {
    res.total = di_block(aom, na, [&](int i) { return occ[static_cast<size_t>(i)]; });
    finish(res.total, res.li);
  } else if (wt == 2) {
    int nmoclose;
    for (nmoclose = nmatsize; nmoclose >= 1; --nmoclose)
      if (w.spin[static_cast<size_t>(nmoclose - 1)] == Spin::AlphaBeta) break;
    res.alpha = di_block(aom, na, [&](int i) {
      double x = occ[static_cast<size_t>(i)];
      if (w.spin[static_cast<size_t>(i)] == Spin::AlphaBeta) x = x / 2.0;
      return x;
    });
    // beta: dsqrt(MOocc(i)/2D0*MOocc(j)/2D0), product order kept
    Eigen::MatrixXd Db = Eigen::MatrixXd::Zero(n, n);
    for (int ia = 0; ia < n; ++ia)
      for (int ja = ia; ja < n; ++ja) {
        double s = 0;
        for (int io = 0; io < nmoclose; ++io)
          for (int jo = 0; jo < nmoclose; ++jo)
            s = s + std::sqrt(occ[static_cast<size_t>(io)] / 2.0 * occ[static_cast<size_t>(jo)] / 2.0) *
                        aom[static_cast<size_t>(ia)](io, jo) * aom[static_cast<size_t>(ja)](io, jo);
        Db(ia, ja) = s;
      }
    res.beta = Db;
    finish(res.alpha, res.li_alpha);
    finish(res.beta, res.li_beta);
    res.total = res.alpha + res.beta;
    res.li = res.li_alpha + res.li_beta;
    res.spin_resolved = true;
  } else {
    res.alpha = di_block(aom, na, [&](int i) { return occ[static_cast<size_t>(i)]; });
    res.li_alpha = res.alpha.diagonal();
    res.alpha = 2 * (res.alpha + Eigen::MatrixXd(res.alpha.transpose()));
    res.beta = Eigen::MatrixXd::Zero(n, n);
    res.li_beta = Eigen::VectorXd::Zero(n);
    if (nb > 0) {
      res.beta = di_block(aomb, nb, [&](int i) { return occ[static_cast<size_t>(iendalpha + i)]; });
      res.li_beta = res.beta.diagonal();
      res.beta = 2 * (res.beta + Eigen::MatrixXd(res.beta.transpose()));
    }
    for (int i = 0; i < n; ++i) {
      res.alpha(i, i) = 0;
      res.beta(i, i) = 0;
      double sa = 0, sb = 0;
      for (int j = 0; j < n; ++j) sa = sa + res.alpha(i, j);
      res.alpha(i, i) = sa;
      for (int j = 0; j < n; ++j) sb = sb + res.beta(i, j);
      res.beta(i, i) = sb;
    }
    res.total = res.alpha + res.beta;
    res.li = res.li_alpha + res.li_beta;
    res.spin_resolved = true;
  }
  // Output (fuzzy.f90:1829)
  rep << " \n The total bond order >=" << F(o.threshold, 10, 6) << "\n";
  int itmp = 0;
  if (res.spin_resolved) {
    for (int i = 0; i < n; ++i)
      for (int j = i + 1; j < n; ++j)
        if (res.alpha(i, j) + res.beta(i, j) >= o.threshold) {
          ++itmp;
          rep << " #" << I(itmp, 5) << ":" << I(i + 1, 5) << lab(w, i) << I(j + 1, 5) << lab(w, j) << " Alpha: "
              << F(res.alpha(i, j), 10, 6) << " Beta:" << F(res.beta(i, j), 10, 6) << " Total:"
              << F(res.alpha(i, j) + res.beta(i, j), 10, 6) << "\n";
        }
  } else {
    for (int i = 0; i < n; ++i)
      for (int j = i + 1; j < n; ++j)
        if (res.total(i, j) >= o.threshold) {
          ++itmp;
          rep << "#" << I(itmp, 5) << ":     " << I(i + 1, 5) << lab(w, i) << I(j + 1, 5) << lab(w, j) << F(res.total(i, j), 14, 8) << "\n";
        }
  }
  if (o.fragment1 && o.fragment2) {
    double fa = 0, fb = 0, ft = 0;
    for (int a : *o.fragment1)
      for (int b : *o.fragment2) {
        if (res.spin_resolved) {
          fa = fa + res.alpha(a - 1, b - 1);
          fb = fb + res.beta(a - 1, b - 1);
        } else {
          ft = ft + res.total(a - 1, b - 1);
        }
      }
    rep << " \n";
    if (res.spin_resolved) {
      res.fragment_alpha = fa;
      res.fragment_beta = fb;
      res.fragment_total = fa + fb;
      rep << " The bond order between fragments 1 and 2:\n";
      rep << " Alpha:" << F(fa, 10, 6) << " Beta:" << F(fb, 10, 6) << " Total:" << F(fa + fb, 10, 6) << "\n";
    } else {
      res.fragment_total = ft;
      rep << " The bond order between fragments 1 and 2:" << F(ft, 12, 6) << "\n";
    }
  }
  std::ostringstream mf;
  if (res.spin_resolved) {
    mf << showmatgau(res.alpha, "Delocalization index matrix for alpha spin") << " \n";
    mf << showmatgau(res.beta, "Delocalization index matrix for beta spin") << " \n";
  }
  mf << showmatgau(res.total, "Total delocalization index matrix") << " \n";
  res.matrix_file = mf.str();
  res.report = rep.str();
  return res;
}

// ============================================================================================ LBO (fuzzyana iwork=2)
FuzzyBondResult laplacian_bond_order(const Wavefunction& w, const FuzzyBondOptions& o) {
  if (w.cell.dims > 0) throw std::invalid_argument("Error: This function does not support periodic systems currently!");  // bondorder.f90:35
  const int n = w.natoms();
  const int radpot = o.radpot > 0 ? o.radpot : 45, sphpot = o.sphpot > 0 ? o.sphpot : 302;
  std::ostringstream rep;
  rep << " \n Citation of Laplacian bond order (LBO):\n";
  rep << " Tian Lu and Feiwu Chen, Bond Order Analysis Based on the Laplacian of Electron Density in Fuzzy Overlap Space, "
         "J. Phys. Chem. A, 117, 3100-3108 (2013)\n \n";
  rep << " Radial points:" << I(radpot, 5) << "    Angular points:" << I(sphpot, 5) << "   Total:" << I(radpot * sphpot, 10)
      << " per center\n Please wait...\n \n";
  const CentreGrid cg = centre_grid(radpot, sphpot, o.radcut);
  const BeckeWeights becke(w);
  Eigen::MatrixXd pos = Eigen::MatrixXd::Zero(n, n), neg = Eigen::MatrixXd::Zero(n, n);
  const size_t i0 = static_cast<size_t>(cg.iradcut) * static_cast<size_t>(sphpot);
  std::vector<double> P;
  for (int ia = 0; ia < n; ++ia) {
    const Vec3& c = w.atoms[static_cast<size_t>(ia)].xyz_bohr;
    std::vector<Vec3> pts;
    for (size_t k = i0; k < cg.pts.size(); ++k) pts.push_back({cg.pts[k][0] + c[0], cg.pts[k][1] + c[1], cg.pts[k][2] + c[2]});
    const Eigen::VectorXd f = evaluate(w, Func::Laplacian, pts, {}, EvalOptions{.nthreads = o.nthreads});
    Eigen::MatrixXd pt = Eigen::MatrixXd::Zero(n, n), nt = Eigen::MatrixXd::Zero(n, n);
    for (size_t q = 0; q < pts.size(); ++q) {
      becke(pts[q], P);
      const double tv = P[static_cast<size_t>(ia)] * f(static_cast<Eigen::Index>(q)) * cg.w[i0 + q];
      for (int ii = 0; ii < n; ++ii)
        for (int jj = ii; jj < n; ++jj) {
          const double t2 = P[static_cast<size_t>(jj)] * P[static_cast<size_t>(ii)] * tv;
          if (tv > 0)
            pt(jj, ii) = pt(jj, ii) + t2;
          else
            nt(jj, ii) = nt(jj, ii) + t2;
        }
    }
    pos = pos + pt;
    neg = neg + nt;
  }
  pos = pos + Eigen::MatrixXd(pos.transpose());
  neg = neg + Eigen::MatrixXd(neg.transpose());
  for (int i = 0; i < n; ++i) {
    pos(i, i) = pos(i, i) / 2.0;
    neg(i, i) = neg(i, i) / 2.0;
  }
  FuzzyBondResult res;
  rep << " The bond orders >=" << F(o.threshold, 10, 6) << "\n";
  int itmp = 0;
  for (int i = 0; i < n; ++i)
    for (int j = i + 1; j < n; ++j)
      if (-10 * neg(i, j) >= o.threshold) {
        ++itmp;
        rep << " #" << I(itmp, 5) << ":" << I(i + 1, 5) << lab(w, i) << I(j + 1, 5) << lab(w, j) << ":" << F(-10 * neg(i, j), 10, 6) << "\n";
      }
  if (o.fragment1 && o.fragment2) {
    double t = 0;
    for (int a : *o.fragment1)
      for (int b : *o.fragment2) t = t - 10 * neg(a - 1, b - 1);
    res.fragment_total = t;
    rep << " \n The bond order between fragments 1 and 2:" << F(t, 12, 6) << "\n";
  }
  Eigen::MatrixXd m = neg;
  for (int i = 0; i < n; ++i) {
    double s = 0;
    for (int j = 0; j < n; ++j) s = s + m(i, j);
    m(i, i) = s - m(i, i);
  }
  res.total = -10 * m;
  res.matrix_file = showmatgau(res.total, "Laplacian bond order matrix");
  res.report = rep.str();
  return res;
}

// visweak.f90:971 calcatmpairdg (iapprox=1): integral of delta-g_pair over Becke atomic grids for every pair
// (atom of list1, atom of list2), 1-based lists; igm 1 = IGM, 2 = IGMH, -1 = mIGM.
Eigen::MatrixXd atom_pair_dg(const Wavefunction& w, int igm, const std::vector<int>& list1, const std::vector<int>& list2,
                             int radpot, int sphpot, double radcut, int nthreads) {
  const int n = w.natoms();
  for (int a : list1)
    if (a < 1 || a > n) throw std::invalid_argument("atom index out of range");
  for (int a : list2)
    if (a < 1 || a > n) throw std::invalid_argument("atom index out of range");
  const MolecularGrid g = becke_grid(w, radpot, sphpot, radcut, nthreads, true);  // gen1cbeckewei: cell ignored
  auto pos = [&](int i) { return w.atoms[static_cast<size_t>(i)].xyz_bohr; };
  auto adist = [&](int i, int j) {
    const Vec3 a = pos(i), b = pos(j);
    return std::sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2]));
  };
  std::vector<char> inlist(static_cast<size_t>(n), 0);
  for (int a : list1) inlist[static_cast<size_t>(a - 1)] = 1;
  for (int a : list2) inlist[static_cast<size_t>(a - 1)] = 1;
  const int n1 = static_cast<int>(list1.size()), n2 = static_cast<int>(list2.size());
  Eigen::MatrixXd dg = Eigen::MatrixXd::Zero(n1, n2);
  std::vector<double> arho(static_cast<size_t>(n)), hw(static_cast<size_t>(n));
  std::vector<std::array<double, 3>> agrad(static_cast<size_t>(n)), atmgrad(static_cast<size_t>(n));
  size_t k = 0;
  for (int icen = 0; icen < n; ++icen) {
    const size_t kb = k;
    while (k < g.pts.size() && g.atom[k] == icen) ++k;
    // iapprox=1: skip centres far from every closely contacted pair
    double distmin = 1e10;
    for (int it = 0; it < n1; ++it)
      for (int jt = 0; jt < n2; ++jt) {
        const int ia = list1[static_cast<size_t>(it)] - 1, ja = list2[static_cast<size_t>(jt)] - 1;
        if (adist(ia, ja) > 9) continue;
        const double xm = (pos(ia)[0] + pos(ja)[0]) / 2, ym = (pos(ia)[1] + pos(ja)[1]) / 2, zm = (pos(ia)[2] + pos(ja)[2]) / 2;
        const Vec3 c = pos(icen);
        const double d = std::sqrt((xm - c[0]) * (xm - c[0]) + (ym - c[1]) * (ym - c[1]) + (zm - c[2]) * (zm - c[2]));
        if (d < distmin) distmin = d;
      }
    if (distmin > 6) continue;
    Eigen::MatrixXd add = Eigen::MatrixXd::Zero(n1, n2);
    for (size_t q = kb; q < k; ++q) {
      const Vec3& p = g.pts[q];
      if (igm == 1) {
        for (int i = 0; i < n; ++i)
          if (inlist[static_cast<size_t>(i)]) detail::promol_atom(w, i, p, 1, arho[static_cast<size_t>(i)], atmgrad[static_cast<size_t>(i)].data());
      } else {
        double realrho = 0, realgrad[3] = {0, 0, 0};
        if (igm == 2) detail::rho_grad_at(w, p, -40.0, realrho, realgrad);
        for (int i = 0; i < n; ++i) {
          const Vec3 a = pos(i);
          const double t = (p[0] - a[0]) * (p[0] - a[0]) + (p[1] - a[1]) * (p[1] - a[1]) + (p[2] - a[2]) * (p[2] - a[2]);
          if (t > 64) {
            arho[static_cast<size_t>(i)] = 0;
            agrad[static_cast<size_t>(i)] = {0, 0, 0};
            continue;
          }
          detail::promol_atom(w, i, p, igm == 2 ? 1 : 2, arho[static_cast<size_t>(i)], agrad[static_cast<size_t>(i)].data());
        }
        double prorho = 0, prograd[3] = {0, 0, 0};
        for (int i = 0; i < n; ++i) prorho += arho[static_cast<size_t>(i)];
        for (int c = 0; c < 3; ++c)
          for (int i = 0; i < n; ++i) prograd[c] += agrad[static_cast<size_t>(i)][static_cast<size_t>(c)];
        if (igm == 2) {
          for (int i = 0; i < n; ++i) hw[static_cast<size_t>(i)] = prorho == 0 ? 0.0 : arho[static_cast<size_t>(i)] / prorho;
          for (int i = 0; i < n; ++i) {
            if (!inlist[static_cast<size_t>(i)]) continue;
            for (int c = 0; c < 3; ++c) {
              const double t1 = hw[static_cast<size_t>(i)] * realgrad[c];
              double t2 = 0, t3 = 0;
              if (prorho != 0) {
                t2 = realrho / prorho * agrad[static_cast<size_t>(i)][static_cast<size_t>(c)];
                t3 = -realrho * arho[static_cast<size_t>(i)] / (prorho * prorho) * prograd[c];
              }
              atmgrad[static_cast<size_t>(i)][static_cast<size_t>(c)] = t1 - t2 - t3;
            }
          }
        } else {
          for (int i = 0; i < n; ++i) {
            if (!inlist[static_cast<size_t>(i)]) continue;
            for (int c = 0; c < 3; ++c)
              atmgrad[static_cast<size_t>(i)][static_cast<size_t>(c)] =
                  prorho == 0 ? -agrad[static_cast<size_t>(i)][static_cast<size_t>(c)]
                              : 2 * arho[static_cast<size_t>(i)] / prorho * prograd[c] - agrad[static_cast<size_t>(i)][static_cast<size_t>(c)];
          }
        }
      }
      const double wq = g.w_grid[q] * g.w_becke[q];
      auto ssq = [](const std::array<double, 3>& v) { return v[0] * v[0] + v[1] * v[1] + v[2] * v[2]; };
      for (int it = 0; it < n1; ++it) {
        const auto& gi = atmgrad[static_cast<size_t>(list1[static_cast<size_t>(it)] - 1)];
        for (int jt = 0; jt < n2; ++jt) {
          const auto& gj = atmgrad[static_cast<size_t>(list2[static_cast<size_t>(jt)] - 1)];
          const std::array<double, 3> gs{gi[0] + gj[0], gi[1] + gj[1], gi[2] + gj[2]};
          const double gn = std::sqrt(ssq(gi)) + std::sqrt(ssq(gj));
          const double d = gn - std::sqrt(ssq(gs));
          add(it, jt) = add(it, jt) + d * wq;
        }
      }
    }
    dg = dg + add;
  }
  return dg;
}

// ============================================================================================ IBSI
IbsiResult ibsi(const Wavefunction& w, const IbsiOptions& o) {
  if (w.cell.dims > 0) throw std::invalid_argument("Error: This function does not support periodic systems currently!");  // bondorder.f90:35
  const int n = w.natoms();
  const int igm = o.igm_type == 0 ? 2 : o.igm_type;
  if (igm != 1 && igm != 2 && igm != -1) throw std::invalid_argument("IBSI: IGM type must be 1, 2 or -1");
  double refval = o.refval;
  std::ostringstream rep;
  if (refval == 0.0) refval = igm == 2 ? 0.566653 : (igm == 1 ? 0.558245 : 0.439922);
  rep << " \n";
  if (igm == 2)
    rep << " Note: The current reference value corresponds to H2 in experimental structure (0.74144 Ang) with density "
           "generated at B3LYP/6-311G** level\n";
  else
    rep << " Note: The current reference value corresponds to H2 in experimental structure (0.74144 Ang)\n";
  std::vector<int> list = o.atoms;
  if (list.empty())
    for (int i = 1; i <= n; ++i) list.push_back(i);
  for (int a : list)
    if (a < 1 || a > n) throw std::invalid_argument("IBSI: atom index out of range");
  const int nl = static_cast<int>(list.size());
  int radpot = o.radpot, sphpot = o.sphpot;
  switch (o.grid) {
    case 1: radpot = 30; sphpot = 110; break;
    case 2: radpot = 40; sphpot = 170; break;
    case 3: radpot = 60; sphpot = 302; break;
    case 4: radpot = 75; sphpot = 434; break;
    case 5: break;
    default: throw std::invalid_argument("IBSI: grid must be 1..5");
  }
  rep << " Radial points:" << I(radpot, 5) << "    Angular points:" << I(sphpot, 5) << "   Total:" << I(radpot * sphpot, 10)
      << " per center\n";
  const Eigen::MatrixXd dg = atom_pair_dg(w, igm, list, list, radpot, sphpot, o.radcut, o.nthreads);
  auto pos = [&](int i) { return w.atoms[static_cast<size_t>(i)].xyz_bohr; };
  auto adist = [&](int i, int j) {
    const Vec3 a = pos(i), b = pos(j);
    return std::sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2]));
  };
  IbsiResult res;
  res.dg_pair = dg;
  res.ibsi = Eigen::MatrixXd::Zero(nl, nl);
  rep << " \n Note: \"Dist\" is distance between the two atoms in Angstrom, Int(dg_pair) is the integral in the numerator "
         "of the IBSI formule (atomic pair delta-g index)\n \n";
  for (int it = 0; it < nl; ++it)
    for (int jt = it + 1; jt < nl; ++jt) {
      const int ia = list[static_cast<size_t>(it)] - 1, ja = list[static_cast<size_t>(jt)] - 1;
      const double dist = adist(ia, ja) * kB2A;
      if (dist > o.dist_threshold) continue;
      res.ibsi(it, jt) = dg(it, jt) / (dist * dist) / refval;
      rep << I(ia + 1, 5) << lab(w, ia) << I(ja + 1, 5) << lab(w, ja) << "  Dist:" << F(dist, 8, 4)
          << "   Int(dg_pair):" << F(dg(it, jt), 8, 5) << "   IBSI:" << F(res.ibsi(it, jt), 8, 5) << "\n";
    }
  if (o.fragment1 && o.fragment2) {
    if (nl == n) {
      double t = 0;
      for (int a : *o.fragment1)
        for (int b : *o.fragment2) t = t + res.ibsi(a - 1, b - 1);
      res.fragment_ibsi = t;
      rep << " \n The total IBSI between fragments 1 and 2:" << F(t, 10, 5) << "\n";
    } else {
      rep << " \n Note: IBSI between the two defined fragments is not shown because the range of the atoms to be taken "
             "into account is not all atoms\n";
    }
  }
  res.report = rep.str();
  return res;
}

// ============================================================================================ AOM (15 -> 3)
namespace {
// showmatgau(mat, "", 1, "f14.8", fid): lower triangle in frames of 5 columns
std::string showmat_lower(const Eigen::MatrixXd& m) {
  return detail::showmatgau(m, "", 1, "f14.8");
}
}  // namespace

AomResult atomic_overlap_matrices(const Wavefunction& w, const FuzzyBondOptions& o) {
  const int radpot = o.radpot > 0 ? o.radpot : 45, sphpot = o.sphpot > 0 ? o.sphpot : 170;
  std::ostringstream rep;
  AomData d = compute_aom(w, radpot, sphpot, o.radcut, rep, o.nthreads, o.pbc_spacing > 0 ? o.pbc_spacing : 0.2);
  AomResult r;
  const int wt = wfntype(w), n = w.natoms();
  r.spin_resolved = wt == 1 || wt == 4;
  r.aom = d.aom;
  r.aom_beta = d.aomb;
  r.sum = d.aomsum;
  r.sum_beta = d.aomsumb;
  r.error = d.aom_error;
  r.error_beta = d.aom_error_beta;
  std::ostringstream f;
  auto title = [&](const char* pre, int i) { return std::string(pre) + I(i + 1, 6) + lab(w, i) + "\n"; };
  if (!r.spin_resolved) {
    for (int i = 0; i < n; ++i) f << title("Atomic overlap matrix of", i) << showmat_lower(d.aom[static_cast<size_t>(i)]) << " \n";
    f << "Sum of atomic overlap matrices\n" << showmat_lower(d.aomsum);
  } else {
    for (int i = 0; i < n; ++i) {
      f << title("Alpha part of atomic overlap matrix of", i) << showmat_lower(d.aom[static_cast<size_t>(i)]);
      if (d.nmatsizeb > 0) f << title("Beta part of atomic overlap matrix of", i) << showmat_lower(d.aomb[static_cast<size_t>(i)]);
      f << " \n";
    }
    f << "Sum of alpha part of atomic overlap matrices\n" << showmat_lower(d.aomsum);
    f << "Sum of beta part of atomic overlap matrices\n" << showmat_lower(d.aomsumb);
  }
  rep << " Exporting AOM.txt in current folder...\n Done, atomic overlap matrices have been exported to AOM.txt in current folder\n";
  r.file_text = f.str();
  r.report = rep.str();
  return r;
}

// ============================================================================================ BOD / NAdO
namespace {
// readmatgau(semi=1, "f14.8", skipcol=6, ncol=5, nspace=1) from the line after `title` (title line itself skipped)
Eigen::MatrixXd readmatgau_lower(std::istream& in, int nsz) {
  Eigen::MatrixXd m = Eigen::MatrixXd::Zero(nsz, nsz);
  std::string line;
  const int nf = static_cast<int>(std::ceil(nsz / static_cast<float>(5)));
  for (int i = 1; i <= nf; ++i) {
    const int ns = (i - 1) * 5 + 1, ne = i != nf ? i * 5 : nsz;
    std::getline(in, line);  // column header
    for (int k = 1; k <= nsz; ++k) {
      if (ns > k) continue;
      if (!std::getline(in, line)) throw std::runtime_error("unexpected end of matrix file");
      size_t pos = 6;
      for (int j = ns; j <= ne; ++j) {
        if (j > k) continue;
        if (line.size() < pos + 14) throw std::runtime_error("short matrix line: " + line);
        m(k - 1, j - 1) = std::stod(line.substr(pos, 14));
        pos += 14;
      }
    }
  }
  Eigen::MatrixXd t = m + Eigen::MatrixXd(m.transpose());
  for (int i = 0; i < nsz; ++i) t(i, i) = t(i, i) / 2.0;
  return t;
}

bool locate(std::istream& in, const std::string& label) {  // loclabel (rewinds first); positions after the label line
  in.clear();
  in.seekg(0);
  std::string line;
  while (std::getline(in, line))
    if (line.find(label) != std::string::npos) return true;
  return false;
}

Eigen::MatrixXd matmul(const Eigen::MatrixXd& A, const Eigen::MatrixXd& B) {
  Eigen::MatrixXd C(A.rows(), B.cols());
  for (Eigen::Index i = 0; i < A.rows(); ++i)
    for (Eigen::Index j = 0; j < B.cols(); ++j) {
      double s = 0;
      for (Eigen::Index k = 0; k < A.cols(); ++k) s = s + A(i, k) * B(k, j);
      C(i, j) = s;
    }
  return C;
}
}  // namespace

Eigen::MatrixXd read_overlap_matrix(const std::string& path, const std::string& title, int size) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("cannot open " + path);
  if (!locate(in, title)) throw std::runtime_error("cannot find \"" + title + "\" in " + path);
  return readmatgau_lower(in, size);
}

BodResult bod_nado(const Wavefunction& w, const BodOptions& o) {
  const int wt = wfntype(w), nmo = w.nmo();
  if (wt >= 2) throw std::invalid_argument("Error: Only restricted and unresticted single-determinant wavefunction are supported!");
  if (!w.basis) throw std::invalid_argument("Error: The input file does not contain basis function information!");
  if (o.energy_mode < 0 || o.energy_mode > 2) throw std::invalid_argument("BOD: energy mode must be 0, 1 or 2");
  if (o.energy_mode == 2 && o.fock_file.empty()) throw std::invalid_argument("BOD: energy mode 2 requires a Fock matrix file");
  const int nbasis = w.basis->nbasis();
  // getHOMOidx
  int idxHOMO = 0, idxHOMOb = 0;
  if (wt == 0) {
    for (idxHOMO = nmo; idxHOMO >= 1; --idxHOMO)
      if (std::lround(w.occ[static_cast<size_t>(idxHOMO - 1)]) == 2) break;
  } else {
    double ea = -1e20, eb = -1e20;
    for (int i = 1; i <= nmo; ++i) {
      if (std::lround(w.occ[static_cast<size_t>(i - 1)]) == 0) continue;
      if (w.spin[static_cast<size_t>(i - 1)] == Spin::Alpha) {
        if (w.energy[static_cast<size_t>(i - 1)] >= ea) {
          idxHOMO = i;
          ea = w.energy[static_cast<size_t>(i - 1)];
        }
      } else if (w.spin[static_cast<size_t>(i - 1)] == Spin::Beta) {
        if (w.energy[static_cast<size_t>(i - 1)] >= eb) {
          idxHOMOb = i;
          eb = w.energy[static_cast<size_t>(i - 1)];
        }
      }
    }
  }
  const int nborb = wt == 1 ? idxHOMOb - nbasis : 0;
  std::ostringstream rep;
  const std::string file = !o.file.empty() ? o.file : (o.mode == 2 ? "BOM.txt" : o.mode == 4 ? "FOM.txt" : "AOM.txt");
  std::ifstream in(file);
  if (!in) throw std::runtime_error("cannot open " + file);
  Eigen::MatrixXd M1, M2, M1b, M2b;
  auto atomlab = [&](int i) { return I(i, 6) + "(" + A2(w.atoms.at(static_cast<size_t>(i - 1)).symbol) + ")"; };
  auto need = [&](const std::string& t, int sz) {
    if (!locate(in, t)) throw std::runtime_error("cannot find \"" + t + "\" in " + file);
    return readmatgau_lower(in, sz);
  };
  if (o.mode == 1 || o.mode == 2) {
    const int c[2] = {o.center1, o.center2};
    Eigen::MatrixXd* A[2] = {&M1, &M2};
    Eigen::MatrixXd* Bm[2] = {&M1b, &M2b};
    for (int t = 0; t < 2; ++t) {
      if (o.mode == 1 && (c[t] < 1 || c[t] > w.natoms())) throw std::invalid_argument("BOD: atom index out of range");
      const std::string base = o.mode == 1 ? "atomic overlap matrix of" + atomlab(c[t]) : "orbital overlap matrix of basin" + I(c[t], 6);
      if (wt == 0) {
        *A[t] = need(o.mode == 1 ? "Atomic overlap matrix of" + atomlab(c[t]) : "Orbital overlap matrix of basin" + I(c[t], 6), idxHOMO);
      } else {
        *A[t] = need("Alpha part of " + base, idxHOMO);
        *Bm[t] = need("Beta part of " + base, nborb);
      }
    }
    rep << (o.mode == 1 ? " AOMs of the two atoms have been successfully loaded\n" : " BOMs of the two basins have been successfully loaded\n");
  } else if (o.mode == 3) {
    M1 = M2 = Eigen::MatrixXd::Zero(idxHOMO, idxHOMO);
    if (wt == 1) M1b = M2b = Eigen::MatrixXd::Zero(nborb, nborb);
    for (int t = 0; t < 2; ++t)
      for (int a : (t == 0 ? o.fragment1 : o.fragment2)) {
        if (a < 1 || a > w.natoms()) throw std::invalid_argument("BOD: atom index out of range");
        rep << " Loading atomic overlap matrix of" << atomlab(a) << "\n";
        Eigen::MatrixXd& F1 = t == 0 ? M1 : M2;
        if (wt == 0) {
          F1 = F1 + need("Atomic overlap matrix of" + atomlab(a), idxHOMO);
        } else {
          Eigen::MatrixXd& F1b = t == 0 ? M1b : M2b;
          F1 = F1 + need("Alpha part of atomic overlap matrix of" + atomlab(a), idxHOMO);
          F1b = F1b + need("Beta part of atomic overlap matrix of" + atomlab(a), nborb);
        }
      }
    rep << " Fragment overlap matrices have been successfully constructed!\n";
  } else if (o.mode == 4) {
    std::string line;
    std::getline(in, line);  // readmatgau skips the title line
    in.seekg(0);
    auto next = [&](int sz, bool skip) {
      if (skip) std::getline(in, line);  // read(10,*)
      std::getline(in, line);           // title line skipped by readmatgau
      return readmatgau_lower(in, sz);
    };
    if (wt == 0) {
      M1 = next(idxHOMO, false);
      M2 = next(idxHOMO, true);
    } else {
      M1 = next(idxHOMO, false);
      M1b = next(nborb, true);
      M2 = next(idxHOMO, true);
      M2b = next(nborb, true);
    }
    rep << " Loading finished\n";
  } else {
    throw std::invalid_argument("BOD: mode must be 1..4");
  }
  rep << " \n Generating natural adaptive orbitals (NAdOs)...\n";
  BodResult r;
  auto nado = [&](const Eigen::MatrixXd& A, const Eigen::MatrixXd& B, int first, int nsz, Eigen::VectorXd& ev, Eigen::MatrixXd& coef) {
    Eigen::MatrixXd bod = matmul(A, B) + matmul(B, A);
    std::vector<double> a(static_cast<size_t>(nsz) * static_cast<size_t>(nsz)), e(static_cast<size_t>(nsz));
    for (int i = 0; i < nsz; ++i)
      for (int j = 0; j < nsz; ++j) a[static_cast<size_t>(i + nsz * j)] = bod(i, j);
    LAPACKE_dsyev(102, 'V', 'U', nsz, a.data(), nsz, e.data());
    // CObas(:,1:n) = matmul(CObas(:,1:n), eigvec); then reverse orbital order (invarrr8 on eigenvalues)
    coef = Eigen::MatrixXd::Zero(nsz, nbasis);
    for (int k = 0; k < nsz; ++k)
      for (int b = 0; b < nbasis; ++b) {
        double s = 0;
        for (int m = 0; m < nsz; ++m) s = s + w.basis_coef(first + m, b) * a[static_cast<size_t>(m + nsz * k)];
        coef(nsz - 1 - k, b) = s;
      }
    ev.resize(nsz);
    for (int k = 0; k < nsz; ++k) ev[k] = e[static_cast<size_t>(nsz - 1 - k)];
  };
  auto print = [&](const char* head, const Eigen::VectorXd& v) {
    double s = 0;
    for (Eigen::Index i = 0; i < v.size(); ++i) s = s + v[i];
    rep << head << F(s, 10, 5) << " )\n";
    for (Eigen::Index i = 0; i < v.size(); ++i) {
      rep << F(v[i], 10, 5);
      if ((i + 1) % 7 == 0 || i + 1 == v.size()) rep << "\n";
    }
  };
  Eigen::VectorXd ev;
  nado(M1, M2, 0, idxHOMO, ev, r.nado_coef);
  if (wt == 0) {
    double s = 0;
    for (Eigen::Index i = 0; i < ev.size(); ++i) s = s + ev[i];
    r.eigenvalues = ev * 2;
    rep << " Eigenvalues of NAdOs: (sum=" << F(2 * s, 10, 5) << " )\n";
    for (Eigen::Index i = 0; i < ev.size(); ++i) {
      rep << F(ev[i] * 2, 10, 5);
      if ((i + 1) % 7 == 0 || i + 1 == ev.size()) rep << "\n";
    }
  } else {
    r.eigenvalues = ev;
    print(" Eigenvalues of alpha NAdOs: (sum=", ev);
    nado(M1b, M2b, nbasis, nborb, r.eigenvalues_beta, r.nado_coef_beta);
    print(" Eigenvalues of beta NAdOs: (sum=", r.eigenvalues_beta);
  }
  rep << " \n";
  r.energy = Eigen::VectorXd::Zero(idxHOMO);
  if (wt == 1) r.energy_beta = Eigen::VectorXd::Zero(nborb);
  if (o.energy_mode == 0) {
    rep << " Note: Energies of NAdOs are not generated, they are simply set to zero\n";
  } else {
    rep << " Generating energies for NAdOs...\n";
    std::string note;
    const FockMatrices f = o.energy_mode == 1 ? fock_from_orbitals(w, &note) : load_fock_file(w, o.fock_file, &note);
    auto evaluate = [](const Eigen::MatrixXd& coef, const Eigen::MatrixXd& fock) {
      Eigen::VectorXd e(coef.rows());
      for (Eigen::Index i = 0; i < coef.rows(); ++i) {
        double s = 0;
        for (Eigen::Index a = 0; a < coef.cols(); ++a)
          for (Eigen::Index b = 0; b < coef.cols(); ++b) s = s + coef(i, a) * fock(a, b) * coef(i, b);
        e[i] = s;
      }
      return e;
    };
    r.energy = evaluate(r.nado_coef, f.alpha);
    if (wt == 1) r.energy_beta = evaluate(r.nado_coef_beta, f.beta);
    rep << " Done!\n";
  }

  Wavefunction out = w;
  out.declared_electrons.reset();
  for (int i = 0; i < idxHOMO; ++i) {
    out.basis_coef.row(i) = r.nado_coef.row(i);
    out.occ[static_cast<size_t>(i)] = (wt == 0 ? 2.0 : 1.0) * ev[static_cast<size_t>(i)];
    out.energy[static_cast<size_t>(i)] = r.energy[static_cast<size_t>(i)];
  }
  if (wt == 1) {
    for (int i = 0; i < nborb; ++i) {
      out.basis_coef.row(nbasis + i) = r.nado_coef_beta.row(i);
      out.occ[static_cast<size_t>(nbasis + i)] = r.eigenvalues_beta[static_cast<size_t>(i)];
      out.energy[static_cast<size_t>(nbasis + i)] = r.energy_beta[static_cast<size_t>(i)];
    }
  }
  r.mwfn_file = mwfn_text(out, 0);
  const std::string outname = o.output_file.empty() ? "NAdOs.mwfn" : o.output_file;
  rep << "\n All NAdO orbitals has been exported to " << outname << " in current folder\n";
  rep << " In this file, original occupied orbitals have been replaced with NAdOs, occupation numbers correspond to eigenvalues, while the unoccupied orbitals are still the original ones\n";
  r.report = rep.str();
  return r;
}

}  // namespace openmtf

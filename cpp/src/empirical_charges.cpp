// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Structure-only atomic charges of population menu 7, isolated systems (population.f90):
//   17 EEM: EEM, genEEMparm, calcEEM_core
//   19 Gasteiger (PEOE): gasteiger
//   24 QEq / QEq^HF / Gaussian OldQEq (option 1) and EQEq (option 3): QEq, genQEqparm, genEQeqparm, calcQEq_core,
//      calcEQeq_core, J_slater_ns (with util.f90 lnfact)
// shared: solve_QEq_system, qeq_solve_reduced_pd, qeq_solve_indef_qp, qeq_project_box_simplex; connectivity from
// sub.f90 genconnmat (bondcrit = 1.15, CSD covalent radii).
#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <Eigen/Dense>

#include "openmtf/matrix_analysis.hpp"
#include "openmtf/tables.hpp"

#include "fortran_fmt.hpp"

extern "C" int LAPACKE_dgesv(int layout, int n, int nrhs, double* a, int lda, int* ipiv, double* b, int ldb);
extern "C" int LAPACKE_dpotrf(int layout, char uplo, int n, double* a, int lda);
extern "C" int LAPACKE_dpotrs(int layout, char uplo, int n, int nrhs, const double* a, int lda, double* b, int ldb);

namespace openmtf {
namespace {

constexpr double kB2A = 0.529177210903;      // define.f90 b2a
constexpr double kAu2eV = 27.2113838;        // define.f90 au2eV
constexpr double kAu2Debye = 2.5417462;      // define.f90 au2debye
constexpr double kBondcrit = 1.15;           // define.f90 bondcrit
constexpr int kNelesupp = 150;

std::string F(double x, int w, int d) { return detail::fmt_F(x, w, d); }
std::string I(long v, int w) {
  std::string s = std::to_string(v);
  if (s.size() > static_cast<size_t>(w)) return std::string(static_cast<size_t>(w), '*');
  return std::string(static_cast<size_t>(w) - s.size(), ' ') + s;
}
std::string A2(const std::string& s) { return s.size() >= 2 ? s.substr(0, 2) : s + std::string(2 - s.size(), ' '); }

using Mat = Eigen::MatrixXd;  // column-major, Mat(i,j) = Fortran (i+1,j+1)
using Vec = Eigen::VectorXd;

double sq(double x) { return x * x; }

double atomdist(const Wavefunction& w, int i, int j) {
  const Vec3& a = w.atoms[static_cast<size_t>(i)].xyz_bohr;
  const Vec3& b = w.atoms[static_cast<size_t>(j)].xyz_bohr;
  return std::sqrt(sq(a[0] - b[0]) + sq(a[1] - b[1]) + sq(a[2] - b[2]));
}

// genconnmat(infomode=1, iallowPBC=1), isolated systems
std::vector<std::vector<int>> genconnmat(const Wavefunction& w, std::ostringstream& rep) {
  static const std::vector<double> covr = [] {
    std::vector<double> v;
    for (const auto& row : data_table("element_covr")) v.push_back(row.at(1) / kB2A);  // covr=covr/b2a (Multiwfn.f90:195)
    return v;
  }();
  rep << " Generating bonding relationship...\n";
  rep << " Note: If distance between two atoms is smaller than sum of their covalent radii multiplied by " << F(kBondcrit, 5, 3)
      << ", then they are regarded as bonded\n";
  const int n = w.natoms();
  std::vector<std::vector<int>> c(static_cast<size_t>(n), std::vector<int>(static_cast<size_t>(n), 0));
  for (int i = 0; i < n; ++i) {
    const double ci = covr.at(static_cast<size_t>(w.atoms[static_cast<size_t>(i)].Z));
    for (int j = i + 1; j < n; ++j) {
      const double cj = covr.at(static_cast<size_t>(w.atoms[static_cast<size_t>(j)].Z));
      if (atomdist(w, i, j) < kBondcrit * (ci + cj)) c[static_cast<size_t>(i)][static_cast<size_t>(j)] = 1;
      c[static_cast<size_t>(j)][static_cast<size_t>(i)] = c[static_cast<size_t>(i)][static_cast<size_t>(j)];
    }
  }
  return c;
}

double default_net_charge(const Wavefunction& w, const ChargeOptions& o) {
  if (o.net_charge) return *o.net_charge;
  const double nelec = w.n_electrons();
  if (nelec > 0) {
    double s = 0;
    for (const auto& a : w.atoms) s += a.nuclear_charge;
    const double t = s - nelec;
    if (std::abs(t - std::nearbyint(t)) < 1e-3) return std::nearbyint(t);
    return t;
  }
  return 0.0;
}

// ------------------------------------------------------------------------------------------- linear-algebra helpers
Vec matvec(const Mat& A, const Vec& x) {  // Fortran matmul(A,x)
  Vec y(A.rows());
  for (Eigen::Index i = 0; i < A.rows(); ++i) {
    double s = 0;
    for (Eigen::Index j = 0; j < A.cols(); ++j) s = s + A(i, j) * x[j];
    y[i] = s;
  }
  return y;
}
double dotv(const Vec& a, const Vec& b) {
  double s = 0;
  for (Eigen::Index i = 0; i < a.size(); ++i) s = s + a[i] * b[i];
  return s;
}
double rowdot(const Mat& J, int i, const Vec& q) {  // dot_product(Jmat(i,:),qarr(:))
  double s = 0;
  for (Eigen::Index j = 0; j < J.cols(); ++j) s = s + J(i, j) * q[j];
  return s;
}

// qeq_project_box_simplex
void project_box_simplex(const Vec& zin, const Vec& l, const Vec& u, double qtot, Vec& qout, double& mu) {
  const int n = static_cast<int>(zin.size());
  qout.resize(n);
  mu = 0;
  double mulo = (zin - u).minCoeff() - 1.0, muhi = (zin - l).maxCoeff() + 1.0;
  mu = 0.5 * (mulo + muhi);
  for (int it = 1; it <= 100; ++it) {
    double s = 0;
    int nact = 0;
    for (int i = 0; i < n; ++i) {
      const double qi = zin[i] - mu;
      if (qi <= l[i])
        qout[i] = l[i];
      else if (qi >= u[i])
        qout[i] = u[i];
      else {
        qout[i] = qi;
        ++nact;
      }
      s = s + qout[i];
    }
    if (std::abs(s - qtot) <= 1e-14 * std::max(1.0, std::abs(qtot))) break;
    if (s > qtot)
      mulo = mu;
    else
      muhi = mu;
    if (muhi - mulo <= 1e-14 * std::max(1.0, std::abs(mu))) break;
    if (nact > 0) {
      const double munew = mu + (s - qtot) / nact;
      mu = (munew > mulo && munew < muhi) ? munew : 0.5 * (mulo + muhi);
    } else {
      mu = 0.5 * (mulo + muhi);
    }
  }
}

// qeq_solve_reduced_pd
bool solve_reduced_pd(const Mat& J, const Vec& g, double qtot, Vec& qsub) {
  const int nf = static_cast<int>(g.size());
  qsub = Vec::Zero(nf);
  if (nf == 1) {
    qsub[0] = qtot;
    return true;
  }
  const int m = nf - 1;
  Vec u = Vec::Ones(nf);
  u[0] = 1.0 + std::sqrt(static_cast<double>(nf));
  const double beta = 1.0 / (static_cast<double>(nf) + std::sqrt(static_cast<double>(nf)));
  const Vec p = beta * matvec(J, u);
  const double alpha = 0.5 * beta * dotv(u, p);
  const Vec wv = p - alpha * u;
  Mat H = Mat::Zero(m, m);
  for (int j = 0; j < m; ++j)
    for (int i = 0; i <= j; ++i) H(i, j) = J(i + 1, j + 1) - wv[i + 1] - wv[j + 1];
  if (LAPACKE_dpotrf(102, 'U', m, H.data(), m) != 0) return false;
  double mindiag = H(0, 0);
  for (int i = 1; i < m; ++i)
    if (H(i, i) < mindiag) mindiag = H(i, i);
  if (mindiag < 1e-6) return false;
  const double qmean = qtot / nf;
  Vec rows(nf);
  for (int i = 0; i < nf; ++i) {
    double s = 0;
    for (int j = 0; j < nf; ++j) s = s + J(i, j);
    rows[i] = s;
  }
  const Vec g0 = g + qmean * rows;
  double s = beta * dotv(u, g0);
  Vec y(m);
  for (int i = 0; i < m; ++i) y[i] = -(g0[i + 1] - s);
  if (LAPACKE_dpotrs(102, 'U', m, 1, H.data(), m, y.data(), m) != 0) return false;
  s = beta * y.sum();
  qsub[0] = qmean - s * u[0];
  for (int i = 0; i < m; ++i) qsub[i + 1] = qmean + y[i] - s;
  return true;
}

// qeq_solve_indef_qp
void solve_indef_qp(const Mat& J, const Vec& chi, const Vec& l, const Vec& u, double qtot, Vec& qarr, double& chieq,
                    std::vector<int>& clamped) {
  const int n = static_cast<int>(chi.size());
  const double btol = 1e-9;
  double mu = 0;
  Vec q, qproj, qnew, qtmp;
  project_box_simplex(Vec::Zero(n), l, u, qtot, q, mu);
  Vec g = chi + matvec(J, q);
  const double L_est = std::max(J.cwiseAbs().maxCoeff(), 1.0);
  double alpha = 1.0 / L_est;
  std::vector<char> prev_free(static_cast<size_t>(n), 0), is_free(static_cast<size_t>(n), 0);
  int same_act = 0;
  chieq = 0;
  const int maxit = std::max(500, 4 * n);
  for (int it = 1; it <= maxit; ++it) {
    int nfree = 0, nlo = 0, nhi = 0;
    double chi_lo = -1e99, chi_hi = 1e99;
    std::vector<int> freeidx;
    std::fill(is_free.begin(), is_free.end(), 0);
    for (int i = 0; i < n; ++i) {
      if (u[i] - l[i] <= btol) {
      } else if (q[i] <= l[i] + btol) {
        ++nlo;
        if (g[i] < chi_hi) chi_hi = g[i];
      } else if (q[i] >= u[i] - btol) {
        ++nhi;
        if (g[i] > chi_lo) chi_lo = g[i];
      } else {
        is_free[static_cast<size_t>(i)] = 1;
        ++nfree;
        freeidx.push_back(i);
      }
    }
    if (nfree > 0) {
      chieq = 0;
      for (int i = 0; i < nfree; ++i) chieq = chieq + g[freeidx[static_cast<size_t>(i)]];
      chieq = chieq / nfree;
    } else if (nlo > 0 && nhi > 0) {
      chieq = 0.5 * (chi_lo + chi_hi);
    } else {
      chieq = g.sum() / n;
    }
    double kkt = 0;
    for (int i = 0; i < n; ++i) {
      if (u[i] - l[i] <= btol) continue;
      double e;
      if (is_free[static_cast<size_t>(i)])
        e = std::abs(g[i] - chieq);
      else if (q[i] <= l[i] + btol)
        e = std::max(0.0, chieq - g[i]);
      else
        e = std::max(0.0, g[i] - chieq);
      if (e > kkt) kkt = e;
    }
    if (kkt < 1e-10) break;
    if (is_free == prev_free) {
      ++same_act;
    } else {
      same_act = 0;
      prev_free = is_free;
    }
    if (same_act >= 2 && nfree >= 2) {
      Mat Jsub(nfree, nfree);
      Vec gsub(nfree), qsub, dq(nfree);
      double qfixedsum = 0;
      for (int i = 0; i < n; ++i)
        if (!is_free[static_cast<size_t>(i)]) qfixedsum = qfixedsum + q[i];
      for (int i = 0; i < nfree; ++i) {
        const int fi = freeidx[static_cast<size_t>(i)];
        gsub[i] = chi[fi];
        for (int j = 0; j < n; ++j)
          if (!is_free[static_cast<size_t>(j)]) gsub[i] = gsub[i] + J(fi, j) * q[j];
        for (int j = 0; j < nfree; ++j) Jsub(i, j) = J(fi, freeidx[static_cast<size_t>(j)]);
      }
      if (solve_reduced_pd(Jsub, gsub, qtot - qfixedsum, qsub)) {
        for (int i = 0; i < nfree; ++i) dq[i] = qsub[i] - q[freeidx[static_cast<size_t>(i)]];
        double tnew = 1.0;
        for (int i = 0; i < nfree; ++i) {
          const int j = freeidx[static_cast<size_t>(i)];
          if (dq[i] > 1e-15) tnew = std::min(tnew, (u[j] - q[j]) / dq[i]);
          if (dq[i] < -1e-15) tnew = std::min(tnew, (l[j] - q[j]) / dq[i]);
        }
        tnew = std::max(0.0, std::min(1.0, tnew));
        if (tnew > 1e-12) {
          for (int i = 0; i < nfree; ++i) {
            const int j = freeidx[static_cast<size_t>(i)];
            q[j] = std::min(std::max(q[j] + tnew * dq[i], l[j]), u[j]);
          }
          qtmp = q;
          project_box_simplex(qtmp, l, u, qtot, q, mu);
          g = chi + matvec(J, q);
          same_act = 0;
          continue;
        }
      }
    }
    qtmp = q - alpha * g;
    project_box_simplex(qtmp, l, u, qtot, qproj, mu);
    Vec d = qproj - q;
    if (d.cwiseAbs().maxCoeff() < 1e-14) {
      qtmp = q - g;
      project_box_simplex(qtmp, l, u, qtot, qproj, mu);
      d = qproj - q;
      if (d.cwiseAbs().maxCoeff() < 1e-14) break;
    }
    const Vec Jd = matvec(J, d);
    const double gd = dotv(g, d), dJd = dotv(d, Jd);
    double tmax = 1e30;
    for (int i = 0; i < n; ++i) {
      if (d[i] > 1e-15) tmax = std::min(tmax, (u[i] - q[i]) / d[i]);
      if (d[i] < -1e-15) tmax = std::min(tmax, (l[i] - q[i]) / d[i]);
    }
    tmax = std::max(1.0, tmax);
    const double t = dJd <= 1e-14 * dotv(d, d) ? tmax : std::min(tmax, -gd / dJd);
    qnew = Vec(n);
    for (int i = 0; i < n; ++i) qnew[i] = std::min(std::max(q[i] + t * d[i], l[i]), u[i]);
    Vec gnew;
    if (it % 20 == 0 || std::abs(t - tmax) < 1e-12) {
      qtmp = qnew;
      project_box_simplex(qtmp, l, u, qtot, qnew, mu);
      gnew = chi + matvec(J, qnew);
    } else {
      gnew = g + t * Jd;
    }
    const Vec svec = qnew - q, yvec = gnew - g;
    const double ss = dotv(svec, svec), sy = dotv(svec, yvec);
    if (sy > 1e-14 * ss)
      alpha = std::min(std::max(ss / sy, 1e-6), 1e4);
    else
      alpha = std::min(std::max(alpha * 2.0, 1.0 / L_est), 1e4);
    q = qnew;
    g = gnew;
  }
  project_box_simplex(q, l, u, qtot, qarr, mu);
  clamped.assign(static_cast<size_t>(n), 0);
  for (int i = 0; i < n; ++i)
    if (u[i] - l[i] > btol && (qarr[i] <= l[i] + btol || qarr[i] >= u[i] - btol)) clamped[static_cast<size_t>(i)] = 1;
}

// solve_QEq_system; returns LAPACK info (0 = success)
int solve_qeq_system(const Mat& J, const Vec& chi, const Vec& qmin, const Vec& qmax, double chgnet, int ichgbound,
                     Vec& qarr, double& chieq, std::vector<int>& clamped) {
  const int n = static_cast<int>(chi.size());
  const double btol = 1e-9;
  clamped.assign(static_cast<size_t>(n), 0);
  std::vector<int> btype(static_cast<size_t>(n), 0);
  qarr = Vec::Zero(n);
  chieq = 0;
  if (n == 1) {
    qarr[0] = chgnet;
    chieq = chi[0] + J(0, 0) * qarr[0];
    if (ichgbound == 1 && qmax[0] - qmin[0] > btol)
      if (qarr[0] <= qmin[0] + btol || qarr[0] >= qmax[0] - btol) clamped[0] = 1;
    return 0;
  }
  if (ichgbound == 1) {
    Vec qs;
    const bool pd = solve_reduced_pd(J, chi, chgnet, qs);
    if (!pd) {
      solve_indef_qp(J, chi, qmin, qmax, chgnet, qarr, chieq, clamped);
      return 0;
    }
    qarr = qs;
    bool inb = true;
    for (int i = 0; i < n; ++i)
      if (!(qarr[i] >= qmin[i] - btol && qarr[i] <= qmax[i] + btol)) inb = false;
    if (inb) {
      const Vec t = chi + matvec(J, qarr);
      chieq = t.sum() / n;
      return 0;
    }
    qarr = Vec::Zero(n);
  }
  const int maxas = std::max(20, 4 * n);
  for (int ias = 1; ias <= maxas; ++ias) {
    std::vector<int> freeidx;
    double qfixedsum = 0;
    for (int i = 0; i < n; ++i) {
      if (!clamped[static_cast<size_t>(i)])
        freeidx.push_back(i);
      else
        qfixedsum = qfixedsum + qarr[i];
    }
    const int nfree = static_cast<int>(freeidx.size());
    if (nfree == 0) {
      double chi_lo = -1e99, chi_hi = 1e99;
      int nlo = 0, nhi = 0;
      for (int i = 0; i < n; ++i) {
        const double chii = chi[i] + rowdot(J, i, qarr);
        if (btype[static_cast<size_t>(i)] == -1) {
          ++nlo;
          if (chii < chi_hi) chi_hi = chii;
        } else if (btype[static_cast<size_t>(i)] == 1) {
          ++nhi;
          if (chii > chi_lo) chi_lo = chii;
        }
      }
      if (nlo > 0 && nhi > 0) {
        chieq = 0.5 * (chi_lo + chi_hi);
      } else {
        chieq = 0;
        for (int i = 0; i < n; ++i) chieq = chieq + chi[i] + rowdot(J, i, qarr);
        chieq = chieq / n;
      }
    } else {
      const int nd = nfree + 1;
      Mat A = Mat::Zero(nd, nd);
      Vec rhs = Vec::Zero(nd);
      for (int uu = 0; uu < nfree; ++uu) {
        const int i = freeidx[static_cast<size_t>(uu)];
        for (int v = 0; v < nfree; ++v) A(uu, v) = J(i, freeidx[static_cast<size_t>(v)]);
        A(uu, nd - 1) = -1.0;
        A(nd - 1, uu) = 1.0;
        rhs[uu] = -chi[i];
        for (int j = 0; j < n; ++j)
          if (clamped[static_cast<size_t>(j)]) rhs[uu] = rhs[uu] - J(i, j) * qarr[j];
      }
      rhs[nd - 1] = chgnet - qfixedsum;
      std::vector<int> ipiv(static_cast<size_t>(nd));
      const int info = LAPACKE_dgesv(102, nd, 1, A.data(), nd, ipiv.data(), rhs.data(), nd);
      if (info != 0) return info;
      for (int uu = 0; uu < nfree; ++uu) qarr[freeidx[static_cast<size_t>(uu)]] = rhs[uu];
      chieq = rhs[nd - 1];
      if (ichgbound == 0) break;
      int iworst = -1;
      double maxviol = btol;
      for (int uu = 0; uu < nfree; ++uu) {
        const int i = freeidx[static_cast<size_t>(uu)];
        if (qarr[i] < qmin[i] - maxviol) {
          maxviol = qmin[i] - qarr[i];
          iworst = i;
        } else if (qarr[i] > qmax[i] + maxviol) {
          maxviol = qarr[i] - qmax[i];
          iworst = i;
        }
      }
      if (iworst >= 0) {
        clamped[static_cast<size_t>(iworst)] = 1;
        if (qarr[iworst] < qmin[iworst]) {
          qarr[iworst] = qmin[iworst];
          btype[static_cast<size_t>(iworst)] = -1;
        } else {
          qarr[iworst] = qmax[iworst];
          btype[static_cast<size_t>(iworst)] = 1;
        }
        continue;
      }
    }
    int irel = -1;
    double maxkkt = 1e-7;
    for (int i = 0; i < n; ++i) {
      if (!clamped[static_cast<size_t>(i)]) continue;
      const double chii = chi[i] + rowdot(J, i, qarr);
      double v = 0;
      if (btype[static_cast<size_t>(i)] == -1)
        v = chieq - chii;
      else if (btype[static_cast<size_t>(i)] == 1)
        v = chii - chieq;
      else
        continue;
      if (v > maxkkt) {
        maxkkt = v;
        irel = i;
      }
    }
    if (irel >= 0 && ias < maxas - 2) {
      clamped[static_cast<size_t>(irel)] = 0;
      btype[static_cast<size_t>(irel)] = 0;
      continue;
    }
    break;
  }
  return 0;
}

// util.f90 lnfact
double lnfact(int k) {
  static const double tab[31] = {
      0.00000000000000000E+00, 0.00000000000000000E+00, 6.93147180559944953E-01, 1.79175946922805540E+00,
      3.17805383034794486E+00, 4.78749174278204670E+00, 6.57925121201010210E+00, 8.52516136106541467E+00,
      1.06046029027452491E+01, 1.28018274800814673E+01, 1.51044125730755141E+01, 1.75023078458738865E+01,
      1.99872144956618847E+01, 2.25521638531234210E+01, 2.51912211827386834E+01, 2.78992713838408903E+01,
      3.06718601060806719E+01, 3.35050734501368908E+01, 3.63954452080330526E+01, 3.93398841871994946E+01,
      4.23356164607534851E+01, 4.53801388984769076E+01, 4.84711813518352201E+01, 5.16066755677643769E+01,
      5.47847293981123187E+01, 5.80036052229805179E+01, 6.12617017610020085E+01, 6.45575386270063376E+01,
      6.78897431371815259E+01, 7.12570389671680005E+01, 7.46582363488301723E+01};
  if (k <= 30) return tab[std::max(0, k)];
  const double twopi = 6.28318530717958647692;
  const double x = k, invx = 1.0 / x, invx2 = invx * invx;
  return x * std::log(x) - x + 0.5 * std::log(twopi * x) +
         invx * (1.0 / 12.0 + invx2 * (-1.0 / 360.0 + invx2 * (1.0 / 1260.0 - invx2 / 1680.0)));
}

// population.f90 J_slater_ns: two-centre Coulomb integral over normalized ns STOs (Hartree)
double J_slater_ns(int nA_in, double zA_in, int nB_in, double zB_in, double R) {
  int nA, nB;
  double zA, zB;
  if (zA_in <= zB_in) {
    nA = nA_in; zA = zA_in; nB = nB_in; zB = zB_in;
  } else {
    nA = nB_in; zA = zB_in; nB = nA_in; zB = zA_in;
  }
  const int p = 2 * nA, q = 2 * nB;
  const double a = 2.0 * zA, b = 2.0 * zB, ab = a + b;
  const double loga = std::log(a), logb = std::log(b), logab = std::log(ab);
  if (R < 1e-10) {
    const double val = b / q;
    double s = 0;
    for (int k = 0; k <= p - 1; ++k) {
      const double lt = lnfact(q + k - 1) - lnfact(k) - lnfact(q) + k * loga + (q + 1) * logb - (q + k) * logab;
      s = s + (static_cast<double>(p - k) / p) * std::exp(lt);
    }
    return val - s;
  }
  const double aR = a * R;
  if (aR > 80.0) return 1.0 / R;
  const double bR = b * R, logR = std::log(R);
  double VB;
  if (bR > 80.0) {
    VB = 1.0 / R;
  } else {
    double sum_vb = 0, term = 1;
    for (int k = 0; k <= q - 1; ++k) {
      sum_vb = sum_vb + (static_cast<double>(q - k) / q) * term;
      term = term * bR / (k + 1);
    }
    VB = (1.0 - std::exp(-bR) * sum_vb) / R;
  }
  double w[31];
  for (int j = 0; j <= p - 1; ++j) w[j] = static_cast<double>((p - j) * (p - j + 1)) / (2 * p);
  const double exp_maR = std::exp(-aR);
  double I_plus = 0;
  for (int j = 0; j <= p - 1; ++j) {
    double sj = 0;
    for (int m = 0; m <= j; ++m) {
      const double lc = lnfact(q + m - 1) - lnfact(q) - lnfact(m) - lnfact(j - m) + j * loga + (q + 1) * logb -
                        (q + m) * logab + (j - m) * logR;
      sj = sj + std::exp(lc);
    }
    I_plus = I_plus + w[j] * sj;
  }
  I_plus = I_plus * exp_maR / a;
  double I_out = 0;
  if (bR <= 80.0) {
    const double exp_mbR = std::exp(-bR);
    for (int j = 0; j <= p - 1; ++j) {
      double sj = 0;
      for (int m = 0; m <= q - 1; ++m) {
        const double lc = lnfact(q - 1) - lnfact(m) - lnfact(q - 1 - m) + lnfact(m + j) - lnfact(q) - lnfact(j) +
                          j * loga + (q + 1) * logb - (m + j + 1) * logab + (q - 1 - m) * logR;
        sj = sj + std::exp(lc);
      }
      I_out = I_out + w[j] * sj;
    }
    I_out = I_out * exp_mbR / a;
  }
  const double t = (b - a) * R;
  double I_in = 0;
  for (int j = 0; j <= p - 1; ++j) {
    const double wj = w[j];
    const double log_pref = std::log(wj) - std::log(a * q) + (q + 1) * logb + j * loga + (q + j) * logR - lnfact(j) - aR;
    if (t < 1e-14) {
      I_in = I_in + std::exp(log_pref + lnfact(j) - lnfact(q + j));
    } else {
      const int l0 = std::max(0, static_cast<int>(t));
      const double log_T0 = -t + l0 * std::log(t) + lnfact(j + l0) - lnfact(q + j + l0) - lnfact(l0);
      if (log_pref + log_T0 > -700.0) {
        const double base = std::exp(log_pref + log_T0);
        double s_rel = 1, tr = 1;
        int l = l0;
        while (true) {
          l = l + 1;
          tr = tr * static_cast<double>(j + l) * t / (static_cast<double>(q + j + l) * l);
          s_rel = s_rel + tr;
          if (tr <= 1e-16 * s_rel) break;
        }
        tr = 1;
        l = l0;
        while (l > 0) {
          tr = tr * static_cast<double>(q + j + l) * l / (static_cast<double>(j + l) * t);
          s_rel = s_rel + tr;
          l = l - 1;
          if (tr <= 1e-16 * s_rel) break;
        }
        I_in = I_in + base * s_rel;
      }
    }
  }
  return VB - (I_in + I_out - I_plus) / (2.0 * R);
}

void dipole_lines(const Wavefunction& w, const Vec& q, double chgnet, std::ostringstream& rep) {
  if (!(std::abs(chgnet) < 1e-6)) return;
  double dip[3];
  for (int c = 0; c < 3; ++c) {
    double s = 0;
    for (int i = 0; i < w.natoms(); ++i) s = s + q[i] * w.atoms[static_cast<size_t>(i)].xyz_bohr[c];
    dip[c] = s;
  }
  const double dn = std::sqrt(dip[0] * dip[0] + dip[1] * dip[1] + dip[2] * dip[2]) * kAu2Debye;
  rep << " Dipole moment (X/Y/Z):" << F(dip[0] * kAu2Debye, 10, 4) << F(dip[1] * kAu2Debye, 10, 4) << F(dip[2] * kAu2Debye, 10, 4)
      << " Debye   Total:" << F(dn, 10, 4) << " Debye\n";
}

void fill_common(const Wavefunction& w, const ChargeOptions& o, ChargeResult& r, std::ostringstream& rep, bool frag_line = true) {
  const int n = w.natoms();
  r.population = Vec::Zero(n);
  r.alpha_population = Vec::Zero(n);
  r.beta_population = Vec::Zero(n);
  r.spin_population = Vec::Zero(n);
  for (int i = 0; i < n; ++i) r.population[i] = w.atoms[static_cast<size_t>(i)].nuclear_charge - r.charge[i];
  if (o.fragment) {
    double q = 0, p = 0;
    for (int a : *o.fragment) {
      q += r.charge[a - 1];
      p += r.population[a - 1];
    }
    r.fragment_charge = q;
    r.fragment_population = p;
    if (frag_line) rep << " Fragment charge:" << F(q, 14, 8) << "\n";
  }
}

// ============================================================================================ EEM
void eem_parameters(int iset, double& kappa, std::vector<std::array<double, 3>>& A, std::vector<std::array<double, 3>>& B,
                    std::ostringstream& rep) {
  A.assign(kNelesupp + 1, {-1, -1, -1});
  B.assign(kNelesupp + 1, {-1, -1, -1});
  auto s = [&](int z, int m, double a, double b) {
    A[static_cast<size_t>(z)][static_cast<size_t>(m - 1)] = a;
    B[static_cast<size_t>(z)][static_cast<size_t>(m - 1)] = b;
  };
  if (iset == 1) {
    rep << " Parameters have been set to those fitted to Mulliken charges at HF/STO-3G, see Int. J. Mol. Sci., 8, 572-582 (2007)\n";
    kappa = 0.44;
    s(1, 1, 2.396, 0.959); s(6, 1, 2.459, 0.611); s(7, 1, 2.597, 0.790); s(8, 1, 2.625, 0.858); s(16, 1, 2.407, 0.491);
    s(6, 2, 2.464, 0.565); s(7, 2, 2.554, 0.611); s(8, 2, 2.580, 0.691);
  } else if (iset == 2) {
    rep << " Parameters have been set to those fitted to MK charges at B3LYP/6-31G*, see J. Comput. Chem., 30, 1174 (2009)\n";
    kappa = 0.302;
    s(35, 1, 2.659, 1.802); s(6, 1, 2.482, 0.464); s(17, 1, 2.519, 1.450); s(9, 1, 3.577, 3.419); s(1, 1, 2.385, 0.737);
    s(7, 1, 2.595, 0.468); s(8, 1, 2.825, 0.844); s(16, 1, 2.452, 0.362); s(30, 1, 2.298, 0.420); s(6, 2, 2.464, 0.392);
    s(7, 2, 2.556, 0.377); s(8, 2, 2.789, 0.834);
  } else if (iset == 3) {
    rep << " Parameters have been set to those fitted to MK charges at HF/6-31G*, see J. Comput. Chem., 30, 1174 (2009)\n";
    kappa = 0.227;
    s(35, 1, 2.615, 1.436); s(6, 1, 2.481, 0.373); s(17, 1, 2.517, 1.043); s(9, 1, 3.991, 3.594); s(1, 1, 2.357, 0.688);
    s(7, 1, 2.585, 0.329); s(8, 1, 2.870, 0.717); s(16, 1, 2.450, 0.269); s(30, 1, 2.185, 0.375); s(6, 2, 2.475, 0.292);
    s(7, 2, 2.556, 0.288); s(8, 2, 2.757, 0.621);
  } else if (iset == 4) {
    rep << " Parameters have been set to those fitted to NPA charges at B3LYP/6-311G*, they were extracted from SI of J. "
           "Cheminform., 8, 57 (2016)\n";
    kappa = 0.4024;
    s(1, 1, 2.4598, 0.9120); s(6, 1, 2.5957, 0.5083); s(6, 2, 2.6029, 0.5021); s(6, 3, 2.5326, 0.5932);
    s(7, 1, 2.7802, 0.7060); s(7, 2, 2.7141, 0.5366); s(7, 3, 2.6391, 0.5171); s(8, 1, 2.9496, 0.8264);
    s(8, 2, 2.8595, 0.6589); s(9, 1, 2.9165, 0.8427); s(15, 2, 2.1712, 0.4802); s(16, 1, 2.5234, 0.3726);
    s(16, 2, 2.5334, 0.3519); s(17, 1, 2.5625, 0.9863); s(35, 1, 2.4772, 1.2131);
  } else {
    throw std::invalid_argument("EEM parameter set must be 1..4");
  }
}

ChargeResult eem_charges(const Wavefunction& w, const ChargeOptions& o) {
  // A wavefunction file has no bond information: the original asks to input "g" and guesses connectivity
  // (genconnmat(1,1)), so every bond has multiplicity 1.
  std::ostringstream rep;
  const int n = w.natoms();
  const auto conn = genconnmat(w, rep);
  const double chgnet = default_net_charge(w, o);
  double kappa = 0;
  std::vector<std::array<double, 3>> Ap, Bp;
  eem_parameters(o.eem_parameter_set, kappa, Ap, Bp, rep);
  rep << " Calculating...\n \n";
  Vec atmA(n), atmB(n);
  for (int i = 0; i < n; ++i) {
    const int z = w.atoms[static_cast<size_t>(i)].Z;
    const std::string nm = w.atoms[static_cast<size_t>(i)].symbol;
    if (z < 1 || z > kNelesupp) throw std::invalid_argument("Error: Atom " + std::to_string(i + 1) + " is not a supported element");
    int imulti = 0;
    for (int j = 0; j < n; ++j) imulti = std::max(imulti, conn[static_cast<size_t>(i)][static_cast<size_t>(j)]);
    if (imulti > 3) throw std::invalid_argument("Error: Multiplicity of atom " + std::to_string(i + 1) + " exceeded upper limit");
    if (imulti <= 0) throw std::invalid_argument("Error: Atom " + std::to_string(i + 1) + "(" + nm + ") is not bonded to any atom!");
    const double a = Ap[static_cast<size_t>(z)][static_cast<size_t>(imulti - 1)], b = Bp[static_cast<size_t>(z)][static_cast<size_t>(imulti - 1)];
    if (a == -1.0 || b == -1.0) throw std::invalid_argument("Error: Parameter for atom " + std::to_string(i + 1) + "(" + nm + ") is unavailable!");
    atmA[i] = a;
    atmB[i] = b;
  }
  ChargeResult r;
  r.method = ChargeMethod::Eem;
  Vec q;
  double chieq = 0;
  std::vector<int> cl;
  if (n == 1) {
    q = Vec::Constant(1, chgnet);
    chieq = atmA[0] + atmB[0] * q[0];
  } else {
    Mat J = Mat::Zero(n, n);
    for (int i = 0; i < n; ++i) J(i, i) = atmB[i];
    for (int i = 0; i < n - 1; ++i)
      for (int j = i + 1; j < n; ++j) {
        const Vec3& a = w.atoms[static_cast<size_t>(i)].xyz_bohr;
        const Vec3& b = w.atoms[static_cast<size_t>(j)].xyz_bohr;
        const double r2 = sq(a[0] - b[0]) + sq(a[1] - b[1]) + sq(a[2] - b[2]);
        if (r2 < 1e-12) throw std::invalid_argument("Error: Overlapping atoms detected (interatomic distance < 1E-6 Bohr)!");
        J(i, j) = kappa / (std::sqrt(r2) * kB2A);
        J(j, i) = J(i, j);
      }
    const Vec qmin = Vec::Constant(n, -14.0), qmax = Vec::Constant(n, 14.0);
    if (solve_qeq_system(J, atmA, qmin, qmax, chgnet, 0, q, chieq, cl) != 0)
      throw std::runtime_error("Error: Linear system solver (DGESV) failed (singular matrix)!");
  }
  r.charge = q;
  r.chi_eq = chieq;
  for (int i = 0; i < n; ++i)
    rep << " EEM charge of atom" << I(i + 1, 8) << "(" << A2(w.atoms[static_cast<size_t>(i)].symbol) << "):" << F(q[i], 15, 10) << "\n";
  rep << " \n Sum of atomic charges:" << F(q.sum(), 14, 8) << "\n";
  rep << " Electronegativity:" << F(chieq, 12, 6) << "\n";
  dipole_lines(w, q, chgnet, rep);
  fill_common(w, o, r, rep);
  r.report = rep.str();
  return r;
}

// ============================================================================================ QEq / EQEq
const int kQeqN[103] = {1, 1, 2, 2, 2, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3, 3, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
                        5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6,
                        6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7};
const double kQeqChi[103] = {
    4.5280, 9.6600, 3.0060, 4.8770, 5.1100, 5.3430, 6.8990, 8.7410, 10.8740, 11.0400, 2.8430, 3.9510, 4.0600, 4.1680,
    5.4630, 6.9280, 8.5640, 9.4650, 2.4210, 3.2310, 3.3950, 3.4700, 3.6500, 3.4150, 3.3250, 3.7600, 4.1050, 4.4650,
    4.2000, 5.1060, 3.6410, 4.0510, 5.1880, 6.4280, 7.7900, 8.5050, 2.3310, 3.0240, 3.8300, 3.4000, 3.5500, 3.4650,
    3.2900, 3.5750, 3.9750, 4.3200, 4.4360, 5.0340, 3.5060, 3.9870, 4.8990, 5.8160, 6.8220, 7.5950, 2.1830, 2.8140,
    2.8355, 2.7740, 2.8580, 2.8685, 2.8810, 2.9115, 2.8785, 3.1665, 3.0180, 3.0555, 3.1270, 3.1865, 3.2514, 3.2889,
    2.9629, 3.7000, 5.1000, 4.6300, 3.9600, 5.1400, 5.0000, 4.7900, 4.8940, 6.2700, 3.2000, 3.9000, 4.6900, 4.2100,
    4.7500, 5.3700, 2.0000, 2.8430, 2.8350, 3.1750, 2.9850, 3.3410, 3.5490, 3.2430, 2.9895, 2.8315, 3.1935, 3.1970,
    3.3330, 3.4000, 3.4700, 3.4750, 3.5000};
const double kQeqJ[103] = {
    13.8904, 29.8400, 4.7720, 8.8860, 9.5000, 10.1260, 11.7600, 13.3640, 14.9480, 21.1000, 4.5920, 7.3860, 7.1800, 6.9740,
    8.0000, 8.9720, 9.8920, 12.7100, 3.8400, 5.7600, 6.1600, 6.7600, 6.8200, 7.7300, 8.2100, 8.2800, 8.3500, 8.4100,
    8.4400, 8.5700, 6.3200, 6.8760, 7.6180, 8.2620, 8.8500, 11.4300, 3.6920, 4.8800, 5.6200, 7.1000, 6.7600, 7.5100,
    7.9800, 8.0300, 8.0100, 8.0000, 6.2680, 7.9140, 5.7920, 6.2480, 6.6840, 7.0520, 7.5240, 9.9500, 3.4220, 4.7920,
    5.4830, 5.3840, 5.1280, 5.2410, 5.3460, 5.4390, 5.5750, 5.9490, 5.6680, 5.7430, 5.7820, 5.8290, 5.8658, 5.9300,
    4.9258, 6.8000, 5.7000, 6.6200, 7.8400, 7.2600, 8.0000, 8.8600, 5.1720, 8.3200, 5.8000, 7.0600, 7.4800, 8.4200,
    9.5000, 10.7400, 4.0000, 4.8680, 5.6700, 5.8100, 5.8100, 5.7060, 5.4340, 5.6380, 6.0070, 6.3790, 6.0710, 6.2020,
    6.1780, 6.2000, 6.2200, 6.3500, 6.4000};
const double kQeqR[103] = {
    0.371, 1.300, 1.557, 1.240, 0.822, 0.759, 0.715, 0.669, 0.706, 1.768, 2.085, 1.500, 1.201, 1.176, 1.102, 1.047, 0.994,
    2.108, 2.586, 2.000, 1.750, 1.607, 1.470, 1.402, 1.533, 1.393, 1.406, 1.398, 1.434, 1.400, 1.211, 1.189, 1.204, 1.224,
    1.141, 2.270, 2.770, 2.415, 1.998, 1.758, 1.603, 1.530, 1.500, 1.500, 1.509, 1.544, 1.622, 1.600, 1.404, 1.354, 1.404,
    1.380, 1.333, 2.459, 2.984, 2.442, 2.071, 1.925, 2.007, 2.007, 2.000, 1.978, 2.227, 1.968, 1.954, 1.934, 1.925, 1.915,
    2.000, 2.158, 1.896, 1.759, 1.605, 1.538, 1.600, 1.700, 1.866, 1.557, 1.618, 1.600, 1.530, 1.444, 1.514, 1.480, 1.470,
    2.200, 2.300, 2.200, 2.108, 2.018, 1.800, 1.713, 1.800, 1.840, 1.942, 1.900, 1.900, 1.900, 1.900, 1.900, 1.900, 1.900,
    1.900};
const double kQeqQmin[103] = {
    -1, 0, -7, -6, -5, -4, -3, -2, -1, 0, -7, -6, -5, -4, -3, -2, -1, 0, -7, -6, -15, -14, -13, -12, -11, -10, -9, -8, -7, -6,
    -5, -4, -3, -2, -1, 0, -7, -6, -15, -14, -13, -12, -11, -10, -9, -8, -7, -6, -5, -4, -3, -2, -1, 0, -7, -6, -14, -14,
    -14, -14, -14, -14, -14, -14, -14, -14, -14, -14, -14, -14, -14, -14, -13, -12, -11, -10, -9, -8, -7, -6, -5, -4, -3, -2,
    -1, 0, -7, -6, -14, -14, -14, -14, -14, -14, -14, -14, -14, -14, -14, -14, -14, -14, -14};
const double kQeqQmax[103] = {
    1, 2, 1, 2, 3, 4, 5, 6, 7, 8, 1, 2, 3, 4, 5, 6, 7, 8, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 3, 4, 5, 6, 7, 8,
    1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 3, 4, 5, 6, 7, 8, 1, 2, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 4,
    5, 6, 7, 8, 9, 10, 11, 12, 3, 4, 5, 6, 7, 8, 1, 2, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6};
const int kEqeqCc[84] = {0, 0, 1, 2, 0, 0, 0, 0, 0, 0, 1, 2, 3, 0, 0, 0, 0, 0, 1, 2, 3, 4, 4, 3, 2, 2, 2, 2,
                         2, 2, 3, 0, 0, 0, 0, 0, 1, 2, 3, 4, 4, 4, 2, 2, 2, 2, 1, 2, 3, 2, 0, 0, 0, 0, 1, 1,
                         2, 3, 3, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 1, 3, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 3, 0};
const double kEqeqIc[84] = {
    -2.00000, 0.00000, 5.39200, 18.21100, 0.27972, 1.26212, -0.07000, 1.46111, 3.40119, 0.00000, 5.13900, 15.03500,
    28.44700, 1.38952, 0.74650, 2.07710, 3.61272, 0.00000, 4.34100, 11.87100, 24.76000, 43.26600, 46.70700, 30.96000,
    15.64000, 16.18000, 17.06000, 18.16800, 20.29200, 17.96400, 30.71000, 1.23271, 0.81400, 2.02070, 3.36359, 0.00000,
    4.17700, 11.03000, 20.52000, 34.34000, 38.30000, 46.40000, 15.26000, 16.76000, 18.08000, 19.43000, 7.57600, 16.90800,
    28.03000, 14.63200, 1.04740, 1.97088, 3.05904, 0.00000, 3.89400, 5.21200, 11.06000, 20.20000, 21.62000, 5.49000,
    5.55000, 5.63000, 5.67000, 6.14000, 5.85000, 5.93000, 6.02000, 6.10000, 12.05000, 12.17000, 5.42600, 23.30000,
    0.32200, 0.81500, 0.01500, 1.07780, 1.56436, 9.00000, 9.22500, 10.43700, 6.10800, 15.03200, 25.56000, 1.90000};
const double kEqeqIc1[84] = {
    13.59800, 24.58700, 75.63800, 153.89300, 8.29800, 11.26000, 14.53400, 13.61800, 17.42200, 21.56400, 47.28600, 80.14300,
    119.99000, 8.15100, 10.45800, 10.36000, 12.96700, 15.75900, 31.62500, 50.90800, 73.47000, 99.22000, 65.23000, 49.10000,
    33.66700, 30.65100, 33.50000, 35.17000, 36.83000, 39.72200, 64.00000, 7.89900, 9.81000, 9.75200, 11.81400, 13.99900,
    27.28000, 43.60000, 61.80000, 81.50000, 50.55000, 61.20000, 29.54000, 28.47000, 31.06000, 32.93000, 21.49000, 37.48000,
    54.00000, 30.50200, 8.64100, 9.00900, 10.45100, 12.13000, 25.10000, 10.00400, 19.17500, 36.72000, 38.95000, 10.72000,
    10.90000, 11.07000, 11.25000, 12.10000, 11.52000, 11.67000, 11.80000, 11.93000, 23.71000, 25.20000, 13.90000, 33.30000,
    7.89000, 7.98000, 7.88000, 8.70000, 9.10000, 18.56300, 20.50000, 18.75600, 20.42800, 31.93700, 45.30000, 8.42000};

ChargeResult qeq_charges(const Wavefunction& w, const ChargeOptions& o) {
  std::ostringstream rep;
  const int n = w.natoms();
  rep << " \n Citation of QEq method:  A. K. Rappe, W. A. Goddard III, J. Phys. Chem., 95, 3358-3363 (1991)\n";
  rep << " Citation of EQEq method: C. E. Wilmer, K. C. Kim, R. Q. Snurr, J. Phys. Chem. Lett., 3, 2506-2511 (2012)\n";
  const double chgnet = default_net_charge(w, o);
  const int impl = o.qeq_variant;
  if (impl < 1 || impl > 3) throw std::invalid_argument("QEq variant must be 1, 2 or 3");
  const double flambda = impl == 3 ? 0.4913 : 0.5;
  const double jhh_scale = impl == 3 ? 1.0 / 1.0698 : 1.0;
  std::vector<int> eleidx(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) eleidx[static_cast<size_t>(i)] = w.atoms[static_cast<size_t>(i)].Z;
  // parameter availability check (QEq menu, option 1 or 3)
  for (int i = 0; i < n; ++i) {
    const int z = eleidx[static_cast<size_t>(i)];
    const std::string lab = std::to_string(i + 1) + "(" + A2(w.atoms[static_cast<size_t>(i)].symbol) + ")";
    if (z < 1 || z > kNelesupp) throw std::invalid_argument("Error: Atom " + lab + " is not a supported element");
    if (o.eqeq ? (z > 84 || kEqeqIc1[z - 1] - kEqeqIc[z - 1] <= 0) : (z > 103))
      throw std::invalid_argument(std::string("Error: ") + (o.eqeq ? "EQEq" : "QEq") + " parameter for atom " + lab + " is unavailable!");
  }
  ChargeResult r;
  r.method = ChargeMethod::Qeq;
  Vec qarr = Vec::Zero(n);
  double chieq = 0;
  std::vector<int> clamped(static_cast<size_t>(n), 0);
  int ncyc = 1;
  bool scf_fail = false;
  if (o.eqeq) {
    rep << " Calculating EQEq charges...\n";
    const double k_eqeq = 14.4, lam_eqeq = 1.2, pref = 0.5 * lam_eqeq * k_eqeq;
    Vec chi(n), Jd(n);
    for (int i = 0; i < n; ++i) {
      const int z = eleidx[static_cast<size_t>(i)];
      Jd[i] = kEqeqIc1[z - 1] - kEqeqIc[z - 1];
      chi[i] = 0.5 * (kEqeqIc1[z - 1] + kEqeqIc[z - 1]) - static_cast<double>(kEqeqCc[z - 1]) * Jd[i];
    }
    if (n == 1) {
      qarr[0] = chgnet;
      chieq = chi[0] + Jd[0] * qarr[0];
    } else {
      Mat J = Mat::Zero(n, n);
      for (int i = 0; i < n; ++i) J(i, i) = Jd[i];
      for (int i = 0; i < n - 1; ++i)
        for (int j = i + 1; j < n; ++j) {
          const Vec3& a = w.atoms[static_cast<size_t>(i)].xyz_bohr;
          const Vec3& b = w.atoms[static_cast<size_t>(j)].xyz_bohr;
          const double r2 = sq(a[0] - b[0]) + sq(a[1] - b[1]) + sq(a[2] - b[2]);
          if (r2 < 1e-12) throw std::invalid_argument("Error: Overlapping atoms detected (interatomic distance < 1E-6 Bohr)!");
          const double r_ang = std::sqrt(r2) * kB2A;
          const double a_ang = std::sqrt(Jd[i] * Jd[j]) / k_eqeq;
          const double x = a_ang * r_ang;
          const double ovlp = x < 25.0 ? -(sq(x - 1.0) / r_ang) * std::exp(-x * x) : 0.0;
          J(i, j) = pref * (1.0 / r_ang + ovlp);
          J(j, i) = J(i, j);
        }
      const Vec qmin = Vec::Constant(n, -14.0), qmax = Vec::Constant(n, 14.0);
      if (solve_qeq_system(J, chi, qmin, qmax, chgnet, 0, qarr, chieq, clamped) != 0)
        throw std::runtime_error("Error: Linear system solver (DGESV) failed (singular matrix)!");
    }
    clamped.assign(static_cast<size_t>(n), 0);
  } else {
    rep << " Calculating QEq charges...\n";
    // calcQEq_core (ihydscf=1, ichgbound=1, maxcyc=200, convcrit=1e-6)
    std::vector<int> atmn(static_cast<size_t>(n));
    Vec chi(n), J0(n), Jself0(n), z0(n), zz(n), qmin(n), qmax(n);
    int nhyd = 0;
    for (int i = 0; i < n; ++i) {
      const int e = eleidx[static_cast<size_t>(i)];
      atmn[static_cast<size_t>(i)] = kQeqN[e - 1];
      chi[i] = kQeqChi[e - 1];
      J0[i] = kQeqJ[e - 1];
      if (impl == 2 && e == 1) {  // genQEqparm(2): QEq^HF hydrogen
        chi[i] = 4.7174;
        J0[i] = 13.4725;
      }
      if (e == 1) {
        Jself0[i] = J0[i] * jhh_scale;
        ++nhyd;
      } else {
        Jself0[i] = J0[i];
      }
      z0[i] = flambda * static_cast<double>(2 * atmn[static_cast<size_t>(i)] + 1) / (2.0 * kQeqR[e - 1] / kB2A);
      zz[i] = z0[i];
      qmin[i] = kQeqQmin[e - 1];
      qmax[i] = kQeqQmax[e - 1];
    }
    if (chgnet < qmin.sum() - 1e-8 || chgnet > qmax.sum() + 1e-8)
      throw std::invalid_argument("Error: Total net charge lies outside feasible valence-shell charge bounds!");
    const bool do_scf = nhyd > 0;
    if (n == 1) {
      qarr[0] = chgnet;
      if (eleidx[0] == 1) {
        const double qh = std::min(std::max(qarr[0], -1.0), 1.0);
        const double zh = std::max(z0[0] + qh, 0.05);
        chieq = chi[0] + Jself0[0] * (zh / z0[0]) * qarr[0];
      } else {
        chieq = chi[0] + Jself0[0] * qarr[0];
      }
      ncyc = 1;
    } else {
      Mat rmat = Mat::Zero(n, n), J = Mat::Zero(n, n);
      for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j) {
          const double rd = atomdist(w, i, j);
          if (rd < 1e-6) throw std::invalid_argument("Error: Overlapping atoms detected (interatomic distance < 1E-6 Bohr)!");
          rmat(i, j) = rd;
          rmat(j, i) = rd;
        }
      for (int i = 0; i < n; ++i) J(i, i) = Jself0[i];
      for (int i = 0; i < n - 1; ++i)
        for (int j = i + 1; j < n; ++j) {
          const double v = J_slater_ns(atmn[static_cast<size_t>(i)], zz[i], atmn[static_cast<size_t>(j)], zz[j], rmat(i, j)) * kAu2eV;
          J(i, j) = v;
          J(j, i) = v;
        }
      if (!do_scf) {
        if (solve_qeq_system(J, chi, qmin, qmax, chgnet, 1, qarr, chieq, clamped) != 0)
          throw std::runtime_error("Error: Linear system solver (DGESV) failed (singular matrix)!");
        ncyc = 1;
      } else {
        const int maxcyc = 200;
        const double convcrit = 1e-6;
        qarr = Vec::Zero(n);
        Vec prev_dq = Vec::Zero(n), qold, qnew;
        double fdamp = 0.5, prevdelta = 1e99;
        bool done = false;
        for (int icyc = 1; icyc <= maxcyc; ++icyc) {
          qold = qarr;
          if (icyc > 1) {
            for (int i = 0; i < n; ++i)
              if (eleidx[static_cast<size_t>(i)] == 1) {
                const double qh = std::min(std::max(qarr[i], -1.0), 1.0);
                const double zh = std::max(z0[i] + qh, 0.05);
                zz[i] = zh;
                J(i, i) = Jself0[i] * (zh / z0[i]);
              }
            for (int i = 0; i < n - 1; ++i)
              for (int j = i + 1; j < n; ++j)
                if (eleidx[static_cast<size_t>(i)] == 1 || eleidx[static_cast<size_t>(j)] == 1) {
                  const double v = J_slater_ns(atmn[static_cast<size_t>(i)], zz[i], atmn[static_cast<size_t>(j)], zz[j], rmat(i, j)) * kAu2eV;
                  J(i, j) = v;
                  J(j, i) = v;
                }
          }
          if (solve_qeq_system(J, chi, qmin, qmax, chgnet, 1, qnew, chieq, clamped) != 0)
            throw std::runtime_error("Error: Linear system solver (DGESV) failed (singular matrix)!");
          const Vec dq = qnew - qold;
          const double deltamax = dq.cwiseAbs().maxCoeff();
          if (deltamax < convcrit) {
            qarr = qnew;
            ncyc = icyc;
            done = true;
            break;
          }
          if (icyc > 1) {
            if (dotv(dq, prev_dq) < 0.0)
              fdamp = std::max(0.02, fdamp * 0.5);
            else if (deltamax > prevdelta * 1.001)
              fdamp = std::max(0.10, fdamp * 0.75);
            else if (deltamax < prevdelta)
              fdamp = std::min(0.95, fdamp * 1.2);
          }
          prev_dq = dq;
          prevdelta = deltamax;
          qarr = (1.0 - fdamp) * qold + fdamp * qnew;
        }
        if (!done) {
          ncyc = maxcyc;
          scf_fail = true;
        }
      }
    }
  }
  int nclamped = 0;
  for (int c : clamped) nclamped += c;
  if (scf_fail)
    rep << " Warning: Hydrogen SCF did not fully converge within" << I(200, 5) << " cycles!\n";
  else if (ncyc > 1)
    rep << " Hydrogen SCF converged after" << I(ncyc, 4) << " cycles\n";
  else
    rep << " Solved directly in 1 step\n";
  if (nclamped > 0) rep << " Note:" << I(nclamped, 5) << " atom(s) reached valence-shell charge bounds (marked with *)\n";
  rep << " \n" << (o.eqeq ? "    Atom       EQEq charge\n" : "    Atom        QEq charge\n");
  for (int i = 0; i < n; ++i)
    rep << I(i + 1, 6) << "(" << A2(w.atoms[static_cast<size_t>(i)].symbol) << ")" << F(qarr[i], 15, 8)
        << (clamped[static_cast<size_t>(i)] ? " *" : "") << "\n";
  rep << " \n Sum of atomic charges:" << F(qarr.sum(), 14, 8) << "\n";
  rep << " Equilibrated electronegativity:" << F(chieq, 12, 6) << " eV\n";
  dipole_lines(w, qarr, chgnet, rep);
  r.charge = qarr;
  r.chi_eq = chieq;
  r.clamped = clamped;
  r.iterations = ncyc;
  fill_common(w, o, r, rep);
  r.report = rep.str();
  return r;
}

// ============================================================================================ Gasteiger
double potpledis(const Vec3& p1, const Vec3& p2, const Vec3& p3, const Vec3& p0) {
  const double v1x = p2[0] - p1[0], v1y = p2[1] - p1[1], v1z = p2[2] - p1[2];
  const double v2x = p3[0] - p1[0], v2y = p3[1] - p1[1], v2z = p3[2] - p1[2];
  const double A = v1y * v2z - v1z * v2y, B = -(v1x * v2z - v1z * v2x), C = v1x * v2y - v1y * v2x;
  const double D = A * (-p1[0]) + B * (-p1[1]) + C * (-p1[2]);
  const double t = (D + A * p0[0] + B * p0[1] + C * p0[2]) / (A * A + B * B + C * C);
  const double px = p0[0] - t * A, py = p0[1] - t * B, pz = p0[2] - t * C;
  return std::sqrt(sq(p0[0] - px) + sq(p0[1] - py) + sq(p0[2] - pz));
}

ChargeResult gasteiger_charges(const Wavefunction& w, const ChargeOptions& o) {
  std::ostringstream rep;
  const int n = w.natoms();
  constexpr int maxbond = 4;
  std::vector<std::array<double, 5>> pa(kNelesupp + 1), pb(kNelesupp + 1), pc(kNelesupp + 1);  // index 1..4
  for (auto* t : {&pa, &pb, &pc})
    for (auto& r : *t) r.fill(0.0);
  auto set = [&](int z, int b1, int b2, double a, double b, double c) {
    for (int k = b1; k <= b2; ++k) {
      pa[static_cast<size_t>(z)][static_cast<size_t>(k)] = a;
      pb[static_cast<size_t>(z)][static_cast<size_t>(k)] = b;
      pc[static_cast<size_t>(z)][static_cast<size_t>(k)] = c;
    }
  };
  set(1, 1, 1, 7.17, 6.24, -0.56);
  set(6, 1, 2, 10.39, 9.45, 0.73);
  set(6, 3, 3, 8.79, 9.32, 1.51);
  set(6, 4, 4, 7.98, 9.18, 1.88);
  set(7, 1, 1, 15.68, 11.70, -0.27);
  set(7, 2, 2, 12.87, 11.15, 0.85);
  set(7, 3, 3, 11.54, 10.82, 1.36);
  set(7, 4, 4, 0.00, 11.86, 11.86);
  set(15, 1, 4, 8.90, 8.24, 0.96);
  set(8, 1, 1, 17.07, 13.79, 0.47);
  set(8, 2, 2, 14.18, 12.92, 1.39);
  set(16, 1, 1, 10.88, 9.485, 1.325);
  set(16, 2, 3, 10.14, 9.13, 1.38);
  set(16, 4, 4, 12.00, 10.805, 1.195);
  set(9, 1, 1, 14.66, 13.85, 2.31);
  set(17, 1, 1, 11.00, 9.69, 1.35);
  set(35, 1, 1, 10.08, 8.47, 1.16);
  set(53, 1, 1, 9.90, 7.96, 0.96);
  const auto conn = genconnmat(w, rep);
  rep << " \n Determined parameters:\n";
  std::vector<int> nbond(static_cast<size_t>(n), 0);
  std::vector<std::array<int, maxbond>> bl(static_cast<size_t>(n));
  Vec qa(n), qb(n), qc(n), charge = Vec::Zero(n);
  auto Z = [&](int i) { return w.atoms[static_cast<size_t>(i)].Z; };
  auto ind2name = [&](int i) { return A2(w.atoms[static_cast<size_t>(i)].symbol); };
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < n; ++j)
      if (conn[static_cast<size_t>(i)][static_cast<size_t>(j)] != 0) {
        ++nbond[static_cast<size_t>(i)];
        if (nbond[static_cast<size_t>(i)] > maxbond)
          throw std::invalid_argument("Error: Number of bonds of atom" + I(i + 1, 5) +
                                      " exceeded 4, in this case Gasteiger charge cannot be calculated!");
        bl[static_cast<size_t>(i)][static_cast<size_t>(nbond[static_cast<size_t>(i)] - 1)] = j;
      }
    const int e = Z(i), nb = nbond[static_cast<size_t>(i)];
    if (nb == 0) throw std::invalid_argument("Error: Parameter is missing for atom " + std::to_string(i + 1));
    qa[i] = pa[static_cast<size_t>(e)][static_cast<size_t>(nb)];
    qb[i] = pb[static_cast<size_t>(e)][static_cast<size_t>(nb)];
    qc[i] = pc[static_cast<size_t>(e)][static_cast<size_t>(nb)];
    if (e == 7 && nb == 3) {
      const auto& b = bl[static_cast<size_t>(i)];
      const double d = potpledis(w.atoms[static_cast<size_t>(b[0])].xyz_bohr, w.atoms[static_cast<size_t>(b[1])].xyz_bohr,
                                 w.atoms[static_cast<size_t>(b[2])].xyz_bohr, w.atoms[static_cast<size_t>(i)].xyz_bohr);
      if (d < 0.5) {
        qa[i] = 12.32;
        qb[i] = 11.20;
        qc[i] = 1.34;
      }
    }
    if (e == 7 && nb == 4) charge[i] = 1.0;
    if (e == 8 && nb == 1 && Z(bl[static_cast<size_t>(i)][0]) == 16) charge[i] = -1.0;
    if (e == 6 && nb == 3) {
      int ncheck = 0;
      for (int t = 0; t < 3; ++t) {
        const int idx = bl[static_cast<size_t>(i)][static_cast<size_t>(t)];
        int cnt = 0;
        for (int k = 0; k < n; ++k) cnt += conn[static_cast<size_t>(k)][static_cast<size_t>(idx)] != 0;
        if (Z(idx) == 8 && cnt == 1) ++ncheck;
      }
      if (ncheck == 2) {
        charge[i] = 1.0;
        for (int t = 0; t < 3; ++t) {
          const int idx = bl[static_cast<size_t>(i)][static_cast<size_t>(t)];
          if (Z(idx) == 8) charge[idx] = -1.0;
        }
      }
    }
    rep << I(i + 1, 5) << "(" << ind2name(i) << ")  numbond=" << I(nb, 2) << "   a=" << F(qa[i], 8, 3) << "   b=" << F(qb[i], 8, 3)
        << "   c=" << F(qc[i], 8, 3) << "\n";
    if (qa[i] + qb[i] + qc[i] == 0) throw std::invalid_argument("Error: Parameter is missing for this atom!");
  }
  for (int i = 0; i < n; ++i) {
    if (Z(i) != 16) continue;
    int noxy = 0;
    for (int k = 0; k < nbond[static_cast<size_t>(i)]; ++k) {
      const int j = bl[static_cast<size_t>(i)][static_cast<size_t>(k)];
      if (Z(j) == 8 && nbond[static_cast<size_t>(j)] == 1) ++noxy;
    }
    if (nbond[static_cast<size_t>(i)] == 3 && noxy == 1)
      charge[i] = 1.0;
    else if (nbond[static_cast<size_t>(i)] == 4)
      charge[i] = noxy;
  }
  // PEOEinit.txt in the working directory is not read (the original asks whether to use it).
  rep << " \n Note: If you want to manually set initial charges, you can prepare PEOEinit.txt in current folder, see Section 3.9.17 of manual\n \n";
  bool anyq = false;
  for (int i = 0; i < n; ++i) anyq = anyq || charge[i] != 0;
  if (anyq) {
    rep << " Nonzero initial charges:\n";
    for (int i = 0; i < n; ++i)
      if (charge[i] != 0) rep << I(i + 1, 5) << "(" << ind2name(i) << ")  q=" << F(charge[i], 12, 6) << "\n";
  } else {
    rep << " All initial charges are zero\n";
  }
  Vec q1(n), eneg(n), dq(n);
  for (int i = 0; i < n; ++i) q1[i] = Z(i) == 1 ? 20.02 : qa[i] + qb[i] + qc[i];
  const double fdamp = 0.5, convcrit = 0.0001;
  const int maxcyc = 50;
  rep << " \n Note: If you want to print atomic charges, amount of charge transfers and atomic electronegativity in each "
         "cycle, set \"outmedinfo\" in settings.ini to 1\n \n";
  rep << " Max cycles:" << I(maxcyc, 3) << "  Charge convergence criterion:" << F(convcrit, 8, 5) << "  Damping factor:" << F(fdamp, 6, 3)
      << "\n \n";
  int icyc;
  for (icyc = 1; icyc <= maxcyc; ++icyc) {
    rep << " Cycle" << I(icyc, 5);
    for (int i = 0; i < n; ++i) eneg[i] = qa[i] + qb[i] * charge[i] + qc[i] * (charge[i] * charge[i]);
    dq.setZero();
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < n; ++j)
        if (conn[static_cast<size_t>(i)][static_cast<size_t>(j)] != 0) {
          if (eneg[j] > eneg[i])
            dq[i] = dq[i] + (eneg[j] - eneg[i]) / q1[i];
          else
            dq[i] = dq[i] + (eneg[j] - eneg[i]) / q1[j];
        }
    dq = dq * std::pow(fdamp, icyc);
    const double dmax = dq.cwiseAbs().maxCoeff();
    rep << "    Maximum change of charges:" << F(dmax, 12, 6) << "\n";
    charge = charge + dq;
    if (dmax < convcrit) break;
  }
  if (icyc == maxcyc + 1) throw std::runtime_error("Error: The convergence is failed!");
  rep << " Convergence succeeded after" << I(icyc, 4) << " cycles\n \n    Atom        Charge\n";
  for (int i = 0; i < n; ++i) rep << I(i + 1, 6) << "(" << ind2name(i) << ")" << F(charge[i], 14, 8) << "\n";
  rep << " \n Total charge:" << F(charge.sum(), 12, 6) << "\n";
  ChargeResult r;
  r.method = ChargeMethod::Gasteiger;
  r.charge = charge;
  r.iterations = icyc;
  if (o.fragment) {
    double s = 0;
    for (int a : *o.fragment) s += charge[a - 1];
    rep << " \n Fragment charge:" << F(s, 14, 8) << "\n";
  }
  fill_common(w, o, r, rep, false);
  r.report = rep.str();
  return r;
}

}  // namespace

ChargeResult empirical_charges(const Wavefunction& w, ChargeMethod method, const ChargeOptions& opts) {
  if (method == ChargeMethod::Eem) return eem_charges(w, opts);
  if (method == ChargeMethod::Qeq) return qeq_charges(w, opts);
  if (method == ChargeMethod::Gasteiger) return gasteiger_charges(w, opts);
  throw std::invalid_argument("empirical charge method is not implemented");
}

}  // namespace openmtf

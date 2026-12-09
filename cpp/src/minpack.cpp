// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Translation of minpack.f90 (MINPACK, John Burkardt's FORTRAN90 version as shipped with Multiwfn):
// lmdif1 (with Multiwfn's maxcall argument), lmdif, lmpar, qrfac, qrsolv, fdjac2, enorm.
// Arrays keep the Fortran layout: column-major, leading dimension as in the Fortran, 1-based indices in the
// loops (accessed through the small helpers below). Every sum / dot_product is accumulated sequentially in
// the Fortran index order. All literals in these routines are double precision (D) in the Fortran.
#include "minpack.hpp"

#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace openmtf::detail {
namespace {

using Fcn = std::function<void(int m, int n, const double* x, double* fvec, int& iflag)>;

// Fortran MAX / MIN of two reals.
inline double fmax2(double a, double b) { return b > a ? b : a; }
inline double fmin2(double a, double b) { return b < a ? b : a; }

// Column-major element pointer, 1-based (i, j), leading dimension ld.
inline double* at(double* a, int ld, int i, int j) {
  return a + (static_cast<std::ptrdiff_t>(i) - 1) + (static_cast<std::ptrdiff_t>(j) - 1) * ld;
}

// enorm: the simplified version, enorm = sqrt ( sum ( x(1:n) ** 2 ) ).
double enorm(int n, const double* x) {
  double s = 0.0;
  for (int i = 0; i < n; ++i) s += x[i] * x[i];
  return std::sqrt(s);
}

// fdjac2 ( fcn, m, n, x, fvec, fjac, ldfjac, iflag, epsfcn )
void fdjac2(const Fcn& fcn, int m, int n, double* x, const double* fvec, double* fjac, int ldfjac, int& iflag,
            double epsfcn) {
  const double epsmch = std::numeric_limits<double>::epsilon();
  const double eps = std::sqrt(fmax2(epsfcn, epsmch));
  std::vector<double> wa(static_cast<std::size_t>(m));
  for (int j = 1; j <= n; ++j) {
    const double temp = x[j - 1];
    double h = eps * std::fabs(temp);
    if (h == 0.0) h = eps;
    iflag = 1;
    x[j - 1] = temp + h;
    fcn(m, n, x, wa.data(), iflag);
    if (iflag < 0) break;  // Fortran: exit (x(j) is left at temp + h)
    x[j - 1] = temp;
    for (int i = 1; i <= m; ++i) *at(fjac, ldfjac, i, j) = (wa[i - 1] - fvec[i - 1]) / h;
  }
}

// qrfac ( m, n, a, lda, pivot, ipvt, lipvt, rdiag, acnorm )
void qrfac(int m, int n, double* a, int lda, bool pivot, int* ipvt, double* rdiag, double* acnorm) {
  const double epsmch = std::numeric_limits<double>::epsilon();
  std::vector<double> r8_temp(static_cast<std::size_t>(m));
  std::vector<double> wa(static_cast<std::size_t>(n));

  for (int j = 1; j <= n; ++j) acnorm[j - 1] = enorm(m, at(a, lda, 1, j));
  for (int j = 1; j <= n; ++j) rdiag[j - 1] = acnorm[j - 1];
  for (int j = 1; j <= n; ++j) wa[j - 1] = acnorm[j - 1];

  if (pivot) {
    for (int j = 1; j <= n; ++j) ipvt[j - 1] = j;
  }

  const int minmn = m < n ? m : n;
  for (int j = 1; j <= minmn; ++j) {
    if (pivot) {
      int kmax = j;
      for (int k = j; k <= n; ++k) {
        if (rdiag[kmax - 1] < rdiag[k - 1]) kmax = k;
      }
      if (kmax != j) {
        for (int i = 1; i <= m; ++i) r8_temp[i - 1] = *at(a, lda, i, j);
        for (int i = 1; i <= m; ++i) *at(a, lda, i, j) = *at(a, lda, i, kmax);
        for (int i = 1; i <= m; ++i) *at(a, lda, i, kmax) = r8_temp[i - 1];
        rdiag[kmax - 1] = rdiag[j - 1];
        wa[kmax - 1] = wa[j - 1];
        const int i4_temp = ipvt[j - 1];
        ipvt[j - 1] = ipvt[kmax - 1];
        ipvt[kmax - 1] = i4_temp;
      }
    }

    double ajnorm = enorm(m - j + 1, at(a, lda, j, j));
    if (ajnorm != 0.0) {
      if (*at(a, lda, j, j) < 0.0) ajnorm = -ajnorm;
      for (int i = j; i <= m; ++i) *at(a, lda, i, j) = *at(a, lda, i, j) / ajnorm;
      *at(a, lda, j, j) = *at(a, lda, j, j) + 1.0;

      for (int k = j + 1; k <= n; ++k) {
        double sum = 0.0;  // dot_product ( a(j:m,j), a(j:m,k) )
        for (int i = j; i <= m; ++i) sum += *at(a, lda, i, j) * *at(a, lda, i, k);
        double temp = sum / *at(a, lda, j, j);
        for (int i = j; i <= m; ++i) *at(a, lda, i, k) = *at(a, lda, i, k) - temp * *at(a, lda, i, j);

        if (pivot && rdiag[k - 1] != 0.0) {
          temp = *at(a, lda, j, k) / rdiag[k - 1];
          rdiag[k - 1] = rdiag[k - 1] * std::sqrt(fmax2(0.0, 1.0 - temp * temp));
          const double q = rdiag[k - 1] / wa[k - 1];
          if (0.05 * (q * q) <= epsmch) {
            rdiag[k - 1] = enorm(m - j, at(a, lda, j + 1, k));
            wa[k - 1] = rdiag[k - 1];
          }
        }
      }
    }
    rdiag[j - 1] = -ajnorm;
  }
}

// qrsolv ( n, r, ldr, ipvt, diag, qtb, x, sdiag )
void qrsolv(int n, double* r, int ldr, const int* ipvt, const double* diag, const double* qtb, double* x,
            double* sdiag) {
  std::vector<double> wa(static_cast<std::size_t>(n));

  // r(j:n,j) = r(j,j:n); x(j) = r(j,j)
  for (int j = 1; j <= n; ++j) {
    for (int i = j; i <= n; ++i) *at(r, ldr, i, j) = *at(r, ldr, j, i);
    x[j - 1] = *at(r, ldr, j, j);
  }
  for (int j = 1; j <= n; ++j) wa[j - 1] = qtb[j - 1];

  for (int j = 1; j <= n; ++j) {
    const int l = ipvt[j - 1];
    if (diag[l - 1] != 0.0) {
      for (int k = j; k <= n; ++k) sdiag[k - 1] = 0.0;
      sdiag[j - 1] = diag[l - 1];
      double qtbpj = 0.0;
      for (int k = j; k <= n; ++k) {
        if (sdiag[k - 1] != 0.0) {
          double c, s;
          double* rkk = at(r, ldr, k, k);
          if (std::fabs(*rkk) < std::fabs(sdiag[k - 1])) {
            const double cotan = *rkk / sdiag[k - 1];
            s = 0.5 / std::sqrt(0.25 + 0.25 * (cotan * cotan));
            c = s * cotan;
          } else {
            const double t = sdiag[k - 1] / *rkk;
            c = 0.5 / std::sqrt(0.25 + 0.25 * (t * t));
            s = c * t;
          }
          *rkk = c * *rkk + s * sdiag[k - 1];
          double temp = c * wa[k - 1] + s * qtbpj;
          qtbpj = -(s * wa[k - 1]) + c * qtbpj;
          wa[k - 1] = temp;
          for (int i = k + 1; i <= n; ++i) {
            double* rik = at(r, ldr, i, k);
            temp = c * *rik + s * sdiag[i - 1];
            sdiag[i - 1] = -(s * *rik) + c * sdiag[i - 1];
            *rik = temp;
          }
        }
      }
    }
    sdiag[j - 1] = *at(r, ldr, j, j);
    *at(r, ldr, j, j) = x[j - 1];
  }

  int nsing = n;
  for (int j = 1; j <= n; ++j) {
    if (sdiag[j - 1] == 0.0 && nsing == n) nsing = j - 1;
    if (nsing < n) wa[j - 1] = 0.0;
  }

  for (int j = nsing; j >= 1; --j) {
    double sum2 = 0.0;  // dot_product ( wa(j+1:nsing), r(j+1:nsing,j) )
    for (int i = j + 1; i <= nsing; ++i) sum2 += wa[i - 1] * *at(r, ldr, i, j);
    wa[j - 1] = (wa[j - 1] - sum2) / sdiag[j - 1];
  }

  for (int j = 1; j <= n; ++j) {
    const int l = ipvt[j - 1];
    x[l - 1] = wa[j - 1];
  }
}

// lmpar ( n, r, ldr, ipvt, diag, qtb, delta, par, x, sdiag )
void lmpar(int n, double* r, int ldr, const int* ipvt, const double* diag, const double* qtb, double delta,
           double& par, double* x, double* sdiag) {
  const double dwarf = std::numeric_limits<double>::min();  // tiny ( dwarf )
  std::vector<double> wa1(static_cast<std::size_t>(n));
  std::vector<double> wa2(static_cast<std::size_t>(n));
  double temp = 0.0;

  // Gauss-Newton direction; least squares solution if rank-deficient.
  int nsing = n;
  for (int j = 1; j <= n; ++j) {
    wa1[j - 1] = qtb[j - 1];
    if (*at(r, ldr, j, j) == 0.0 && nsing == n) nsing = j - 1;
    if (nsing < n) wa1[j - 1] = 0.0;
  }
  for (int k = 1; k <= nsing; ++k) {
    const int j = nsing - k + 1;
    wa1[j - 1] = wa1[j - 1] / *at(r, ldr, j, j);
    temp = wa1[j - 1];
    for (int i = 1; i <= j - 1; ++i) wa1[i - 1] = wa1[i - 1] - *at(r, ldr, i, j) * temp;
  }
  for (int j = 1; j <= n; ++j) {
    const int l = ipvt[j - 1];
    x[l - 1] = wa1[j - 1];
  }

  int iter = 0;
  for (int j = 1; j <= n; ++j) wa2[j - 1] = diag[j - 1] * x[j - 1];
  double dxnorm = enorm(n, wa2.data());
  double fp = dxnorm - delta;
  if (fp <= 0.1 * delta) {
    if (iter == 0) par = 0.0;
    return;
  }

  double parl = 0.0;
  if (n <= nsing) {
    for (int j = 1; j <= n; ++j) {
      const int l = ipvt[j - 1];
      wa1[j - 1] = diag[l - 1] * (wa2[l - 1] / dxnorm);
    }
    for (int j = 1; j <= n; ++j) {
      double sum2 = 0.0;  // dot_product ( wa1(1:j-1), r(1:j-1,j) )
      for (int i = 1; i <= j - 1; ++i) sum2 += wa1[i - 1] * *at(r, ldr, i, j);
      wa1[j - 1] = (wa1[j - 1] - sum2) / *at(r, ldr, j, j);
    }
    temp = enorm(n, wa1.data());
    parl = ((fp / delta) / temp) / temp;
  }

  for (int j = 1; j <= n; ++j) {
    double sum2 = 0.0;  // dot_product ( qtb(1:j), r(1:j,j) )
    for (int i = 1; i <= j; ++i) sum2 += qtb[i - 1] * *at(r, ldr, i, j);
    const int l = ipvt[j - 1];
    wa1[j - 1] = sum2 / diag[l - 1];
  }
  const double gnorm = enorm(n, wa1.data());
  double paru = gnorm / delta;
  if (paru == 0.0) paru = dwarf / fmin2(delta, 0.1);

  par = fmax2(par, parl);
  par = fmin2(par, paru);
  if (par == 0.0) par = gnorm / dxnorm;

  for (;;) {
    iter = iter + 1;
    if (par == 0.0) par = fmax2(dwarf, 0.001 * paru);

    const double sp = std::sqrt(par);
    for (int j = 1; j <= n; ++j) wa1[j - 1] = sp * diag[j - 1];

    qrsolv(n, r, ldr, ipvt, wa1.data(), qtb, x, sdiag);

    for (int j = 1; j <= n; ++j) wa2[j - 1] = diag[j - 1] * x[j - 1];
    dxnorm = enorm(n, wa2.data());
    temp = fp;
    fp = dxnorm - delta;

    if (std::fabs(fp) <= 0.1 * delta) break;
    if (parl == 0.0 && fp <= temp && temp < 0.0) {
      break;
    } else if (iter == 10) {
      break;
    }

    // Newton correction.
    for (int j = 1; j <= n; ++j) {
      const int l = ipvt[j - 1];
      wa1[j - 1] = diag[l - 1] * (wa2[l - 1] / dxnorm);
    }
    for (int j = 1; j <= n; ++j) {
      wa1[j - 1] = wa1[j - 1] / sdiag[j - 1];
      temp = wa1[j - 1];
      for (int i = j + 1; i <= n; ++i) wa1[i - 1] = wa1[i - 1] - *at(r, ldr, i, j) * temp;
    }
    temp = enorm(n, wa1.data());
    const double parc = ((fp / delta) / temp) / temp;

    if (0.0 < fp) {
      parl = fmax2(parl, par);
    } else if (fp < 0.0) {
      paru = fmin2(paru, par);
    }
    par = fmax2(parl, par + parc);
  }

  if (iter == 0) par = 0.0;
}

// lmdif ( fcn, m, n, x, fvec, ftol, xtol, gtol, maxfev, epsfcn, diag, mode, factor, nprint, info, nfev,
//         fjac, ldfjac, ipvt, qtf )
void lmdif(const Fcn& fcn, int m, int n, double* x, double* fvec, double ftol, double xtol, double gtol, int maxfev,
           double epsfcn, double* diag, int mode, double factor, int nprint, int& info, int& nfev, double* fjac,
           int ldfjac, int* ipvt, double* qtf) {
  const double epsmch = std::numeric_limits<double>::epsilon();
  std::vector<double> wa1(static_cast<std::size_t>(n));
  std::vector<double> wa2(static_cast<std::size_t>(n));
  std::vector<double> wa3(static_cast<std::size_t>(n));
  std::vector<double> wa4(static_cast<std::size_t>(m));

  // Locals live for the whole routine, as in the Fortran (temp keeps its last value between uses).
  double actred = 0.0, delta = 0.0, dirder = 0.0, fnorm = 0.0, fnorm1 = 0.0, gnorm = 0.0, par = 0.0;
  double pnorm = 0.0, prered = 0.0, ratio = 0.0, sum2 = 0.0, temp = 0.0, temp1 = 0.0, temp2 = 0.0, xnorm = 0.0;
  int iter = 0;
  int iflag = 0;

  info = 0;
  iflag = 0;
  nfev = 0;

  if (n <= 0) {
    goto done;
  } else if (m < n) {
    goto done;
  } else if (ldfjac < m) {
    goto done;
  } else if (ftol < 0.0) {
    goto done;
  } else if (xtol < 0.0) {
    goto done;
  } else if (gtol < 0.0) {
    goto done;
  } else if (maxfev <= 0) {
    goto done;
  } else if (factor <= 0.0) {
    goto done;
  }

  if (mode == 2) {
    for (int j = 1; j <= n; ++j) {
      if (diag[j - 1] <= 0.0) goto done;
    }
  }

  // Evaluate the function at the starting point and calculate its norm.
  iflag = 1;
  fcn(m, n, x, fvec, iflag);
  nfev = 1;
  if (iflag < 0) goto done;

  fnorm = enorm(m, fvec);

  par = 0.0;
  iter = 1;

  // Outer loop (label 30).
  for (;;) {
    iflag = 2;
    fdjac2(fcn, m, n, x, fvec, fjac, ldfjac, iflag, epsfcn);
    nfev = nfev + n;
    if (iflag < 0) goto done;

    if (0 < nprint) {
      iflag = 0;
      if ((iter - 1) % nprint == 0) fcn(m, n, x, fvec, iflag);
      if (iflag < 0) goto done;
    }

    // QR factorization of the jacobian (wa1 = rdiag, wa2 = acnorm).
    qrfac(m, n, fjac, ldfjac, true, ipvt, wa1.data(), wa2.data());

    if (iter == 1) {
      if (mode != 2) {
        for (int j = 1; j <= n; ++j) diag[j - 1] = wa2[j - 1];
        for (int j = 1; j <= n; ++j) {
          if (wa2[j - 1] == 0.0) diag[j - 1] = 1.0;
        }
      }
      for (int j = 1; j <= n; ++j) wa3[j - 1] = diag[j - 1] * x[j - 1];
      xnorm = enorm(n, wa3.data());
      delta = factor * xnorm;
      if (delta == 0.0) delta = factor;
    }

    // Form Q' * FVEC and store the first N components in QTF.
    for (int i = 1; i <= m; ++i) wa4[i - 1] = fvec[i - 1];
    for (int j = 1; j <= n; ++j) {
      double* fjj = at(fjac, ldfjac, j, j);
      if (*fjj != 0.0) {
        sum2 = 0.0;  // dot_product ( wa4(j:m), fjac(j:m,j) )
        for (int i = j; i <= m; ++i) sum2 += wa4[i - 1] * *at(fjac, ldfjac, i, j);
        temp = -sum2 / *fjj;
        for (int i = j; i <= m; ++i) wa4[i - 1] = wa4[i - 1] + *at(fjac, ldfjac, i, j) * temp;
      }
      *fjj = wa1[j - 1];
      qtf[j - 1] = wa4[j - 1];
    }

    // Norm of the scaled gradient.
    gnorm = 0.0;
    if (fnorm != 0.0) {
      for (int j = 1; j <= n; ++j) {
        const int l = ipvt[j - 1];
        if (wa2[l - 1] != 0.0) {
          sum2 = 0.0;
          for (int i = 1; i <= j; ++i) sum2 = sum2 + *at(fjac, ldfjac, i, j) * (qtf[i - 1] / fnorm);
          gnorm = fmax2(gnorm, std::fabs(sum2 / wa2[l - 1]));
        }
      }
    }

    if (gnorm <= gtol) {
      info = 4;
      goto done;
    }

    if (mode != 2) {
      for (int j = 1; j <= n; ++j) diag[j - 1] = fmax2(diag[j - 1], wa2[j - 1]);
    }

    // Inner loop (label 200).
    for (;;) {
      lmpar(n, fjac, ldfjac, ipvt, diag, qtf, delta, par, wa1.data(), wa2.data());

      for (int j = 1; j <= n; ++j) wa1[j - 1] = -wa1[j - 1];
      for (int j = 1; j <= n; ++j) wa2[j - 1] = x[j - 1] + wa1[j - 1];
      for (int j = 1; j <= n; ++j) wa3[j - 1] = diag[j - 1] * wa1[j - 1];
      pnorm = enorm(n, wa3.data());

      if (iter == 1) delta = fmin2(delta, pnorm);

      iflag = 1;
      fcn(m, n, wa2.data(), wa4.data(), iflag);
      nfev = nfev + 1;
      if (iflag < 0) goto done;
      fnorm1 = enorm(m, wa4.data());

      // Scaled actual reduction.
      if (0.1 * fnorm1 < fnorm) {
        const double q = fnorm1 / fnorm;
        actred = 1.0 - q * q;
      } else {
        actred = -1.0;
      }

      // Scaled predicted reduction and scaled directional derivative.
      for (int j = 1; j <= n; ++j) {
        wa3[j - 1] = 0.0;
        const int l = ipvt[j - 1];
        temp = wa1[l - 1];
        for (int i = 1; i <= j; ++i) wa3[i - 1] = wa3[i - 1] + *at(fjac, ldfjac, i, j) * temp;
      }
      temp1 = enorm(n, wa3.data()) / fnorm;
      temp2 = (std::sqrt(par) * pnorm) / fnorm;
      prered = temp1 * temp1 + (temp2 * temp2) / 0.5;
      dirder = -(temp1 * temp1 + temp2 * temp2);

      ratio = 0.0;
      if (prered != 0.0) ratio = actred / prered;

      // Update the step bound.
      if (ratio <= 0.25) {
        if (actred >= 0.0) temp = 0.5;
        if (actred < 0.0) temp = 0.5 * dirder / (dirder + 0.5 * actred);
        if (0.1 * fnorm1 >= fnorm || temp < 0.1) temp = 0.1;
        delta = temp * fmin2(delta, pnorm / 0.1);
        par = par / temp;
      } else {
        if (par == 0.0 || ratio >= 0.75) {
          delta = 2.0 * pnorm;
          par = 0.5 * par;
        }
      }

      // Successful iteration: update X, FVEC, and their norms.
      if (0.0001 <= ratio) {
        for (int j = 1; j <= n; ++j) x[j - 1] = wa2[j - 1];
        for (int j = 1; j <= n; ++j) wa2[j - 1] = diag[j - 1] * x[j - 1];
        for (int i = 1; i <= m; ++i) fvec[i - 1] = wa4[i - 1];
        xnorm = enorm(n, wa2.data());
        fnorm = fnorm1;
        iter = iter + 1;
      }

      // Tests for convergence.
      if (std::fabs(actred) <= ftol && prered <= ftol && 0.5 * ratio <= 1.0) info = 1;
      if (delta <= xtol * xnorm) info = 2;
      if (std::fabs(actred) <= ftol && prered <= ftol && 0.5 * ratio <= 1.0 && info == 2) info = 3;
      if (info != 0) goto done;

      // Tests for termination and stringent tolerances.
      if (maxfev <= nfev) info = 5;
      if (std::fabs(actred) <= epsmch && prered <= epsmch && 0.5 * ratio <= 1.0) info = 6;
      if (delta <= epsmch * xnorm) info = 7;
      if (gnorm <= epsmch) info = 8;
      if (info != 0) goto done;

      // End of the inner loop. Repeat if iteration unsuccessful.
      if (!(ratio < 0.0001)) break;
    }
  }

done:
  if (iflag < 0) info = iflag;
  iflag = 0;
  if (0 < nprint) fcn(m, n, x, fvec, iflag);
}

}  // namespace

// lmdif1 ( fcn, m, n, x, fvec, tol, maxcall, info )
int lmdif1(const std::function<void(int m, int n, const double* x, double* fvec, int& iflag)>& fcn, int m, int n,
           double* x, double* fvec, double tol, int maxcall) {
  int info = 0;
  if (n <= 0) {
    return info;
  } else if (m < n) {
    return info;
  } else if (tol < 0.0) {
    return info;
  }

  const double factor = 100.0;
  const double ftol = tol;
  const double xtol = tol;
  const double gtol = 0.0;
  const double epsfcn = 0.0;
  const int mode = 1;
  const int nprint = 0;
  const int ldfjac = m;

  // diag(n), fjac(m,n), ipvt(n), qtf(n) are automatic arrays in the Fortran (diag is set by lmdif, mode = 1).
  std::vector<double> diag(static_cast<std::size_t>(n), 0.0);
  std::vector<double> fjac(static_cast<std::size_t>(m) * static_cast<std::size_t>(n), 0.0);
  std::vector<int> ipvt(static_cast<std::size_t>(n), 0);
  std::vector<double> qtf(static_cast<std::size_t>(n), 0.0);
  int nfev = 0;

  lmdif(fcn, m, n, x, fvec, ftol, xtol, gtol, maxcall, epsfcn, diag.data(), mode, factor, nprint, info, nfev,
        fjac.data(), ldfjac, ipvt.data(), qtf.data());

  if (info == 8) info = 4;
  return info;
}

}  // namespace openmtf::detail

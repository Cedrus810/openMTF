// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#include "esp_old.hpp"

#include <cmath>

#include "fortran_pow.hpp"
#include "openmtf/errors.hpp"
#include "openmtf/gtf.hpp"

namespace openmtf::detail {

namespace {

constexpr double kPi = 3.141592653589793;              // define.f90:27
constexpr long kFact[11] = {1, 1, 2, 6, 24, 120, 720, 5040, 40320, 362880, 3628800};  // integer :: fact(0:10)

double ipow(double x, int n) { return powr8i4(x, n); }  // Fortran x**n (ifort __powr8i4)

double fj(int j, int l, int m, double aa, double bb) {  // Cook book p237
  const int imax = std::min(j, l), imin = std::max(0, j - m);
  double s = 0.0;
  for (int k = imin; k <= imax; ++k) {
    // integer arithmetic, left to right, as the Fortran (fact is an integer array)
    const long pre = kFact[l] / kFact[l - k] / kFact[k] * kFact[m] / kFact[m - j + k] / kFact[j - k];
    double at = 1.0, bt = 1.0;
    if (l - k != 0) at = ipow(aa, l - k);
    if (m + k - j != 0) bt = ipow(bb, m + k - j);
    s = s + static_cast<double>(pre) * at * bt;
  }
  return s;
}

double getAfac(int l, int r, int i, double PC, double gamma, double fjtmp) {
  const int ti = (i % 2 == 1) ? -1 : 1;
  double PCterm = 1.0;
  if (l - 2 * r - 2 * i != 0) PCterm = ipow(PC, l - 2 * r - 2 * i);
  const double comp = ti * PCterm * ipow(0.25 / gamma, r + i) /
                      static_cast<double>(kFact[r] * kFact[i] * kFact[l - 2 * r - 2 * i]);
  return fjtmp * comp;
}

// expansion along one axis: Alri / maplri of eleesp1
void axis_terms(int a, int b, double PA, double PB, double PC, double ep, double* A, int* map, int& n) {
  n = 0;
  for (int l = 0; l <= a + b; ++l) {
    const double tl = (l % 2 == 1) ? -1.0 : 1.0;
    const double fjtmp = fj(l, a, b, PA, PB) * tl * static_cast<double>(kFact[l]);
    for (int r = 0; r <= l / 2; ++r)              // do r=0,l/2D0
      for (int i = 0; i <= (l - 2 * r) / 2; ++i) {  // do i=0,(l-2*r)/2D0
        A[n] = getAfac(l, r, i, PC, ep, fjtmp);
        map[n] = l - 2 * r - i;
        ++n;
      }
  }
}

}  // namespace

double Fmch(int m, double x, double expnx) {
  const double eps = 1.0e-8;
  if (x <= 10) {
    if (expnx == 0.0) return 0.0;
    double A = m + 0.5;
    double term = 1.0 / A;
    double partsum = term;
    for (int I = 2; I <= 50; ++I) {
      A = A + 1.0;
      term = term * x / A;
      partsum = partsum + term;
      if (term / partsum < eps) return 0.5 * partsum * expnx;
    }
    return 0.0;  // "Error: Fmch did not converge" (value stays 0)
  }
  double A = m;
  double B = A + 0.5;
  A = A - 0.5;
  const double XD = 1.0 / x;
  double APPROX = 0.88622692 * (std::sqrt(XD) * ipow(XD, m));
  for (int I = 1; I <= m; ++I) {
    B = B - 1.0;
    APPROX = APPROX * B;
  }
  const double FIMULT = 0.5 * expnx * XD;
  double partsum = 0.0;
  if (FIMULT == 0.0) return APPROX - FIMULT * partsum;
  const double FIPROP = FIMULT / APPROX;
  double term = 1.0;
  partsum = term;
  double NOTRMS = x;
  NOTRMS = NOTRMS + m;
  const int nmax = static_cast<int>(NOTRMS);  // real DO bound converted to integer
  for (int I = 2; I <= nmax; ++I) {
    term = term * A * XD;
    partsum = partsum + term;
    if (std::abs(term * FIPROP / partsum) < eps) return APPROX - FIMULT * partsum;
    A = A - 1.0;
  }
  return 0.0;  // "Error: Fmch did not converge"
}

OldEsp::OldEsp(const Wavefunction& w) {
  // doinitlibreta (sub.f90:4794): the original prints this error and continues ("then Multiwfn may crash")
  if (w.cell.dims > 0) throw Unsupported("Evaluation of ESP does not support periodic systems");
  const int np = w.nprims();
  for (int ip = 0; ip < np; ++ip) {
    const Primitive& gA = w.gtf.prims[static_cast<size_t>(ip)];
    const Vec3& A = w.atoms[static_cast<size_t>(gA.center)].xyz_bohr;
    const GtfPowers pa = gtf_powers(gA.type);
    for (int jp = ip; jp < np; ++jp) {
      const Primitive& gB = w.gtf.prims[static_cast<size_t>(jp)];
      const Vec3& B = w.atoms[static_cast<size_t>(gB.center)].xyz_bohr;
      const GtfPowers pb = gtf_powers(gB.type);
      Pair q;
      q.i = ip;
      q.j = jp;
      q.Ai[0] = pa.ix; q.Ai[1] = pa.iy; q.Ai[2] = pa.iz;
      q.Bi[0] = pb.ix; q.Bi[1] = pb.iy; q.Bi[2] = pb.iz;
      const double Aexp = gA.exp, Bexp = gB.exp;
      q.ep = Aexp + Bexp;
      for (int k = 0; k < 3; ++k) {
        q.P[k] = (A[static_cast<size_t>(k)] * Aexp + B[static_cast<size_t>(k)] * Bexp) / q.ep;
        q.PA[k] = q.P[k] - A[static_cast<size_t>(k)];
        q.PB[k] = q.P[k] - B[static_cast<size_t>(k)];
      }
      const double sqAB = (A[0] - B[0]) * (A[0] - B[0]) + (A[1] - B[1]) * (A[1] - B[1]) + (A[2] - B[2]) * (A[2] - B[2]);
      const double tmpval = -Aexp * Bexp * sqAB / q.ep;
      q.prefac = 2 * kPi / q.ep * std::exp(tmpval);
      double addesp = 0.0;
      for (int imo = 0; imo < w.nmo(); ++imo)
        addesp = addesp + w.occ[static_cast<size_t>(imo)] * w.gtf.coef(imo, ip) * w.gtf.coef(imo, jp);
      q.addesp = addesp;
      pairs_.push_back(q);
    }
    row_end_.push_back(static_cast<int>(pairs_.size()));
  }
}

double OldEsp::pair_integral(const Pair& q, const Vec3& C) {
  double Alri[396], Amsj[396], Antk[396], Fn[11];
  int maplri[396], mapmsj[396], mapntk[396];
  const double PCx = q.P[0] - C[0], PCy = q.P[1] - C[1], PCz = q.P[2] - C[2];
  const double sqPC = PCx * PCx + PCy * PCy + PCz * PCz;
  const double expngaPC = std::exp(-q.ep * sqPC);
  const int maxFn = q.Ai[0] + q.Ai[1] + q.Ai[2] + q.Bi[0] + q.Bi[1] + q.Bi[2];
  Fn[maxFn] = Fmch(maxFn, q.ep * sqPC, expngaPC);
  const double twoepsqPC = 2 * q.ep * sqPC;
  for (int nu = maxFn; nu > 0; --nu) Fn[nu - 1] = (expngaPC + twoepsqPC * Fn[nu]) / (2 * nu - 1);
  int nl, nm, nn;
  axis_terms(q.Ai[0], q.Bi[0], q.PA[0], q.PB[0], PCx, q.ep, Alri, maplri, nl);
  axis_terms(q.Ai[1], q.Bi[1], q.PA[1], q.PB[1], PCy, q.ep, Amsj, mapmsj, nm);
  axis_terms(q.Ai[2], q.Bi[2], q.PA[2], q.PB[2], PCz, q.ep, Antk, mapntk, nn);
  double term = 0.0;
  for (int l = 0; l < nl; ++l)
    for (int m = 0; m < nm; ++m)
      for (int n = 0; n < nn; ++n) term = term + Alri[l] * Amsj[m] * Antk[n] * Fn[maplri[l] + mapmsj[m] + mapntk[n]];
  return term;
}

double OldEsp::operator()(const Vec3& C) const {
  double ele = 0.0;
  size_t k0 = 0;
  for (int end : row_end_) {
    double espprivate = 0.0;
    for (size_t k = k0; k < static_cast<size_t>(end); ++k) {
      const Pair& q = pairs_[k];
      double term = pair_integral(q, C);
      if (q.i != q.j) term = 2.0 * term;
      term = term * q.prefac;
      espprivate = espprivate + q.addesp * term;
    }
    ele = ele + espprivate;
    k0 = static_cast<size_t>(end);
  }
  return -ele;
}

void OldEsp::integrals(const Vec3& C, Eigen::MatrixXd& V) const {
  const auto n = static_cast<Eigen::Index>(row_end_.size());
  V.resize(n, n);
  for (const Pair& q : pairs_) V(q.i, q.j) = V(q.j, q.i) = pair_integral(q, C) * q.prefac;
}

}  // namespace openmtf::detail

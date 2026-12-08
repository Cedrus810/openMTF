// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
// LIBRETA: J. Zhang, J. Chem. Theory Comput. 14, 572 (2018); ESP algorithm: Phys. Chem. Chem. Phys. 23, 20323 (2021).
#include "libreta.hpp"

#include <cmath>

#include "openmtf/errors.hpp"
#include <map>
#include <stdexcept>
#include <tuple>
#include <utility>

#include "fortran_pow.hpp"
#include "libreta_gen/libreta_gen.hpp"
#include "openmtf/gtf.hpp"
#include "openmtf/tables.hpp"

namespace openmtf::detail {

namespace lb = libreta;

namespace {

// ---- boysfunc.f90 -------------------------------------------------------------------------------------------
constexpr int kMaxN = 26;
constexpr double kAsymX = 27;
const double kdX1 = static_cast<double>(0.01f);  // real*8,parameter :: dX1 = 0.01 (single-precision literal)
const double kdX2 = kdX1 * 2, kdX3 = kdX1 * 3, kdX4 = kdX1 * 4;

struct BoysData {
  std::vector<double> table;  // BoysTable(2801,27), column-major
  double asym[27] = {};
};

const BoysData& boys_data() {
  static const BoysData B = [] {
    BoysData b;
    b.table.assign(2801 * 27, 0.0);
    for (const auto& r : data_table("libreta_boys")) {
      const int i = static_cast<int>(r.at(0)), j = static_cast<int>(r.at(1));
      if (i == 0) b.asym[j - 1] = r.at(2);
      else b.table[static_cast<size_t>((i - 1) + 2801 * (j - 1))] = r.at(2);
    }
    return b;
  }();
  return B;
}

double accboys(double x, int n) {  // accurate (slow) Boys function, Neville extrapolation of trapezoid sums
  const int NIt = 4;
  double tdts[NIt], tres[NIt];
  const int n2 = n * 2;
  int ngs = 25;
  for (int i = 0; i < NIt; ++i) {
    ngs = ngs * 4;
    const double dt = static_cast<double>(1.f / static_cast<float>(ngs));  // dt = 1./ngs (single precision)
    double tresult = (n2 == 0) ? 0.5 : 0.0;
    double t = dt;
    for (int j = 1; j <= ngs; ++j) {
      tresult = tresult + std::exp(-x * t * t) * powr8i4(t, n2);  // t**n2
      t = t + dt;
    }
    tresult = tresult + std::exp(-x * t * t) * powr8i4(t, n2) / 2;
    tresult = tresult * dt;
    tdts[i] = dt;
    tres[i] = tresult;
  }
  const double r12 = (-tdts[1]) * (tres[0] - tres[1]) / (tdts[0] - tdts[1]) + tres[1];
  const double r23 = (-tdts[2]) * (tres[1] - tres[2]) / (tdts[1] - tdts[2]) + tres[2];
  const double r34 = (-tdts[3]) * (tres[2] - tres[3]) / (tdts[2] - tdts[3]) + tres[3];
  const double r123 = (-tdts[2]) * (r12 - r23) / (tdts[0] - tdts[2]) + r23;
  const double r234 = (-tdts[3]) * (r23 - r34) / (tdts[1] - tdts[3]) + r34;
  return (-tdts[3]) * (r123 - r234) / (tdts[0] - tdts[3]) + r234;
}

}  // namespace

namespace libreta {
double boys(double x, int n) {  // boys_libreta (iaccurateESP = 0)
  if (n > kMaxN) return accboys(x, n);
  const BoysData& B = boys_data();
  if (x > kAsymX) {
    double xn = 1.0;
    for (int ipw = 1; ipw <= n; ++ipw) xn = xn * x;
    return B.asym[n] / (xn * std::sqrt(x));
  }
  const int idx1 = static_cast<int>(x * 100 + 1);  // integer assignment truncates
  const double x1 = static_cast<double>(static_cast<float>(idx1 - 1) / 100.0f);  // (idx1-1)/100.0, single precision
  const double* col = B.table.data() + 2801 * n;
  const double y1 = col[idx1 - 1], y2 = col[idx1], y3 = col[idx1 + 1], y4 = col[idx1 + 2], y5 = col[idx1 + 3];
  const double x2 = x1 + kdX1, x3 = x1 + kdX2, x4 = x1 + kdX3, x5 = x1 + kdX4;
  const double y12 = (x - x2) * (y1 - y2) / (x1 - x2) + y2;
  const double y23 = (x - x3) * (y2 - y3) / (x2 - x3) + y3;
  const double y34 = (x - x4) * (y3 - y4) / (x3 - x4) + y4;
  const double y45 = (x - x5) * (y4 - y5) / (x4 - x5) + y5;
  const double y123 = (x - x3) * (y12 - y23) / (x1 - x3) + y23;
  const double y234 = (x - x4) * (y23 - y34) / (x2 - x4) + y34;
  const double y345 = (x - x5) * (y34 - y45) / (x3 - x5) + y45;
  const double y1234 = (x - x4) * (y123 - y234) / (x1 - x4) + y234;
  const double y2345 = (x - x5) * (y234 - y345) / (x2 - x5) + y345;
  return (x - x5) * (y1234 - y2345) / (x1 - x5) + y2345;
}
}  // namespace libreta

namespace {

const double kPI2 = static_cast<double>(6.28318530717958647693f);  // ean.f90: real*8,parameter :: PI2 = 6.28...
const double kZeroTol = static_cast<double>(1.e-7f);                // ean.f90: ZeroTol = 1.E-7

int canon_index(const GtfPowers& p) {  // position inside a LIBRETA shell (lx desc, ly desc), 0-based
  const int l = p.l();
  int k = 0;
  for (int lx = l; lx >= 0; --lx)
    for (int ly = l - lx; ly >= 0; --ly) {
      if (lx == p.ix && ly == p.iy) return k;
      ++k;
    }
  throw std::logic_error("canon_index");
}

struct Shell {
  Vec3 center;
  double exponent = 0;
  int centeridx = 0;  // 1-based, as Fortran
  int L = 0;
  int indices[21];    // 0-based effective GTF index, -1 if absent (uninitialized in the original)
};

struct EanArgs {
  double p, rec_p2, MABdps, centerP[3], PA[3], AB[3], maxD;
  int idxLAB, idxRAB;
  std::vector<int> ind1, ind2;
};

EanArgs calceanargs_core(const Shell& A, const Shell& B, const Eigen::MatrixXd& P, int ncenter) {
  EanArgs a;
  const double expA = A.exponent, expB = B.exponent;
  a.p = expA + expB;
  const double mu = expA * expB / a.p;
  a.rec_p2 = 0.5 / a.p;
  for (int k = 0; k < 3; ++k) a.AB[k] = A.center[static_cast<size_t>(k)] - B.center[static_cast<size_t>(k)];
  const double AB2 = a.AB[0] * a.AB[0] + a.AB[1] * a.AB[1] + a.AB[2] * a.AB[2];
  const double MAB = std::exp(-mu * AB2);
  a.MABdps = MAB / a.p;
  for (int k = 0; k < 3; ++k) {
    a.centerP[k] = (A.center[static_cast<size_t>(k)] * expA + B.center[static_cast<size_t>(k)] * expB) / a.p;
    a.PA[k] = a.centerP[k] - A.center[static_cast<size_t>(k)];
  }
  a.idxLAB = A.L * (A.L + 1) / 2 + B.L + 1;
  a.maxD = -1;
  const int na = (A.L + 1) * (A.L + 2) / 2, nb = (B.L + 1) * (B.L + 2) / 2;
  for (int iA = 0; iA < na; ++iA)
    for (int iB = 0; iB < nb; ++iB) {
      a.ind1.push_back(A.indices[iA]);
      a.ind2.push_back(B.indices[iB]);
      if (A.indices[iA] >= 0 && B.indices[iB] >= 0)
        a.maxD = std::max(a.maxD, std::abs(P(A.indices[iA], B.indices[iB])));
    }
  int iA = A.centeridx, iB = B.centeridx;
  if (iA == iB) iA = iB = 1;
  a.idxRAB = (iA - 1) * ncenter + iB;
  return a;
}

EanArgs calceanargs(const Shell& s1, const Shell& s2, const Eigen::MatrixXd& P, int ncenter) {
  if (s1.L > s2.L) return calceanargs_core(s1, s2, P, ncenter);
  if (s1.L < s2.L) return calceanargs_core(s2, s1, P, ncenter);
  if (s1.centeridx >= s2.centeridx) return calceanargs_core(s1, s2, P, ncenter);
  return calceanargs_core(s2, s1, P, ncenter);
}

}  // namespace

LibretaEsp::LibretaEsp(const Wavefunction& w) {
  // doinitlibreta (sub.f90:4794): the original prints this error and continues ("then Multiwfn may crash")
  if (w.cell.dims > 0) throw Unsupported("Evaluation of ESP does not support periodic systems");
  // ---- formshell: merge identical GTFs (center, type, exponent) in first-occurrence order
  const int nprims = w.nprims(), nmo = w.nmo();
  std::vector<Primitive> effb;
  std::vector<char> flag(static_cast<size_t>(nprims), 0);
  Eigen::MatrixXd effCO = Eigen::MatrixXd::Zero(nmo, nprims);
  for (int i = 0; i < nprims; ++i) {
    if (flag[static_cast<size_t>(i)]) continue;
    const Primitive& bi = w.gtf.prims[static_cast<size_t>(i)];
    const int ne = static_cast<int>(effb.size());
    effb.push_back(bi);
    for (int j = i; j < nprims; ++j) {
      const Primitive& bj = w.gtf.prims[static_cast<size_t>(j)];
      if (bj.center == bi.center && bj.type == bi.type && bj.exp == bi.exp) {
        flag[static_cast<size_t>(j)] = 1;
        effCO.col(ne) += w.gtf.coef.col(j);
      }
    }
  }
  const int neff = static_cast<int>(effb.size());
  effCO.conservativeResize(nmo, neff);
  auto first_type = [](int L) { return L == 0 ? 1 : L == 1 ? 2 : L == 2 ? 5 : L == 3 ? 11 : L == 4 ? 21 : 36; };
  std::vector<Shell> shells;
  for (int ip = 0; ip < neff; ++ip) {
    const Primitive& e = effb[static_cast<size_t>(ip)];
    const int L = gtf_l(e.type);
    if (e.type != first_type(L)) continue;
    Shell s;
    s.center = w.atoms[static_cast<size_t>(e.center)].xyz_bohr;
    s.exponent = e.exp;
    s.centeridx = e.center + 1;
    s.L = L;
    for (int& x : s.indices) x = -1;
    for (int i = 0; i < neff; ++i) {
      const Primitive& f = effb[static_cast<size_t>(i)];
      if (f.center == e.center && f.exp == e.exp && gtf_l(f.type) == L) s.indices[canon_index(gtf_powers(f.type))] = i;
    }
    shells.push_back(s);
  }
  // ---- primP (formshell end): R uses the first nint(naelec) orbitals x2, U alpha+beta blocks, others MOocc
  Eigen::MatrixXd P = Eigen::MatrixXd::Zero(neff, neff);
  const int wt = static_cast<int>(w.kind);
  const int naint = static_cast<int>(std::lround(w.n_alpha())), nbint = static_cast<int>(std::lround(w.n_beta()));
  auto add_block = [&](int k0, int k1, double fac) {  // sum_{k=k0..k1-1} effCO(k,i) effCO(k,j)
    for (int i = 0; i < neff; ++i)
      for (int j = 0; j < neff; ++j) {
        double s = 0;
        for (int k = k0; k < k1; ++k) s += effCO(k, i) * effCO(k, j);
        P(i, j) += fac * s;
      }
  };
  if (wt == 0) {
    add_block(0, naint, 1.0);
    P *= 2;
  } else if (wt == 1) {
    int ibbeg = 1;
    for (; ibbeg <= nmo; ++ibbeg)
      if (w.spin[static_cast<size_t>(ibbeg - 1)] == Spin::Beta) break;
    const int ibend = ibbeg - 1 + nbint;
    add_block(0, naint, 1.0);
    if (nbint > 0) {
      Eigen::MatrixXd keep = P;
      P.setZero();
      add_block(ibbeg - 1, ibend, 1.0);
      P = keep + P;
    }
  } else {
    for (int i = 0; i < neff; ++i)
      for (int j = 0; j < neff; ++j)
        for (int k = 0; k < nmo; ++k) P(i, j) = P(i, j) + w.occ[static_cast<size_t>(k)] * effCO(k, i) * effCO(k, j);
  }
  // ---- formblock: group shell pairs by (idxRAB, idxLAB), entries in (i, j<=i) order
  const int ncenter = w.natoms();
  std::map<std::pair<int, int>, Block> by_key;  // key (idxLAB, idxRAB): iteration order = summation order
  for (size_t i = 0; i < shells.size(); ++i)
    for (size_t j = 0; j <= i; ++j) {
      const EanArgs a = calceanargs(shells[i], shells[j], P, ncenter);
      Block& b = by_key[{a.idxLAB, a.idxRAB}];
      b.idxLAB = a.idxLAB;
      b.KAB += 1;
      for (int k = 0; k < 3; ++k) b.AB[k] = a.AB[k];
      b.p.push_back(a.p);
      b.rec_p2.push_back(a.rec_p2);
      b.MABdps.push_back(a.MABdps);
      b.maxD.push_back(a.maxD);
      for (int k = 0; k < 3; ++k) b.centerP.push_back(a.centerP[k]);
      for (int k = 0; k < 3; ++k) b.PA.push_back(a.PA[k]);
      std::vector<double> row(a.ind1.size());
      for (size_t k = 0; k < a.ind1.size(); ++k)
        row[k] = (a.ind1[k] >= 0 && a.ind2[k] >= 0) ? P(a.ind1[k], a.ind2[k]) : 0.0;
      if (a.ind1[0] != a.ind2[0])
        for (double& v : row) v = v * 2;
      b.D.insert(b.D.end(), row.begin(), row.end());  // temporarily row-major per entry; transposed below
    }
  for (auto& [key, b] : by_key) {
    const int sps = lb::kShellPairSize[b.idxLAB - 1];
    std::vector<double> Dc(static_cast<size_t>(b.KAB) * static_cast<size_t>(sps));
    for (int i = 0; i < b.KAB; ++i)
      for (int k = 0; k < sps; ++k)
        Dc[static_cast<size_t>(i) + static_cast<size_t>(b.KAB) * static_cast<size_t>(k)] =
            b.D[static_cast<size_t>(i) * static_cast<size_t>(sps) + static_cast<size_t>(k)];
    b.D = std::move(Dc);
    blocks_.push_back(std::move(b));
  }
}

double LibretaEsp::operator()(const Vec3& C) const {
  std::vector<double> theta(lb::kMaxThetaSize + 8, 0.0), vrrbuf;
  double s = 0;
  for (const Block& b : blocks_) {  // eleesp2: eleesp2 = eleesp2 - eanblock(...)
    const int L = b.idxLAB - 1;
    const int ctrsz = lb::kCTRSize[L], vrr0 = lb::kVRRL0Start[L] - 1;
    vrrbuf.assign(static_cast<size_t>(b.KAB) * static_cast<size_t>(ctrsz), 0.0);
    for (int i = 0; i < b.KAB; ++i) {
      if (b.maxD[static_cast<size_t>(i)] > kZeroTol) {
        lb::EanVrrArgs a;
        for (int k = 0; k < 3; ++k) a.PC[k] = b.centerP[static_cast<size_t>(3 * i + k)] - C[static_cast<size_t>(k)];
        a.pRPC2 = b.p[static_cast<size_t>(i)] * (a.PC[0] * a.PC[0] + a.PC[1] * a.PC[1] + a.PC[2] * a.PC[2]);
        a.pRPC2_2 = a.pRPC2 * 2;
        a.rec_p2 = b.rec_p2[static_cast<size_t>(i)];
        a.MABpi = b.MABdps[static_cast<size_t>(i)] * kPI2;
        a.MexppRPC2 = a.MABpi * std::exp(-a.pRPC2);
        for (int k = 0; k < 3; ++k) a.PA[k] = b.PA[static_cast<size_t>(3 * i + k)];
        lb::kVrr[L](a, theta.data());
      } else {
        for (int j = 0; j < ctrsz; ++j) theta[static_cast<size_t>(vrr0 + j)] = 0.;
      }
      for (int j = 0; j < ctrsz; ++j)
        vrrbuf[static_cast<size_t>(i) + static_cast<size_t>(b.KAB) * static_cast<size_t>(j)] = theta[static_cast<size_t>(vrr0 + j)];
    }
    lb::kBlockHrr[L](b.AB, vrrbuf.data(), b.KAB, b.D.data(), theta.data());
    double sum = 0;
    const int t0 = lb::kTargetStart[L] - 1, n = lb::kShellPairSize[L];
    for (int k = 0; k < n; ++k) sum += theta[static_cast<size_t>(t0 + k)];
    s = s - sum;
  }
  return s;
}

}  // namespace openmtf::detail

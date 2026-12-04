// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// MK / CHELPG ESP fitting charges: port of population.f90 fitESP (igridtype 1/2) with setESPfitvdwr, setMKpt,
// setCHELPGpt, pointcloseatom, unitspherept, fitESP_calcESP (internal code, iESPcode=2) and util.f90 invmat/KROUT.
#include "openmtf/esp_fit.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>

#include "openmtf/realspace.hpp"
#include "openmtf/tables.hpp"

#include "fortran_fmt.hpp"
#include "libreta.hpp"

namespace openmtf {
namespace {

constexpr double kB2A = 0.529177210903;
constexpr double kPi = 3.141592653589793;

std::string F(double x, int w, int d) { return detail::fmt_F(x, w, d); }
std::string I(long v, int w) {
  std::string s = std::to_string(v);
  if (s.size() > static_cast<size_t>(w)) return std::string(static_cast<size_t>(w), '*');
  return std::string(static_cast<size_t>(w) - s.size(), ' ') + s;
}
std::string A2(const std::string& s) { return s.size() >= 2 ? s.substr(0, 2) : s + std::string(2 - s.size(), ' '); }
double sq(double x) { return x * x; }
long nint(double x) { return std::lround(x); }

// util.f90 invmat -> KROUT(MO=0, N, M=0); on a zero pivot the partially processed matrix is returned, as invmat does
Eigen::MatrixXd invmat(const Eigen::MatrixXd& in) {
  const int N = static_cast<int>(in.rows());
  Eigen::MatrixXd A0 = in;
  auto A = [&](int i, int j) -> double& { return A0(i - 1, j - 1); };
  if (N < 2) {
    if (A(1, 1) != 0.0) A(1, 1) = 1.0 / A(1, 1);
    return A0;
  }
  std::vector<int> INDX(static_cast<size_t>(N), 0);
  std::vector<double> TEMP(static_cast<size_t>(N) + 1, 0.0);
  const int NM1 = N - 1;
  int KM1 = 0;
  for (int K = 1; K <= NM1; ++K) {
    const int KP1 = K + 1;
    double P = std::abs(A(K, K));
    int L = K;
    for (int i = KP1; i <= N; ++i) {
      const double T = std::abs(A(i, K));
      if (P >= T) continue;
      P = T;
      L = i;
    }
    if (P == 0.0) return A0;
    P = A(L, K);
    INDX[static_cast<size_t>(K)] = L;
    if (K != L)
      for (int J = 1; J <= N; ++J) std::swap(A(K, J), A(L, J));
    if (K <= 1) {
      for (int J = KP1; J <= N; ++J) A(K, J) = A(K, J) / P;
    } else {
      for (int J = KP1; J <= N; ++J) {
        double dp = 0;
        for (int q = 1; q <= KM1; ++q) dp = dp + A(K, q) * A(q, J);
        A(K, J) = (A(K, J) - dp) / P;
      }
    }
    for (int i = KP1; i <= N; ++i) {
      double dp = 0;
      for (int q = 1; q <= K; ++q) dp = dp + A(i, q) * A(q, KP1);
      A(i, KP1) = A(i, KP1) - dp;
    }
    KM1 = K;
  }
  if (A(N, N) == 0.0) return A0;
  for (int J = 1; J <= NM1; ++J) {
    A(J, J) = 1.0 / A(J, J);
    for (int i = J + 1; i <= N; ++i) {
      double dp = 0;
      for (int q = J; q <= i - 1; ++q) dp = dp + A(i, q) * A(q, J);
      A(i, J) = -dp / A(i, i);
    }
  }
  A(N, N) = 1.0 / A(N, N);
  for (int NMK = 1; NMK <= NM1; ++NMK) {
    const int K = N - NMK, KP1 = K + 1;
    for (int J = KP1; J <= N; ++J) {
      TEMP[static_cast<size_t>(J)] = A(K, J);
      A(K, J) = 0.0;
    }
    for (int J = 1; J <= N; ++J) {
      double dp = 0;
      for (int q = KP1; q <= N; ++q) dp = dp + TEMP[static_cast<size_t>(q)] * A(q, J);
      A(K, J) = A(K, J) - dp;
    }
  }
  for (int NMJ = 1; NMJ <= NM1; ++NMJ) {
    const int J = N - NMJ, K = INDX[static_cast<size_t>(J)];
    if (J == K) continue;
    for (int i = 1; i <= N; ++i) std::swap(A(i, J), A(i, K));
  }
  return A0;
}

// unitspherept: numpt in, actual number of points out
std::vector<Vec3> unitspherept(int& numpt) {
  std::vector<Vec3> p;
  const double pi = 3.141592653589793;
  const int numequ = static_cast<int>(std::sqrt(numpt * pi));
  const int numvert = numequ / 2;
  int ipt = 0;
  for (int iv = 0; iv <= numvert; ++iv) {
    const double angz = static_cast<double>(iv) / numvert * pi;
    const double scalexy = std::sin(angz), z = std::cos(angz);
    int numxy = static_cast<int>(numequ * scalexy);
    if (numxy == 0) numxy = 1;
    for (int ih = 1; ih <= numxy; ++ih) {
      ++ipt;
      if (ipt > numpt) {
        numpt = ipt - 1;
        return p;
      }
      const double angxy = 2.0 * pi * ih / numxy;
      p.push_back({std::cos(angxy) * scalexy, std::sin(angxy) * scalexy, z});
    }
  }
  numpt = ipt;
  return p;
}

const std::vector<double>& uff_bohr() {
  static const std::vector<double> v = [] {
    std::vector<double> r;
    for (const auto& row : data_table("element_vdwr_UFF")) r.push_back(row.at(1) / kB2A);
    return r;
  }();
  return v;
}

}  // namespace

namespace {
// setESPfitvdwr + setMKpt/setCHELPGpt + fitESP_calcESP. fitESP prints a blank line before the points (blank_before).
void prepare_points(const Wavefunction& w, int igridtype, const EspFitOptions& o, bool blank_before, std::ostringstream& rep,
                    std::vector<Vec3>& cen, EspFitResult& res) {
  if (o.esp_type != 1 && o.esp_type != 2) throw std::invalid_argument("ESP fitting: esp_type must be 1 or 2");
  const int n = w.natoms();
  // setESPfitvdwr
  std::vector<double> vdwr(151, -1.0);
  auto name = [&](int z) {
    for (const auto& a : w.atoms)
      if (a.Z == z) return A2(a.symbol);
    return std::string("  ");
  };
  if (o.radii == 1) {
    if (igridtype == 1) {
      const double r[17] = {1.20, 1.20, 1.37, 1.45, 1.45, 1.50, 1.50, 1.40, 1.35, 1.30, 1.57, 1.65, 1.65, 1.8, 1.80, 1.75, 1.70};
      for (int z = 1; z <= 17; ++z) vdwr[static_cast<size_t>(z)] = r[z - 1] / kB2A;
    } else {
      for (int z = 1; z <= 18; ++z) vdwr[static_cast<size_t>(z)] = (z <= 2 ? 1.45 : z <= 6 ? 1.5 : z <= 10 ? 1.7 : 2.0) / kB2A;
    }
    rep << " Atomic radii used:\n";
    for (int z = 1; z <= 150; ++z) {
      bool present = false;
      for (const auto& a : w.atoms) present = present || a.Z == z;
      if (present && vdwr[static_cast<size_t>(z)] != -1.0)
        rep << " Element:" << name(z) << "     vdW radius (Angstrom):" << F(vdwr[static_cast<size_t>(z)] * kB2A, 6, 3) << "\n";
    }
    for (const auto& a : w.atoms)
      if (vdwr[static_cast<size_t>(a.Z)] == -1.0) {
        // ispecial=0: the original asks for the radius; pressing ENTER takes the UFF radius scaled by 1/1.2
        vdwr[static_cast<size_t>(a.Z)] = uff_bohr().at(static_cast<size_t>(a.Z)) / 1.2;
        rep << " \n vdW radius used in fitting for " << name(a.Z) << " is missing, input it in Angstrom, e.g. 1.7\n";
        rep << " Radius of " << name(a.Z) << " has been set to" << F(vdwr[static_cast<size_t>(a.Z)] * kB2A, 8, 4) << " Angstrom\n";
      }
  } else if (o.radii == 2) {
    for (const auto& a : w.atoms)
      if (vdwr[static_cast<size_t>(a.Z)] == -1.0) {
        vdwr[static_cast<size_t>(a.Z)] = uff_bohr().at(static_cast<size_t>(a.Z)) / 1.2;
        rep << " Radius of " << name(a.Z) << " has been set to" << F(vdwr[static_cast<size_t>(a.Z)] * kB2A, 8, 4) << " Angstrom\n";
      }
  } else {
    throw std::invalid_argument("ESP fitting: radii must be 1 or 2");
  }
  cen.assign(static_cast<size_t>(n), Vec3{});
  std::vector<double> cenr(static_cast<size_t>(n));
  for (int i = 0; i < n; ++i) {
    cen[static_cast<size_t>(i)] = w.atoms[static_cast<size_t>(i)].xyz_bohr;
    cenr[static_cast<size_t>(i)] = vdwr[static_cast<size_t>(w.atoms[static_cast<size_t>(i)].Z)];
  }
  std::vector<int> list = o.atoms;
  if (list.empty())
    for (int i = 1; i <= n; ++i) list.push_back(i);
  for (int a : list)
    if (a < 1 || a > n) throw std::invalid_argument("ESP fitting: atom index out of range");
  if (blank_before) rep << " \n";
  std::vector<Vec3>& pts = res.points;
  if (igridtype == 1) {  // setMKpt(2)
    const double dens = o.mk_density > 0 ? o.mk_density * kB2A * kB2A : 1.68017136515525;
    std::vector<double> layers = o.mk_layers.empty() ? std::vector<double>{1.4, 1.6, 1.8, 2.0} : o.mk_layers;
    double cutinner = layers[0];
    for (double s : layers) cutinner = std::min(cutinner, s);
    for (int a : list) {
      const int ic = a - 1;
      for (double scl : layers) {
        const double radius = cenr[static_cast<size_t>(ic)] * scl;
        int num = static_cast<int>(nint(4.0 * kPi * (radius * radius) * dens));
        std::vector<Vec3> sp = unitspherept(num);
        for (int ip = 0; ip < num; ++ip) {
          Vec3 p = sp[static_cast<size_t>(ip)];
          for (int d = 0; d < 3; ++d) p[d] = p[d] * radius;
          for (int d = 0; d < 3; ++d) p[d] = p[d] + cen[static_cast<size_t>(ic)][d];
          bool ok = true;
          for (int j = 0; j < n; ++j) {
            if (j == ic) continue;
            const double d2 = sq(cen[static_cast<size_t>(j)][0] - p[0]) + sq(cen[static_cast<size_t>(j)][1] - p[1]) +
                              sq(cen[static_cast<size_t>(j)][2] - p[2]);
            if (d2 < sq(cenr[static_cast<size_t>(j)] * cutinner)) {
              ok = false;
              break;
            }
          }
          if (ok) pts.push_back(p);
        }
      }
    }
    rep << " Number of MK fitting points used:" << I(static_cast<long>(pts.size()), 10) << "\n";
  } else {  // setCHELPGpt
    const double fitspc = o.chelpg_spacing > 0 ? o.chelpg_spacing : 0.566917796573677;
    const double extdis = o.chelpg_extension > 0 ? o.chelpg_extension : 5.29123276802099;
    double lo[3], hi[3];
    for (int d = 0; d < 3; ++d) {
      lo[d] = hi[d] = cen[0][d];
      for (int i = 1; i < n; ++i) {
        lo[d] = std::min(lo[d], cen[static_cast<size_t>(i)][d]);
        hi[d] = std::max(hi[d], cen[static_cast<size_t>(i)][d]);
      }
      lo[d] = lo[d] - extdis;
      hi[d] = hi[d] + extdis;
    }
    const int nx = static_cast<int>((hi[0] - lo[0]) / fitspc) + 1, ny = static_cast<int>((hi[1] - lo[1]) / fitspc) + 1,
              nz = static_cast<int>((hi[2] - lo[2]) / fitspc) + 1;
    std::vector<double> dis(static_cast<size_t>(n));
    std::vector<char> inlist(static_cast<size_t>(n) + 1, 0);
    for (int a : list) inlist[static_cast<size_t>(a)] = 1;
    for (int ix = 0; ix <= nx; ++ix)
      for (int iy = 0; iy <= ny; ++iy)
        for (int iz = 0; iz <= nz; ++iz) {
          const double x = lo[0] + ix * fitspc, y = lo[1] + iy * fitspc, z = lo[2] + iz * fitspc;
          int ic;
          for (ic = 0; ic < n; ++ic) {
            dis[static_cast<size_t>(ic)] = std::sqrt(sq(cen[static_cast<size_t>(ic)][0] - x) + sq(cen[static_cast<size_t>(ic)][1] - y) +
                                                     sq(cen[static_cast<size_t>(ic)][2] - z));
            if (dis[static_cast<size_t>(ic)] <= cenr[static_cast<size_t>(ic)]) break;
          }
          if (ic != n) continue;
          bool any = false;
          for (double d : dis) any = any || d <= extdis;
          if (!any) continue;
          // pointcloseatom
          double d2min = 1e10;
          int iclose = 0;
          for (int i = 0; i < n; ++i) {
            if (w.atoms[static_cast<size_t>(i)].Z < 1) continue;
            const double d2 = sq(x - cen[static_cast<size_t>(i)][0]) + sq(y - cen[static_cast<size_t>(i)][1]) + sq(z - cen[static_cast<size_t>(i)][2]);
            if (d2 < d2min) {
              iclose = i + 1;
              d2min = d2;
            }
          }
          if (inlist[static_cast<size_t>(iclose)]) pts.push_back({x, y, z});
        }
    rep << " Number of CHELPG fitting points used:" << I(static_cast<long>(pts.size()), 10) << "\n";
  }
  // fitESP_calcESP (internal code, LIBRETA)
  rep << " Calculating ESP at fitting points, please wait...\n \n";
  const size_t np = pts.size();
  res.esp.resize(np);
  if (o.esp_type == 1) {
    FuncParams par;
    par.esp_code = EspCode::Libreta;
    const Eigen::VectorXd v = evaluate(w, Func::EspTotal, pts, par, EvalOptions{.nthreads = o.nthreads});
    for (size_t k = 0; k < np; ++k) res.esp[k] = v(static_cast<Eigen::Index>(k));
  } else {
    const detail::LibretaEsp ele(w);
    for (size_t k = 0; k < np; ++k) res.esp[k] = ele(pts[k]);
  }
}
}  // namespace

EspFitResult esp_fit_charges(const Wavefunction& w, int method, const EspFitOptions& o) {
  if (method != 12 && method != 13) throw std::invalid_argument("ESP fitting: method must be 12 (CHELPG) or 13 (MK)");
  const int igridtype = method == 13 ? 1 : 2;
  const int n = w.natoms();
  std::ostringstream rep;
  std::vector<Vec3> cen;
  EspFitResult res;
  prepare_points(w, igridtype, o, true, rep, cen, res);
  const std::vector<Vec3>& pts = res.points;
  const size_t np = pts.size();
  // fit
  const int m = n + 1;
  Eigen::MatrixXd A = Eigen::MatrixXd::Zero(m, m);
  auto dist = [&](const Vec3& p, int i) {
    const Vec3& c = cen[static_cast<size_t>(i)];
    return std::sqrt(sq(p[0] - c[0]) + sq(p[1] - c[1]) + sq(p[2] - c[2]));
  };
  for (int i = 0; i < n; ++i)
    for (int j = i; j < n; ++j) {
      double s = 0;
      for (size_t k = 0; k < np; ++k) s = s + 1.0 / dist(pts[k], i) / dist(pts[k], j);
      A(i, j) = s;
      A(j, i) = s;
    }
  for (int i = 0; i < n; ++i) A(n, i) = A(i, n) = 1.0;
  Eigen::VectorXd B = Eigen::VectorXd::Zero(m);
  for (int i = 0; i < n; ++i) {
    double s = 0;
    for (size_t k = 0; k < np; ++k) s = s + res.esp[k] / dist(pts[k], i);
    B[i] = s;
  }
  double zsum = 0;
  for (const auto& a : w.atoms) zsum = zsum + a.nuclear_charge;
  B[n] = o.esp_type == 1 ? zsum - w.n_electrons() : -w.n_electrons();
  const Eigen::MatrixXd Ainv = invmat(A);
  res.charge = Eigen::VectorXd(n);
  for (int i = 0; i < n; ++i) {
    double s = 0;
    for (int j = 0; j < m; ++j) s = s + Ainv(i, j) * B[j];
    res.charge[i] = s;
  }
  rep << " \n   Center       Charge\n";
  for (int i = 0; i < n; ++i)
    rep << I(i + 1, 6) << "(" << A2(w.atoms[static_cast<size_t>(i)].symbol) << ")" << F(res.charge[i], 15, 10) << "\n";
  rep << " Sum of charges:" << F(res.charge.sum(), 15, 10) << "\n";
  for (int d = 0; d < 3; ++d) {
    double s = 0;
    for (int i = 0; i < n; ++i) s = s + cen[static_cast<size_t>(i)][d] * res.charge[i];
    res.dipole[d] = s;
  }
  rep << " \n Dipole moment from fitted atomic charges (a.u.):\n";
  rep << " X=" << F(res.dipole[0], 12, 6) << "   Y=" << F(res.dipole[1], 12, 6) << "   Z=" << F(res.dipole[2], 12, 6)
      << "   Norm=" << F(std::sqrt(sq(res.dipole[0]) + sq(res.dipole[1]) + sq(res.dipole[2])), 12, 6) << "\n \n";
  double rmse = 0, v2 = 0;
  for (size_t k = 0; k < np; ++k) {
    double e = 0;
    for (int i = 0; i < n; ++i) e = e + res.charge[i] / dist(pts[k], i);
    rmse = rmse + sq(res.esp[k] - e);
  }
  for (size_t k = 0; k < np; ++k) v2 = v2 + sq(res.esp[k]);
  res.rrmse = std::sqrt(rmse / v2);
  res.rmse = std::sqrt(rmse / static_cast<double>(np));
  rep << " Fitting error:\n RMSE:" << F(res.rmse, 12, 6) << " a.u.   RRMSE:" << F(res.rrmse, 12, 6) << "\n";
  if (o.fragment) {
    double q = 0, z = 0;
    for (int a : *o.fragment) {
      q += res.charge[a - 1];
      z += w.atoms[static_cast<size_t>(a - 1)].nuclear_charge;
    }
    res.fragment_charge = q;
    res.fragment_population = z - q;
    rep << " \n Fragment charge:" << F(q, 14, 8) << "\n Fragment population:" << F(z - q, 14, 8) << "\n";
  }
  res.report = rep.str();
  return res;
}

namespace {

struct EqvList {
  std::vector<std::vector<int>> groups;  // 0-based centres
};

void showeqvcons(const Wavefunction& w, const EqvList& e, std::ostringstream& rep) {
  bool any = false;
  for (const auto& g : e.groups) any = any || g.size() > 1;
  if (!any) {
    rep << " No atom equivalence constraint is imposed in this fitting stage\n";
    return;
  }
  rep << " Atom equivalence constraint imposed in this fitting stage:\n";
  int icons = 0;
  for (const auto& g : e.groups) {
    if (g.size() <= 1) continue;
    rep << " Constraint" << I(++icons, 4) << ":";
    for (int a : g) rep << I(a + 1, 5) << "(" << A2(w.atoms[static_cast<size_t>(a)].symbol) << ")";
    rep << " \n";
  }
}

// RESPiter; returns false on convergence failure
bool respiter(const Wavefunction& w, double ha, double hb, const std::vector<Vec3>& cen, const std::vector<Vec3>& pts,
              const std::vector<double>& esp, const std::vector<std::pair<std::vector<int>, double>>& cons, const EqvList& eqv,
              int esp_type, int maxiter, double conv, Eigen::VectorXd& charge, std::ostringstream& rep) {
  const int n = static_cast<int>(cen.size()), nc = static_cast<int>(cons.size());
  if (ha == 0)
    rep << " Since restraint strength was set to zero, no iteration will be carried out\n";
  else
    rep << " Convergence criterion:" << F(conv, 14, 10) << "\n Hyperbolic restraint strength (a):" << F(ha, 9, 6)
        << "    Tightness (b):" << F(hb, 9, 6) << "\n";
  const int md = n + nc + 1;
  Eigen::MatrixXd A = Eigen::MatrixXd::Zero(md, md);
  auto dist = [&](const Vec3& p, int i) {
    return std::sqrt(sq(p[0] - cen[static_cast<size_t>(i)][0]) + sq(p[1] - cen[static_cast<size_t>(i)][1]) + sq(p[2] - cen[static_cast<size_t>(i)][2]));
  };
  for (int i = 0; i < n; ++i)
    for (int j = i; j < n; ++j) {
      double t = 0;
      for (const auto& p : pts) t = t + 1.0 / dist(p, i) / dist(p, j);
      A(i, j) = A(i, j) + t * 1.0;
      A(j, i) = A(i, j);
    }
  for (int i = 0; i < n; ++i) A(n, i) = A(i, n) = 1.0;
  for (int c = 0; c < nc; ++c)
    for (int a : cons[static_cast<size_t>(c)].first) A(a, n + 1 + c) = A(n + 1 + c, a) = 1.0;
  const Eigen::MatrixXd Abk = A;
  Eigen::VectorXd B = Eigen::VectorXd::Zero(md);
  for (int i = 0; i < n; ++i) {
    double t = 0;
    for (size_t k = 0; k < pts.size(); ++k) t = t + esp[k] / dist(pts[k], i);
    B[i] = B[i] + t * 1.0;
  }
  double zsum = 0;
  for (const auto& a : w.atoms) zsum = zsum + a.nuclear_charge;
  B[n] = esp_type == 1 ? zsum - w.n_electrons() : -w.n_electrons();
  for (int c = 0; c < nc; ++c) B[n + 1 + c] = cons[static_cast<size_t>(c)].second;
  const int ne = static_cast<int>(eqv.groups.size());
  const int mde = ne + nc + 1;
  Eigen::VectorXd q = Eigen::VectorXd::Zero(md), qold;
  int iter;
  for (iter = 1; iter <= maxiter; ++iter) {
    qold = q;
    for (int i = 0; i < n; ++i) {
      if (w.atoms[static_cast<size_t>(i)].Z == 1) continue;
      A(i, i) = Abk(i, i) + ha / std::sqrt(q[i] * q[i] + hb * hb);
    }
    Eigen::MatrixXd At = Eigen::MatrixXd::Zero(mde, md), Ae = Eigen::MatrixXd::Zero(mde, mde);
    Eigen::VectorXd Be = Eigen::VectorXd::Zero(mde);
    for (int e = 0; e < ne; ++e)
      for (int r : eqv.groups[static_cast<size_t>(e)]) {
        for (int c = 0; c < md; ++c) At(e, c) = At(e, c) + A(r, c);
        Be[e] = Be[e] + B[r];
      }
    for (int k = 0; k < nc + 1; ++k) {
      At.row(ne + k) = A.row(n + k);
      Be[ne + k] = B[n + k];
    }
    for (int e = 0; e < ne; ++e)
      for (int c : eqv.groups[static_cast<size_t>(e)])
        for (int r = 0; r < mde; ++r) Ae(r, e) = Ae(r, e) + At(r, c);
    for (int k = 0; k < nc + 1; ++k) Ae.col(ne + k) = At.col(n + k);
    const Eigen::MatrixXd Ai = invmat(Ae);
    Eigen::VectorXd qe(mde);
    for (int r = 0; r < mde; ++r) {
      double s = 0;
      for (int c = 0; c < mde; ++c) s = s + Ai(r, c) * Be[c];
      qe[r] = s;
    }
    for (int e = 0; e < ne; ++e)
      for (int a : eqv.groups[static_cast<size_t>(e)]) q[a] = qe[e];
    if (ha == 0) break;
    double dmax = 0;
    for (int i = 0; i < n; ++i) dmax = std::max(dmax, std::abs(q[i] - qold[i]));
    rep << " Iter:" << I(iter, 4) << "   Maximum charge variation:" << F(dmax, 16, 10) << "\n";
    if (dmax < conv) break;
  }
  if (iter == maxiter + 1) {
    rep << " Error: Convergence failed!\n";
    return false;
  }
  if (ha != 0) rep << " Successfully converged!\n";
  charge = q.head(n);
  return true;
}

}  // namespace

RespResult resp_charges(const Wavefunction& w, const RespOptions& o) {
  if (o.grid_type != 1 && o.grid_type != 2) throw std::invalid_argument("RESP: grid_type must be 1 (MK) or 2 (CHELPG)");
  const int n = w.natoms();
  std::ostringstream rep;
  std::vector<Vec3> cen;
  RespResult res;
  EspFitOptions po = o.points;
  po.atoms.clear();
  prepare_points(w, o.grid_type, po, false, rep, cen, res);
  rep << " \n";
  // bonding matrix and stage-2 lists (needed for two-stage RESP or the CH2/CH3 equivalence)
  std::vector<int> chlist;
  EqvList eqvH;
  if (o.two_stage || o.equivalence == 2) {
    static const std::vector<double> covr = [] {
      std::vector<double> v;
      for (const auto& row : data_table("element_covr")) v.push_back(row.at(1) / kB2A);
      return v;
    }();
    std::vector<std::vector<int>> bonded(static_cast<size_t>(n), std::vector<int>(static_cast<size_t>(n), 0));
    for (int i = 0; i < n; ++i)
      for (int j = i + 1; j < n; ++j) {
        const double d = std::sqrt(sq(cen[static_cast<size_t>(i)][0] - cen[static_cast<size_t>(j)][0]) +
                                   sq(cen[static_cast<size_t>(i)][1] - cen[static_cast<size_t>(j)][1]) +
                                   sq(cen[static_cast<size_t>(i)][2] - cen[static_cast<size_t>(j)][2]));
        if (d < (covr.at(static_cast<size_t>(w.atoms[static_cast<size_t>(i)].Z)) + covr.at(static_cast<size_t>(w.atoms[static_cast<size_t>(j)].Z))) * 1.15)
          bonded[static_cast<size_t>(i)][static_cast<size_t>(j)] = 1;
        bonded[static_cast<size_t>(j)][static_cast<size_t>(i)] = bonded[static_cast<size_t>(i)][static_cast<size_t>(j)];
      }
    std::vector<char> seen(static_cast<size_t>(n), 0);
    for (int i = 0; i < n; ++i) {
      if (w.atoms[static_cast<size_t>(i)].Z != 6) continue;
      int nbond = 0, nH = 0, nC = 0;
      std::vector<int> hl;
      for (int j = 0; j < n; ++j) {
        nbond += bonded[static_cast<size_t>(i)][static_cast<size_t>(j)];
        if (bonded[static_cast<size_t>(i)][static_cast<size_t>(j)] == 1) {
          if (w.atoms[static_cast<size_t>(j)].Z == 1) {
            ++nH;
            hl.push_back(j);
          } else if (w.atoms[static_cast<size_t>(j)].Z == 6) {
            ++nC;
          }
        }
      }
      if (nbond == 4 || (nH == 2 && nC == 1)) {
        chlist.push_back(i);
        eqvH.groups.push_back({i});
        seen[static_cast<size_t>(i)] = 1;
        if (nH > 0) {
          eqvH.groups.push_back({});
          for (int h : hl) {
            chlist.push_back(h);
            eqvH.groups.back().push_back(h);
            seen[static_cast<size_t>(h)] = 1;
          }
        }
      }
    }
    for (int i = 0; i < n; ++i)
      if (!seen[static_cast<size_t>(i)]) eqvH.groups.push_back({i});
  }
  std::vector<std::pair<std::vector<int>, double>> cons;
  if (!o.charge_constraints.empty()) {
    int ic = 0;
    for (const auto& c : o.charge_constraints) {
      std::vector<int> z;
      for (int a : c.first) {
        if (a < 1 || a > n) throw std::invalid_argument("RESP: charge constraint atom out of range");
        z.push_back(a - 1);
      }
      cons.push_back({z, c.second});
      rep << " Charge constraint" << I(++ic, 4) << ":" << I(static_cast<long>(z.size()), 4) << " atoms, charge:" << F(c.second, 12, 6) << "\n";
    }
  } else {
    rep << " No charge constraint is imposed in this stage\n";
  }
  EqvList eqv;
  for (int i = 0; i < n; ++i) eqv.groups.push_back({i});
  if (o.equivalence == 1) {
    eqv.groups.clear();
    std::vector<char> seen(static_cast<size_t>(n), 0);
    for (const auto& g : o.equivalence_groups) {
      eqv.groups.push_back({});
      for (int a : g) {
        if (a < 1 || a > n) throw std::invalid_argument("RESP: equivalence atom out of range");
        eqv.groups.back().push_back(a - 1);
        seen[static_cast<size_t>(a - 1)] = 1;
      }
    }
    for (int i = 0; i < n; ++i)
      if (!seen[static_cast<size_t>(i)]) eqv.groups.push_back({i});
  } else if (o.equivalence == 2 && !o.two_stage) {
    eqv = eqvH;
  } else if (o.equivalence != 0 && o.equivalence != 2) {
    throw std::invalid_argument("RESP: equivalence must be 0, 1 or 2");
  }
  showeqvcons(w, eqv, rep);
  rep << " \n";
  const int etype = o.points.esp_type;
  Eigen::VectorXd q;
  if (o.two_stage) {
    rep << " **** Stage 1: RESP fitting under weak hyperbolic penalty\n";
    if (!respiter(w, o.hyper_a_1, o.hyper_b, cen, res.points, res.esp, cons, eqv, etype, o.max_iter, o.conv, res.stage1_charge, rep))
      throw std::runtime_error("RESP: convergence failed in stage 1");
    rep << " \n **** Stage 2: RESP fitting under strong hyperbolic penalty\n";
    if (!chlist.empty()) {
      showeqvcons(w, eqvH, rep);
      rep << " Fitting objects: sp3 carbons, methyl carbons and hydrogens attached to them\n Indices of these atoms:\n";
      for (size_t i = 0; i < chlist.size(); ++i) {
        rep << I(chlist[i] + 1, 5) << A2(w.atoms[static_cast<size_t>(chlist[i])].symbol);
        if ((i + 1) % 10 == 0) rep << " \n";
      }
      std::vector<std::pair<std::vector<int>, double>> cons2;
      for (int i = 0; i < n; ++i)
        if (std::find(chlist.begin(), chlist.end(), i) == chlist.end()) cons2.push_back({{i}, res.stage1_charge[i]});
      rep << " \n";
      if (!respiter(w, o.hyper_a_2, o.hyper_b, cen, res.points, res.esp, cons2, eqvH, etype, o.max_iter, o.conv, q, rep))
        throw std::runtime_error("RESP: convergence failed in stage 2");
    } else {
      rep << " Stage 2 of standard RESP fitting is skipped since no atom needs to be fitted\n";
      q = res.stage1_charge;
    }
  } else {
    rep << " One-stage restrainted ESP fitting iteration has started\n";
    if (!respiter(w, o.hyper_a, o.hyper_b, cen, res.points, res.esp, cons, eqv, etype, o.max_iter, o.conv, q, rep))
      throw std::runtime_error("RESP: convergence failed");
  }
  res.charge = q;
  rep << " \n   Center       Charge\n";
  for (int i = 0; i < n; ++i) rep << I(i + 1, 6) << "(" << A2(w.atoms[static_cast<size_t>(i)].symbol) << ")" << F(q[i], 15, 10) << "\n";
  rep << " Sum of charges:" << F(q.sum(), 15, 10) << "\n";
  double rmse = 0, v2 = 0;
  for (size_t k = 0; k < res.points.size(); ++k) {
    double e = 0;
    for (int i = 0; i < n; ++i)
      e = e + q[i] / std::sqrt(sq(res.points[k][0] - cen[static_cast<size_t>(i)][0]) + sq(res.points[k][1] - cen[static_cast<size_t>(i)][1]) +
                               sq(res.points[k][2] - cen[static_cast<size_t>(i)][2]));
    rmse = rmse + sq(res.esp[k] - e);
  }
  for (double v : res.esp) v2 = v2 + sq(v);
  res.rrmse = std::sqrt(rmse / v2);
  res.rmse = std::sqrt(rmse / static_cast<double>(res.points.size()));
  rep << " RMSE:" << F(res.rmse, 12, 6) << "   RRMSE:" << F(res.rrmse, 12, 6) << "\n";
  if (o.points.fragment) {
    double s = 0, z = 0;
    for (int a : *o.points.fragment) {
      s += q[a - 1];
      z += w.atoms[static_cast<size_t>(a - 1)].nuclear_charge;
    }
    res.fragment_charge = s;
    res.fragment_population = z - s;
    rep << " \n Fragment charge:" << F(s, 14, 8) << "\n Fragment population:" << F(z - s, 14, 8) << "\n";
  }
  res.report = rep.str();
  return res;
}

}  // namespace openmtf

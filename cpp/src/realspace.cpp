// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Standard real-space functions, Multiwfn function.f90 `calcfuncall`. Each case names the original routine; the
// arithmetic follows it (summation order over orbitals, special values at rho = 0 etc.) so that results agree to
// the printed digits. EDF core density enters exactly where the original adds it (fdens, fgrad, flapl,
// calchessmat_dens) and nowhere else.
#include "openmtf/realspace.hpp"

#include <array>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "openmtf/gtf.hpp"
#include "openmtf/tables.hpp"

#include "esp.hpp"
#include "fortran_pow.hpp"
#include "esp_old.hpp"
#include "libreta.hpp"
#include "mwfn_linalg.hpp"
#include "promol.hpp"
#include "orbeval.hpp"
#include "pbc.hpp"
#include "userfunc.hpp"

namespace openmtf {

namespace {

using detail::gtf_block;

struct Work {
  Eigen::MatrixXd G, Phi, tmp;  // Phi: nmo x ncol (val | dx dy dz | dxx dyy dzz dxy dxz dyz)
  // occupied-orbital rows of the wavefunction being evaluated; a Work lives within one evaluation call
  const Wavefunction* owner = nullptr;
  std::optional<detail::OccupiedOrbitals> occorb;
};

bool open_shell(const Wavefunction& w) {
  return w.kind == WfnKind::UnrestrictedSD || w.kind == WfnKind::RestrictedOpenShell ||
         w.kind == WfnKind::UnrestrictedMC;
}

// Multiwfn orbderv for all orbitals up to `deriv`
void orbitals(const Wavefunction& w, const Vec3& p, int deriv, double expcutoff, Work& k) {
  gtf_block(w, p, deriv, expcutoff, k.G);
  if (k.owner != &w || !k.occorb) {
    k.occorb.emplace(w);
    k.owner = &w;
  }
  k.occorb->eval(w, k.G, k.Phi, k.tmp);  // every user weights the orbitals by occupation; unoccupied rows are 0
}

struct RhoGH {  // calchessmat_dens / fgrad / fdens (with EDF)
  double rho = 0, g[3] = {0, 0, 0}, h[6] = {0, 0, 0, 0, 0, 0};  // h: xx yy zz xy xz yz
};

RhoGH rho_derivs(const Wavefunction& w, const Vec3& p, int deriv, const Work& k) {
  RhoGH r;
  const int nmo = w.nmo();
  double g[3] = {0, 0, 0}, h[6] = {0, 0, 0, 0, 0, 0};
  for (int i = 0; i < nmo; ++i) {
    const double occ = w.occ[static_cast<size_t>(i)];
    const double v = k.Phi(i, 0);
    r.rho += occ * v * v;
    if (deriv >= 1)
      for (int c = 0; c < 3; ++c) g[c] += occ * v * k.Phi(i, 1 + c);
    if (deriv >= 2) {
      const double gx = k.Phi(i, 1), gy = k.Phi(i, 2), gz = k.Phi(i, 3);
      h[0] += occ * (gx * gx + v * k.Phi(i, 4));
      h[1] += occ * (gy * gy + v * k.Phi(i, 5));
      h[2] += occ * (gz * gz + v * k.Phi(i, 6));
      h[3] += occ * (gx * gy + k.Phi(i, 7) * v);
      h[4] += occ * (gx * gz + k.Phi(i, 8) * v);
      h[5] += occ * (gy * gz + k.Phi(i, 9) * v);
    }
  }
  for (int c = 0; c < 3; ++c) r.g[c] = 2 * g[c];
  for (int c = 0; c < 6; ++c) r.h[c] = 2 * h[c];
  if (!w.edf.empty()) {
    const detail::EdfValue e = detail::edf_at(w, p, deriv);
    r.rho += e.v;
    for (int c = 0; c < 3; ++c) r.g[c] += e.g[c];
    for (int c = 0; c < 6; ++c) r.h[c] += e.h[c];
  }
  return r;
}

double sumsq3(const double* g) { return g[0] * g[0] + g[1] * g[1] + g[2] * g[2]; }

// fspindens: alpha and beta orbital densities (no EDF)
void spin_densities(const Wavefunction& w, const Work& k, double& a, double& b) {
  a = b = 0;
  for (int i = 0; i < w.nmo(); ++i) {
    const double occ = w.occ[static_cast<size_t>(i)], v = k.Phi(i, 0);
    switch (w.spin[static_cast<size_t>(i)]) {
      case Spin::Alpha: a += occ * v * v; break;
      case Spin::Beta: b += occ * v * v; break;
      case Spin::AlphaBeta:
        a += occ / 2.0 * v * v;
        b += occ / 2.0 * v * v;
        break;
    }
  }
}

double laplacian_t(const Wavefunction& w, const Vec3& p, const Work& k, double laplfac) {  // flapl 't'
  double lx = 0, ly = 0, lz = 0;
  for (int i = 0; i < w.nmo(); ++i) {
    const double occ = w.occ[static_cast<size_t>(i)], v = k.Phi(i, 0);
    lx += occ * (k.Phi(i, 1) * k.Phi(i, 1) + v * k.Phi(i, 4));
    ly += occ * (k.Phi(i, 2) * k.Phi(i, 2) + v * k.Phi(i, 5));
    lz += occ * (k.Phi(i, 3) * k.Phi(i, 3) + v * k.Phi(i, 6));
  }
  lx *= 2;
  ly *= 2;
  lz *= 2;
  if (!w.edf.empty()) {
    const detail::EdfValue e = detail::edf_at(w, p, 2);
    lx += e.h[0];
    ly += e.h[1];
    lz += e.h[2];
  }
  return (lx + ly + lz) * laplfac;
}

double rdg_value(double rho, double sumgrad2, double maxrho) {  // fgrad 'r'
  if (maxrho != 0.0 && rho >= maxrho) return 100.0;
  if (sumgrad2 == 0.0 || rho == 0.0) return 999.0;
  return 0.161620459673995 * std::sqrt(sumgrad2) / std::pow(rho, 4.0 / 3.0);
}

constexpr double kFc = 2.871234000;      // Thomas-Fermi constant (3/10)(3 pi^2)^(2/3), as in ELF_LOL
constexpr double kFcPol = 4.557799872;   // spin-polarized (3/10)(6 pi^2)^(2/3)

double elf_lol(const Wavefunction& w, const Vec3& p, Work& k, bool is_elf, const FuncParams& par, double expcutoff) {
  const bool closed = !open_shell(w);
  if (par.elflol_type == 1) {  // Tsirelson's definitions
    orbitals(w, p, 2, expcutoff, k);
    const RhoGH r = rho_derivs(w, p, 1, k);
    double Dh;
    if (closed) {
      Dh = kFc * std::pow(r.rho, 5.0 / 3.0);
    } else {
      double a, b;
      spin_densities(w, k, a, b);
      const double spin = a - b;
      const double ra = (spin + r.rho) / 2.0, rb = (r.rho - spin) / 2.0;
      Dh = kFcPol * (std::pow(ra, 5.0 / 3.0) + std::pow(rb, 5.0 / 3.0));
    }
    const double gn = std::sqrt(sumsq3(r.g));
    const double lap = laplacian_t(w, p, k, par.laplfac);
    if (is_elf) {
      const double D = Dh - (1 / 9.0) * gn * gn / r.rho + (1 / 6.0) * lap;
      return 1 / (1 + (D / Dh) * (D / Dh));
    }
    const double D = Dh + (1 / 72.0) * gn * gn / r.rho + (1 / 6.0) * lap;
    const double t = Dh / D;
    return 1.0 / (1.0 / t + 1);
  }
  orbitals(w, p, 1, expcutoff, k);
  const int nmo = w.nmo();
  double D = 0, rho = 0, ra = 0, rb = 0, Dh = 0;
  double gr[3] = {0, 0, 0}, ga[3] = {0, 0, 0}, gb[3] = {0, 0, 0};
  if (is_elf) {
    if (closed) {
      for (int i = 0; i < nmo; ++i) {
        const double occ = w.occ[static_cast<size_t>(i)], v = k.Phi(i, 0);
        rho += occ * v * v;
        for (int c = 0; c < 3; ++c) gr[c] += 2.0 * occ * v * k.Phi(i, 1 + c);
        D += occ * (k.Phi(i, 1) * k.Phi(i, 1) + k.Phi(i, 2) * k.Phi(i, 2) + k.Phi(i, 3) * k.Phi(i, 3));
      }
      D /= 2.0;
      if (rho != 0.0) D -= sumsq3(gr) / rho / 8.0;
      Dh = kFc * std::pow(rho, 5.0 / 3.0);
    } else {
      for (int i = 0; i < nmo; ++i) {
        const Spin s = w.spin[static_cast<size_t>(i)];
        double occ = w.occ[static_cast<size_t>(i)];
        const double v = k.Phi(i, 0);
        double occnow = (s == Spin::AlphaBeta) ? occ / 2.0 : occ;
        if (s == Spin::Alpha || s == Spin::AlphaBeta) {
          ra += occnow * v * v;
          for (int c = 0; c < 3; ++c) ga[c] += 2.0 * occnow * v * k.Phi(i, 1 + c);
        }
        if (s == Spin::Beta || s == Spin::AlphaBeta) {
          rb += occnow * v * v;
          for (int c = 0; c < 3; ++c) gb[c] += 2.0 * occnow * v * k.Phi(i, 1 + c);
        }
        D += occ * (k.Phi(i, 1) * k.Phi(i, 1) + k.Phi(i, 2) * k.Phi(i, 2) + k.Phi(i, 3) * k.Phi(i, 3));
      }
      D /= 2.0;
      if (ra != 0.0) D -= sumsq3(ga) / ra / 8;
      if (rb != 0.0) D -= sumsq3(gb) / rb / 8;
      Dh = kFcPol * (std::pow(ra, 5.0 / 3.0) + std::pow(rb, 5.0 / 3.0));
    }
    switch (par.elflol_type) {
      case 0:
        if (par.elf_addminimal) D += 1e-5;
        return 1 / (1 + (D / Dh) * (D / Dh));
      case 2:
        if (par.elf_addminimal) D += 1e-5;
        return 1 / (1 + (D / Dh));
      case 3: return D / Dh;
      default: throw std::invalid_argument("ELFLOL_type must be 0..3");
    }
  }
  // LOL
  double t = 0;
  if (closed) {
    for (int i = 0; i < nmo; ++i) {
      const double occ = w.occ[static_cast<size_t>(i)], v = k.Phi(i, 0);
      rho += occ * v * v;
      t += occ * (k.Phi(i, 1) * k.Phi(i, 1) + k.Phi(i, 2) * k.Phi(i, 2) + k.Phi(i, 3) * k.Phi(i, 3));
    }
    t /= 2.0;
    Dh = kFc * std::pow(rho, 5.0 / 3.0);
  } else {
    for (int i = 0; i < nmo; ++i) {
      const Spin s = w.spin[static_cast<size_t>(i)];
      const double occ = w.occ[static_cast<size_t>(i)], v = k.Phi(i, 0);
      const double occnow = (s == Spin::AlphaBeta) ? occ / 2.0 : occ;
      if (s == Spin::Alpha || s == Spin::AlphaBeta) ra += occnow * v * v;
      if (s == Spin::Beta || s == Spin::AlphaBeta) rb += occnow * v * v;
      t += occ * (k.Phi(i, 1) * k.Phi(i, 1) + k.Phi(i, 2) * k.Phi(i, 2) + k.Phi(i, 3) * k.Phi(i, 3));
    }
    t /= 2.0;
    Dh = kFcPol * (std::pow(ra, 5.0 / 3.0) + std::pow(rb, 5.0 / 3.0));
  }
  if (t != 0.0) t = Dh / t;
  if (par.elflol_type == 2) return 1.0 / ((1.0 / t) * (1.0 / t) + 1);
  if (par.elflol_type == 0) return 1.0 / (1.0 / t + 1);
  throw std::invalid_argument("LOL is defined for ELFLOL_type 0, 1, 2");
}


// ---- functions 8, 17, 19, 20, 21, 25 ----

// Constant exponents (vdwpotfunc's **12, **6) are inlined by ifort as SSE multiplications whose exact order is not
// recoverable from the binary; repeated squaring is used for those. Variable exponents use powr8i4 (ifort runtime).
double ipow_sq(double x, int n) {  // integer power by repeated squaring
  double r = 1.0;
  while (n > 0) {
    if (n & 1) r *= x;
    x *= x;
    n >>= 1;
  }
  return r;
}

double nucesp(const Wavefunction& w, const Vec3& p) {  // ESP of nuclear charges; 1000 at a nucleus
  double v = 0;
  for (const Atom& a : w.atoms) {
    const double dx = p[0] - a.xyz_bohr[0], dy = p[1] - a.xyz_bohr[1], dz = p[2] - a.xyz_bohr[2];
    const double d2 = dx * dx + dy * dy + dz * dz;
    if (d2 == 0.0) return 1e3;
    v += a.nuclear_charge / std::sqrt(d2);
  }
  return v;
}

constexpr double kPi = 3.141592653589793;
constexpr double kB2A = 0.529177210903;

double vdwpot(const Wavefunction& w, const Vec3& p, int probe) {  // vdwpotfunc(itype=1), kcal/mol
  double repul, disp;
  detail::vdw_potential_parts(w, p, probe, repul, disp);
  return repul + disp;
}

}  // namespace

namespace detail {
// vdwpotfunc / vdwpotential (visweak.f90:1656): UFF repulsion and dispersion of a probe atom, kcal/mol
void vdw_potential_parts(const Wavefunction& w, const Vec3& p, int probe, double& repul, double& disp) {
  const auto& uff = data_table("element_UFF");  // Z D x
  auto parm = [&](int Z, int col) {
    if (Z < 1 || Z > static_cast<int>(uff.size())) throw std::invalid_argument("vdW potential: no UFF parameter for Z");
    return uff[static_cast<size_t>(Z - 1)][static_cast<size_t>(col)];
  };
  const double Aj = parm(probe, 1), Bj = parm(probe, 2);
  repul = 0;
  disp = 0;
  // periodic: images around the point's cell (atmx = a%x + tvec)
  for_cell_images(w, p, [&](const Vec3& t) {
  for (const Atom& a : w.atoms) {
    const double ax = a.xyz_bohr[0] + t[0], ay = a.xyz_bohr[1] + t[1], az = a.xyz_bohr[2] + t[2];
    double dist = std::sqrt((ax - p[0]) * (ax - p[0]) + (ay - p[1]) * (ay - p[1]) + (az - p[2]) * (az - p[2])) * kB2A;
    if (dist > 25) continue;
    if (dist == 0) dist = static_cast<double>(1e-10f);  // Fortran literal 1E-10 is single precision
    const double Dij = std::sqrt(parm(a.Z, 1) * Aj), Xij = std::sqrt(parm(a.Z, 2) * Bj);
    repul += Dij * ipow_sq(Xij / dist, 12);
    disp -= 2 * Dij * ipow_sq(Xij / dist, 6);
  }
  });
}
}  // namespace detail

namespace {

// pairfunc (Multiwfn function.f90): exchange-correlation density / correlation hole / factor / pair density
double pairfunc(const Wavefunction& w, const Vec3& r1, const Vec3& r2, const FuncParams& par, double expcutoff,
                Work& k) {
  const int nmo = w.nmo();
  gtf_block(w, r1, 0, expcutoff, k.G);
  const Eigen::VectorXd o1 = w.gtf.coef * k.G.col(0);
  gtf_block(w, r2, 0, expcutoff, k.G);
  const Eigen::VectorXd o2 = w.gtf.coef * k.G.col(0);
  double a1 = 0, b1 = 0, a2 = 0, b2 = 0;
  for (int i = 0; i < nmo; ++i) {
    const double occ = w.occ[static_cast<size_t>(i)];
    switch (w.spin[static_cast<size_t>(i)]) {
      case Spin::AlphaBeta:
        a1 += occ / 2 * o1(i) * o1(i);
        a2 += occ / 2 * o2(i) * o2(i);
        b1 += occ / 2 * o1(i) * o1(i);
        b2 += occ / 2 * o2(i) * o2(i);
        break;
      case Spin::Alpha:
        a1 += occ * o1(i) * o1(i);
        a2 += occ * o2(i) * o2(i);
        break;
      case Spin::Beta:
        b1 += occ * o1(i) * o1(i);
        b2 += occ * o2(i) * o2(i);
        break;
    }
  }
  const int t = par.pairfunctype;
  const int wt = static_cast<int>(w.kind);
  auto mot = [&](int i1) { return static_cast<int>(w.spin[static_cast<size_t>(i1 - 1)]); };  // 1-based
  double aXC = 0, bXC = 0, result = 0;
  const int ntime = (t == 12) ? 2 : 1;
  for (int itime = 1; itime <= ntime; ++itime) {
    const bool alpha = (t == 1 || t == 4 || t == 7 || t == 10 || (t == 12 && itime == 1));
    const bool beta = (t == 2 || t == 5 || t == 8 || t == 11 || (t == 12 && itime == 2));
    if (!alpha && !beta) throw std::invalid_argument("pairfunctype not supported");
    int istart = 1, iend = nmo;  // 1-based, Fortran DO-loop exit values reproduced
    if (alpha) {
      if (wt == 1 || wt == 4) {
        for (iend = nmo; iend >= 1; --iend)
          if (mot(iend) == 1) break;
      }
    } else {
      if (wt == 2) {
        for (iend = 1; iend <= nmo; ++iend)
          if (mot(iend) == 1) break;
        iend = iend - 1;
      } else if (wt == 1 || wt == 4) {
        for (istart = 1; istart <= nmo; ++istart)
          if (mot(istart) == 2) break;
        iend = nmo;
        if (std::lround(w.n_beta()) == 0) iend = 0;
      }
    }
    double XC = 0, X = 0, C = 0;
    for (int i = istart; i <= iend; ++i) {
      double oi = w.occ[static_cast<size_t>(i - 1)];
      if (mot(i) == 0) oi /= 2.0;
      for (int j = istart; j <= iend; ++j) {
        double oj = w.occ[static_cast<size_t>(j - 1)];
        if (mot(j) == 0) oj /= 2.0;
        const double m = o1(i - 1) * o2(j - 1) * o1(j - 1) * o2(i - 1);
        XC -= std::sqrt(oi * oj) * m;
        X -= oi * oj * m;
        C += (oi * oj - std::sqrt(oi * oj)) * m;
      }
    }
    const double xc = par.paircorrtype == 1 ? X : (par.paircorrtype == 2 ? C : XC);
    if (alpha) {
      aXC = xc;
      const double hole = aXC / a1, fac = hole / a2;
      if (t == 1) result = hole;
      if (t == 4) result = fac;
      if (t == 7) result = aXC;
      if (t == 10) result = a1 * a2 + aXC;
    } else {
      bXC = xc;
      const double hole = bXC / b1, fac = hole / b2;
      if (t == 2) result = hole;
      if (t == 5) result = fac;
      if (t == 8) result = bXC;
      if (t == 11) result = b1 * b2 + bXC;
    }
  }
  if (t == 12) result = a1 * (a2 + b2) + aXC + b1 * (a2 + b2) + bXC;
  return result;
}

// EDRcal (contributed to Multiwfn by A. Mehmood): runtype 1 = EDR(r;d) for one exponent, 2 = D(r)
double edr_cal(const Wavefunction& w, const Vec3& p, int runtype, const std::vector<double>& ed, double expcutoff,
               Work& k) {
  orbitals(w, p, 0, expcutoff, k);
  const double rho = rho_derivs(w, p, 0, k).rho;  // fdens (EDF included)
  const size_t ne = ed.size();
  std::vector<double> edrval(ne, 0.0);
  if (!(rho > 1e-10)) return 0.0;
  const int nmo = w.nmo();
  std::vector<char> use(static_cast<size_t>(nmo));
  for (int i = 0; i < nmo; ++i) use[static_cast<size_t>(i)] = std::lround(w.occ[static_cast<size_t>(i)]) >= 1;
  std::vector<double> psi(static_cast<size_t>(nmo), 0.0), Bint(static_cast<size_t>(nmo) * ne, 0.0);
  std::vector<double> amu0(ne), amu(ne);
  for (int j = 0; j < w.nprims(); ++j) {
    const Primitive& g = w.gtf.prims[static_cast<size_t>(j)];
    const GtfPowers pw = gtf_powers(g.type);
    const double ep = g.exp;
    const Vec3& c = w.atoms[static_cast<size_t>(g.center)].xyz_bohr;
    const double sx = p[0] - c[0], sy = p[1] - c[1], sz = p[2] - c[2];
    const double rr = sx * sx + sy * sy + sz * sz;
    double expterm = 0.0;
    std::fill(amu0.begin(), amu0.end(), 0.0);
    if (expcutoff > 0 || -ep * rr > expcutoff) {
      expterm = std::exp(-ep * rr);
      for (size_t e = 0; e < ne; ++e)
        amu0[e] = std::pow(2.0 * ed[e] / kPi, 3.0 / 4.0) * std::pow(kPi / (ep + ed[e]), 3.0 / 2.0) *
                  std::exp(-ep * ed[e] / (ep + ed[e]) * rr);
    }
    if (expterm == 0.0) continue;
    const double gval = detail::powr8i4(sx, pw.ix) * detail::powr8i4(sy, pw.iy) * detail::powr8i4(sz, pw.iz) * expterm;
    for (size_t e = 0; e < ne; ++e) {
      const double d = ed[e];
      double xamu[3];
      const int ivals[3] = {pw.ix, pw.iy, pw.iz};
      const double svals[3] = {sx, sy, sz};
      for (int a = 0; a < 3; ++a) {
        const int iv = ivals[a];
        const double s = svals[a];
        if (iv == 0) xamu[a] = 1.0;
        else if (iv == 1) xamu[a] = s * d / (d + ep);
        else if (iv == 2) xamu[a] = std::pow(s * d / (d + ep), 2.0) + 1.0 / (2.0 * (d + ep));
        else if (iv == 3) xamu[a] = std::pow(s * d / (d + ep), 3.0) + s * 3.0 * d / (2.0 * std::pow(d + ep, 2.0));
        else if (iv == 4)
          xamu[a] = std::pow(s, 4.0) * std::pow(d / (d + ep), 4.0) + std::pow(s, 2.0) * 3.0 * std::pow(d, 2.0) / std::pow(d + ep, 3.0) +
                    3.0 / (4.0 * std::pow(d + ep, 2.0));
        else if (iv == 5)
          xamu[a] = std::pow(s, 5.0) * std::pow(d, 5.0) / std::pow(d + ep, 5.0) +
                    std::pow(s, 3.0) * 5.0 * std::pow(d, 3.0) / std::pow(d + ep, 4.0) + s * 15.0 * d / (4.0 * std::pow(d + ep, 3.0));
        else throw std::invalid_argument("EDR: angular momentum out of range");
      }
      amu[e] = amu0[e] * xamu[0] * xamu[1] * xamu[2];
    }
    for (int i = 0; i < nmo; ++i)
      if (use[static_cast<size_t>(i)]) psi[static_cast<size_t>(i)] += w.gtf.coef(i, j) * gval;
    for (size_t e = 0; e < ne; ++e)
      for (int i = 0; i < nmo; ++i)
        if (use[static_cast<size_t>(i)]) Bint[static_cast<size_t>(i) * ne + e] += w.gtf.coef(i, j) * amu[e];
  }
  for (int i = 0; i < nmo; ++i)
    for (size_t e = 0; e < ne; ++e) edrval[e] += psi[static_cast<size_t>(i)] * Bint[static_cast<size_t>(i) * ne + e];
  if (runtype == 1) return edrval[0] * std::pow(rho, -0.5);
  // three_point_interpolation
  double ymax = -1.0;
  int imax = -1;
  for (size_t i = 0; i < ne; ++i)
    if (edrval[i] > ymax) {
      ymax = edrval[i];
      imax = static_cast<int>(i);
    }
  if (imax < 0) throw std::runtime_error("D(r): bad imax");
  if (imax == 0 || imax == static_cast<int>(ne) - 1) return std::pow(ed[static_cast<size_t>(imax)], -0.5);
  const double x1 = std::pow(ed[static_cast<size_t>(imax - 1)], -0.5), x2 = std::pow(ed[static_cast<size_t>(imax)], -0.5),
               x3 = std::pow(ed[static_cast<size_t>(imax + 1)], -0.5);
  const double y1 = edrval[static_cast<size_t>(imax - 1)], y2 = edrval[static_cast<size_t>(imax)],
               y3 = edrval[static_cast<size_t>(imax + 1)];
  const double A = ((y3 - y2) / (x3 - x2) - (y2 - y1) / (x2 - x1)) / (x3 - x1);
  const double B = ((y3 - y2) / (x3 - x2) * (x2 - x1) + (y2 - y1) / (x2 - x1) * (x3 - x2)) / (x3 - x1);
  return x2 - B / (2.0 * A);
}

double point_value(const Wavefunction& w, Func f, const Vec3& p, const FuncParams& par, double expcutoff, Work& k) {
  switch (f) {
    case Func::Rho: {
      if (w.nprims() == 0) return detail::calcprodens(w, p);  // calcfuncall: no GTFs -> promolecular density
      orbitals(w, p, 0, expcutoff, k);
      return rho_derivs(w, p, 0, k).rho;
    }
    case Func::GradNorm: {
      orbitals(w, p, 1, expcutoff, k);
      const RhoGH r = rho_derivs(w, p, 1, k);
      return std::sqrt(sumsq3(r.g));
    }
    case Func::Laplacian: {
      orbitals(w, p, 2, expcutoff, k);
      return laplacian_t(w, p, k, par.laplfac);
    }
    case Func::OrbitalValue:
    case Func::OrbitalDensity: {
      gtf_block(w, p, 0, expcutoff, k.G);
      const double v = w.gtf.coef.row(par.orbital).dot(k.G.col(0));
      return f == Func::OrbitalValue ? v : v * v;
    }
    case Func::SpinDensity: {
      orbitals(w, p, 0, expcutoff, k);
      double a, b;
      spin_densities(w, k, a, b);
      return par.spin_polarization ? (a - b) / (a + b) : a - b;
    }
    case Func::KineticK: {  // Hamkin(0)
      orbitals(w, p, 2, expcutoff, k);
      double hx = 0, hy = 0, hz = 0;
      for (int i = 0; i < w.nmo(); ++i) {
        const double occ = w.occ[static_cast<size_t>(i)], v = k.Phi(i, 0);
        hx += occ * k.Phi(i, 4) * v;
        hy += occ * k.Phi(i, 5) * v;
        hz += occ * k.Phi(i, 6) * v;
      }
      return -(hx + hy + hz) / 2.0;
    }
    case Func::KineticG: {  // Lagkin(0)
      orbitals(w, p, 1, expcutoff, k);
      double s = 0;
      for (int i = 0; i < w.nmo(); ++i)
        s += w.occ[static_cast<size_t>(i)] *
             (k.Phi(i, 1) * k.Phi(i, 1) + k.Phi(i, 2) * k.Phi(i, 2) + k.Phi(i, 3) * k.Phi(i, 3));
      return s / 2.0;
    }
    case Func::ELF: return elf_lol(w, p, k, true, par, expcutoff);
    case Func::LOL: return elf_lol(w, p, k, false, par, expcutoff);
    case Func::InfoEntropy: {  // infoentro(1)
      const double nelec = w.n_electrons();
      if (nelec == 0.0) return 0.0;
      orbitals(w, p, 0, expcutoff, k);
      const double rho = rho_derivs(w, p, 0, k).rho / nelec;
      return rho <= 1e-100 ? 0.0 : -rho * std::log(rho);
    }
    case Func::RDG: {
      orbitals(w, p, 1, expcutoff, k);
      const RhoGH r = rho_derivs(w, p, 1, k);
      return rdg_value(r.rho, sumsq3(r.g), par.rdg_maxrho);
    }
    case Func::SignL2Rho: {  // signlambda2rho_IRI_RDG: calchessmat_dens(2), Multiwfn's Jacobi, sorted
      orbitals(w, p, 2, expcutoff, k);
      const RhoGH r = rho_derivs(w, p, 2, k);
      Eigen::MatrixXd H(3, 3), S;
      H << r.h[0], r.h[3], r.h[4], r.h[3], r.h[1], r.h[5], r.h[4], r.h[5], r.h[2];
      Eigen::VectorXd ev;
      detail::diagmat(H, S, ev, 100, 1e-10);  // call diagmat(elehess,eigvecmat,eigval,100,1D-10)
      detail::sort_ascending(ev);
      if (ev(1) == 0.0) return r.rho;
      return r.rho * ev(1) / std::abs(ev(1));
    }
    case Func::ALIE: {  // avglocion
      orbitals(w, p, 0, expcutoff, k);
      double s = 0, rho = 0;
      for (int i = 0; i < w.nmo(); ++i) {
        const double occ = w.occ[static_cast<size_t>(i)], v = k.Phi(i, 0);
        s += std::abs(w.energy[static_cast<size_t>(i)]) * occ * v * v;
        rho += occ * v * v;
      }
      return rho == 0.0 ? 0.0 : s / rho;
    }
    case Func::IRI: {  // IRIfunc: calchessmat_dens(1)
      orbitals(w, p, 1, expcutoff, k);
      const RhoGH r = rho_derivs(w, p, 1, k);
      const double gn = std::sqrt(sumsq3(r.g));
      double v = gn / std::pow(r.rho, par.iri_exponent);
      if (r.rho == 0.0) v = 5;
      if (par.iri_rhocut != 0.0 && (gn == 0.0 || r.rho <= par.iri_rhocut)) v = 5;
      return v;
    }
    case Func::RDGPromol: {  // RDGprodens (RDGprodens_maxrho = 0.1)
      double rho, g[3];
      detail::promol_density(w, p, rho, g, nullptr);
      const double gn = std::sqrt(sumsq3(g));
      if (rho >= 0.1) return 100.0;
      if (gn == 0.0 || rho == 0.0) return 999.0;
      return 0.161620459673995 * gn / std::pow(rho, 4.0 / 3.0);
    }
    case Func::SignL2RhoPromol: {  // signlambda2rho_RDG_prodens: diagmat(...,100,1D-6)
      double rho, g[3], h[6];
      detail::promol_density(w, p, rho, g, h);
      Eigen::MatrixXd H(3, 3), S;
      H << h[0], h[3], h[4], h[3], h[1], h[5], h[4], h[5], h[2];
      Eigen::VectorXd ev;
      detail::diagmat(H, S, ev, 100, 1e-6);
      detail::sort_ascending(ev);
      if (ev(1) != 0.0) return rho * ev(1) / std::abs(ev(1));
      return -rho;
    }
    case Func::DeltaGPromol: {  // delta_g_promol: IGMgrad_promol with proatmgrad(2) (STO fits)
      double g[3] = {0, 0, 0}, igm = 0;
      for (int i = 0; i < w.natoms(); ++i) {
        double rho, ag[3];
        detail::promol_atom(w, i, p, 2, rho, ag);
        for (int c = 0; c < 3; ++c) g[c] += ag[c];
        igm += std::sqrt(sumsq3(ag));
      }
      return igm - std::sqrt(sumsq3(g));
    }
    case Func::DeltaGHirshfeld: {  // delta_g_Hirsh: IGMgrad_Hirsh
      orbitals(w, p, 1, expcutoff, k);
      const RhoGH real = rho_derivs(w, p, 1, k);  // calchessmat_dens(1): EDF included
      const int n = w.natoms();
      std::vector<double> arho(static_cast<size_t>(n));
      std::vector<std::array<double, 3>> agrad(static_cast<size_t>(n));
      for (int i = 0; i < n; ++i) detail::promol_atom(w, i, p, 1, arho[static_cast<size_t>(i)], agrad[static_cast<size_t>(i)].data());
      double prorho = 0, prograd[3] = {0, 0, 0};
      for (int i = 0; i < n; ++i) prorho += arho[static_cast<size_t>(i)];
      for (int c = 0; c < 3; ++c)
        for (int i = 0; i < n; ++i) prograd[c] += agrad[static_cast<size_t>(i)][static_cast<size_t>(c)];
      double g[3] = {0, 0, 0}, igm = 0;
      for (int i = 0; i < n; ++i) {
        const double wt = prorho == 0 ? 0.0 : arho[static_cast<size_t>(i)] / prorho;
        double ag[3];
        for (int c = 0; c < 3; ++c) {
          const double t1 = wt * real.g[c];
          double t2 = 0, t3 = 0;
          if (prorho != 0) {
            t2 = real.rho / prorho * agrad[static_cast<size_t>(i)][static_cast<size_t>(c)];
            t3 = -real.rho * arho[static_cast<size_t>(i)] / (prorho * prorho) * prograd[c];
          }
          ag[c] = t1 - t2 - t3;
        }
        for (int c = 0; c < 3; ++c) g[c] += ag[c];
        igm += std::sqrt(sumsq3(ag));
      }
      return igm - std::sqrt(sumsq3(g));
    }
    case Func::EspNuclear: return nucesp(w, p);
    case Func::VdwPotential: return vdwpot(w, p, par.vdw_probe);
    case Func::PairFunction: return pairfunc(w, par.ref, p, par, expcutoff, k);
    case Func::SourceFunction: {  // srcfunc
      const double dx = p[0] - par.ref[0], dy = p[1] - par.ref[1], dz = p[2] - par.ref[2];
      double den = 4 * kPi * std::sqrt(dx * dx + dy * dy + dz * dz);
      if (den == 0.0) den = 0.001;
      const Vec3& q = par.srcfuncmode == 2 ? par.ref : p;
      orbitals(w, q, 2, expcutoff, k);
      return -laplacian_t(w, q, k, par.laplfac) / den;
    }
    case Func::EDR: return edr_cal(w, p, 1, {std::pow(par.edr_d, -2.0)}, expcutoff, k);
    case Func::EDRDmax: {
      std::vector<double> ed(static_cast<size_t>(par.edr_n));
      double e = par.edr_start;
      for (auto& x : ed) {
        x = e;
        e /= par.edr_inc;
      }
      return edr_cal(w, p, 2, ed, expcutoff, k);
    }
    default:
      throw std::invalid_argument("real-space function " + std::to_string(static_cast<int>(f)) +
                                  " is not implemented yet");
  }
}

}  // namespace

namespace detail {
struct StandardPoint::Impl {
  const Wavefunction& w;
  FuncParams par;
  double expcutoff;
  Work work;
};
StandardPoint::StandardPoint(const Wavefunction& w, const FuncParams& par, double expcutoff)
    : impl_(new Impl{w, par, expcutoff, {}}) {}
StandardPoint::~StandardPoint() = default;
double StandardPoint::operator()(Func f, const Vec3& p) {
  return point_value(impl_->w, f, p, impl_->par, impl_->expcutoff, impl_->work);
}
double StandardPoint::pair_function(const Vec3& r1, const Vec3& r2, int pairfunctype) {
  FuncParams par = impl_->par;
  par.pairfunctype = pairfunctype;
  return pairfunc(impl_->w, r1, r2, par, impl_->expcutoff, impl_->work);
}
}  // namespace detail

bool is_standard_func(int n) { return (n >= 1 && n <= 25) || n == 44; }

bool is_real_space_func(int n) { return is_standard_func(n) || n == static_cast<int>(Func::User); }

Eigen::VectorXd evaluate(const Wavefunction& w, Func f, std::span<const Vec3> points, const FuncParams& par,
                         const EvalOptions& opt) {
  const bool user = f == Func::User;
  if (!user && !is_standard_func(static_cast<int>(f))) throw std::invalid_argument("unknown real-space function");
  if ((f == Func::OrbitalValue || f == Func::OrbitalDensity) && (par.orbital < 0 || par.orbital >= w.nmo()))
    throw std::invalid_argument("orbital index out of range");
  const auto npts = static_cast<Eigen::Index>(points.size());
  Eigen::VectorXd out(npts);
  std::string err;
  // totesp = eleesp + nucesp. Main functions 3/5 and 100->4 initialize LIBRETA first (doinitlibreta), so eleesp is
  // eleesp2, Multiwfn's LIBRETA code (ported in libreta.cpp, with its single-precision constants).
  std::optional<detail::LibretaEsp> esp;
  std::optional<detail::OldEsp> esp_old;
  std::optional<detail::UserFunction> userfunc;
  if (user) userfunc.emplace(w, par, opt);
  if (f == Func::EspTotal) {
    if (par.esp_code == EspCode::Libreta) esp.emplace(w);
    else esp_old.emplace(w);
  }
#pragma omp parallel num_threads(opt.nthreads)
  {
    Work k;
    std::optional<detail::UserFunction::Point> user_point;
    if (userfunc) user_point.emplace(*userfunc);
#pragma omp for schedule(dynamic, 16)
    for (Eigen::Index p = 0; p < npts; ++p) {
      try {
        const Vec3& pt = points[static_cast<size_t>(p)];
        out(p) = user_point ? (*user_point)(pt)
                 : esp       ? (*esp)(pt) + nucesp(w, pt)
                 : esp_old ? (*esp_old)(pt) + nucesp(w, pt)
                           : point_value(w, f, pt, par, opt.expcutoff, k);
      } catch (const std::exception& e) {
#pragma omp critical
        err = e.what();
      }
    }
  }
  if (!err.empty()) throw std::invalid_argument(err);
  return out;
}

void evaluate_sl2r_rho_grad(const Wavefunction& w, std::span<const Vec3> points, Eigen::VectorXd& sl2r,
                            std::vector<double>& rho, std::vector<std::array<double, 3>>& grad, const EvalOptions& opt) {
  const auto npts = static_cast<Eigen::Index>(points.size());
  sl2r.resize(npts);
  rho.assign(points.size(), 0.0);
  grad.assign(points.size(), {0, 0, 0});
  std::string err;
#pragma omp parallel num_threads(opt.nthreads)
  {
    Work k;
#pragma omp for schedule(dynamic, 16)
    for (Eigen::Index q = 0; q < npts; ++q) {
      try {
        const Vec3& p = points[static_cast<size_t>(q)];
        orbitals(w, p, 2, opt.expcutoff, k);
        const RhoGH r = rho_derivs(w, p, 2, k);
        Eigen::MatrixXd H(3, 3), S;
        H << r.h[0], r.h[3], r.h[4], r.h[3], r.h[1], r.h[5], r.h[4], r.h[5], r.h[2];
        Eigen::VectorXd ev;
        detail::diagmat(H, S, ev, 100, 1e-10);
        detail::sort_ascending(ev);
        sl2r(q) = ev(1) == 0.0 ? r.rho : r.rho * ev(1) / std::abs(ev(1));
        rho[static_cast<size_t>(q)] = r.rho;
        grad[static_cast<size_t>(q)] = {r.g[0], r.g[1], r.g[2]};
      } catch (const std::exception& e) {
#pragma omp critical
        err = e.what();
      }
    }
  }
  if (!err.empty()) throw std::invalid_argument(err);
}

void evaluate_weak_pair(const Wavefunction& w, WeakPair kind, std::span<const Vec3> points, Eigen::VectorXd& f1,
                        Eigen::VectorXd& f2, const FuncParams& par, const EvalOptions& opt, double promol_maxrho) {
  const auto npts = static_cast<Eigen::Index>(points.size());
  f1.resize(npts);
  f2.resize(npts);
  auto sl2r_of = [](double rho, const double h[6], double tol, bool promol) {
    Eigen::MatrixXd H(3, 3), S;
    H << h[0], h[3], h[4], h[3], h[1], h[5], h[4], h[5], h[2];
    Eigen::VectorXd ev;
    detail::diagmat(H, S, ev, 100, tol);
    detail::sort_ascending(ev);
    if (promol) return ev(1) != 0.0 ? rho * ev(1) / std::abs(ev(1)) : -rho;
    return ev(1) == 0.0 ? rho : rho * ev(1) / std::abs(ev(1));
  };
  std::string err;
#pragma omp parallel num_threads(opt.nthreads)
  {
    Work k;
#pragma omp for schedule(dynamic, 16)
    for (Eigen::Index q = 0; q < npts; ++q) {
      try {
        const Vec3& p = points[static_cast<size_t>(q)];
        if (kind == WeakPair::NciPromol) {  // signlambda2rho_RDG_prodens
          double rho, g[3], h[6];
          detail::promol_density(w, p, rho, g, h);
          f1(q) = sl2r_of(rho, h, 1e-6, true);
          const double sumgrad2 = g[0] * g[0] + g[1] * g[1] + g[2] * g[2];
          if ((promol_maxrho != 0.0 && rho >= promol_maxrho) || rho == 0.0) f2(q) = 100.0;
          else if (sumgrad2 == 0.0 || rho == 0.0) f2(q) = 999.0;
          else f2(q) = 0.161620459673995 * std::sqrt(sumgrad2) / std::pow(rho, 4.0 / 3.0);
          continue;
        }
        orbitals(w, p, 2, opt.expcutoff, k);
        const RhoGH r = rho_derivs(w, p, 2, k);  // calchessmat_dens(2)
        if (kind == WeakPair::Nci) {  // signlambda2rho_IRI_RDG(1)
          f1(q) = sl2r_of(r.rho, r.h, 1e-10, false);
          const double sumgrad2 = r.g[0] * r.g[0] + r.g[1] * r.g[1] + r.g[2] * r.g[2];  // sum(elegrad(:)**2)
          if (par.rdg_maxrho != 0.0 && r.rho >= par.rdg_maxrho) f2(q) = 100.0;
          else if (sumgrad2 == 0.0 || r.rho == 0.0) f2(q) = 999.0;
          else f2(q) = 0.161620459673995 * std::sqrt(sumgrad2) / std::pow(r.rho, 4.0 / 3.0);
        } else if (kind == WeakPair::Iri) {  // IRI_s2lr
          const double gradnorm = std::sqrt(r.g[0] * r.g[0] + r.g[1] * r.g[1] + r.g[2] * r.g[2]);
          double v = gradnorm / std::pow(r.rho, par.iri_exponent);
          if (par.iri_rhocut != 0.0 && (gradnorm == 0.0 || r.rho <= par.iri_rhocut)) v = 5;
          f2(q) = v;
          f1(q) = sl2r_of(r.rho, r.h, 1e-10, false);
        } else {  // DORI (function.f90 DORI) and function 15 (signlambda2rho_IRI_RDG)
          const double* g = r.g;
          const double hxx = r.h[0], hyy = r.h[1], hzz = r.h[2], hxy = r.h[3], hxz = r.h[4], hyz = r.h[5];
          const double dersqr = g[0] * g[0] + g[1] * g[1] + g[2] * g[2];
          const double t11 = r.rho * (g[0] * hxx + g[1] * hxy + g[2] * hxz), t12 = g[0] * dersqr;
          const double t21 = r.rho * (g[0] * hxy + g[1] * hyy + g[2] * hyz), t22 = g[1] * dersqr;
          const double t31 = r.rho * (g[0] * hxz + g[1] * hyz + g[2] * hzz), t32 = g[2] * dersqr;
          const double theta = 4.0 / (dersqr * dersqr * dersqr) *
                               ((t11 - t12) * (t11 - t12) + (t21 - t22) * (t21 - t22) + (t31 - t32) * (t31 - t32));
          f2(q) = theta / (1 + theta);
          f1(q) = sl2r_of(r.rho, r.h, 1e-10, false);
        }
      } catch (const std::exception& e) {
#pragma omp critical
        err = e.what();
      }
    }
  }
  if (!err.empty()) throw std::invalid_argument(err);
}

namespace detail {
void rho_grad_at(const Wavefunction& w, const Vec3& p, double expcutoff, double& rho, double g[3]) {
  Work k;
  orbitals(w, p, 1, expcutoff, k);
  const RhoGH r = rho_derivs(w, p, 1, k);
  rho = r.rho;
  for (int c = 0; c < 3; ++c) g[c] = r.g[c];
}
}  // namespace detail

}  // namespace openmtf

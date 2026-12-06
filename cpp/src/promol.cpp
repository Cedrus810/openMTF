// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#include "promol.hpp"
#include "pbc.hpp"

#include <array>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "openmtf/tables.hpp"

namespace openmtf::detail {

namespace {

constexpr double kB2A = 0.529177210903;

struct Tables {
  std::vector<double> pos;                     // atmradpos(1..200), index 0 unused
  std::vector<std::vector<double>> dens;       // per Z: rhoarr(1..npt), index 0 unused
  std::vector<int> npt;                        // per Z
  std::vector<std::vector<double>> sto_c, sto_e;  // per Z: genatmraddens_STOfitparm
  std::vector<std::array<double, 3>> ywt_c, ywt_e;  // per Z (1..18)
  std::vector<double> vdwr_bohr, rhocut, rhocut_1en5;       // per Z (0..150)
};

const Tables& tables() {
  static const Tables T = [] {
    Tables t;
    t.pos.assign(201, 0.0);
    for (const auto& r : data_table("atmrad_positions")) t.pos[static_cast<size_t>(r.at(0))] = r.at(1);
    t.dens.assign(104, {});
    t.npt.assign(104, 0);
    for (const auto& r : data_table("atmrad_npt")) t.npt[static_cast<size_t>(r.at(0))] = static_cast<int>(r.at(1));
    for (auto& d : t.dens) d.assign(201, 0.0);  // genatmraddens: rhoarr=0 then filled
    for (const auto& r : data_table("atmrad_density"))
      t.dens[static_cast<size_t>(r.at(0))][static_cast<size_t>(r.at(1))] = r.at(2);
    t.sto_c.assign(104, {});
    t.sto_e.assign(104, {});
    for (const auto& r : data_table("atmrad_sto_fit")) {
      t.sto_c[static_cast<size_t>(r.at(0))].push_back(r.at(2));
      t.sto_e[static_cast<size_t>(r.at(0))].push_back(r.at(3));
    }
    t.ywt_c.assign(19, {0, 0, 0});
    t.ywt_e.assign(19, {0, 0, 0});
    for (const auto& r : data_table("element_YWTatomcoeff")) t.ywt_c[static_cast<size_t>(r.at(0))] = {r.at(1), r.at(2), r.at(3)};
    for (const auto& r : data_table("element_YWTatomexp")) t.ywt_e[static_cast<size_t>(r.at(0))] = {r.at(1), r.at(2), r.at(3)};
    for (const auto& r : data_table("element_vdwr")) t.vdwr_bohr.push_back(r.at(1) / kB2A);  // vdwr=vdwr/b2a
    for (const auto& r : data_table("element_atmrhocut")) t.rhocut.push_back(r.at(1));
    for (const auto& r : data_table("element_atmrhocut_1En5")) t.rhocut_1en5.push_back(r.at(1));
    return t;
  }();
  return T;
}

void check_element(int Z) {
  if (Z < 1 || Z > 103)
    throw std::invalid_argument("promolecular density is available for elements 1..103 only (Z=" + std::to_string(Z) + ")");
}

}  // namespace

void lagintpol(const double* pos, const double* val, int npt, double r, double& v, double& der1, double& der2,
               int itype) {
  // pos, val are 1-based (pos[1..npt])
  if (r <= pos[1]) {
    der1 = (val[2] - val[1]) / (pos[2] - pos[1]);
    der2 = 0.0;
    v = val[1] - (pos[1] - r) * der1;
    return;
  }
  if (r >= pos[npt]) {
    v = der1 = der2 = 0.0;
    return;
  }
  int i = 1;
  for (; i <= npt; ++i)
    if (pos[i] > r) break;
  int iend = i + 1, istart = i - 2;
  if (istart < 1) {
    istart += 1;
    iend += 1;
  } else if (iend > npt) {
    iend -= 1;
    istart -= 1;
  }
  v = 0.0;
  for (int m = istart; m <= iend; ++m) {
    double poly = 1.0;
    for (int j = istart; j <= iend; ++j) {
      if (j == m) continue;
      poly = poly * (r - pos[j]) / (pos[m] - pos[j]);
    }
    v += val[m] * poly;
  }
  if (itype < 2) return;
  der1 = 0.0;
  for (int m = istart; m <= iend; ++m) {
    double suml = 0.0;
    for (int l = istart; l <= iend; ++l) {
      if (l == m) continue;
      double poly = 1.0;
      for (int j = istart; j <= iend; ++j) {
        if (j == m || j == l) continue;
        poly = poly * (r - pos[j]) / (pos[m] - pos[j]);
      }
      suml += poly / (pos[m] - pos[l]);
    }
    der1 += val[m] * suml;
  }
  if (itype < 3) return;
  der2 = 0.0;
  for (int m = istart; m <= iend; ++m) {
    double suml = 0.0;
    for (int l = istart; l <= iend; ++l) {
      if (l == m) continue;
      double sumn = 0.0;
      for (int n = istart; n <= iend; ++n) {
        if (n == l || n == m) continue;
        double poly = 1.0;
        for (int j = istart; j <= iend; ++j) {
          if (j == l || j == m || j == n) continue;
          poly = poly * (r - pos[j]) / (pos[m] - pos[j]);
        }
        sumn += poly / (pos[m] - pos[n]);
      }
      suml += sumn / (pos[m] - pos[l]);
    }
    der2 += val[m] * suml;
  }
}

void promol_density(const Wavefunction& w, const Vec3& p, double& elerho, double grad[3], double* hess) {
  const Tables& T = tables();
  elerho = 0;
  double derx = 0, dery = 0, derz = 0, dxx = 0, dyy = 0, dzz = 0, dxy = 0, dyz = 0, dxz = 0;
  const bool dohess = hess != nullptr;
  // periodic: images around the point's cell (cells outer, atoms inner); rx = x - tvec - a%x as the original
  for_cell_images(w, p, [&](const Vec3& t) {
  for (const Atom& a : w.atoms) {
    const int iele = a.Z;
    if (iele == 0) continue;  // Bq: the original would index YWT tables out of bounds; skipped here
    check_element(iele);
    const double rx = p[0] - t[0] - a.xyz_bohr[0], ry = p[1] - t[1] - a.xyz_bohr[1], rz = p[2] - t[2] - a.xyz_bohr[2];
    const double rx2 = rx * rx, ry2 = ry * ry, rz2 = rz * rz;
    const double r2 = rx2 + ry2 + rz2;
    const double r = std::sqrt(r2);
    if (iele <= 18) {  // Yang-Weitao STO fits, atomdenscut = 1
      if (iele == 1 && r2 > 25.0) continue;
      if (iele == 6 && r2 > 58.6756) continue;
      if (iele == 7 && r2 > 43.917129) continue;
      if (iele == 8 && r2 > 34.9281) continue;
      if (iele != 1 && iele != 6 && iele != 7 && iele != 8) {
        const double c = 2.5 * T.vdwr_bohr[static_cast<size_t>(iele)];
        if (r2 > c * c) continue;
      }
      const double r2_1d5 = std::pow(r2, 1.5);
      for (int k = 0; k < 3; ++k) {
        const double coef = T.ywt_c[static_cast<size_t>(iele)][static_cast<size_t>(k)];
        if (coef == 0.0) continue;
        const double ex = T.ywt_e[static_cast<size_t>(iele)][static_cast<size_t>(k)];
        const double term = coef * std::exp(-r / ex);
        elerho += term;
        if (r == 0.0) continue;
        const double tmp = term / ex / r;
        derx -= tmp * rx;
        dery -= tmp * ry;
        derz -= tmp * rz;
        if (dohess) {
          const double tmp1 = 1 / r2_1d5 / ex;
          const double tmp2 = 1 / r2 / (ex * ex);
          dxx += term * (tmp1 * rx2 - 1 / r / ex + tmp2 * rx2);
          dyy += term * (tmp1 * ry2 - 1 / r / ex + tmp2 * ry2);
          dzz += term * (tmp1 * rz2 - 1 / r / ex + tmp2 * rz2);
          const double t = term * (tmp1 + tmp2);
          dxy += rx * ry * t;
          dyz += ry * rz * t;
          dxz += rx * rz * t;
        }
      }
    } else {
      if (r > T.rhocut[static_cast<size_t>(iele)]) continue;
      const int npt = T.npt[static_cast<size_t>(iele)];
      double term = 0, der1r = 0, der2r = 0;
      lagintpol(T.pos.data(), T.dens[static_cast<size_t>(iele)].data(), npt, r, term, der1r, der2r, dohess ? 3 : 2);
      elerho += term;
      const double der1rdr = der1r / r;
      derx += der1rdr * rx;
      dery += der1rdr * ry;
      derz += der1rdr * rz;
      if (dohess) {
        const double tmpval = (der2r - der1rdr) / r2;
        dxx += der1rdr + tmpval * rx2;
        dyy += der1rdr + tmpval * ry2;
        dzz += der1rdr + tmpval * rz2;
        dxy += tmpval * rx * ry;
        dyz += tmpval * ry * rz;
        dxz += tmpval * rx * rz;
      }
    }
  }
  });
  grad[0] = derx;
  grad[1] = dery;
  grad[2] = derz;
  if (dohess) {
    hess[0] = dxx;
    hess[1] = dyy;
    hess[2] = dzz;
    hess[3] = dxy;
    hess[4] = dxz;
    hess[5] = dyz;
  }
}

void promol_atom(const Wavefunction& w, int iatm, const Vec3& p, int itype, double& rho, double grad[3]) {
  const Tables& T = tables();
  const Atom& a = w.atoms[static_cast<size_t>(iatm)];
  rho = 0;
  grad[0] = grad[1] = grad[2] = 0;
  const int iele = a.Z;
  if (iele == 0) return;  // Bq (out-of-range table access in the original); no contribution
  check_element(iele);
  for_cell_images(w, p, [&](const Vec3& t) {
  const double rx = p[0] - t[0] - a.xyz_bohr[0], ry = p[1] - t[1] - a.xyz_bohr[1], rz = p[2] - t[2] - a.xyz_bohr[2];
  const double r2 = rx * rx + ry * ry + rz * rz;
  const double cut = T.rhocut[static_cast<size_t>(iele)];
  if (!(r2 < cut * cut)) return;  // atmrhocutsqr = atmrhocut**2
  const double r = std::sqrt(r2);
  if (itype == 1) {
    double v = 0, d1 = 0, d2 = 0;
    lagintpol(T.pos.data(), T.dens[static_cast<size_t>(iele)].data(), T.npt[static_cast<size_t>(iele)], r, v, d1, d2, 2);
    rho += v;
    if (r != 0) {
      const double d = d1 / r;
      grad[0] += d * rx;
      grad[1] += d * ry;
      grad[2] += d * rz;
    }
  } else {
    const auto& c = T.sto_c[static_cast<size_t>(iele)];
    const auto& e = T.sto_e[static_cast<size_t>(iele)];
    for (size_t k = 0; k < c.size(); ++k) {
      const double term = c[k] * std::exp(-r * e[k]);
      rho += term;
      if (r != 0) {
        const double tmp = term * e[k] / r;
        grad[0] -= tmp * rx;
        grad[1] -= tmp * ry;
        grad[2] -= tmp * rz;
      }
    }
  }
  });
}

double interp_radial_density(int Z, double r) {
  if (Z == 0) return 0;
  check_element(Z);
  const Tables& T = tables();
  if (r > T.rhocut[static_cast<size_t>(Z)]) return 0;
  double v = 0, d1 = 0, d2 = 0;
  lagintpol(T.pos.data(), T.dens[static_cast<size_t>(Z)].data(), T.npt[static_cast<size_t>(Z)], r, v, d1, d2, 1);
  return v;
}

double calcprodens(const Wavefunction& w, const Vec3& p) {
  double s = 0;
  for_cell_images(w, p, [&](const Vec3& t) {
    for (const Atom& a : w.atoms) {
      const double ax = a.xyz_bohr[0] + t[0], ay = a.xyz_bohr[1] + t[1], az = a.xyz_bohr[2] + t[2];
      const double r = std::sqrt((ax - p[0]) * (ax - p[0]) + (ay - p[1]) * (ay - p[1]) + (az - p[2]) * (az - p[2]));
      s = s + interp_radial_density(a.Z, r);
    }
  });
  return s;
}

double sto_radial_density(int Z, double r) {
  if (Z == 0) return 0;
  check_element(Z);
  const Tables& T = tables();
  const auto& c = T.sto_c[static_cast<size_t>(Z)];
  const auto& e = T.sto_e[static_cast<size_t>(Z)];
  double v = 0;
  for (size_t k = 0; k < c.size(); ++k) v = v + c[k] * std::exp(-r * e[k]);
  return v;
}

void promol_atom_sto_1en5(const Wavefunction& w, int iatm, const Vec3& p, double& rho, double grad[3]) {
  const Tables& T = tables();
  const Atom& a = w.atoms[static_cast<size_t>(iatm)];
  rho = 0;
  grad[0] = grad[1] = grad[2] = 0;
  const int iele = a.Z;
  if (iele == 0) return;
  check_element(iele);
  const double rx = p[0] - a.xyz_bohr[0], ry = p[1] - a.xyz_bohr[1], rz = p[2] - a.xyz_bohr[2];
  const double r2 = rx * rx + ry * ry + rz * rz;
  const double cut = T.rhocut_1en5[static_cast<size_t>(iele)];
  if (!(r2 < cut * cut)) return;  // atmrhocutsqr_1En5 = atmrhocut_1En5**2
  const double r = std::sqrt(r2);
  const auto& c = T.sto_c[static_cast<size_t>(iele)];
  const auto& e = T.sto_e[static_cast<size_t>(iele)];
  for (size_t k = 0; k < c.size(); ++k) {
    const double term = c[k] * std::exp(-r * e[k]);
    rho += term;
    if (r != 0) {
      const double tmp = term * e[k] / r;
      grad[0] -= tmp * rx;
      grad[1] -= tmp * ry;
      grad[2] -= tmp * rz;
    }
  }
}

}  // namespace openmtf::detail

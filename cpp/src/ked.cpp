// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161,
// 082503 (2024).
#include "ked.hpp"

#include <cmath>

#include "orbeval.hpp"

namespace openmtf::detail {

std::array<double, 25> kinetic_energy_densities(const Wavefunction& w, const Vec3& p, const Eigen::MatrixXd& Phi,
                                                double nelec, bool second, double lapl_divisor) {
  constexpr double C_TF = 4.557799872;
  const float f0187 = 0.187f, f1em8 = 1e-8f;  // single-precision literals of the original
  const int nmo = w.nmo();
  double rho[3] = {0, 0, 0}, gr[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};  // gr[spin][xyz]
  for (int i = 0; i < nmo; ++i) {
    const double oc = w.occ[static_cast<size_t>(i)];
    if (oc == 0)
      continue;
    const double v = Phi(i, 0);
    const Spin s = w.spin[static_cast<size_t>(i)];
    if (s == Spin::AlphaBeta) {
      const double t = oc / 2;
      rho[1] += t * v * v;
      rho[2] += t * v * v;
      for (int d = 0; d < 3; ++d)
        gr[1][d] += t * v * Phi(i, d + 1), gr[2][d] += t * v * Phi(i, d + 1);
    } else if (s == Spin::Alpha) {
      rho[1] += oc * v * v;
      for (int d = 0; d < 3; ++d)
        gr[1][d] += oc * v * Phi(i, d + 1);
    } else {
      rho[2] += oc * v * v;
      for (int d = 0; d < 3; ++d)
        gr[2][d] += oc * v * Phi(i, d + 1);
    }
  }
  for (auto& r : gr)
    for (double& x : r)
      x *= 2;
  double lapl[3] = {0, 0, 0};
  if (second) {
    for (int i = 0; i < nmo; ++i) {
      const double oc = w.occ[static_cast<size_t>(i)];
      if (oc == 0)
        continue;
      double t = 0;
      for (int d = 0; d < 3; ++d)
        t += 2 * oc * (Phi(i, d + 1) * Phi(i, d + 1) + Phi(i, 0) * Phi(i, d + 4));
      const Spin s = w.spin[static_cast<size_t>(i)];
      if (s != Spin::Beta)
        lapl[1] += s == Spin::Alpha ? t : t / 2;
      if (s != Spin::Alpha)
        lapl[2] += s == Spin::Beta ? t : t / 2;
    }
  }
  if (w.has_edf()) {
    const EdfValue e = edf_at(w, p, second ? 2 : 1);
    rho[1] += e.v / 2;
    rho[2] += e.v / 2;
    for (int d = 0; d < 3; ++d)
      gr[1][d] += e.g[d] / 2, gr[2][d] += e.g[d] / 2;
    if (second)
      for (int d = 0; d < 3; ++d)
        lapl[1] += e.h[d] / 2, lapl[2] += e.h[d] / 2;
  }
  rho[0] = rho[1] + rho[2];
  for (int d = 0; d < 3; ++d)
    gr[0][d] = gr[1][d] + gr[2][d];
  double rg[3] = {0, 0, 0}, rgs[3] = {0, 0, 0};
  if (rho[0] != 0) {
    for (int i = 0; i < 3; ++i) {
      if (rho[i] == 0)
        continue;  // a spin without electrons contributes nothing (0/0 in the original)
      rg[i] = std::sqrt(gr[i][0] * gr[i][0] + gr[i][1] * gr[i][1] + gr[i][2] * gr[i][2]) / std::pow(rho[i], 4.0 / 3.0);
      rgs[i] = 0.161620459673995 * rg[i];
    }
  }
  std::array<double, 25> K{};
  for (int i = 0; i < nmo; ++i)
    K[2] += w.occ[static_cast<size_t>(i)] * (Phi(i, 1) * Phi(i, 1) + Phi(i, 2) * Phi(i, 2) + Phi(i, 3) * Phi(i, 3));
  K[2] /= 2;
  double tf[3];
  for (int i = 1; i <= 2; ++i)
    tf[i] = C_TF * std::pow(rho[i], 5.0 / 3.0);
  tf[0] = tf[1] + tf[2];
  K[3] = tf[0];
  for (int i = 1; i <= 2; ++i)
    if (rho[i] != 0)
      K[4] += (gr[i][0] * gr[i][0] + gr[i][1] * gr[i][1] + gr[i][2] * gr[i][2]) / 8 / rho[i];
  const double c13 = 1.0 / 3.0, c23 = 2.0 / 3.0, cr2 = std::pow(2.0, 1.0 / 3.0);
  for (int i = 1; i <= 2; ++i) {
    if (rho[i] == 0)
      continue;
    const double r = rg[i], r2 = r * r, t = tf[i];
    K[5] += t * (1 + 1.0 / (72 * C_TF) * r2);
    K[6] += t * (1 + 1.0 / (40 * C_TF) * r2);
    K[7] += t * (1 + 1.0 / (8 * C_TF) * r2);
    K[8] += t * (1 + 1.067 / (72 * C_TF) * r2);
    K[9] += t * (1 + 0.313 / std::pow(nelec, c13) - static_cast<double>(f0187) / std::pow(nelec, c23));
    {
      const double s2 = rgs[i] / cr2;
      const double t2 = (gr[i][0] * gr[i][0] + gr[i][1] * gr[i][1] + gr[i][2] * gr[i][2]) / rho[i] / 72;
      K[10] += t + t2 / (1 + std::pow(s2, 6));
    }
    {
      const double a1 = 0.95, a2 = 14.28111, a3 = -19.57962, b1 = -0.05, b2 = 9.99802, b3 = 2.96085;
      const double xt = r2 / (72 * C_TF);
      const double t1 = 9 * b3 * std::pow(xt, 4) + a3 * std::pow(xt, 3) + a2 * xt * xt + a1 * xt + 1;
      const double tt2 = b3 * std::pow(xt, 3) + b2 * xt * xt + b1 * xt + 1;
      K[11] += t * (t1 / tt2);
    }
    K[12] += t * (1 + 0.0044188 * r2 / (1 + 0.0253 * r * std::asinh(r)));
    K[13] += t * (1 + 1.0 / (72 * C_TF) * r2 + 0.00187 * r);
    K[14] += t * (1 + 1.0 / (72 * C_TF) * r2 + 0.0245 * r / (1 + std::pow(2.0, 5.0 / 3.0) * r));
    K[15] += t * (1 + 0.0055 * r2 / (1 + 0.0253 * r * std::asinh(r)) - 0.072 * r / (1 + std::pow(2.0, 5.0 / 3.0) * r));
    K[16] += t * (1 + 0.0039 * r2 / (1 + 0.004 * r2));
    K[17] += t * (1 + 0.00403 * r2 / std::pow(1 + 0.007 * r2, 4.0 / 5.0));
    K[18] += t * (1 + 0.00132327 * r2 * (1.0 + 0.861504 * r) / (1.0 + 0.044286 * r2));
    {
      const double s2 = rgs[i] / cr2;
      K[19] += t * std::pow(1 + 1.296 * s2 * s2 + 14 * std::pow(s2, 4) + 0.2 * std::pow(s2, 6), 1.0 / 15.0);
      const double a1 = 0.19645, a2 = 0.2743, a3 = 0.1508, a4 = 0.004, bt = 7.7956;
      const double t1 = 1 + a1 * s2 * std::asinh(bt * s2) + (a2 - a3 * std::exp(-100 * s2 * s2)) * s2 * s2;
      const double tt2 = 1 + a1 * s2 * std::asinh(bt * s2) + a4 * std::pow(s2, 4);
      K[20] += t * (t1 / tt2);
      const double btmp = 0.024974, b2_ = (static_cast<double>(f1em8) + 0.1234) / btmp, b4 = 29.790, b6 = 22.417,
                   b8 = 12.119, b10 = 1570.1, b12 = 55.944;
      // LG94: the original writes a6*rgs2*6 instead of a6*rgs2**6 (bug); openMTF uses rgs2**6 (see the P6-R ledger)
      const double u1 = 1 + b2_ * s2 * s2 + b4 * std::pow(s2, 4) + b6 * std::pow(s2, 6) + b8 * std::pow(s2, 8) +
                        b10 * std::pow(s2, 10) + b12 * std::pow(s2, 12);
      const double u2 = 1 + static_cast<double>(f1em8) * s2 * s2;
      K[21] += t * (std::pow(u1, btmp) / u2);
    }
    K[22] += t * (r2 / (8 * C_TF) + 1 - 1.412 / std::pow(nelec, c13));
    K[23] +=
        t * (r2 / (8 * C_TF) + (1 - 2.0 / nelec) * (1 - 1.303 / std::pow(nelec, c13) + 0.029 / std::pow(nelec, c23)));
  }
  if (second) {
    for (int i = 0; i < nmo; ++i)
      K[1] -= w.occ[static_cast<size_t>(i)] * Phi(i, 0) * (Phi(i, 4) + Phi(i, 5) + Phi(i, 6)) / 2;
    for (int i = 1; i <= 2; ++i) {  // GEA4, open-shell form
      if (rho[i] == 0)
        continue;
      const double gr2 = gr[i][0] * gr[i][0] + gr[i][1] * gr[i][1] + gr[i][2] * gr[i][2], q = lapl[i] / rho[i];
      const double pre =
          std::pow(6 * 3.141592653589793 * 3.141592653589793, -2.0 / 3.0) / 540 * std::pow(rho[i], 1.0 / 3.0);
      const double u = gr2 / (rho[i] * rho[i]);
      K[24] += tf[i] + gr2 / 72 / rho[i] + pre * (q * q - 9.0 / 8.0 * q * u + u * u / 3);
    }
    if (lapl_divisor != 0)
      for (double& k : K)
        k += (lapl[1] + lapl[2]) / lapl_divisor;
  }
  return K;
}

}  // namespace openmtf::detail

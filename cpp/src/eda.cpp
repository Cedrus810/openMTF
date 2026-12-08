// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#include "openmtf/eda.hpp"

#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <vector>

#include <Eigen/Dense>

#include "fortran_fmt.hpp"
#include "openmtf/intgrid.hpp"
#include "orbeval.hpp"

namespace openmtf {

namespace {

using detail::fmt_F;
using detail::fmt_I;

/// KEDall form 4 (Weizsacker): sum over spins of |grad rho_s|^2 / 8 / rho_s, accumulated as KEDall does
double weizsacker_spin(const Wavefunction& w, const Vec3& p, const detail::OccupiedOrbitals& occ, Eigen::MatrixXd& G, Eigen::MatrixXd& Phi,
                       Eigen::MatrixXd& tmp) {
  detail::gtf_block(w, p, 1, -40.0, G);
  occ.eval(w, G, Phi, tmp);
  double rho[3] = {0, 0, 0}, g[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};  // [spin 1/2]
  for (int i = 0; i < w.nmo(); ++i) {
    const double o = w.occ[static_cast<size_t>(i)];
    if (o == 0) continue;
    const double v = Phi(i, 0);
    const Spin s = w.spin[static_cast<size_t>(i)];
    if (s == Spin::AlphaBeta) {
      const double t = o / 2;
      rho[1] = rho[1] + t * (v * v);
      rho[2] = rho[2] + t * (v * v);
      for (int c = 0; c < 3; ++c) g[1][c] = g[1][c] + t * v * Phi(i, 1 + c), g[2][c] = g[2][c] + t * v * Phi(i, 1 + c);
    } else {
      const int k = s == Spin::Alpha ? 1 : 2;
      rho[k] = rho[k] + o * (v * v);
      for (int c = 0; c < 3; ++c) g[k][c] = g[k][c] + o * v * Phi(i, 1 + c);
    }
  }
  for (int k = 1; k <= 2; ++k)
    for (int c = 0; c < 3; ++c) g[k][c] = 2 * g[k][c];
  if (!w.edf.empty()) {
    const detail::EdfValue e = detail::edf_at(w, p, 1);
    for (int k = 1; k <= 2; ++k) {
      rho[k] = rho[k] + e.v / 2;
      for (int c = 0; c < 3; ++c) g[k][c] = g[k][c] + e.g[c] / 2;
    }
  }
  double ked = 0;
  for (int k = 1; k <= 2; ++k) ked = ked + (g[k][0] * g[k][0] + g[k][1] * g[k][1] + g[k][2] * g[k][2]) / 8 / rho[k];
  return ked;
}

double field(const std::string& l, size_t from, size_t len) {  // Fortran fixed-width real read
  if (from >= l.size()) return 0;
  std::string t = l.substr(from, len);
  std::stringstream ss(t);
  double x = 0;
  ss >> x;
  return x;
}

double listread(const std::string& l, size_t from) {  // read(c(from:),*) x
  std::stringstream ss(from < l.size() ? l.substr(from) : "");
  double x = 0;
  if (!(ss >> x)) throw std::runtime_error("eda-sbl: cannot read a number in: " + l);
  return x;
}

}  // namespace

std::string eda_sbl(const Wavefunction& w, const std::string& gaussian_out, int radpot, int sphpot, double radcut, int nthreads) {
  std::string o = " Citation: J. Chem. Phys., 126, 244103 (2007)\n \n Input path of Gaussian output file with \"ExtraLinks=L608\", e.g. C:\\Yohane.out\n";
  std::ifstream in(gaussian_out);
  if (!in) throw std::runtime_error("eda-sbl: cannot find " + gaussian_out);
  std::vector<std::string> L;
  for (std::string l; std::getline(in, l);) L.push_back(l);
  size_t iet = 0;
  while (iet < L.size() && L[iet].find("ET=") == std::string::npos) ++iet;
  if (iet == L.size()) {
    o += " Error: Unable to find \"ET=\" term, please double check your Gaussian input file and Multiwfn manual\n Press ENTER button to exit\n";
    return o;
  }
  const double ET = listread(L[iet], 5), EJ = listread(L[iet], 36), ENuc = listread(L[iet], 70);
  size_t iex = 0;
  while (iex < L.size() && L[iex].find("Ex= ") == std::string::npos) ++iex;
  if (iex == L.size()) throw std::runtime_error("eda-sbl: no \"Ex= \" line in " + gaussian_out);
  const double ENTVJ = field(L[iex], 18, 12), Ex = field(L[iex], 34, 12), Ec = field(L[iex], 50, 12);
  const double EV = ENTVJ - ET - EJ - ENuc;
  o += " Data has been successfully loaded from this file\n \n Calculating E_steric (Weizsacker kinetic energy)\n";
  o += " Radial points:" + fmt_I(radpot, 5) + "    Angular points:" + fmt_I(sphpot, 5) + "   Total:" + fmt_I(static_cast<long long>(radpot) * sphpot, 10) +
       " per center\n";
  const MolecularGrid g = becke_grid(w, radpot, sphpot, radcut, nthreads);
  std::vector<double> f(g.pts.size());
  const detail::OccupiedOrbitals occ(w);
#pragma omp parallel num_threads(nthreads)
  {
    Eigen::MatrixXd G, Phi, tmp;
#pragma omp for schedule(dynamic, 64)
    for (size_t i = 0; i < g.pts.size(); ++i) f[i] = weizsacker_spin(w, g.pts[i], occ, G, Phi, tmp);
  }
  double TW = 0;
  for (size_t i = 0; i < g.pts.size(); ++i) TW = TW + f[i] * g.w_becke[i] * g.w_grid[i];  // funcval*weigrid*gridatmorg%value
  const double E_elst = EJ + EV + ENuc, E_quan = ET - TW + Ex + Ec, E_tot = TW + E_elst + E_quan;
  auto ln = [&](const std::string& t, double v) { return t + fmt_F(v, 16, 6) + " Hartree\n"; };
  o += "\n" + ln(" Electronic kinetic energy (ET):", ET);
  o += ln(" Weizsacker kinetic energy (TW):", TW);
  o += ln(" Interelectronic Coulomb repulsion energy (EJ):", EJ);
  o += ln(" Internuclear Coulomb repulsion energy (ENuc):", ENuc);
  o += ln(" Nuclear-electronic Coulomb attraction energy (EV):", EV);
  o += ln(" Energy without electronic correlation (ET+EV+EJ+ENuc):", ET + EV + EJ + ENuc);
  o += ln(" Exchange correlation energy (Ex):", Ex);
  o += ln(" Coulomb correlation energy (Ec):", Ec);
  o += ln(" Pauli kinetic energy (ET-TW):", ET - TW);
  o += " \n ----- EDA-SBL energy decomposition terms:\n";
  o += ln(" E_steric:       ", TW);
  o += ln(" E_electrostatic:", E_elst);
  o += ln(" E_quantum:      ", E_quan);
  o += "\n" + ln(" E_total:        ", E_tot);
  if (std::abs(w.total_energy - E_tot) > 1e-4)
    o += "\n Warning: The total energy shown above is detectably different to the total energy (" + fmt_F(w.total_energy, 14, 6) +
         " a.u.) in fch/fchk file! This issue is known in some versions of Gaussian for certain DFT functionals, the reason is that the "
         "correlation energy printed by Link 608 is inaccurate. You are suggested to either try to use other Gaussian version (G09 D.01 seems "
         "always gives correct result), or try to use other functionals\n Press ENTER button to continue\n";
  return o;
}

}  // namespace openmtf

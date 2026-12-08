// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#include "openmtf/ets_nocv.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>

#include <Eigen/Dense>

#include "basis_names.hpp"
#include "fortran_fmt.hpp"
#include "gtf_build.hpp"
#include "gtf_integrals.hpp"
#include "openmtf/density.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/errors.hpp"
#include "openmtf/grids.hpp"
#include "openmtf/io.hpp"
#include "openmtf/modwfn.hpp"
#include "openmtf/realspace.hpp"
#include "str2arr.hpp"

extern "C" int LAPACKE_dsyev(int matrix_layout, char jobz, char uplo, int n, double* a, int lda, double* w);

namespace openmtf {

namespace {

using detail::fmt_F;
using detail::fmt_I;
constexpr double kAu2kcal = 627.51, kB2A = kBohrToAngstrom;

Eigen::MatrixXd dsyev(Eigen::MatrixXd A, Eigen::VectorXd& ev) {
  ev.resize(A.rows());
  if (LAPACKE_dsyev(102, 'V', 'U', static_cast<int>(A.rows()), A.data(), static_cast<int>(A.rows()), ev.data()) != 0)
    throw std::runtime_error("ets-nocv: diagonalization failed");
  return A;
}

std::string onepe81(double x) {  // 1PE8.1
  return detail::fmt_1PE(x, 8, 1, 2);
}

struct Spin1 {                // one spin (or spatial) channel
  Eigen::MatrixXd pro, frz;   // nbasis x nbasis, columns = orbitals
  Eigen::VectorXd occfrag;    // occupation of fragment orbitals
  Eigen::MatrixXd P, Pfrz;    // complex and frozen-state density matrices
  Eigen::MatrixXd nocv;       // NOCV orbitals (columns)
  Eigen::VectorXd eig, ene;   // NOCV eigenvalues and energies
  Eigen::MatrixXd corg;       // complex orbitals (columns)
  Eigen::VectorXd occorg, eneorg;
};

}  // namespace

std::string ets_nocv_session(const std::string& path, const std::vector<std::string>& frags, const std::vector<std::string>& actions,
                             std::map<std::string, std::string>* files, int nthreads) {
  const Wavefunction cw = read_wavefunction(path);
  std::string o;
  const int wt = static_cast<int>(cw.kind);
  if (!cw.basis) return " Error: Your input file must contain basis function information!\n Press ENTER button to return\n";
  if (wt == 2) return " Error: Restricted open-shell wavefunction is not supported by this function!\n Press ENTER button to return\n";
  if (wt == 3 || wt == 4) return " Error: Only single-determinant wavefunction is supported by this function!\n Press ENTER button to return\n";
  const int nb = cw.basis->nbasis(), nfrag = static_cast<int>(frags.size());
  o += " \n How many fragments do you want to define for NOCV analysis?  e.g. 2\n To return to main menu, press ENTER button directly\n";
  if (nfrag < 2) throw std::invalid_argument("ets-nocv: at least two fragments are needed");
  int iopsh = wt == 1 ? 1 : 0;
  std::vector<Wavefunction> fw;
  int ncomb = 0, nbcomb = 0;
  std::vector<int> ibas(static_cast<size_t>(nfrag));
  for (int f = 0; f < nfrag; ++f) {
    o += "\n Input path of wavefunction file of fragment" + fmt_I(f + 1, 4) + "\n For example, D:\\ll\\A-Rise.mwfn\n";
    fw.push_back(read_wavefunction(frags[static_cast<size_t>(f)]));
    const Wavefunction& w = fw.back();
    if (!w.basis) throw Unsupported("ets-nocv: fragment without basis functions");
    if (ncomb + w.natoms() > cw.natoms()) {
      o += " Error: Total number of atoms of already loaded fragments (" + fmt_I(ncomb + w.natoms(), 5) + ") is larger than that of the whole system (" +
           fmt_I(cw.natoms(), 5) + ")!\n Press ENTER button to return\n";
      return o;
    }
    if (nbcomb + w.basis->nbasis() > nb) {
      o += " Error: Total number of basis functions of already loaded fragments (" + fmt_I(nbcomb + w.basis->nbasis(), 5) +
           ") is larger than that of the whole system (" + fmt_I(nb, 5) + ")!\n Press ENTER button to return\n";
      return o;
    }
    for (int i = 0; i < w.natoms(); ++i, ++ncomb) {
      const Vec3 &a = w.atoms[static_cast<size_t>(i)].xyz_bohr, &b = cw.atoms[static_cast<size_t>(ncomb)].xyz_bohr;
      if (std::sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2])) > 0.01) {
        o += " Error: Atom" + fmt_I(i + 1, 5) + " of this fragment has evidently different coordinate to the corresponding atom (" + fmt_I(ncomb + 1, 5) +
             " ) of the whole system!\n";
        o += " X,Y,Z of atom" + fmt_I(i + 1, 5) + " in this fragment:" + fmt_F(a[0] * kB2A, 10, 5) + fmt_F(a[1] * kB2A, 10, 5) + fmt_F(a[2] * kB2A, 10, 5) + " Angstrom\n";
        o += " X,Y,Z of atom" + fmt_I(ncomb + 1, 5) + " in whole system: " + fmt_F(b[0] * kB2A, 10, 5) + fmt_F(b[1] * kB2A, 10, 5) + fmt_F(b[2] * kB2A, 10, 5) +
             " Angstrom\n Press ENTER button to return\n";
        return o;
      }
    }
    ibas[static_cast<size_t>(f)] = nbcomb;
    nbcomb += w.basis->nbasis();
    if (w.kind == WfnKind::UnrestrictedSD) iopsh = 1;
    else if (w.kind == WfnKind::RestrictedOpenShell) {
      o += " Error: Restricted open-shell wavefunction is not supported by this function!\n Press ENTER button to return\n";
      return o;
    }
  }
  // stage 2: promolecular coefficients and occupations
  Spin1 A, B;
  A.pro = Eigen::MatrixXd::Zero(nb, nb), A.occfrag = Eigen::VectorXd::Zero(nb);
  if (iopsh) B.pro = Eigen::MatrixXd::Zero(nb, nb), B.occfrag = Eigen::VectorXd::Zero(nb);
  std::vector<int> nae(static_cast<size_t>(nfrag)), nbe(static_cast<size_t>(nfrag));
  size_t ia = 0;
  o += " \n";
  for (int f = 0; f < nfrag; ++f) {
    const Wavefunction& w = fw[static_cast<size_t>(f)];
    const int n = w.basis->nbasis(), b0 = ibas[static_cast<size_t>(f)];
    o += " Loading wavefunction information from " + frags[static_cast<size_t>(f)] + "\n";
    const Eigen::MatrixXd ca = w.basis_coef.topRows(n).transpose();
    Eigen::VectorXd oa(n), ob(n);
    for (int i = 0; i < n; ++i) oa[i] = w.occ[static_cast<size_t>(i)];
    A.pro.block(b0, b0, n, n) = ca;
    A.occfrag.segment(b0, n) = oa;
    nae[static_cast<size_t>(f)] = static_cast<int>(std::lround(w.n_alpha()));
    nbe[static_cast<size_t>(f)] = static_cast<int>(std::lround(w.n_beta()));
    if (iopsh) {
      if (w.kind == WfnKind::RestrictedSD) {
        A.occfrag.segment(b0, n) = oa / 2;
        B.occfrag.segment(b0, n) = oa / 2;
        B.pro.block(b0, b0, n, n) = ca;
      } else {
        const Eigen::MatrixXd cb = w.basis_coef.middleRows(n, n).transpose();
        for (int i = 0; i < n; ++i) ob[i] = w.occ[static_cast<size_t>(n + i)];
        B.occfrag.segment(b0, n) = ob;
        B.pro.block(b0, b0, n, n) = cb;
        o += " Fragment" + fmt_I(f + 1, 4) + ", number of alpha and beta electrons:" + fmt_I(nae[static_cast<size_t>(f)], 5) + fmt_I(nbe[static_cast<size_t>(f)], 5) + "\n";
        o += " Do you want to flip spin (exchange information of alpha and beta spins)? (y/n)\n";
        std::string yn = "n";
        if (ia < actions.size() && actions[ia].rfind("flip=", 0) == 0) yn = actions[ia++].substr(5);
        if (yn == "y" || yn == "Y") {
          A.pro.block(b0, b0, n, n) = cb, B.pro.block(b0, b0, n, n) = ca;
          A.occfrag.segment(b0, n) = ob, B.occfrag.segment(b0, n) = oa;
          std::swap(nae[static_cast<size_t>(f)], nbe[static_cast<size_t>(f)]);
        }
      }
    }
  }
  while (ia < actions.size() && actions[ia].rfind("flip=", 0) == 0) ++ia;
  int sa = 0, sb = 0;
  for (int f = 0; f < nfrag; ++f) sa += nae[static_cast<size_t>(f)], sb += nbe[static_cast<size_t>(f)];
  o += "\n Alpha and beta electrons of all fragments:" + fmt_I(sa, 7) + fmt_I(sb, 7) + "\n";
  const int naorg = static_cast<int>(std::lround(cw.n_alpha())), nborg = static_cast<int>(std::lround(cw.n_beta()));
  if (sa != naorg) {
    o += " Total number of alpha electrons of all fragments (" + fmt_I(sa, 5) + ") is different to that of the whole system (" + fmt_I(naorg, 5) +
         ")!\n Press ENTER button to return\n";
    return o;
  }
  if (sb != nborg) {
    o += " Total number of beta electrons of all fragments (" + fmt_I(sb, 5) + ") is different to that of the whole system (" + fmt_I(nborg, 5) +
         ")!\n Press ENTER button to return\n";
    return o;
  }
  o += "\n Reloading " + path + "\n";
  // complex orbitals and density matrices
  auto dens = [&](const Eigen::MatrixXd& C, const Eigen::VectorXd& occ) {
    Eigen::MatrixXd P = Eigen::MatrixXd::Zero(nb, nb);
    for (int i = 0; i < C.cols(); ++i)
      if (occ[i] != 0) P += occ[i] * C.col(i) * C.col(i).transpose();
    return P;
  };
  {
    const int nmo = cw.nmo();
    A.corg = cw.basis_coef.topRows(nb).transpose();
    A.occorg.resize(nb), A.eneorg.resize(nb);
    for (int i = 0; i < nb; ++i) A.occorg[i] = cw.occ[static_cast<size_t>(i)], A.eneorg[i] = cw.energy[static_cast<size_t>(i)];
    if (wt == 1) {
      B.corg = cw.basis_coef.middleRows(nb, nb).transpose();
      B.occorg.resize(nb), B.eneorg.resize(nb);
      for (int i = 0; i < nb; ++i) B.occorg[i] = cw.occ[static_cast<size_t>(nb + i)], B.eneorg[i] = cw.energy[static_cast<size_t>(nb + i)];
    } else if (iopsh) {
      B.corg = A.corg, B.eneorg = A.eneorg;
      A.occorg /= 2, B.occorg = A.occorg;
    }
    (void)nmo;
    if (!iopsh) A.P = dens(A.corg, A.occorg);
    else if (wt == 0) A.P = dens(A.corg, A.occorg * 2) / 2, B.P = A.P;  // Palpha = Ptot/2
    else A.P = dens(A.corg, A.occorg), B.P = dens(B.corg, B.occorg);
  }
  const Eigen::MatrixXd S = detail::basis_overlap(cw);
  // occorb_Lowdinorth(1, ...)
  auto lowdin = [&](Spin1& X, int nocc) {
    std::vector<int> idx;
    for (int i = 0; i < nb; ++i)
      if (X.occfrag[i] != 0) idx.push_back(i);
    idx.resize(static_cast<size_t>(std::min<int>(nocc, static_cast<int>(idx.size()))));
    const Eigen::MatrixXd FO = X.pro.transpose() * (S * X.pro);
    Eigen::MatrixXd Fo(nocc, nocc);
    for (int i = 0; i < nocc; ++i)
      for (int j = 0; j < nocc; ++j) Fo(i, j) = FO(idx[static_cast<size_t>(i)], idx[static_cast<size_t>(j)]);
    Eigen::VectorXd sv;
    const Eigen::MatrixXd U = dsyev(Fo, sv);
    const Eigen::MatrixXd Xm = U * sv.array().inverse().sqrt().matrix().asDiagonal() * U.transpose();
    X.frz = X.pro;
    for (int i = 0; i < nocc; ++i) {
      Eigen::VectorXd c = Eigen::VectorXd::Zero(nb);
      for (int j = 0; j < nocc; ++j) c = c + X.pro.col(idx[static_cast<size_t>(j)]) * Xm(i, j);
      X.frz.col(idx[static_cast<size_t>(i)]) = c;
    }
    X.Pfrz = Eigen::MatrixXd::Zero(nb, nb);
    for (int i = 0; i < nocc; ++i) {
      const int m = idx[static_cast<size_t>(i)];
      X.Pfrz = X.Pfrz + X.occfrag[m] * X.frz.col(m) * X.frz.col(m).transpose();
    }
  };
  o += " \n Calculating overlap integral matrix between fragment orbitals ...\n \n Lowdin orthogonalization between occupied fragment orbitals ...\n";
  lowdin(A, naorg);
  if (iopsh) lowdin(B, nborg);
  o += " \n Generating frozen state density matrix (P_frz) ...\n";
  auto trps = [&](const Eigen::MatrixXd& P) { return P.cwiseProduct(S).sum(); };
  if (!iopsh) o += " Tr(P_frz*S):" + fmt_F(trps(A.Pfrz), 12, 6) + "\n";
  else o += " Tr(P_frz_A*S):" + fmt_F(trps(A.Pfrz), 12, 6) + "\n Tr(P_frz_B*S):" + fmt_F(trps(B.Pfrz), 12, 6) + "\n";
  o += " \n Calculating difference density matrix (delta-P_rho) ...\n \n Generating NOCV orbitals and eigenvalues ...\n";
  // gennatorb: X = S^1/2, Xi = S^-1/2; eigenvectors of X dP X, back-transformed and sorted by decreasing eigenvalue
  Eigen::VectorXd ssv;
  const Eigen::MatrixXd SU = dsyev(S, ssv);
  const Eigen::MatrixXd Xs = SU * ssv.array().sqrt().matrix().asDiagonal() * SU.transpose();
  const Eigen::MatrixXd Xi = SU * ssv.array().sqrt().inverse().matrix().asDiagonal() * SU.transpose();
  auto natorb = [&](Spin1& X) {
    Eigen::VectorXd ev;
    Eigen::MatrixXd C = Xi * dsyev(Xs.transpose() * (X.P - X.Pfrz) * Xs, ev);
    for (int i = 0; i < nb; ++i)
      for (int j = i + 1; j < nb; ++j)
        if (ev[i] < ev[j]) {
          std::swap(ev[i], ev[j]);
          C.col(i).swap(C.col(j));
        }
    X.nocv = C, X.eig = ev, X.ene = Eigen::VectorXd::Zero(nb);
  };
  natorb(A);
  if (iopsh) natorb(B);
  o += "\n Now orbitals in memory correspond to NOCV eigenvectors, and occupation numbers correspond to NOCV eigenvalues\n";
  o += " NOCV orbital energies are not calculated. To obtain them, you should select option -1 or -2 to load or generate Fock/KS matrix\n";
  const int nmoT = iopsh ? 2 * nb : nb;
  std::vector<int> p1, p2;  // 1-based global NOCV orbital indices of each pair
  const int nhalf = static_cast<int>(std::ceil(nb / 2.0));
  for (int s = 0; s < (iopsh ? 2 : 1); ++s)
    for (int i = 1; i <= nhalf; ++i) p1.push_back(s * nb + i), p2.push_back(s * nb + nb + 1 - i);
  bool fock = false;
  double thres = 0.001;
  auto occ = [&](int g) { return g <= nb ? A.eig[g - 1] : B.eig[g - nb - 1]; };
  auto ene = [&](int g) { return g <= nb ? A.ene[g - 1] : B.ene[g - nb - 1]; };
  auto shownocv = [&](bool screen) {
    std::string t;
    if (screen) t += " \n";
    t += "        --------------- Pair and NOCV orbital information --------------\n";
    t += " There are totally" + fmt_I(static_cast<long long>(p1.size()), 5) + " NOCV pairs and" + fmt_I(nmoT, 6) + " NOCV orbitals\n";
    if (thres > 0) t += " NOCV orbitals with absolute eigenvalues smaller than" + onepe81(thres) + " are not shown\n";
    t += fock ? " Note: All energies are given in kcal/mol\n" : " Note: Energies of NOCV orbitals have not been evaluated, so they are all zero\n";
    auto block = [&](size_t lo, size_t hi, double& tot) {
      tot = 0;
      for (size_t q = lo; q < hi; ++q) {
        const int i = p1[q], j = p2[q];
        if (occ(i) < thres) continue;
        double pe;
        if (i != j) {
          pe = (occ(i) * ene(i) + occ(j) * ene(j)) * kAu2kcal;
          t += fmt_I(static_cast<long long>(q + 1), 6) + fmt_F(pe, 8, 2) + "  " + fmt_I(i, 6) + fmt_F(occ(i), 13, 5) + fmt_F(ene(i) * kAu2kcal, 11, 2) + "   " + fmt_I(j, 6) +
               fmt_F(occ(j), 13, 5) + fmt_F(ene(j) * kAu2kcal, 11, 2) + "\n";
        } else {
          pe = occ(i) * ene(i) * kAu2kcal;
          t += fmt_I(static_cast<long long>(q + 1), 6) + fmt_F(pe, 8, 2) + "  " + fmt_I(i, 6) + fmt_F(occ(i), 13, 5) + fmt_F(ene(i) * kAu2kcal, 11, 2) + "\n";
        }
        tot = tot + pe;
      }
    };
    const std::string hdr = "  Pair  Energy | Orbital  Eigenvalue    Energy  | Orbital  Eigenvalue    Energy\n";
    if (!iopsh) {
      t += " \n" + hdr;
      double tot;
      block(0, p1.size(), tot);
      double s = 0;
      for (int i = 0; i < nb; ++i) s = s + A.eig[i];
      t += " Sum of NOCV eigenvalues:" + fmt_F(s, 10, 5) + "\n";
      if (fock) t += " Sum of pair energies:" + fmt_F(tot, 11, 2) + " kcal/mol\n";
    } else {
      double ta, tb;
      t += "                         ----- Alpha NOCV orbitals -----\n" + hdr;
      block(0, p1.size() / 2, ta);
      t += "                         ----- Beta NOCV orbitals -----\n" + hdr;
      block(p1.size() / 2, p1.size(), tb);
      double s1 = 0, s2 = 0;
      for (int i = 0; i < nb; ++i) s1 = s1 + A.eig[i], s2 = s2 + B.eig[i];
      t += " Sum of NOCV eigenvalues:  Alpha=" + fmt_F(s1, 10, 5) + "  Beta=" + fmt_F(s2, 10, 5) + "\n";
      if (fock) t += " Sum of pair energies:  Alpha=" + fmt_F(ta, 11, 2) + "  Beta=" + fmt_F(tb, 11, 2) + "  Total=" + fmt_F(ta + tb, 11, 2) + "\n";
    }
    return t;
  };
  o += shownocv(true);
  // wavefunction of given orbitals (columns) for real-space evaluation
  auto make_wfn = [&](const Eigen::MatrixXd& Ca, const Eigen::VectorXd& oa, const Eigen::MatrixXd* Cb, const Eigen::VectorXd* ob) {
    Wavefunction w = cw;
    const int n = Cb ? 2 * nb : nb;
    w.basis_coef.resize(n, nb);
    w.occ.assign(static_cast<size_t>(n), 0.0);
    w.energy.assign(static_cast<size_t>(n), 0.0);
    w.spin.assign(static_cast<size_t>(n), Cb ? Spin::Alpha : Spin::AlphaBeta);
    w.basis_coef.topRows(nb) = Ca.transpose();
    for (int i = 0; i < nb; ++i) w.occ[static_cast<size_t>(i)] = oa[i];
    if (Cb) {
      w.basis_coef.middleRows(nb, nb) = Cb->transpose();
      for (int i = 0; i < nb; ++i) w.occ[static_cast<size_t>(nb + i)] = (*ob)[i], w.spin[static_cast<size_t>(nb + i)] = Spin::Beta;
    }
    w.kind = Cb ? WfnKind::UnrestrictedMC : WfnKind::RestrictedMC;
    w.orbital_sym.clear();
    detail::regenerate_gtf_coef(w);
    return w;
  };
  bool have_grid = false;
  GridSpec g;
  EvalOptions eo;
  eo.nthreads = nthreads;
  Eigen::VectorXd rho_pro, rho_frz, rho_cpx;
  auto set_grid = [&](const std::string& sel) {
    o += " \n Please select a method to set up grid\n -10 Set extension distance of grid range for mode 1~4, current:" + fmt_F(3.0, 7, 3) + " Bohr\n"
         " 1 Low-quality grid,    covering whole system, about 125000 points in total\n"
         " 2 Medium-quality grid, covering whole system, about 512000 points in total\n"
         " 3 High-quality grid,   covering whole system, about 1728000 points in total\n"
         " 4 Input the number of points or grid spacing in X,Y,Z, covering whole system\n"
         " 5 Input original point, grid spacings, and the number of points\n"
         " 6 Input center coordinate, number of points and extension distance\n"
         " 7 The same as 6, but input two atoms, the midpoint will be defined as center\n"
         " 8 Use grid setting of another cube file\n"
         " 10 Set box of grid data visually using a GUI window\n"
         " 11 Select a set of atoms, set extension distance around them and grid spacing\n";
    const int q = std::stoi(sel);
    if (q < 1 || q > 3) throw Unsupported("ets-nocv: setgrid option " + sel + " (only 1-3)");
    g = grid_quality(cw, q, 3.0);
    const double ex = g.org[0] + g.dx * (g.nx - 1), ey = g.org[1] + g.dy * (g.ny - 1), ez = g.org[2] + g.dz * (g.nz - 1);
    o += " Coordinate of origin in X,Y,Z is   " + fmt_F(g.org[0], 12, 6) + fmt_F(g.org[1], 12, 6) + fmt_F(g.org[2], 12, 6) + " Bohr\n";
    o += " Coordinate of end point in X,Y,Z is" + fmt_F(ex, 12, 6) + fmt_F(ey, 12, 6) + fmt_F(ez, 12, 6) + " Bohr\n";
    o += " Grid spacing in X,Y,Z is" + fmt_F(g.dx, 12, 6) + fmt_F(g.dy, 12, 6) + fmt_F(g.dz, 12, 6) + " Bohr\n";
    o += " Number of points in X,Y,Z is" + fmt_I(g.nx, 5) + fmt_I(g.ny, 5) + fmt_I(g.nz, 5) + "   Total:" + fmt_I(static_cast<long long>(g.size()), 12) + "\n \n";
    have_grid = true;
  };
  std::string pending_grid;
  for (size_t step = ia;; ++step) {
    o += " \n            ---------------- Post-processing menu ------------------\n -10 Return\n -6 Manually define correspondence between NOCV pairs and orbitals\n";
    o += have_grid ? " -5 Set grid for calculation of various densities, current:" + fmt_I(static_cast<long long>(g.size()), 10) + " points\n"
                   : " -5 Set grid for calculation of various densities, current: Undefined\n";
    o += " -4 Export NOCV information to a plain text file\n -3 Set printing threshold of NOCV eigenvalues, current:" + fmt_F(thres, 8, 5) + "\n";
    o += fock ? " -2 Generate Fock/KS matrix and re-evaluate NOCV orbital energies\n -1 Load Fock/KS matrix and re-evaluate NOCV orbital energies\n"
              : " -2 Generate Fock/KS matrix and evaluate NOCV orbital energies\n -1 Load Fock/KS matrix and evaluate NOCV orbital energies\n";
    o += "  0 Print NOCV information\n  1 Show isosurface of NOCV orbitals\n  2 Show isosurface of NOCV pair density\n  3 Show isosurface of Pauli deformation density\n"
         "  4 Show isosurface of orbital deformation density\n  5 Show isosurface of total deformation density\n  6 Export cube file of a NOCV orbital\n"
         "  7 Export cube file of NOCV pair density\n  8 Export cube file of Pauli deformation density\n  9 Export cube file of orbital deformation density\n"
         " 10 Export cube file of total deformation density\n 11 Visualize promolecular orbitals\n 12 Visualize frozen state orbitals\n"
         " 13 Visualize actual complex orbitals\n 14 Calculate composition of NOCV orbitals and pairs\n";
    if (step >= actions.size()) {  // -10
      o += "\n Note that current orbitals in memory correspond to NOCV eigenvectors, and occupation numbers correspond to NOCV eigenvalues\n";
      break;
    }
    const std::string& act = actions[step];
    const auto eq = act.find('=');
    const std::string k = act.substr(0, eq), v = eq == std::string::npos ? "" : act.substr(eq + 1);
    const bool needs_grid = k == "orbcube" || k == "pair" || k == "pauli" || k == "orbdef" || k == "edd";
    if (k == "grid") {
      set_grid(v);
      continue;
    }
    if (needs_grid && !have_grid) throw std::invalid_argument("ets-nocv: set the grid first (grid=1|2|3)");
    if (k == "pairdef") {
      const auto c = v.find(':');
      const int ip = std::stoi(v.substr(0, c));
      const auto ij = detail::str2arr(v.substr(c + 1));
      o += " Current NOCV pairs and orbitals are shown below:\n" + shownocv(true) + " \n Define which NOCV pair? e.g. 2\n";
      if (iopsh) o += "If no suffix, alpha pair will be selected; if suffix is added, e.g. 3 b, beta pair will be selected\n";
      o += " Input \"q\" can return\n Input indices of two NOCV orbitals corresponding to this NOCV pair, e.g. 20,37\n Done!\n";
      p1.at(static_cast<size_t>(ip - 1)) = ij.at(0), p2.at(static_cast<size_t>(ip - 1)) = ij.at(1);
      o += " Current NOCV pairs and orbitals are shown below:\n" + shownocv(true) + " \n Define which NOCV pair? e.g. 2\n";
      if (iopsh) o += "If no suffix, alpha pair will be selected; if suffix is added, e.g. 3 b, beta pair will be selected\n";
      o += " Input \"q\" can return\n";
    } else if (k == "export") {
      o += " Output NOCV information to which file? e.g. E:\\K-ON\\Azusa_Nakano.txt\n If press ENTER button directly, NOCV information will be outputted to "
           "NOCV.txt in current folder\n";
      if (files) (*files)[v.empty() ? "NOCV.txt" : v] = shownocv(false);
      o += " Outputting finished!\n";
    } else if (k == "thres") {
      o += " Input printing threshold of NOCV eigenvalues, e.g. 0.05\n";
      thres = std::stod(v);
    } else if (k == "genfock" || k == "loadfock") {
      std::string note;
      FockMatrices F;
      bool ok = true;
      if (k == "genfock") {
        if (std::any_of(cw.energy.begin(), cw.energy.end(), [](double x) { return x == 0; })) ok = false;
        F = fock_from_orbitals(cw, &note);
      } else {
        F = load_fock_file(cw, v, &note);
      }
      o += note + " \n";
      if (ok && F.alpha.size()) {
        o += " Calculating energies of NOCV orbitals ...\n";
        const Eigen::MatrixXd Ea = A.nocv.transpose() * (F.alpha * A.nocv);
        for (int i = 0; i < nb; ++i) A.ene[i] = Ea(i, i);
        if (iopsh) {
          const Eigen::MatrixXd Fb = F.beta.size() ? F.beta : F.alpha;
          const Eigen::MatrixXd Eb = B.nocv.transpose() * (Fb * B.nocv);
          for (int i = 0; i < nb; ++i) B.ene[i] = Eb(i, i);
        }
        fock = true;
        o += shownocv(true);
      } else {
        o += " Energies of NOCV orbitals are not calculated since Fock matrix is unavailable\n";
      }
    } else if (k == "print") {
      o += shownocv(true);
    } else if (k == "orbcube") {
      const auto c = v.find(':');
      const int io = std::stoi(v.substr(0, c));
      o += " Output which NOCV orbital? Input its index, e.g. 2\n";
      if (io < 1 || io > nmoT) {
        o += " Error: The index exceeded valid range!\n";
        continue;
      }
      o += " Calculating grid data...\n";
      const Wavefunction nw = iopsh ? make_wfn(A.nocv, A.eig, &B.nocv, &B.eig) : make_wfn(A.nocv, A.eig, nullptr, nullptr);
      FuncParams par;
      par.orbital = io - 1;
      const Eigen::VectorXd val = evaluate_grid(nw, Func::OrbitalValue, g, par, eo);
      const std::string def = "NOCV_" + std::to_string(io) + ".cub";
      o += " \n Input the file path for outputting the cube file, e.g. D:\\Akiyama\\MIO.cub\n If press ENTER button directly, " + def +
           " will be generated in current folder\n Outputting grid data...\n";
      if (files) (*files)[c == std::string::npos ? def : v.substr(c + 1)] = cube_text(cw, g, val);
      o += " Done!\n";
    } else if (k == "pair") {
      const auto c = v.find(':');
      const std::string outp = c == std::string::npos ? "NOCVpair.cub" : v.substr(c + 1);
      std::stringstream ss(v.substr(0, c));
      const Wavefunction nw = iopsh ? make_wfn(A.nocv, A.eig, &B.nocv, &B.eig) : make_wfn(A.nocv, A.eig, nullptr, nullptr);
      std::vector<Vec3> pts(g.size());
      for (int i = 0; i < g.nx; ++i)
        for (int j = 0; j < g.ny; ++j)
          for (int kk = 0; kk < g.nz; ++kk)
            pts[static_cast<size_t>(i + g.nx * (j + g.ny * kk))] = {g.org[0] + i * g.dx, g.org[1] + j * g.dy, g.org[2] + kk * g.dz};
      for (std::string sel; std::getline(ss, sel, '/');) {
        o += shownocv(true);
        o += " \n Input the index of the NOCV pair of interest, e.g. 2\n You can also input indices of multiple pairs, e.g. 3-6,8,10-12, their densities will "
             "be summed up\n To return to post-processing menu, input \"q\"\n";
        const auto sl = detail::str2arr(sel);
        if (sl.size() > 1) {
          double sp = 0;
          for (int q : sl) sp = sp + occ(p1[static_cast<size_t>(q - 1)]);
          o += " Sum of positive eigenvalues of selected pairs:" + fmt_F(sp, 10, 5) + "\n";
          if (fock) {
            double tp = 0;
            for (int q : sl) {
              const int i = p1[static_cast<size_t>(q - 1)], j = p2[static_cast<size_t>(q - 1)];
              tp = tp + (i != j ? (occ(i) * ene(i) + occ(j) * ene(j)) * kAu2kcal : occ(i) * ene(i) * kAu2kcal);
            }
            o += " Sum of energies of selected pairs:" + fmt_F(tp, 12, 2) + " kcal/mol\n";
          }
          o += " \n";
        }
        o += " Calculating grid data...\n";
        std::vector<int> orbs;
        for (int q : sl) orbs.push_back(p1[static_cast<size_t>(q - 1)] - 1), orbs.push_back(p2[static_cast<size_t>(q - 1)] - 1);
        const Eigen::MatrixXd ov = orbital_values(nw, pts, orbs, eo);
        Eigen::VectorXd val = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(pts.size()));
        for (size_t p = 0; p < pts.size(); ++p) {
          double s = 0;
          for (size_t q = 0; q < sl.size(); ++q) {
            const int i = orbs[2 * q] + 1, j = orbs[2 * q + 1] + 1;
            const double vi = ov(static_cast<Eigen::Index>(p), static_cast<Eigen::Index>(2 * q)), vj = ov(static_cast<Eigen::Index>(p), static_cast<Eigen::Index>(2 * q + 1));
            s = i != j ? s + occ(i) * (vi * vi) + occ(j) * (vj * vj) : s + occ(i) * (vi * vi);
          }
          val(static_cast<Eigen::Index>(p)) = s;
        }
        o += " \n Input the file path for outputting the cube file, e.g. D:\\NOCV\\pair.cub\n If press ENTER button directly, NOCVpair.cub will be generated "
             "in current folder\n Outputting NOCV pair density as cube file...\n";
        if (files) (*files)[outp] = cube_text(cw, g, val);
        o += " Done!\n";
      }
      o += shownocv(true) + " \n Input the index of the NOCV pair of interest, e.g. 2\n You can also input indices of multiple pairs, e.g. 3-6,8,10-12, their "
                            "densities will be summed up\n To return to post-processing menu, input \"q\"\n";
    } else if (k == "pauli" || k == "orbdef" || k == "edd") {
      const bool need_pro = k == "pauli" || k == "edd", need_frz = k == "pauli" || k == "orbdef", need_cpx = k == "orbdef" || k == "edd";
      if (need_pro && rho_pro.size() == 0) {
        o += " \n Calculating grid data of promolecular density ...\n";
        rho_pro = evaluate_grid(iopsh ? make_wfn(A.pro, A.occfrag, &B.pro, &B.occfrag) : make_wfn(A.pro, A.occfrag, nullptr, nullptr), Func::Rho, g, {}, eo);
      }
      if (need_frz && rho_frz.size() == 0) {
        o += " \n Calculating grid data of frozen state density ...\n";
        rho_frz = evaluate_grid(iopsh ? make_wfn(A.frz, A.occfrag, &B.frz, &B.occfrag) : make_wfn(A.frz, A.occfrag, nullptr, nullptr), Func::Rho, g, {}, eo);
      }
      if (need_cpx && rho_cpx.size() == 0) {
        o += " \n Calculating grid data of complex density ...\n";
        rho_cpx = evaluate_grid(iopsh ? make_wfn(A.corg, A.occorg, &B.corg, &B.occorg) : make_wfn(A.corg, A.occorg, nullptr, nullptr), Func::Rho, g, {}, eo);
      }
      const Eigen::VectorXd val = k == "pauli" ? Eigen::VectorXd(rho_frz - rho_pro) : (k == "orbdef" ? Eigen::VectorXd(rho_cpx - rho_frz) : Eigen::VectorXd(rho_cpx - rho_pro));
      const std::string def = k == "pauli" ? "Pauli.cub" : (k == "orbdef" ? "orb_def.cub" : "EDD.cub");
      o += " \n Input the file path for outputting the cube file, e.g. D:\\grid.cub\n If press ENTER button directly, " + def +
           " will be generated in current folder\n Outputting cube file...\n";
      if (files) (*files)[v.empty() ? def : v] = cube_text(cw, g, val);
      o += " Done!\n";
    } else if (k == "comp") {  // 14: SCPA composition of NOCV pairs v = "P/P/..."
      const BasisSet& Bs = *cw.basis;
      const std::vector<int> bt = detail::bastypes(Bs);
      std::vector<int> bshell, bcen;
      for (size_t is = 0; is < Bs.shells.size(); ++is)
        for (int q = 0; q < Bs.shells[is].size(); ++q) bshell.push_back(static_cast<int>(is)), bcen.push_back(Bs.shells[is].center);
      auto coef = [&](int g) -> Eigen::VectorXd { return g <= nb ? Eigen::VectorXd(A.nocv.col(g - 1)) : Eigen::VectorXd(B.nocv.col(g - nb - 1)); };
      auto nm2 = [&](int a) {
        std::string t(element_symbol(cw.atoms[static_cast<size_t>(a)].Z));
        t.resize(2, ' ');
        return t;
      };
      const double compthres = 0.5;  // settings.ini compthres
      const auto sel = detail::str2arr(v);
      for (size_t q = 0; q <= sel.size(); ++q) {
        o += shownocv(true) + " \n Input the NOCV pair index to obtain its composition, e.g. 5\n To return, input \"q\"\n";
        if (q == sel.size()) break;
        const int ip = sel[q], io = p1.at(static_cast<size_t>(ip - 1)), jo = p2.at(static_cast<size_t>(ip - 1));
        const Eigen::VectorXd ci = coef(io), cj = coef(jo);
        const double si = ci.squaredNorm(), sj = cj.squaredNorm();
        auto comp_i = [&](int b) { return ci[b] * ci[b] / si * 100; };
        auto comp_j = [&](int b) { return cj[b] * cj[b] / sj * 100; };
        o += " Note: Only the basis functions and shells having absolute composition in the NOCV pair or corresponding NOCV orbitals larger than" +
             fmt_F(compthres, 8, 3) + " % are printed below. The threshold can be changed via \"compthres\" parameter in settings.ini\n";
        o += "\n Contribution of each basis function to NOCV pair/orbitals:\n";
        o += "  Basis    Type    Atom    Shell    Orb." + fmt_I(io, 5) + "   Orb." + fmt_I(jo, 5) + "   Pair" + fmt_I(ip, 5) + "\n";
        auto pairc = [&](double a, double b) { return io != jo ? a * occ(io) + b * occ(jo) : a * occ(io); };
        for (int b = 0; b < nb; ++b) {
          const double a = comp_i(b), c = comp_j(b), pc = pairc(a, c);
          if (std::abs(pc) > compthres || std::abs(a) > compthres || std::abs(c) > compthres)
            o += fmt_I(b + 1, 6) + "     " + detail::type_name(bt[static_cast<size_t>(b)]) + fmt_I(bcen[static_cast<size_t>(b)] + 1, 5) + "(" +
                 nm2(bcen[static_cast<size_t>(b)]) + ")" + fmt_I(bshell[static_cast<size_t>(b)] + 1, 5) + "  " + fmt_F(a, 10, 2) + " %" + fmt_F(c, 10, 2) + " %" +
                 fmt_F(pc, 10, 2) + " %\n";
        }
        o += "\n Contribution of each basis function shell to NOCV pair/orbitals:\n";
        o += "  Shell    Type    Atom         Orb." + fmt_I(io, 5) + "   Orb." + fmt_I(jo, 5) + "   Pair" + fmt_I(ip, 5) + "\n";
        double li[11] = {0}, lj[11] = {0}, lp[11] = {0};
        for (size_t is = 0; is < Bs.shells.size(); ++is) {
          double a = 0, c = 0, pc = 0;
          int at = 0;
          for (int b = 0; b < nb; ++b) {
            if (bshell[static_cast<size_t>(b)] != static_cast<int>(is)) continue;
            a = a + comp_i(b), c = c + comp_j(b);
            pc = io != jo ? pc + comp_i(b) * occ(io) + comp_j(b) * occ(jo) : pc + comp_i(b) * occ(io);
            at = bcen[static_cast<size_t>(b)];
          }
          if (std::abs(a) > compthres || std::abs(c) > compthres || std::abs(pc) > compthres)
            o += fmt_I(static_cast<long long>(is + 1), 6) + "     " + std::string(1, detail::shell_type_name(Bs.shells[is])) + "   " + fmt_I(at + 1, 6) + "(" + nm2(at) +
                 ")   " + fmt_F(a, 10, 2) + " %" + fmt_F(c, 10, 2) + " %" + fmt_F(pc, 10, 2) + " %\n";
          const int L = Bs.shells[is].l;
          li[L] = li[L] + a, lj[L] = lj[L] + c, lp[L] = lp[L] + pc;
        }
        o += "\n Contribution of various types of shells to NOCV pair/orbitals:\n";
        o += " Type     Orb." + fmt_I(io, 5) + "   Orb." + fmt_I(jo, 5) + "   Pair" + fmt_I(ip, 5) + "\n";
        const char* ln[6] = {"  s:", "  p:", "  d:", "  f:", "  g:", "  h:"};
        for (int L = 0; L < 6; ++L) o += std::string(ln[L]) + "  " + fmt_F(li[L], 10, 2) + " %" + fmt_F(lj[L], 10, 2) + " %" + fmt_F(lp[L], 10, 2) + " %\n";
        o += "\n Contribution of each atom to NOCV pair/orbitals:\n";
        o += "   Atom         Orb." + fmt_I(io, 5) + "   Orb." + fmt_I(jo, 5) + "   Pair" + fmt_I(ip, 5) + "\n";
        for (int at = 0; at < cw.natoms(); ++at) {
          double a = 0, c = 0;
          bool any = false;
          for (int b = 0; b < nb; ++b)
            if (bcen[static_cast<size_t>(b)] == at) a = a + comp_i(b), c = c + comp_j(b), any = true;
          if (!any) continue;
          o += fmt_I(at + 1, 6) + "(" + nm2(at) + "): " + fmt_F(a, 10, 2) + " %" + fmt_F(c, 10, 2) + " %" + fmt_F(pairc(a, c), 10, 2) + " %\n";
        }
      }
    } else if (k == "popvar") {  // 15 (hidden): population variation within and between fragments (closed shell: Pdiff)
      if (iopsh) throw Unsupported("ets-nocv: option 15 for the open-shell case (Pdiff undefined in the original)");
      const Eigen::MatrixXd Pd = A.P - A.Pfrz;
      o += " Variation in electron population:\n";
      auto rng = [&](int f, int& b, int& e) {
        b = ibas[static_cast<size_t>(f)];
        e = f == nfrag - 1 ? nb : ibas[static_cast<size_t>(f + 1)];
      };
      double tot = 0;
      for (int f = 0; f < nfrag; ++f) {
        int b, e;
        rng(f, b, e);
        const double pv = S.block(b, b, e - b, e - b).cwiseProduct(Pd.block(b, b, e - b, e - b)).sum();
        o += " Within fragment" + fmt_I(f + 1, 3) + ":" + fmt_F(pv, 12, 6) + "\n";
        tot = tot + pv;
      }
      o += " \n";
      for (int f = 0; f < nfrag; ++f)
        for (int h = f + 1; h < nfrag; ++h) {
          int b, e, c, d;
          rng(f, b, e);
          rng(h, c, d);
          const double pv = 2 * S.block(b, c, e - b, d - c).cwiseProduct(Pd.block(b, c, e - b, d - c)).sum();
          o += " Between fragment" + fmt_I(f + 1, 3) + " and" + fmt_I(h + 1, 3) + ":" + fmt_F(pv, 12, 6) + "\n";
          tot = tot + pv;
        }
      o += "\n Sum of variation:" + fmt_F(tot, 12, 6) + "\n";
    } else {
      throw std::invalid_argument("ets-nocv: unknown action " + act);
    }
  }
  return o;
}

}  // namespace openmtf

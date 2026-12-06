// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Main function 19 (orbloc.f90). The Jacobi sweeps follow the original's round-robin pairing exactly: in every round
// the pairs are disjoint, so the original's OpenMP loops give the same result as the sequential loops here.
#include "openmtf/orbloc.hpp"
#include "fuzzy_evengrid.hpp"

#include <Eigen/Eigenvalues>
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

#include "fortran_fmt.hpp"
#include "gtf_build.hpp"
#include "gtf_integrals.hpp"
#include "openmtf/density.hpp"
#include "openmtf/intgrid.hpp"
#include "openmtf/modwfn.hpp"
#include "openmtf/wfn_write.hpp"
#include "promol.hpp"
#include "openmtf/tables.hpp"
#include "openmtf/elements.hpp"

namespace openmtf {

namespace {

using detail::fmt_F;

std::string fI(long long v, int w) {
  return detail::fmt_I(v, w);
}
std::string a2(const std::string& s) { return s.size() >= 2 ? s.substr(0, 2) : s + std::string(2 - s.size(), ' '); }

int inner_electrons(const Wavefunction& w) {  // getninnerele (sub.f90:1628)
  int n = 0;
  for (const auto& a : w.atoms) {
    if (static_cast<int>(a.nuclear_charge) != a.Z) continue;
    const int z = a.Z;
    if (z > 2 && z <= 10) n += 2;
    if (z > 10 && z <= 18) n += 10;
    if (z > 18 && z <= 36) n += 18;
    if (z > 36 && z <= 54) n += 36;
    if (z > 54 && z <= 86) n += 54;
    if (z > 86) n += 86;
  }
  return n;
}

}  // namespace

Eigen::MatrixXd orbital_atom_composition(const Wavefunction& w, int itype, const std::vector<int>& orbs, int nthreads, int igrid) {
  if (w.cell.dims > 0) {  // orbcomp.f90:1078 / 1182
    if (itype == 2) throw std::invalid_argument("Error: Becke method was not implemented for periodic case!");
    return detail::orbcomp_evengrid(w, orbs, igrid == 1 ? 0.25 : 0.35, nthreads);
  }
  const int n = w.natoms(), no = static_cast<int>(orbs.size());
  const CentreGrid cg = igrid == 1 ? centre_grid(30, 302, 15.0) : centre_grid(25, 170, 15.0);
  const size_t i0 = static_cast<size_t>(cg.iradcut) * static_cast<size_t>(cg.sphpot), np = cg.pts.size();
  Eigen::MatrixXd comp = Eigen::MatrixXd::Zero(n, no);
  EvalOptions eo;
  eo.nthreads = nthreads;
  for (int ia = 0; ia < n; ++ia) {
    const Vec3& c = w.atoms[static_cast<size_t>(ia)].xyz_bohr;
    std::vector<Vec3> pts;
    std::vector<double> wt;
    for (size_t k = i0; k < np; ++k) {
      const Vec3 p{cg.pts[k][0] + c[0], cg.pts[k][1] + c[1], cg.pts[k][2] + c[2]};
      double hw = 0;
      if (itype == 1) {
        double promol = 0, self = 0;
        for (int j = 0; j < n; ++j) {
          double rho, g[3];
          detail::promol_atom(w, j, p, 1, rho, g);
          promol = promol + rho;
          if (j == ia) self = rho;
        }
        hw = promol != 0.0 ? self / promol : 0.0;
      } else {
        hw = becke_weight(w, ia, p);
      }
      const double wv = hw * cg.w[k];
      if (wv < 1e-9) continue;
      pts.push_back(p);
      wt.push_back(wv);
    }
    if (pts.empty()) continue;
    const Eigen::MatrixXd ov = orbital_values(w, pts, orbs, eo);
    for (int m = 0; m < no; ++m) {
      double s = 0;
      for (size_t q = 0; q < pts.size(); ++q) s = s + ov(static_cast<Eigen::Index>(q), m) * ov(static_cast<Eigen::Index>(q), m) * wt[q];
      comp(ia, m) = comp(ia, m) + s;
    }
  }
  for (int m = 0; m < no; ++m) {
    double s = 0;
    for (int ia = 0; ia < n; ++ia) s = s + comp(ia, m);
    if (s == 0) continue;
    for (int ia = 0; ia < n; ++ia) comp(ia, m) = comp(ia, m) / s;
  }
  return comp;
}

std::string localize_orbitals(Wavefunction& w, int isel, int orbtype, const std::vector<int>& orblist_in, const OrbLocOptions& opt,
                              std::string* newfch, int nthreads, std::vector<std::array<int, 3>>* lmo_class) {
  if (lmo_class) lmo_class->assign(static_cast<size_t>(w.nmo()), {0, 0, 0});
  constexpr double au2eV = 27.2113838;
  const int wt = static_cast<int>(w.kind);
  if (wt == 2 || wt == 3 || wt == 4) return " Error: This function only works for single-determinant SCF wavefunction!\n Press ENTER button to return\n";
  if (!w.basis) return " Error: Basis function information was not provided by your input file!\n Press ENTER button to return\n";
  if (opt.method != 1 && opt.method != 2 && opt.method != 3 && opt.method != 10) throw std::invalid_argument("localization method must be 1, 2, 3 or 10");
  const int nb = w.basis->nbasis(), na = w.natoms();
  const Eigen::MatrixXd S = detail::basis_overlap(w);
  std::string o;
  // Fock matrices (option -4 is answered before localization, i.e. from the canonical orbitals)
  FockMatrices F;
  if (opt.energies == 1) F = fock_from_orbitals(w, &o);
  else if (opt.energies == 2) F = load_fock_file(w, opt.fock_file, &o);
  int domark[4] = {0, 0, 0, 0};
  if (wt == 0) {
    if (isel == 1) domark[0] = 1;
    else if (isel == 2) domark[0] = domark[1] = 1;
    else domark[orbtype - 1] = 1;
  } else {
    if (isel == 1) domark[0] = domark[2] = 1;
    else if (isel == 2) domark[0] = domark[1] = domark[2] = domark[3] = 1;
    else domark[orbtype - 1] = 1;
  }
  const int ninner = inner_electrons(w);
  if (isel != 3 && !opt.docore) o += " Note: Lowest" + fI(ninner / 2, 5) + " orbitals are regarded as core orbitals and will not be localized\n";
  const int naelec = static_cast<int>(w.n_alpha()), nbelec = static_cast<int>(w.n_beta());  // nmoend=naelec (truncation)
  // per-atom basis ranges (basstart/basend; atoms without functions are skipped)
  std::vector<int> bs(static_cast<size_t>(na), -1), be(static_cast<size_t>(na), -2);
  {
    int k = 0;
    for (const auto& sh : w.basis->shells) {
      if (bs[static_cast<size_t>(sh.center)] < 0) bs[static_cast<size_t>(sh.center)] = k;
      k += sh.size();
      be[static_cast<size_t>(sh.center)] = k - 1;
    }
  }
  std::vector<int> ast, aen;
  for (int i = 0; i < na; ++i)
    if (bs[static_cast<size_t>(i)] >= 0) ast.push_back(bs[static_cast<size_t>(i)]), aen.push_back(be[static_cast<size_t>(i)]);
  const int nact = static_cast<int>(ast.size());
  // method preparation
  Eigen::MatrixXd X, Xi;
  if (opt.method == 2) {
    o += " Performing Lowdin orthonormalization...\n";
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(S);
    // A negative eigenvalue (the image-summed overlap matrix of a small periodic cell, e.g. graphene.fch) makes S^1/2
    // NaN; the original then iterates on NaN and writes NaN orbitals. Stop here instead (P6R ledger).
    if (es.eigenvalues().minCoeff() < 0)
      throw std::runtime_error("Lowdin orthonormalization is impossible: the overlap matrix has a negative eigenvalue (" +
                               std::to_string(es.eigenvalues().minCoeff()) + ")");
    X = es.eigenvectors() * es.eigenvalues().array().sqrt().matrix().asDiagonal() * es.eigenvectors().transpose();
    Xi = es.eigenvectors() * es.eigenvalues().array().sqrt().inverse().matrix().asDiagonal() * es.eigenvectors().transpose();
    w.basis_coef.topRows(nb) = (X * w.basis_coef.topRows(nb).transpose()).transpose();
    if (wt == 1) w.basis_coef.middleRows(nb, nb) = (X * w.basis_coef.middleRows(nb, nb).transpose()).transpose();
  }
  std::vector<Eigen::MatrixXd> D;  // matrices in the basis-function layer whose MO-basis diagonals are maximized
  if (opt.method == 10) {
    o += " Generating electric dipole moment integral matrix...\n";
    const auto d = detail::basis_dipole(w);
    D.assign(d.begin(), d.end());
  } else if (opt.method == 3) {  // genAOMbas (sub.f90): Becke atomic overlap matrices of the basis functions
    o += " Generating atomic overlap matrix of basis functions...\n";
    const int radpot = 75, sphpot = 434;  // settings.ini; radcut forced to 0
    o += " Radial points:" + fI(radpot, 5) + "    Angular points:" + fI(sphpot, 5) + "   Total:" + fI(radpot * sphpot, 10) + " per center\n";
    Wavefunction wb = w;  // basis functions as orbitals: CObasa = I
    wb.kind = WfnKind::RestrictedSD;
    wb.basis_coef = Eigen::MatrixXd::Identity(nb, nb);
    wb.occ.assign(static_cast<size_t>(nb), 0.0);
    wb.energy.assign(static_cast<size_t>(nb), 0.0);
    wb.spin.assign(static_cast<size_t>(nb), Spin::AlphaBeta);
    detail::regenerate_gtf_coef(wb);
    std::vector<int> all(static_cast<size_t>(nb));
    for (int k = 0; k < nb; ++k) all[static_cast<size_t>(k)] = k;
    const CentreGrid cg = centre_grid(radpot, sphpot, 0.0);
    EvalOptions eo;
    eo.nthreads = nthreads;
    for (int ia = 0; ia < na; ++ia) {
      const Vec3& c = w.atoms[static_cast<size_t>(ia)].xyz_bohr;
      std::vector<Vec3> pts;
      std::vector<double> wt;
      for (size_t k = static_cast<size_t>(cg.iradcut) * static_cast<size_t>(cg.sphpot); k < cg.pts.size(); ++k) {
        const Vec3 p{cg.pts[k][0] + c[0], cg.pts[k][1] + c[1], cg.pts[k][2] + c[2]};
        pts.push_back(p);
        wt.push_back(becke_weight(w, ia, p) * cg.w[k]);
      }
      const Eigen::MatrixXd B = orbital_values(wb, pts, all, eo);  // npts x nb
      const Eigen::Map<const Eigen::VectorXd> W(wt.data(), static_cast<Eigen::Index>(wt.size()));
      D.push_back(B.transpose() * (W.asDiagonal() * B));
    }
  }
  std::vector<char> did(static_cast<size_t>(nb), 0);
  std::vector<int> orblist;
  bool converged_any = true;
  (void)converged_any;
  for (int it = 0; it < 4; ++it) {
    if (!domark[it]) continue;
    const int off = it < 2 ? 0 : nb;  // rows of basis_coef holding this spin
    if (isel != 3) {
      int beg = 1, end = 0;
      if (it == 0) beg = opt.docore ? 1 : ninner / 2 + 1, end = naelec;
      if (it == 1) beg = naelec + 1, end = nb;
      if (it == 2) beg = opt.docore ? 1 : ninner / 2 + 1, end = nbelec;
      if (it == 3) beg = nbelec + 1, end = nb;
      orblist.clear();
      for (int k = beg; k <= end; ++k) orblist.push_back(k);
    } else {
      orblist = orblist_in;
    }
    for (int k : orblist) did[static_cast<size_t>(k - 1)] = 1;
    static const char* lab0[2] = {" Localizing occupied orbitals...", " Localizing unoccupied orbitals..."};
    static const char* lab1[4] = {" Localizing alpha occupied orbitals...", " Localizing alpha unoccupied orbitals...", " Localizing beta occupied orbitals...",
                                  " Localizing beta unoccupied orbitals..."};
    o += std::string(" \n") + (wt == 0 ? lab0[it] : lab1[it]) + "\n";
    const int nl = static_cast<int>(orblist.size());
    const int neven = nl + nl % 2, nhalf = neven / 2;
    int icyc = 0;
    if (opt.method == 1 || opt.method == 2) {
      if (nl <= 0 || nact <= 0) continue;
      Eigen::MatrixXd C(nb, nl), SC;
      for (int k = 0; k < nl; ++k) C.col(k) = w.basis_coef.row(off + orblist[static_cast<size_t>(k)] - 1).transpose();
      if (opt.method == 1) {
        o += " Calculating intermediate matrix, please wait...\n";
        SC = S * C;
      }
      const double r_tol2 = 1e-12, gam_tol = 1e-10;
      const int p = opt.pm_exponent;
      Eigen::MatrixXd Q(nact, nl);
      std::vector<double> P(static_cast<size_t>(nl));
      std::vector<std::vector<char>> mask(static_cast<size_t>(nl), std::vector<char>(static_cast<size_t>(nact), 0));
      auto info = [&](int k) {  // calc_orb_pm_info
        double po = 0;
        for (int ia = 0; ia < nact; ++ia) {
          double qii = 0, c2 = 0, v2 = 0, r2;
          for (int ib = ast[static_cast<size_t>(ia)]; ib <= aen[static_cast<size_t>(ia)]; ++ib) {
            if (opt.method == 1) {
              qii = qii + C(ib, k) * SC(ib, k);
              c2 = c2 + C(ib, k) * C(ib, k);
              v2 = v2 + SC(ib, k) * SC(ib, k);
            } else {
              qii = qii + C(ib, k) * C(ib, k);
            }
          }
          r2 = opt.method == 1 ? 0.5 * (c2 + v2) : qii;
          Q(ia, k) = qii;
          po = po + (p == 2 ? qii * qii : qii * qii * qii * qii);
          mask[static_cast<size_t>(k)][static_cast<size_t>(ia)] = r2 > r_tol2;
        }
        P[static_cast<size_t>(k)] = po;
      };
      for (int k = 0; k < nl; ++k) info(k);
      double Pold = 0;
      for (int k = 0; k < nl; ++k) Pold = Pold + P[static_cast<size_t>(k)];
      o += " Initial P:" + fmt_F(Pold, 16, 8) + "\n";
      std::vector<int> top(static_cast<size_t>(nhalf)), bot(static_cast<size_t>(nhalf));
      for (icyc = 1; icyc <= opt.maxcyc; ++icyc) {
        for (int ip = 1; ip <= nhalf; ++ip) top[static_cast<size_t>(ip - 1)] = ip, bot[static_cast<size_t>(ip - 1)] = neven - ip + 1;
        for (int ir = 1; ir <= neven - 1; ++ir) {
          for (int ip = 0; ip < nhalf; ++ip) {
            const int i = top[static_cast<size_t>(ip)] - 1, j = bot[static_cast<size_t>(ip)] - 1;
            if (i >= nl || j >= nl) continue;
            double A = p == 2 ? -0.25 * (P[static_cast<size_t>(i)] + P[static_cast<size_t>(j)]) : -(P[static_cast<size_t>(i)] + P[static_cast<size_t>(j)]);
            double B = 0;
            bool ovl = false;
            for (int ia = 0; ia < nact; ++ia) {
              if (!mask[static_cast<size_t>(i)][static_cast<size_t>(ia)] || !mask[static_cast<size_t>(j)][static_cast<size_t>(ia)]) continue;
              ovl = true;
              double qij = 0;
              for (int ib = ast[static_cast<size_t>(ia)]; ib <= aen[static_cast<size_t>(ia)]; ++ib) {
                if (opt.method == 1) qij = qij + C(ib, j) * SC(ib, i) + C(ib, i) * SC(ib, j);
                else qij = qij + C(ib, i) * C(ib, j);
              }
              if (opt.method == 1) qij = 0.5 * qij;
              const double qii = Q(ia, i), qjj = Q(ia, j);
              if (p == 2) {
                A = A + qij * qij + 0.5 * qii * qjj;
                B = B + qij * (qii - qjj);
              } else {
                A = A + 6.0 * (qii * qii + qjj * qjj) * qij * qij + qii * qjj * (qii * qii + qjj * qjj);
                B = B + 4.0 * qij * (qii * qii * qii - qjj * qjj * qjj);
              }
            }
            if (!ovl) continue;
            if (A * A + B * B < 1e-14) continue;
            const double g = 0.25 * std::atan2(B, -A);
            if (std::abs(g) < gam_tol) continue;
            const double cgm = std::cos(g), sgm = std::sin(g);
            for (int ib = 0; ib < nb; ++ib) {
              const double t1 = C(ib, i), t2 = C(ib, j);
              C(ib, i) = cgm * t1 + sgm * t2;
              C(ib, j) = -sgm * t1 + cgm * t2;
            }
            if (opt.method == 1)
              for (int ib = 0; ib < nb; ++ib) {
                const double t1 = SC(ib, i), t2 = SC(ib, j);
                SC(ib, i) = cgm * t1 + sgm * t2;
                SC(ib, j) = -sgm * t1 + cgm * t2;
              }
            info(i);
            info(j);
          }
          if (nhalf > 1) {  // round-robin cyclic shift (top(1) fixed)
            const int t = bot[0];
            for (int ip = 0; ip < nhalf - 1; ++ip) bot[static_cast<size_t>(ip)] = bot[static_cast<size_t>(ip + 1)];
            bot[static_cast<size_t>(nhalf - 1)] = top[static_cast<size_t>(nhalf - 1)];
            for (int ip = nhalf - 1; ip >= 2; --ip) top[static_cast<size_t>(ip)] = top[static_cast<size_t>(ip - 1)];
            top[1] = t;
          }
        }
        double Pv = 0;
        for (int k = 0; k < nl; ++k) Pv = Pv + P[static_cast<size_t>(k)];
        o += " Cycle:" + fI(icyc, 5) + "  P:" + fmt_F(Pv, 16, 8) + "  Delta P:" + fmt_F(Pv - Pold, 16, 8) + "\n";
        if (std::abs(Pv - Pold) < opt.crit) break;
        Pold = Pv;
      }
      for (int k = 0; k < nl; ++k) w.basis_coef.row(off + orblist[static_cast<size_t>(k)] - 1) = C.col(k).transpose();
    } else {  // PM-Becke / Foster-Boys (MO-basis Jacobi)
      if (nl <= 0) continue;
      Eigen::MatrixXd C(nb, nl);
      for (int k = 0; k < nl; ++k) C.col(k) = w.basis_coef.row(off + orblist[static_cast<size_t>(k)] - 1).transpose();
      const int nmat = static_cast<int>(D.size()), iexp = opt.method == 3 ? opt.pm_exponent : 2;
      if (opt.method == 3) o += " Transforming atomic overlap matrices to MO basis, please wait...\n";
      std::vector<Eigen::MatrixXd> O(static_cast<size_t>(nmat));
      for (int d = 0; d < nmat; ++d) {
        O[static_cast<size_t>(d)] = C.transpose() * (D[static_cast<size_t>(d)] * C);
        if (opt.method != 10) continue;
        double avg = 0;
        for (int k = 0; k < nl; ++k) avg = avg + O[static_cast<size_t>(d)](k, k);
        avg = avg / nl;
        for (int k = 0; k < nl; ++k) O[static_cast<size_t>(d)](k, k) -= avg;
      }
      Eigen::MatrixXd U = Eigen::MatrixXd::Identity(nl, nl);
      auto fval = [&]() {
        double v = 0;
        for (int k = 0; k < nl; ++k)
          for (int d = 0; d < nmat; ++d) {
            const double q = O[static_cast<size_t>(d)](k, k);
            v = v + (iexp == 2 ? q * q : q * q * q * q);
          }
        return v;
      };
      double Pold = fval();
      o += opt.method == 3 ? " Initial P:" + fmt_F(Pold, 16, 8) + "\n" : " Initial F:" + fmt_F(Pold, 18, 8) + "\n";
      std::vector<int> top(static_cast<size_t>(nhalf)), bot(static_cast<size_t>(nhalf));
      for (icyc = 1; icyc <= opt.maxcyc; ++icyc) {
        for (int ip = 1; ip <= nhalf; ++ip) top[static_cast<size_t>(ip - 1)] = ip, bot[static_cast<size_t>(ip - 1)] = neven - ip + 1;
        for (int ir = 1; ir <= neven - 1; ++ir) {
          std::vector<int> ri, rj;
          std::vector<double> rc, rs;
          for (int ip = 0; ip < nhalf; ++ip) {
            const int i = top[static_cast<size_t>(ip)] - 1, j = bot[static_cast<size_t>(ip)] - 1;
            if (i >= nl || j >= nl) continue;
            double A = 0, B = 0;
            for (int d = 0; d < nmat; ++d) {
              const double qii = O[static_cast<size_t>(d)](i, i), qjj = O[static_cast<size_t>(d)](j, j), qij = O[static_cast<size_t>(d)](i, j);
              if (iexp == 2) {
                A = A + qij * qij - 0.25 * (qii - qjj) * (qii - qjj);
                B = B + qij * (qii - qjj);
              } else {
                A = A - qii * qii * qii * qii - qjj * qjj * qjj * qjj + 6.0 * (qii * qii + qjj * qjj) * qij * qij + qii * qii * qii * qjj + qjj * qjj * qjj * qii;
                B = B + 4.0 * qij * (qii * qii * qii - qjj * qjj * qjj);
              }
            }
            if (A * A + B * B < 1e-14) continue;
            const double g = 0.25 * std::atan2(B, -A);
            if (std::abs(g) < 1e-10) continue;
            ri.push_back(i), rj.push_back(j), rc.push_back(std::cos(g)), rs.push_back(std::sin(g));
          }
          for (size_t r = 0; r < ri.size(); ++r) {  // O <- O*G, U <- U*G
            const int i = ri[r], j = rj[r];
            for (int d = 0; d < nmat; ++d)
              for (int row = 0; row < nl; ++row) {
                const double t1 = O[static_cast<size_t>(d)](row, i), t2 = O[static_cast<size_t>(d)](row, j);
                O[static_cast<size_t>(d)](row, i) = rc[r] * t1 + rs[r] * t2;
                O[static_cast<size_t>(d)](row, j) = -rs[r] * t1 + rc[r] * t2;
              }
            for (int row = 0; row < nl; ++row) {
              const double t1 = U(row, i), t2 = U(row, j);
              U(row, i) = rc[r] * t1 + rs[r] * t2;
              U(row, j) = -rs[r] * t1 + rc[r] * t2;
            }
          }
          for (int col = 0; col < nl; ++col)  // O <- G^T*O
            for (size_t r = 0; r < ri.size(); ++r) {
              const int i = ri[r], j = rj[r];
              for (int d = 0; d < nmat; ++d) {
                const double t1 = O[static_cast<size_t>(d)](i, col), t2 = O[static_cast<size_t>(d)](j, col);
                O[static_cast<size_t>(d)](i, col) = rc[r] * t1 + rs[r] * t2;
                O[static_cast<size_t>(d)](j, col) = -rs[r] * t1 + rc[r] * t2;
              }
            }
          if (nhalf > 1) {
            const int t = bot[0];
            for (int ip = 0; ip < nhalf - 1; ++ip) bot[static_cast<size_t>(ip)] = bot[static_cast<size_t>(ip + 1)];
            bot[static_cast<size_t>(nhalf - 1)] = top[static_cast<size_t>(nhalf - 1)];
            for (int ip = nhalf - 1; ip >= 2; --ip) top[static_cast<size_t>(ip)] = top[static_cast<size_t>(ip - 1)];
            top[1] = t;
          }
        }
        const double Pv = fval();
        if (opt.method == 3) o += " Cycle:" + fI(icyc, 5) + "  P:" + fmt_F(Pv, 16, 8) + "  Delta P:" + fmt_F(Pv - Pold, 16, 8) + "\n";
        else o += " Cycle:" + fI(icyc, 5) + "  F:" + fmt_F(Pv, 18, 8) + "  Delta F:" + fmt_F(Pv - Pold, 18, 8) + "\n";
        if (std::abs(Pv - Pold) < opt.crit) break;
        Pold = Pv;
      }
      const Eigen::MatrixXd Cn = C * U;
      for (int k = 0; k < nl; ++k) w.basis_coef.row(off + orblist[static_cast<size_t>(k)] - 1) = Cn.col(k).transpose();
    }
    o += icyc == opt.maxcyc + 1 ? " Warning: Convergence failed!\n" : " Successfully converged!\n";
  }
  if (opt.method == 2) {
    w.basis_coef.topRows(nb) = (Xi * w.basis_coef.topRows(nb).transpose()).transpose();
    if (wt == 1) w.basis_coef.middleRows(nb, nb) = (Xi * w.basis_coef.middleRows(nb, nb).transpose()).transpose();
  }
  o += " \n Orbital localization took up wall clock time" + fI(0, 10) + " s\n";
  detail::regenerate_gtf_coef(w);

  // energies of LMOs, sorting
  if (opt.energies > 0) {
    o += " Evaluating orbital energies...\n";
    const int beg = (isel != 3 && !opt.docore) ? ninner / 2 + 1 : 1;
    for (int s = 0; s < (wt == 1 ? 2 : 1); ++s) {
      const int off = s * nb;
      const Eigen::MatrixXd C = w.basis_coef.middleRows(off, nb).transpose();
      const Eigen::MatrixXd FL = C.transpose() * (s == 0 ? F.alpha : F.beta) * C;
      const int end = isel == 1 ? (s == 0 ? naelec : nbelec) : nb;
      for (int i = beg; i <= end; ++i) w.energy[static_cast<size_t>(off + i - 1)] = FL(i - 1, i - 1);
      for (int i = beg; i <= end; ++i)
        for (int j = i + 1; j <= end; ++j)
          if (w.energy[static_cast<size_t>(off + i - 1)] > w.energy[static_cast<size_t>(off + j - 1)]) {
            w.basis_coef.row(off + i - 1).swap(w.basis_coef.row(off + j - 1));
            w.gtf.coef.row(off + i - 1).swap(w.gtf.coef.row(off + j - 1));
            std::swap(w.energy[static_cast<size_t>(off + i - 1)], w.energy[static_cast<size_t>(off + j - 1)]);
          }
      if (s == 0) o += " \n Energies of localized orbitals:\n";
      for (int i = beg; i <= end; ++i) {
        if (s == 0 && !did[static_cast<size_t>(i - 1)]) continue;
        if (s == 1 && std::find(orblist.begin(), orblist.end(), i) == orblist.end()) continue;
        const double e = w.energy[static_cast<size_t>(off + i - 1)];
        o += fI(off + i, 6) + "   Energy:" + fmt_F(e, 13, 7) + " a.u." + fmt_F(e * au2eV, 13, 4) + " eV   Type: " +
             (s == 1 ? "B   " : (wt == 1 ? "A   " : "A+B ")) + "  Occ:" + fmt_F(w.occ[static_cast<size_t>(off + i - 1)], 4, 1) + "\n";
      }
    }
    if (isel != 3 && !opt.docore) o += " Energies of core orbitals are not updated since they were not localized\n";
    if (isel == 1) o += " Energies of unoccupied orbitals are not updated since they were not localized\n";
  }

  // compositions and major character
  if (opt.compmethod > 0) {
    for (int it = 0; it < 4; ++it) {
      if (!domark[it]) continue;
      const int off = it < 2 ? 0 : nb;
      int ibeg, iend;
      if (isel != 3) {
        if (it == 0) ibeg = opt.docore ? 1 : ninner / 2 + 1, iend = naelec;
        else if (it == 1) ibeg = naelec + 1, iend = nb;
        else if (it == 2) ibeg = opt.docore ? 1 : ninner / 2 + 1, iend = nbelec;
        else ibeg = nbelec + 1, iend = nb;
        orblist.clear();
        for (int k = ibeg; k <= iend; ++k) orblist.push_back(k);
      } else {
        orblist = orblist_in;
        ibeg = *std::min_element(orblist.begin(), orblist.end());
        iend = *std::max_element(orblist.begin(), orblist.end());
      }
      o += " Calculating orbital compositions...\n";
      Eigen::MatrixXd comp = Eigen::MatrixXd::Zero(na, nb);  // orbcomp(atom, orbital)
      if (opt.compmethod == 1) {
        for (int iorb : orblist) {
          const auto c = w.basis_coef.row(off + iorb - 1);
          if (it == 0 || it == 2) {
            std::vector<double> bt(static_cast<size_t>(nb));
            for (int ib = 0; ib < nb; ++ib) {
              double cross = 0;
              for (int jb = 0; jb < nb; ++jb) {
                if (jb == ib) continue;
                cross = cross + c(ib) * c(jb) * S(ib, jb);
              }
              bt[static_cast<size_t>(ib)] = c(ib) * c(ib) + cross;
            }
            for (int ia = 0; ia < na; ++ia) {
              if (bs[static_cast<size_t>(ia)] < 0) continue;
              double t = 0;
              for (int ib = bs[static_cast<size_t>(ia)]; ib <= be[static_cast<size_t>(ia)]; ++ib) t = t + bt[static_cast<size_t>(ib)];
              comp(ia, iorb - 1) = t;
            }
          } else {
            for (int ia = 0; ia < na; ++ia) {
              if (bs[static_cast<size_t>(ia)] < 0) continue;
              double t = 0;
              for (int ib = bs[static_cast<size_t>(ia)]; ib <= be[static_cast<size_t>(ia)]; ++ib) t = t + c(ib) * c(ib);
              comp(ia, iorb - 1) = t;
            }
            const double s = comp.col(iorb - 1).sum();
            comp.col(iorb - 1) /= s;
          }
        }
      } else {
        o += " \n";
        o += opt.compmethod == 2 ? " Calculating atomic contributions to orbitals by Hirshfeld method...\n"
                                 : " Calculating atomic contributions to orbitals by Becke method...\n";
        std::vector<int> orbs;
        for (int k = ibeg; k <= iend; ++k) orbs.push_back(off + k - 1);
        const Eigen::MatrixXd cm = orbital_atom_composition(w, opt.compmethod == 2 ? 1 : 2, orbs, nthreads);
        for (int k = ibeg; k <= iend; ++k) comp.col(k - 1) = cm.col(k - ibeg);
      }
      // sort atomic contributions (sortr8 exchange sort ascending, then reversed)
      std::vector<std::vector<double>> sc(static_cast<size_t>(nb));
      std::vector<std::vector<int>> si(static_cast<size_t>(nb));
      for (int iorb : orblist) {
        std::vector<double> v(static_cast<size_t>(na));
        std::vector<int> id(static_cast<size_t>(na));
        for (int ia = 0; ia < na; ++ia) v[static_cast<size_t>(ia)] = comp(ia, iorb - 1), id[static_cast<size_t>(ia)] = ia + 1;
        for (int a = 0; a < na - 1; ++a)
          for (int b = a + 1; b < na; ++b)
            if (v[static_cast<size_t>(a)] > v[static_cast<size_t>(b)]) {
              std::swap(v[static_cast<size_t>(a)], v[static_cast<size_t>(b)]);
              std::swap(id[static_cast<size_t>(a)], id[static_cast<size_t>(b)]);
            }
        std::reverse(v.begin(), v.end());
        std::reverse(id.begin(), id.end());
        sc[static_cast<size_t>(iorb - 1)] = v;
        si[static_cast<size_t>(iorb - 1)] = id;
      }
      auto nm = [&](int ia) { return a2(w.atoms[static_cast<size_t>(ia - 1)].symbol); };
      if (it == 0)
        o += " \n Hint: If you hope to print the LMOs in the order of atoms and atomic pairs, set \"iprintLMOorder\" in settings.ini to 1 prior to the analysis\n";
      static const char* h0[2] = {" **** Major character of occupied LMOs:", " **** Major character of unoccupied LMOs:"};
      static const char* h1[4] = {" **** Major character of alpha occupied LMOs:", " **** Major character of alpha unoccupied LMOs:",
                                  " **** Major character of beta occupied LMOs:", " **** Major character of beta unoccupied LMOs:"};
      o += std::string(" \n") + (wt == 0 ? h0[it] : h1[it]) + "\n";
      std::vector<char> done(static_cast<size_t>(nb), 0);
      o += " Almost single center LMOs: (An atom has contribution >" + fmt_F(opt.crit1c * 100, 5, 1) + "%)\n";
      int cnt = 0;
      for (int iorb : orblist) {
        const auto& v = sc[static_cast<size_t>(iorb - 1)];
        const auto& id = si[static_cast<size_t>(iorb - 1)];
        if (v[0] > opt.crit1c) {
          if (lmo_class) (*lmo_class)[static_cast<size_t>(off + iorb - 1)] = {1, id[0], 0};
          o += fI(iorb, 5) + ":" + fI(id[0], 4) + "(" + nm(id[0]) + ")" + fmt_F(v[0] * 100, 5, 1) + "%    ";
          if (++cnt % 3 == 0) o += "\n";
          done[static_cast<size_t>(iorb - 1)] = 1;
        }
      }
      if (cnt % 3 != 0) o += "\n";
      if (cnt == 0) o += " None!\n";
      auto all_done = [&]() {
        for (int iorb : orblist)
          if (!done[static_cast<size_t>(iorb - 1)]) return false;
        return true;
      };
      if (all_done()) continue;
      o += " \n Almost two-center LMOs: (Sum of two largest contributions >" + fmt_F(opt.crit2c * 100, 5, 1) + "%)\n";
      cnt = 0;
      for (int iorb : orblist) {
        if (done[static_cast<size_t>(iorb - 1)]) continue;
        const auto& v = sc[static_cast<size_t>(iorb - 1)];
        const auto& id = si[static_cast<size_t>(iorb - 1)];
        if (v[0] + v[1] > opt.crit2c) {
          if (lmo_class) (*lmo_class)[static_cast<size_t>(off + iorb - 1)] = {2, id[0], id[1]};
          o += fI(iorb, 5) + ":" + fI(id[0], 4) + "(" + nm(id[0]) + ")" + fmt_F(v[0] * 100, 5, 1) + "%" + fI(id[1], 4) + "(" + nm(id[1]) + ")" +
               fmt_F(v[1] * 100, 5, 1) + "%     ";
          if (++cnt % 2 == 0) o += "\n";
          done[static_cast<size_t>(iorb - 1)] = 1;
        }
      }
      if (cnt % 2 != 0) o += "\n";
      if (cnt == 0) o += " None!\n";
      if (all_done()) continue;
      o += " \n More delocalized LMOs: (Three largest contributions are printed)\n";
      for (int iorb : orblist) {
        if (done[static_cast<size_t>(iorb - 1)]) continue;
        const auto& v = sc[static_cast<size_t>(iorb - 1)];
        const auto& id = si[static_cast<size_t>(iorb - 1)];
        o += fI(iorb, 5) + ":";
        for (int q = 0; q < 3; ++q) o += fI(id[static_cast<size_t>(q)], 5) + "(" + nm(id[static_cast<size_t>(q)]) + ")" + fmt_F(v[static_cast<size_t>(q)] * 100, 5, 1) + "%";
        o += "\n";
      }
    }
  }
  o += " \n Exporting localized orbitals to new.fch in current folder...\n";
  if (newfch) *newfch = fch_text(w);
  return o;
}

std::string lmo_centers_dipoles(Wavefunction& w, int isel, bool docore, const std::vector<std::array<int, 3>>& cls, bool dipole,
                                std::string* lmocen, std::string* lmodip) {
  if (isel == 3) return " Note: Calculating center of LMOs is not supported in current case\n";
  const int nb = w.basis->nbasis(), wt = static_cast<int>(w.kind), nat0 = w.natoms();
  const int ninner = inner_electrons(w);
  const int nae = static_cast<int>(std::lround(w.n_alpha())), nbe = static_cast<int>(std::lround(w.n_beta()));
  std::string o = " Generating electric dipole moment integral matrix...\n \n Calculating center of LMOs and meanwhile adding them as Bq atoms...\n";
  const auto D = detail::basis_dipole(w);
  std::vector<std::array<double, 3>> pos(static_cast<size_t>(2 * nb), {0, 0, 0});
  std::string c;
  int itmp = nat0;
  std::vector<Atom> bq;
  for (int t = 0; t < (wt == 1 ? 2 : 1); ++t) {
    int beg, end;
    if (t == 0) beg = docore ? 1 : ninner / 2 + 1, end = isel == 2 ? nb : nae;
    else beg = nb + (docore ? 1 : ninner / 2 + 1), end = isel == 2 ? 2 * nb : nb + nbe;
    for (int iorb = beg; iorb <= end; ++iorb) {
      const auto cv = w.basis_coef.row(iorb - 1);
      for (int d = 0; d < 3; ++d) {
        double v = 0;
        for (int i = 0; i < nb; ++i)
          for (int j = 0; j < nb; ++j) v = v - D[static_cast<size_t>(d)](i, j) * cv(i) * cv(j);
        pos[static_cast<size_t>(iorb - 1)][static_cast<size_t>(d)] = v;
      }
      ++itmp;
      Atom a;
      a.Z = 0;
      a.symbol = "Bq";
      a.nuclear_charge = 0;
      a.xyz_bohr = {pos[static_cast<size_t>(iorb - 1)][0], pos[static_cast<size_t>(iorb - 1)][1], pos[static_cast<size_t>(iorb - 1)][2]};
      bq.push_back(a);
      const auto& p = pos[static_cast<size_t>(iorb - 1)];
      const std::string xyz = fmt_F(p[0], 10, 4) + fmt_F(p[1], 10, 4) + fmt_F(p[2], 10, 4);
      if (t == 0) {
        if (wt == 0) c += " LMO" + fI(iorb, 6) + " corresponds to Bq" + fI(itmp, 6) + ", X,Y,Z:" + xyz + " Bohr\n";
        else c += " Alpha LMO" + fI(iorb, 6) + ": Bq" + fI(itmp, 6) + ", X,Y,Z:" + xyz + " Bohr\n";
      } else {
        c += " Beta LMO " + fI(iorb - nb, 6) + ": Bq" + fI(itmp, 6) + ", X,Y,Z:" + xyz + " Bohr\n";
      }
    }
  }
  if (lmocen) *lmocen = c;
  const std::vector<Atom> atoms0 = w.atoms;
  w.atoms.insert(w.atoms.end(), bq.begin(), bq.end());
  o += " \n Done! The Bq atoms in current system now correspond to center of LMOs. The LMO center coordinates, correspondence between LMO "
       "indices and Bq indices have been exported to LMOcen.txt in current folder. In addition, the plotting parameters in main function 0 "
       "have been set to the best status for showing LMO centers\n";
  o += " Note: Since these Bq atoms do not have corresponding basis functions, the present wavefunction should not be subjected to wavefunction "
       "analyses, otherwise Multiwfn may crash\n \n";
  o += " Would you like to perform dipole moment analysis for occupied LMOs? (y/n)\n";
  if (!dipole) return o;
  auto f5 = [](double v) { return fmt_F(v, 10, 5); };
  auto vec = [&](double x, double y, double z) { return f5(x) + f5(y) + f5(z) + "  Norm:" + f5(std::sqrt(x * x + y * y + z * z)); };
  double nuc[3] = {0, 0, 0}, ele[3] = {0, 0, 0};
  for (int d = 0; d < 3; ++d)
    for (const auto& a : w.atoms) nuc[d] = nuc[d] + a.nuclear_charge * a.xyz_bohr[static_cast<size_t>(d)];
  const double occval = wt == 0 ? 2.0 : 1.0;
  for (int d = 0; d < 3; ++d) {
    for (int k = 0; k < nae; ++k) ele[d] = ele[d] - pos[static_cast<size_t>(k)][static_cast<size_t>(d)];
    if (wt == 1)
      for (int k = 0; k < nbe; ++k) ele[d] = ele[d] - pos[static_cast<size_t>(nb + k)][static_cast<size_t>(d)];
    ele[d] = ele[d] * occval;
  }
  std::vector<double> covr(200, 0.0);
  for (const auto& row : data_table("element_covr")) covr[static_cast<size_t>(row.at(0))] = row.at(1);
  std::string t = " Dipole moment of the whole system (including nuclear and electronic contributions)\n X/Y/Z:" +
                  vec(nuc[0] + ele[0], nuc[1] + ele[1], nuc[2] + ele[2]) + " a.u.\n";
  t += " Nuclear contribution:\n X/Y/Z:" + vec(nuc[0], nuc[1], nuc[2]) + " a.u.\n";
  t += " Electronic contribution:\n X/Y/Z:" + vec(ele[0], ele[1], ele[2]) + " a.u.\n\n";
  auto nm = [&](int ia) { return a2(w.atoms[static_cast<size_t>(ia - 1)].symbol); };
  for (int s = 0; s < (wt == 1 ? 2 : 1); ++s) {
    const int off = s * nb, ne = s == 0 ? nae : nbe;
    if (wt == 1) {
      if (s == 1) t += " \n";
      t += " ====================================\n";
      t += s == 0 ? " ============ Alpha LMOs ============\n" : " ============ Beta LMOs =============\n";
      t += " ====================================\n \n";
    }
    t += " Single-center orbital dipole moments (a.u.):\n";
    double sb[3] = {0, 0, 0};
    for (int k = 1; k <= ne; ++k) {
      const auto& cl = cls[static_cast<size_t>(off + k - 1)];
      if (cl[0] != 1) continue;
      const Atom& A = w.atoms[static_cast<size_t>(cl[1] - 1)];
      double dv[3];
      for (int d = 0; d < 3; ++d) dv[d] = (A.xyz_bohr[static_cast<size_t>(d)] - pos[static_cast<size_t>(off + k - 1)][static_cast<size_t>(d)]) * occval, sb[d] = sb[d] + dv[d];
      t += fI(k, 5) + " (" + fI(cl[1], 4) + nm(cl[1]) + ")  X/Y/Z:" + vec(dv[0], dv[1], dv[2]) + "\n";
    }
    t += " Sum            X/Y/Z:" + vec(sb[0], sb[1], sb[2]) + "\n \n";
    t += s == 0 ? " Two-center bond dipole moments (a.u.):\n" : " Two-center bond dipole\tmoments (a.u.):\n";
    sb[0] = sb[1] = sb[2] = 0;
    bool deloc = false;
    for (int k = 1; k <= ne; ++k) {
      const auto& cl = cls[static_cast<size_t>(off + k - 1)];
      if (cl[0] == 0) deloc = true;
      if (cl[0] != 2) continue;
      const Atom &A = w.atoms[static_cast<size_t>(cl[1] - 1)], &B = w.atoms[static_cast<size_t>(cl[2] - 1)];
      double ri = covr[static_cast<size_t>(A.Z)], rj = covr[static_cast<size_t>(B.Z)];
      const double sm = ri + rj;
      ri = ri / sm, rj = rj / sm;
      double dv[3];
      for (int d = 0; d < 3; ++d) {
        const double pc = A.xyz_bohr[static_cast<size_t>(d)] * rj + B.xyz_bohr[static_cast<size_t>(d)] * ri;
        dv[d] = occval * pc - occval * pos[static_cast<size_t>(off + k - 1)][static_cast<size_t>(d)];
        sb[d] = sb[d] + dv[d];
      }
      t += fI(k, 5) + " (" + fI(cl[1], 4) + nm(cl[1]) + " -" + fI(cl[2], 4) + nm(cl[2]) + ")  X/Y/Z:" + vec(dv[0], dv[1], dv[2]) + "\n";
    }
    t += " Sum                    X/Y/Z:" + vec(sb[0], sb[1], sb[2]) + "\n";
    if (deloc) t += "\n Some more delocalized LMOs exist, but ignored here\n";
    t += " \n Contributions of all occupied LMOs to system dipole moment (a.u.):\n";
    double sl[3] = {0, 0, 0};
    for (int k = 1; k <= ne; ++k) {
      const auto& p = pos[static_cast<size_t>(off + k - 1)];
      t += fI(k, 5) + "  X/Y/Z:" + f5(-p[0] * occval) + f5(-p[1] * occval) + f5(-p[2] * occval) + "  Norm:" +
           f5(std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]) * occval) + "\n";
    }
    for (int d = 0; d < 3; ++d) {
      for (int k = 1; k <= ne; ++k) sl[d] = sl[d] + (-pos[static_cast<size_t>(off + k - 1)][static_cast<size_t>(d)]);
      sl[d] = sl[d] * occval;
    }
    t += " Sum   X/Y/Z:" + vec(sl[0], sl[1], sl[2]) + "\n";
  }
  if (lmodip) *lmodip = t;
  (void)atoms0;
  o += " Done! Dipole moment of occupied LMOs as well as their contribution to system dipole moment have been exported as LMOdip.txt in current folder\n";
  return o;
}

}  // namespace openmtf

// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#include "openmtf/orbtools.hpp"

#include <Eigen/Eigenvalues>
#include <cmath>
#include <sstream>
#include <fstream>
#include <cstdio>
#include <stdexcept>
#include <vector>

#include "showmat.hpp"
#include "fortran_fmt.hpp"
#include "gtf_build.hpp"
#include "gtf_integrals.hpp"
#include "openmtf/density.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/errors.hpp"
#include "openmtf/grids.hpp"
#include "openmtf/intgrid.hpp"
#include "openmtf/modwfn.hpp"
#include "openmtf/realspace.hpp"
#include "openmtf/tables.hpp"
#include "openmtf/matrix_analysis.hpp"
#include "openmtf/wfn_write.hpp"
#include "openmtf/io.hpp"

extern "C" int LAPACKE_dsyev(int matrix_layout, char jobz, char uplo, int n, double* a, int lda, double* w);
extern "C" int LAPACKE_dgesvd(int matrix_layout, char jobu, char jobvt, int m, int n, double* a, int lda, double* s, double* u,
                              int ldu, double* vt, int ldvt, double* superb);

namespace openmtf {

namespace {

using detail::fmt_1PE;
using detail::fmt_F;

std::string fI(long long v, int w) {
  return detail::fmt_I(v, w);
}

/// Ew.dEe (0.DDDDE+XXX)
std::string fmt_Ee(double x, int w, int d, int e) {
  if (x == 0.0) x = 0.0;
  std::string m;
  int ex = 0;
  if (x == 0.0) {
    m = "0." + std::string(static_cast<size_t>(d), '0');
  } else {
    char b[64];
    std::snprintf(b, sizeof b, "%.*E", d - 1, std::abs(x));
    std::string s = b;
    const size_t ep = s.find('E');
    ex = std::stoi(s.substr(ep + 1)) + 1;
    m = "0." + s.substr(0, 1) + s.substr(2, ep - 2);
  }
  std::string dig = std::to_string(std::abs(ex));
  while (static_cast<int>(dig.size()) < e) dig = "0" + dig;
  std::string out = (x < 0 ? "-" : "") + m + "E" + (ex < 0 ? "-" : "+") + dig;
  if (static_cast<int>(out.size()) < w) out = std::string(static_cast<size_t>(w) - out.size(), ' ') + out;
  return out;
}

/// showmatgau with form "1PE14.6" or (f148) "f14.8" (util.f90:2071); an empty label prints no label line
std::string showmat_1pe146(const Eigen::MatrixXd& m, const std::string& label, bool f148 = false) {
  return detail::showmatgau(m, label, 0, f148 ? "f14.8" : "1PE14.6");
}

std::string a2(const std::string& s) { return s.size() >= 2 ? s.substr(0, 2) : s + std::string(2 - s.size(), ' '); }

/// showmatgau(mat, "", 1, "f14.8"): lower triangle in frames of 5 columns
std::string showmat_1pe146_semi(const Eigen::MatrixXd& m) {
  return detail::showmatgau(m, "", 1, "f14.8");
}

}  // namespace

std::string alpha_beta_overlap(const Wavefunction& w, int type, std::string* ovlpmat) {
  const int kind = static_cast<int>(w.kind);
  if (kind == 0 || kind == 2 || kind == 3) return " Error: This function is only available for unrestricted wavefunction!\n \n";
  int isplit = 0;
  while (isplit < w.nmo() && w.spin[static_cast<size_t>(isplit)] != Spin::Beta) ++isplit;
  const int na = isplit, nb = w.nmo() - isplit, np = w.nprims();
  Eigen::MatrixXd G(np, np);
  for (int i = 0; i < np; ++i)
    for (int j = 0; j < np; ++j) G(i, j) = detail::gtf_overlap(w, i, j);
  std::string o = " Please wait...\n";
  auto gtf_ovlp = [&](int a, int b) {
    double acc = 0;
    for (int ii = 0; ii < np; ++ii)
      for (int jj = 0; jj < np; ++jj) acc = acc + w.gtf.coef(a, ii) * w.gtf.coef(b, jj) * G(ii, jj);
    return acc;
  };
  if (type == 1) {
    Eigen::MatrixXd M = Eigen::MatrixXd::Zero(na, nb);
    if (w.basis) {
      const Eigen::MatrixXd S = detail::basis_overlap(w);
      const int nbas = w.basis->nbasis();
#pragma omp parallel for schedule(dynamic)
      for (int a = 0; a < na; ++a)
        for (int b = 0; b < nb; ++b) {
          double acc = 0;
          for (int ii = 0; ii < nbas; ++ii)
            for (int jj = 0; jj < nbas; ++jj) acc = acc + w.basis_coef(a, ii) * w.basis_coef(isplit + b, jj) * S(ii, jj);
          M(a, b) = acc;
        }
    } else {
#pragma omp parallel for schedule(dynamic)
      for (int a = 0; a < na; ++a)
        for (int b = 0; b < nb; ++b) M(a, b) = gtf_ovlp(a, isplit + b);
    }
    o += " \n";
    for (int i = 0; i < nb; ++i) o += " Overlap between the" + fI(i + 1, 6) + "th alpha and beta orbitals:" + fmt_F(i < na ? M(i, i) : 0.0, 12, 6) + "\n";
    const double nae = w.n_alpha(), nbe = w.n_beta();
    double tmp = 0;  // the original leaves tmp unset for wfntype 4; the same sum is used here
    for (int a = 1; a <= static_cast<int>(nae); ++a)
      for (int b = 1; b <= static_cast<int>(nbe); ++b) tmp = tmp + M(a - 1, b - 1) * M(a - 1, b - 1);
    o += " <S**2> is " + fmt_F((nae - nbe) / 2 * ((nae - nbe) / 2 + 1) + nbe - tmp, 14, 8) + "\n \n";
    o += " Maximum pairing:\n";
    for (int i = 0; i < na; ++i) {
      int im = 0;
      for (int j = 1; j < nb; ++j)
        if (std::abs(M(i, j)) > std::abs(M(i, im))) im = j;
      o += " Alpha" + fI(i + 1, 6) + "   Beta" + fI(im + 1, 6) + "   Overlap:" + fmt_F(std::abs(M(i, im)), 12, 6) + "\n";
    }
    o += " \n";
    if (ovlpmat) {
      *ovlpmat = showmat_1pe146(M, "Overlap matrix between alpha & beta orbitals");
      o += " Done! The (i,j) element means the overlap integral between the ith alpha orbital and the jth beta orbital\n";
    }
  } else if (type == 2) {
    for (int a = 0; a < nb; ++a) o += " Overlap between the " + fI(a + 1, 5) + "th alpha and beta orbitals:" + fmt_F(gtf_ovlp(a, isplit + a), 12, 6) + "\n";
  } else {
    throw std::invalid_argument("type must be 1 or 2");
  }
  return o;
}

std::string orbital_overlap_centroid(Wavefunction& w, int oi, int oj, bool add_dummies, int nthreads) {
  constexpr double b2a = kBohrToAngstrom;
  if (oi < 1 || oi > w.nmo() || oj < 1 || oj > w.nmo()) throw std::invalid_argument("orbital index out of range");
  const int radpot = 20, sphpot = 170;
  std::string o = " Note: The default integration grids in general should be sufficient. If you want to change, set \"iautointgrid\" in settings.ini to 0, and set \"radpot\" and \"sphpot\" to expected values\n";
  o += " Radial points:" + fI(radpot, 5) + "    Angular points:" + fI(sphpot, 5) + "   Total:" + fI(radpot * sphpot, 10) + " per center\n";
  const MolecularGrid g = becke_grid(w, radpot, sphpot, 18.0, nthreads);
  FuncParams pi, pj;
  pi.orbital = oi - 1;
  pj.orbital = oj - 1;
  EvalOptions eo;
  eo.nthreads = nthreads;
  const Eigen::VectorXd vi = evaluate(w, Func::OrbitalValue, g.pts, pi, eo), vj = evaluate(w, Func::OrbitalValue, g.pts, pj, eo);
  double iv[2] = {0, 0}, cen[3][2] = {{0, 0}, {0, 0}, {0, 0}};
  for (size_t k = 0; k < g.pts.size(); ++k) {
    const double a = vi[static_cast<Eigen::Index>(k)], b = vj[static_cast<Eigen::Index>(k)];
    const double a2 = a * a, b2 = b * b;
    const double f1 = std::abs(a) * std::abs(b), f2 = a2 * b2;
    const double wg = g.w_grid[k], wb = g.w_becke[k];
    iv[0] = iv[0] + f1 * wg * wb;
    iv[1] = iv[1] + f2 * wg * wb;
    for (int c = 0; c < 3; ++c) {
      cen[c][0] = cen[c][0] + a2 * g.pts[k][static_cast<size_t>(c)] * wg * wb;
      cen[c][1] = cen[c][1] + b2 * g.pts[k][static_cast<size_t>(c)] * wg * wb;
    }
  }
  o += " \n X/Y/Z of centroid of electron density (Angstrom)\n";
  o += " Orbital" + fI(oi, 6) + ":" + fmt_F(cen[0][0] * b2a, 12, 6) + fmt_F(cen[1][0] * b2a, 12, 6) + fmt_F(cen[2][0] * b2a, 12, 6) + "\n";
  o += " Orbital" + fI(oj, 6) + ":" + fmt_F(cen[0][1] * b2a, 12, 6) + fmt_F(cen[1][1] * b2a, 12, 6) + fmt_F(cen[2][1] * b2a, 12, 6) + "\n";
  const double dx = cen[0][0] - cen[0][1], dy = cen[1][0] - cen[1][1], dz = cen[2][0] - cen[2][1];
  o += " Centroid distance between the two orbitals:" + fmt_F(std::sqrt((dx * dx + dy * dy) + dz * dz) * b2a, 12, 6) + " Angstrom\n";
  o += " Overlap integral of norm of the two orbitals:" + fmt_F(iv[0], 16, 10) + "\n";
  o += " Overlap integral of square of the two orbitals:" + fmt_F(iv[1], 16, 10) + "\n \n";
  if (add_dummies) {
    for (int c = 0; c < 2; ++c) {
      Atom d;
      d.Z = 0;
      d.symbol = "Bq";
      d.nuclear_charge = 0;
      d.xyz_bohr = {cen[0][c], cen[1][c], cen[2][c]};
      w.atoms.push_back(d);
    }
    o += " Done!\n";
  }
  return o;
}

std::string fock_export_text(const Wavefunction& w, std::string* note) {
  const FockMatrices f = fock_from_orbitals(w, note);
  std::string o;
  auto tri = [&](const Eigen::MatrixXd& F) {
    std::vector<double> v;
    for (Eigen::Index i = 0; i < F.rows(); ++i)
      for (Eigen::Index j = 0; j <= i; ++j) v.push_back(F(i, j));
    for (size_t k = 0; k < v.size(); k += 4) {
      for (size_t m = k; m < std::min(v.size(), k + 4); ++m) o += fmt_Ee(v[m], 18, 8, 3);
      o += "\n";
    }
  };
  tri(f.alpha);
  if (w.kind == WfnKind::UnrestrictedSD || w.kind == WfnKind::UnrestrictedMC) tri(f.beta);
  if (note) *note += " \n Exporting finished!\n";
  return o;
}

std::string biorthogonalize(const Wavefunction& w0, int range, int energies, const std::string& fock_file, bool order,
                            std::string* biortho_txt, std::string* biortho_fch, Wavefunction* result) {
  constexpr double au2eV = 27.2113838;
  if (w0.kind != WfnKind::UnrestrictedSD) return " Error: This function is only available for unrestricted SCF wavefunction!\n";
  if (!w0.basis) return " Error: This function requires basis function information!\n";
  Wavefunction w = w0;
  const int nb = w.basis->nbasis();
  const Eigen::MatrixXd S = detail::basis_overlap(w);
  std::string o = " \n";
  FockMatrices F;
  if (energies == 1) F = fock_from_orbitals(w, &o);
  else if (energies == 2) F = load_fock_file(w, fock_file, &o);
  const int na_e = static_cast<int>(std::lround(w.n_alpha())), nb_e = static_cast<int>(std::lround(w.n_beta()));
  auto stage = [&](int a0, int a1, int b0, int b1) {  // 1-based inclusive ranges; beta orbital k is row nbasis + k - 1
    char buf[160];
    std::snprintf(buf, sizeof buf, "\n Doing biorthogonalization for alpha%5d to%5d, Beta%5d to%5d ...\n", a0, a1, b0, b1);
    o += buf;
    const int na = a1 - a0 + 1, nbb = b1 - b0 + 1, mn = std::min(na, nbb);
    Eigen::MatrixXd O(na, nbb);
#pragma omp parallel for schedule(dynamic)
    for (int ia = 0; ia < na; ++ia)
      for (int ib = 0; ib < nbb; ++ib) {
        double t = 0;
        for (int i = 0; i < nb; ++i)
          for (int j = 0; j < nb; ++j) t = t + w.basis_coef(a0 - 1 + ia, i) * w.basis_coef(nb + b0 - 1 + ib, j) * S(i, j);
        O(ia, ib) = t;
      }
    Eigen::MatrixXd A = O, U(na, na), VT(nbb, nbb);
    std::vector<double> sv(static_cast<size_t>(mn)), superb(static_cast<size_t>(std::max(1, mn)));
    const int info = LAPACKE_dgesvd(102, 'A', 'A', na, nbb, A.data(), na, sv.data(), U.data(), na, VT.data(), nbb, superb.data());
    if (info != 0) throw std::runtime_error("SVD failed in biorthogonalization");
    o += " Singular values of orbital overlap matrix:\n";
    for (int k = 0; k < mn; k += 8) {
      for (int m = k; m < std::min(mn, k + 8); ++m) o += fmt_F(sv[static_cast<size_t>(m)], 9, 4);
      o += "\n";
    }
    const Eigen::MatrixXd V = VT.transpose();
    const Eigen::MatrixXd Ca = w.basis_coef.middleRows(a0 - 1, na).transpose(), Cb = w.basis_coef.middleRows(nb + b0 - 1, nbb).transpose();
    w.basis_coef.middleRows(a0 - 1, na) = (Ca * U).transpose();
    w.basis_coef.middleRows(nb + b0 - 1, nbb) = (Cb * V).transpose();
    for (int k = 0; k < mn; ++k) {
      w.energy[static_cast<size_t>(a0 - 1 + k)] = sv[static_cast<size_t>(k)];
      w.energy[static_cast<size_t>(nb + b0 - 1 + k)] = sv[static_cast<size_t>(k)];
    }
  };
  stage(1, na_e, 1, nb_e);
  if (na_e != nb_e) stage(nb_e + 1, na_e, nb_e + 1, nb);
  if (range == 2) stage(na_e + 1, nb, na_e + 1, nb);
  else o += " Biorthogonalization between unoccupied orbitals is skipped as requested\n";
  std::vector<double> sing = w.energy;
  if (energies > 0) {
    o += " \n Evaluating energies of biorthogonalized orbitals...\n";
    const Eigen::MatrixXd Ca = w.basis_coef.topRows(nb).transpose(), Cb = w.basis_coef.middleRows(nb, nb).transpose();
    const Eigen::MatrixXd Ea = Ca.transpose() * F.alpha * Ca, Eb = Cb.transpose() * F.beta * Cb;
    for (int i = 0; i < nb; ++i) {
      w.energy[static_cast<size_t>(i)] = Ea(i, i);
      w.energy[static_cast<size_t>(nb + i)] = Eb(i, i);
    }
    o += " Orbital energies have been successfully evaluated!\n \n";
    if (order) {
      int beg = 0, end = 0;
      for (int it = 1; it <= 3; ++it) {
        if (it == 1) {
          beg = 1;
          end = nb_e;
        } else if (it == 2) {
          if (na_e == nb_e) continue;
          beg = nb_e + 1;
          end = na_e;
        } else {
          if (end == 1) continue;
          beg = na_e + 1;
          end = nb;
        }
        for (int i = beg; i <= end; ++i)
          for (int j = i + 1; j <= end; ++j) {
            const double ai = (w.energy[static_cast<size_t>(i - 1)] + w.energy[static_cast<size_t>(i - 1 + nb)]) / 2.0;
            const double aj = (w.energy[static_cast<size_t>(j - 1)] + w.energy[static_cast<size_t>(j - 1 + nb)]) / 2.0;
            if (ai > aj)
              for (int off : {0, nb}) {
                w.basis_coef.row(off + i - 1).swap(w.basis_coef.row(off + j - 1));
                std::swap(w.energy[static_cast<size_t>(off + i - 1)], w.energy[static_cast<size_t>(off + j - 1)]);
                std::swap(sing[static_cast<size_t>(off + i - 1)], sing[static_cast<size_t>(off + j - 1)]);
              }
          }
      }
      o += " Ordering of biorthogonalized orbitals has finished!\n";
    }
  }
  o += " \n Exporting biortho.txt...\n";
  std::string t = " S = Singular value, E = Energy (in eV), O= Occupancy, A=Alpha, B=Beta\n \n";
  const int nend = range == 1 ? na_e : nb;
  const double nae = w.n_alpha(), nbe = w.n_beta();
  for (int i = 1; i <= nend; ++i) {
    const size_t a = static_cast<size_t>(i - 1), b = static_cast<size_t>(i - 1 + nb);
    if (energies > 0) {
      t += " Orb:" + fI(i, 6) + "   S=" + fmt_F(sing[a], 7, 4) + "  E(A)=" + fmt_F(w.energy[a] * au2eV, 11, 3) + "  O(A)=" + fmt_F(w.occ[a], 4, 1) +
           "  E(B)=" + fmt_F(w.energy[b] * au2eV, 11, 3) + "  O(B)=" + fmt_F(w.occ[b], 4, 1) + "\n";
      if (i == nb_e && nae != nbe) t += " -------------------------------------------------------------------------------\n";
      if (range == 2 && i == na_e) t += " -------------------------------------------------------------------------------\n";
    } else {
      t += " Orb:" + fI(i, 6) + "   S=" + fmt_F(sing[a], 7, 4) + "   O(A)=" + fmt_F(w.occ[a], 4, 1) + "   O(B)=" + fmt_F(w.occ[b], 4, 1) + "\n";
      if (i == nb_e && nae != nbe) t += " -----------------------------------------------\n";
      if (range == 2 && i == na_e) t += " -----------------------------------------------\n";
    }
  }
  if (biortho_txt) *biortho_txt = t;
  o += energies > 0 ? " Done! Singular values and energies of the biorthogonalized orbitals have been exported to biortho.txt in current folder\n"
                    : " Done! Singular values of the biorthogonalized orbitals have been exported to biortho.txt in current folder\n";
  o += " \n Exporting biortho.fch...\n";
  if (biortho_fch) *biortho_fch = fch_text(w);
  o += " Done! biortho.fch has been exported in current folder, which contains biorthogonalized orbitals.";
  o += energies == 0 ? " The orbital energies in a.u. correspond to singular values of orbital overlap matrix\n"
                     : " The orbital energy information correspond to actual energy of the biorthogonalized orbitals\n";
  if (range == 1) {
    char buf[200];
    std::snprintf(buf, sizeof buf, " Note: Since biorthgonalization between unoccupied MOs was not performed, the alpha and beta orbitals in the range%6d to%6d are not meaningful\n", na_e + 1, nb);
    o += buf;
  }
  if (result) *result = w;
  return o;
}

std::string orbital_energies_from_fock(Wavefunction& w, const std::string& fock_file, int isel, std::string* orbene_txt) {
  constexpr double au2eV = 27.2113838;
  if (!w.basis)
    return " Error: To use this function, the input file must contain basis function information! See Section 2.5 of Multiwfn manual for detail\n"
           " Press ENTER button to return\n";
  std::string o;
  const FockMatrices F = load_fock_file(w, fock_file, &o);
  o += " Evaluating orbital energies...\n";
  const int nb = w.basis->nbasis();
  const bool beta = w.kind == WfnKind::UnrestrictedSD || w.kind == WfnKind::UnrestrictedMC;  // CObasb allocated
  std::vector<double> e(w.energy);
  for (int s = 0; s < (beta ? 2 : 1); ++s) {
    const Eigen::MatrixXd C = w.basis_coef.middleRows(s * nb, nb).transpose();
    const Eigen::MatrixXd E = C.transpose() * (s == 0 ? F.alpha : F.beta) * C;
    for (int i = 0; i < nb; ++i) e[static_cast<size_t>(s * nb + i)] = E(i, i);
  }
  o += " Orbital energies have been successfully evaluated!\n \n";
  if (isel == 1 || isel == 3) {
    std::string t;
    auto line = [&](int i, size_t k) {
      t += fI(i, 7) + "  Occ=" + fmt_F(w.occ[k], 8, 4) + "  E=" + fmt_F(e[k], 16, 8) + " Hartree" + fmt_F(e[k] * au2eV, 12, 4) + " eV\n";
    };
    if (!beta && w.kind != WfnKind::UnrestrictedSD) {
      for (int i = 1; i <= nb; ++i) line(i, static_cast<size_t>(i - 1));
    } else {
      t += " ===== Alpha orbitals =====\n";
      for (int i = 1; i <= nb; ++i) line(i, static_cast<size_t>(i - 1));
      t += " \n ===== Beta orbitals =====\n";
      for (int i = 1; i <= nb; ++i) line(i, static_cast<size_t>(nb + i - 1));
    }
    if (orbene_txt) *orbene_txt = t;
    o += " The new orbital energies have been exported to orbene.txt in current folder!\n";
  }
  if (isel == 2 || isel == 3) {
    w.energy = e;
    o += " The original orbital energies in memory have been replaced by the new ones!\n";
  }
  return o;
}

std::string lowdin_orthogonalize_occupied(Wavefunction& w) {
  if (w.kind != WfnKind::RestrictedSD && w.kind != WfnKind::UnrestrictedSD)
    return " Error: Lowdin orthogonalization between occupied orbitals can only be performed for single-determinant wavefunction\n";
  // the original has no check and reads an unallocated CObasa for files without basis functions (fixed)
  if (!w.basis) return " Error: This function requires basis function information!\n";
  const int nb = w.basis->nbasis();
  const Eigen::MatrixXd S = detail::basis_overlap(w);
  for (int s = 0; s < (w.kind == WfnKind::UnrestrictedSD ? 2 : 1); ++s) {
    const int nocc = static_cast<int>(std::lround(s == 0 ? w.n_alpha() : w.n_beta()));
    std::vector<int> idx;
    for (int i = 0; i < nb && static_cast<int>(idx.size()) < nocc; ++i)
      if (w.occ[static_cast<size_t>(s * nb + i)] != 0) idx.push_back(s * nb + i);
    const int n = static_cast<int>(idx.size());
    Eigen::MatrixXd C(nb, n);
    for (int k = 0; k < n; ++k) C.col(k) = w.basis_coef.row(idx[static_cast<size_t>(k)]).transpose();
    const Eigen::MatrixXd O = C.transpose() * S * C;
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(O);
    const Eigen::VectorXd d = es.eigenvalues().array().inverse().sqrt();
    const Eigen::MatrixXd X = es.eigenvectors() * d.asDiagonal() * es.eigenvectors().transpose();  // S^-1/2
    const Eigen::MatrixXd Cn = C * X.transpose();  // new_i = sum_j old_j X(i,j)
    for (int k = 0; k < n; ++k) w.basis_coef.row(idx[static_cast<size_t>(k)]) = Cn.col(k).transpose();
  }
  detail::regenerate_gtf_coef(w);
  return " Done! Orbital coefficients and density matrix have been updated\n";
}

std::string fch_natural_orbitals(Wavefunction& w, const std::string& denstype, int notype) {
  if (w.format != "fch") return " Error: .fch/.fchk should be used as input file for this function\n Press ENTER button to return\n";
  if (!w.basis) throw std::runtime_error("fch_natural_orbitals: no basis functions");
  std::string dt = denstype.substr(0, 10);  // character*10
  while (!dt.empty() && dt.back() == ' ') dt.pop_back();
  const std::string label = "Total " + dt + " Density";
  std::ifstream in(w.source_path);
  std::vector<std::string> lines;
  for (std::string l; std::getline(in, l);) lines.push_back(l);
  size_t at = 0;
  while (at < lines.size() && lines[at].substr(0, 200).find(label) == std::string::npos) ++at;
  if (at == lines.size()) return " Error: Unable to find \"" + label + "\" from the input file\n Press ENTER button to return\n";
  const bool unres = w.kind == WfnKind::UnrestrictedSD || w.kind == WfnKind::RestrictedOpenShell || w.kind == WfnKind::UnrestrictedMC;
  if (!unres) notype = 1;
  std::string o = " Loading density matrix...\n";
  const int nb = w.basis->nbasis();
  auto read_tri = [&](size_t& ln) {  // header line at ln; values follow (5 per line)
    Eigen::MatrixXd P = Eigen::MatrixXd::Zero(nb, nb);
    std::vector<double> v;
    const size_t need = static_cast<size_t>(nb) * (nb + 1) / 2;
    ++ln;
    while (v.size() < need && ln < lines.size()) {
      std::istringstream ss(lines[ln++]);
      for (std::string t; ss >> t && v.size() < need;) {
        for (auto& c : t)
          if (c == 'D' || c == 'd') c = 'E';
        v.push_back(std::stod(t));
      }
    }
    if (v.size() < need) throw std::runtime_error("fch_natural_orbitals: density matrix is incomplete");
    size_t k = 0;
    for (int i = 0; i < nb; ++i)
      for (int j = 0; j <= i; ++j) P(i, j) = P(j, i) = v[k++];
    return P;
  };
  size_t ln = at;
  const Eigen::MatrixXd Ptot = read_tri(ln);
  Eigen::MatrixXd Pa, Pb;
  if (notype > 1) {
    const Eigen::MatrixXd Pspin = read_tri(ln);  // the section right after the total density
    Pa = (Ptot + Pspin) / 2.0;
    Pb = (Ptot - Pspin) / 2.0;
  }
  o += " Density matrix was loaded from .fch/.fchk file\n";
  // gennatorb: X = S^1/2, Xinv = S^-1/2 (symmorthomat); NOs = Xinv * eigvec(X P X), sorted by decreasing occupation
  const Eigen::MatrixXd S = detail::basis_overlap(w);
  auto dsyev = [&](Eigen::MatrixXd A, Eigen::VectorXd& ev) {
    ev.resize(A.rows());
    if (LAPACKE_dsyev(102, 'V', 'U', static_cast<int>(A.rows()), A.data(), static_cast<int>(A.rows()), ev.data()) != 0)
      throw std::runtime_error("diagonalization failed in gennatorb");
    return A;
  };
  Eigen::VectorXd sv;
  const Eigen::MatrixXd U = dsyev(S, sv);
  const Eigen::MatrixXd X = U * sv.array().sqrt().matrix().asDiagonal() * U.transpose();
  const Eigen::MatrixXd Xi = U * sv.array().sqrt().inverse().matrix().asDiagonal() * U.transpose();
  auto natorb = [&](const Eigen::MatrixXd& P, std::vector<double>& occ) {
    Eigen::VectorXd ev;
    Eigen::MatrixXd C = Xi * dsyev(X.transpose() * P * X, ev);
    occ.assign(ev.data(), ev.data() + ev.size());
    for (int i = 0; i < nb; ++i)
      for (int j = i + 1; j < nb; ++j)
        if (occ[static_cast<size_t>(i)] < occ[static_cast<size_t>(j)]) {
          std::swap(occ[static_cast<size_t>(i)], occ[static_cast<size_t>(j)]);
          C.col(i).swap(C.col(j));
        }
    return C;
  };
  auto occ_lines = [&](const std::vector<double>& occ) {
    for (size_t k = 0; k < occ.size(); k += 6) {
      for (size_t m = k; m < std::min(occ.size(), k + 6); ++m) o += fmt_F(occ[m], 12, 6);
      o += "\n";
    }
  };
  o += " \n";
  std::vector<double> oa, ob;
  if (notype == 1 || notype == 3) {
    o += notype == 1 ? " Generating NOs, please wait...\n" : " Generating SNOs, please wait...\n";
    const Eigen::MatrixXd C = natorb(notype == 1 ? Ptot : Eigen::MatrixXd(Pa - Pb), oa);
    w.basis_coef = C.transpose();
    w.occ = oa;
    w.energy.assign(static_cast<size_t>(nb), 0.0);
    w.spin.assign(static_cast<size_t>(nb), Spin::AlphaBeta);
    if (w.orbital_sym.size() > static_cast<size_t>(nb)) w.orbital_sym.resize(static_cast<size_t>(nb));
    o += " Occupation numbers:\n";
    occ_lines(oa);
    w.kind = WfnKind::RestrictedMC;
  } else {
    o += " Generating alpha and beta NOs, please wait...\n";
    const Eigen::MatrixXd Ca = natorb(Pa, oa);
    o += " Occupation numbers of alpha NOs:\n";
    occ_lines(oa);
    o += " \n";
    const Eigen::MatrixXd Cb = natorb(Pb, ob);
    o += " Occupation numbers of beta NOs:\n";
    occ_lines(ob);
    o += " \n";
    // (restricted open-shell: the original writes into the unallocated beta arrays; here the result is unrestricted)
    w.basis_coef.resize(2 * nb, nb);
    w.basis_coef.topRows(nb) = Ca.transpose();
    w.basis_coef.bottomRows(nb) = Cb.transpose();
    w.occ = oa;
    w.occ.insert(w.occ.end(), ob.begin(), ob.end());
    w.energy.assign(static_cast<size_t>(2 * nb), 0.0);
    w.spin.assign(static_cast<size_t>(nb), Spin::Alpha);
    w.spin.insert(w.spin.end(), static_cast<size_t>(nb), Spin::Beta);
    if (!w.orbital_sym.empty()) w.orbital_sym.resize(static_cast<size_t>(2 * nb), w.orbital_sym.back());
    w.kind = WfnKind::UnrestrictedMC;
  }
  w.n_indep_basis = nb;
  detail::regenerate_gtf_coef(w);
  o += " Done! Basis function information now correspond to natural orbitals\n";
  return o;
}

std::string orbital_integrals(const Wavefunction& w, int type, int range, std::array<int, 4> bounds,
                              const std::vector<std::array<int, 2>>& pairs, std::string* orbint, int nthreads) {
  if (w.kind == WfnKind::RestrictedMC || w.kind == WfnKind::UnrestrictedMC) range = 3;
  const int np = w.nprims(), nmo = w.nmo();
  const int ncomp = type <= 3 ? 3 : 1;
  std::vector<Eigen::MatrixXd> M(static_cast<size_t>(ncomp), Eigen::MatrixXd::Zero(np, np));
  const bool anti = type == 2 || type == 3;
#pragma omp parallel for schedule(dynamic) num_threads(nthreads)
  for (int i = 0; i < np; ++i)
    for (int j = i; j < np; ++j) {  // <i|op|j>, i <= j (genGTF*mat), the other triangle by (anti)symmetry
      double v[3] = {0, 0, 0};
      if (type == 1) {
        const auto d = detail::gtf_dipole(w, i, j);
        v[0] = d[0], v[1] = d[1], v[2] = d[2];
      } else if (type == 2) {
        if (j == i) continue;
        const auto d = detail::gtf_magnetic(w, i, j);
        v[0] = d[0], v[1] = d[1], v[2] = d[2];
      } else if (type == 3) {
        const auto d = detail::gtf_velocity(w, i, j);
        v[0] = d[0], v[1] = d[1], v[2] = d[2];
      } else {
        v[0] = type == 4 ? detail::gtf_kinetic(w, i, j) : detail::gtf_overlap(w, i, j);
      }
      for (int c = 0; c < ncomp; ++c) {
        M[static_cast<size_t>(c)](i, j) = v[c];
        if (j != i) M[static_cast<size_t>(c)](j, i) = anti ? -v[c] : v[c];
      }
    }
  const Eigen::MatrixXd& CO = w.gtf.coef;  // nmo x nprims
  std::vector<Eigen::MatrixXd> T(static_cast<size_t>(ncomp));
  for (int c = 0; c < ncomp; ++c) T[static_cast<size_t>(c)] = M[static_cast<size_t>(c)] * CO.transpose();
  auto val = [&](int c, int a, int b) { return CO.row(a).dot(T[static_cast<size_t>(c)].col(b)); };
  std::string o, f;
  auto one = [&](int a, int b) {  // 0-based orbitals
    if (ncomp == 3) {
      const double x = val(0, a, b), y = val(1, a, b), z = val(2, a, b), nrm = std::sqrt(x * x + y * y + z * z);
      if (range == 6) {
        o += " X, Y, Z:" + fmt_F(x, 18, 10) + fmt_F(y, 18, 10) + fmt_F(z, 18, 10) + " a.u.\n";
        o += " Norm:" + fmt_F(nrm, 18, 10) + " a.u.\n";
      } else {
        f += fI(a + 1, 8) + fI(b + 1, 8) + "    " + fmt_F(x, 18, 10) + fmt_F(y, 18, 10) + fmt_F(z, 18, 10) + fmt_F(nrm, 18, 10) + "\n";
      }
    } else {
      const double v = val(0, a, b);
      if (range == 6) o += " Result:" + fmt_F(v, 18, 10) + "\n";
      else f += fI(a + 1, 8) + fI(b + 1, 8) + "    " + fmt_F(v, 18, 10) + "\n";
    }
  };
  if (range == 6) {
    for (const auto& p : pairs) {
      if (p[0] >= 1 && p[0] <= nmo && p[1] >= 1 && p[1] <= nmo) one(p[0] - 1, p[1] - 1);
      o += " \n";
    }
    return o;
  }
  for (int a = 0; a < nmo; ++a) {
    for (int b = 0; b < nmo; ++b) {
      const double oa = w.occ[static_cast<size_t>(a)], ob = w.occ[static_cast<size_t>(b)];
      if (range == 1 && (oa == 0 || ob == 0)) continue;
      if (range == 2 && (oa == 0 || ob != 0)) continue;
      if (range == 4 && a != b) continue;
      if (range == 5 && (a + 1 < bounds[0] || a + 1 > bounds[1] || b + 1 < bounds[2] || b + 1 > bounds[3])) continue;
      one(a, b);
    }
    o += " Finished" + fI(a + 1, 7) + " /" + fI(nmo, 7) + "\n";
  }
  if (orbint) *orbint = f;
  o += " Done! Calculation took up wall clock time" + fI(0, 10) + " s\n\n";
  o += " The integrals have been outputted to orbint.txt in current folder\n";
  o += ncomp == 3 ? " The first and the second columns correspond to orbital indices, the next three columns correspond to the integral in X/Y/Z (a.u.), the final column is the norm\n"
                  : " The first and the second columns correspond to orbital indices. The last column corresponds to the integral value (a.u.)\n";
  return o;
}

std::string combine_fragments(const std::vector<Wavefunction>& fr, int ifile, bool samebas, const std::vector<int>& flip,
                              Wavefunction* out) {
  const bool bas = ifile == 2 || ifile == 3;
  const int nfrag = static_cast<int>(fr.size());
  auto open = [](const Wavefunction& f) { return f.kind == WfnKind::UnrestrictedSD || f.kind == WfnKind::UnrestrictedMC; };
  bool iopsh = false;
  for (const auto& f : fr) iopsh = iopsh || open(f);
  std::string o;
  int ncen = 0, npr = 0, nsh = 0, npsh = 0, nbas = 0, nmo = 0, nmoa = 0, nmob = 0;
  auto nprimshell = [](const Wavefunction& f) {
    int n = 0;
    for (const auto& sh : f.basis->shells) n += static_cast<int>(sh.exps.size());
    return n;
  };
  for (int i = 0; i < nfrag; ++i) {
    const Wavefunction& f = fr[static_cast<size_t>(i)];
    ncen += f.natoms();
    npr += f.nprims();
    if (bas) {
      if (!f.basis) return o + " Error: This file does not contain basis function information!\n Press ENTER button to exit\n";
      nsh += static_cast<int>(f.basis->shells.size());
      npsh += nprimshell(f);
      nbas += f.basis->nbasis();
    }
    if (iopsh) {
      if (open(f)) {
        int na = 0, nb = 0;
        for (const auto sp : f.spin) na += sp == Spin::Alpha, nb += sp == Spin::Beta;
        o += " Number of alpha orbitals of this fragment:" + fI(na, 6) + "\n";
        o += " Number of beta orbitals of this fragment: " + fI(nb, 6) + "\n";
        o += " Number of alpha electrons of this fragment:" + fmt_F(f.n_alpha(), 10, 6) + "\n";
        o += " Number of beta electrons of this fragment: " + fmt_F(f.n_beta(), 10, 6) + "\n \n";
        o += " If flipping electron spin for this fragment? (y/n)\n";
        const bool fl = flip[static_cast<size_t>(i)] != 0;
        nmoa += fl ? nb : na;
        nmob += fl ? na : nb;
      } else {
        nmoa += f.nmo();
        nmob += f.nmo();
      }
    } else {
      nmo += f.nmo();
    }
  }
  if (iopsh) nmo = nmoa + nmob;
  const Wavefunction& last = fr.back();
  if (samebas) {
    ncen = last.natoms();
    npr = last.nprims();
    if (last.basis) {
      nsh = static_cast<int>(last.basis->shells.size());
      npsh = nprimshell(last);
      nbas = last.basis->nbasis();
    }
    if (bas) {
      if (iopsh) nmoa = nmob = nbas;
      else nmo = nbas;  // (the original uses 2*nbasis and then reads past CObasa when writing .mwfn; fixed)
      if (iopsh) nmo = nmoa + nmob;
    }
  }
  o += " \n Information of combined wavefunction:\n";
  o += " Total number of atoms:" + fI(ncen, 6) + "\n";
  o += " Total number of GTFs:" + fI(npr, 6) + "\n";
  if (bas) {
    o += " Total number of basis functions:" + fI(nbas, 6) + "\n";
    o += " Total number of basis function shells:" + fI(nsh, 6) + "\n";
    o += " Total number of primitive shells:" + fI(npsh, 6) + "\n";
  }
  o += " Total number of orbitals:" + fI(nmo, 6) + "\n";
  if (iopsh) o += " Total number of alpha and beta orbitals:" + fI(nmoa, 6) + fI(nmob, 6) + "\n";
  o += " \n";

  Wavefunction c;
  c.source_path = fr.front().source_path;
  c.format = bas ? "mwfn" : "wfn";
  c.atoms.resize(static_cast<size_t>(ncen));
  c.gtf.prims.resize(static_cast<size_t>(npr));
  c.gtf.coef = Eigen::MatrixXd::Zero(nmo, npr);
  c.occ.assign(static_cast<size_t>(nmo), 0.0);
  c.energy.assign(static_cast<size_t>(nmo), 0.0);
  std::vector<int> type(static_cast<size_t>(nmo), 0);
  if (bas) {
    c.basis = BasisSet{};
    c.basis->sph_prog = fr.front().basis->sph_prog;
    c.basis_coef = Eigen::MatrixXd::Zero(iopsh ? 2 * nbas : nbas, nbas);
  }
  // unfilled orbitals (samebas): alpha slots 1, beta slots 2 for open shells, 0 otherwise (the original sets 1 for the
  // first nbasis of the last fragment and 0 for the rest, inconsistent with wfntype; fixed)
  if (iopsh)
    for (int k = 0; k < nmo; ++k) type[static_cast<size_t>(k)] = k < nmoa ? 1 : 2;
  int icen = 0, ipr = 0, ibas = 0, imo = 0, imoa = 0, imob = nmoa;
  auto put = [&](int dst, const Wavefunction& f, int src, double occ_scale, int t, int prim_off) {
    c.energy[static_cast<size_t>(dst)] = f.energy[static_cast<size_t>(src)];
    c.occ[static_cast<size_t>(dst)] = f.occ[static_cast<size_t>(src)] * occ_scale;
    type[static_cast<size_t>(dst)] = t;
    c.gtf.coef.block(dst, prim_off, 1, f.nprims()) = f.gtf.coef.row(src);
  };
  if (samebas) {
    c.atoms = last.atoms;
    c.gtf.prims = last.gtf.prims;
    if (bas) c.basis->shells = last.basis->shells;
  }
  for (int i = 0; i < nfrag; ++i) {
    const Wavefunction& f = fr[static_cast<size_t>(i)];
    const int fnb = f.basis ? f.basis->nbasis() : 0, fnmo = f.nmo();
    const bool fl = flip[static_cast<size_t>(i)] != 0;
    if (!samebas) {
      for (int k = 0; k < f.natoms(); ++k) c.atoms[static_cast<size_t>(icen + k)] = f.atoms[static_cast<size_t>(k)];
      for (int k = 0; k < f.nprims(); ++k) {
        Primitive p = f.gtf.prims[static_cast<size_t>(k)];
        p.center += icen;
        c.gtf.prims[static_cast<size_t>(ipr + k)] = p;
      }
      if (bas)
        for (Shell sh : f.basis->shells) {
          sh.center += icen;
          c.basis->shells.push_back(sh);
        }
      auto blk = [&](int row0, int srcrow0) {  // CObas*_all(ibasis.., ibasis..) = CObas*: orbitals are rows here
        if (bas) c.basis_coef.block(row0 + ibas, ibas, fnb, fnb) = f.basis_coef.block(srcrow0, 0, fnb, fnb);
      };
      if (!iopsh) {
        for (int k = 0; k < fnmo; ++k) put(imo + k, f, k, 1.0, 0, ipr);
        imo += fnmo;
        blk(0, 0);
      } else if (!open(f)) {
        for (int k = 0; k < fnmo; ++k) put(imoa + k, f, k, 0.5, 1, ipr);  // (the original writes MOtype 0; fixed)
        imoa += fnmo;
        blk(0, 0);
        for (int k = 0; k < fnmo; ++k) put(imob + k, f, k, 0.5, 2, ipr);
        imob += fnmo;
        blk(nbas, 0);
      } else {
        int isep = fnmo - 1;
        while (isep >= 0 && f.spin[static_cast<size_t>(isep)] != Spin::Alpha) --isep;
        int na = 0, nb = 0;
        for (const auto sp : f.spin) na += sp == Spin::Alpha, nb += sp == Spin::Beta;
        if (!fl) {
          for (int k = 0; k <= isep; ++k) put(imoa + k, f, k, 1.0, 1, ipr);
          imoa += na;
          blk(0, 0);
          if (nb > 0) {
            for (int k = isep + 1; k < fnmo; ++k) put(imob + k - isep - 1, f, k, 1.0, 2, ipr);
            imob += nb;
            blk(nbas, fnb);
          }
        } else {
          if (nb > 0) {
            for (int k = isep + 1; k < fnmo; ++k) put(imoa + k - isep - 1, f, k, 1.0, 1, ipr);
            imoa += nb;
            blk(0, fnb);
          }
          for (int k = 0; k <= isep; ++k) put(imob + k, f, k, 1.0, 2, ipr);
          imob += na;
          blk(nbas, 0);
        }
      }
      icen += f.natoms();
      ipr += f.nprims();
      ibas += fnb;
    } else {
      for (int k = 0; k < f.natoms(); ++k)
        if (f.atoms[static_cast<size_t>(k)].nuclear_charge > 0) c.atoms[static_cast<size_t>(k)] = f.atoms[static_cast<size_t>(k)];
      auto row = [&](int dst, int src) {
        if (bas) c.basis_coef.row(dst) = f.basis_coef.row(src);
      };
      for (int k = 0; k < fnmo; ++k) {
        if (!(f.occ[static_cast<size_t>(k)] > 0)) continue;
        if (!iopsh) {
          put(imo, f, k, 1.0, 0, 0);
          row(imo, k);
          ++imo;
        } else if (!open(f)) {
          put(imoa, f, k, 0.5, 1, 0);
          put(imob, f, k, 0.5, 2, 0);
          row(imoa, k);
          row(imob, k);  // CObasb_all(:,imob-nbasis) = CObasa(:,itmp)
          ++imoa;
          ++imob;
        } else {
          const bool alpha = f.spin[static_cast<size_t>(k)] == Spin::Alpha;
          if (f.spin[static_cast<size_t>(k)] == Spin::AlphaBeta) continue;
          if (alpha != fl) {
            put(imoa, f, k, 1.0, 1, 0);
            row(imoa, k);
            ++imoa;
          } else {
            put(imob, f, k, 1.0, 2, 0);
            row(imob, k);
            ++imob;
          }
        }
      }
    }
  }
  bool integer = true, one = false;
  for (const double v : c.occ) integer = integer && std::nearbyint(v) == v, one = one || v == 1.0;
  if (integer) c.kind = iopsh ? WfnKind::UnrestrictedSD : (one ? WfnKind::RestrictedOpenShell : WfnKind::RestrictedSD);
  else c.kind = iopsh ? WfnKind::UnrestrictedMC : WfnKind::RestrictedMC;
  if (!samebas) {  // sort by decreasing occupation (exchange sort of the original), alpha and beta separately
    for (int t = 0; t < (iopsh ? 2 : 1); ++t) {
      const int lo = iopsh && t == 1 ? nmoa : 0, hi = iopsh ? (t == 0 ? nmoa : nmo) : nmo;
      for (int a = lo; a < hi; ++a)
        for (int b = a + 1; b < hi; ++b) {
          if (c.occ[static_cast<size_t>(a)] >= c.occ[static_cast<size_t>(b)]) continue;
          std::swap(c.energy[static_cast<size_t>(a)], c.energy[static_cast<size_t>(b)]);
          std::swap(c.occ[static_cast<size_t>(a)], c.occ[static_cast<size_t>(b)]);
          std::swap(type[static_cast<size_t>(a)], type[static_cast<size_t>(b)]);
          c.gtf.coef.row(a).swap(c.gtf.coef.row(b));
          if (bas) c.basis_coef.row(a).swap(c.basis_coef.row(b));
        }
    }
  }
  c.spin.resize(static_cast<size_t>(nmo));
  for (int k = 0; k < nmo; ++k) c.spin[static_cast<size_t>(k)] = static_cast<Spin>(type[static_cast<size_t>(k)]);
  c.total_energy = 0;
  c.virial_ratio = 2;
  if (bas) c.n_indep_basis = nbas;
  if (out) *out = std::move(c);
  return o;
}

std::string intermolecular_orbital_overlap(const Wavefunction& dimer, const Wavefunction& m1, const Wavefunction& m2,
                                           const std::vector<std::string>& queries, std::string* ovlpint) {
  if (!dimer.basis || !m1.basis || !m2.basis) throw std::invalid_argument("This function requires basis function information");
  const int nball = dimer.basis->nbasis(), nb1 = m1.basis->nbasis(), nb2 = m2.basis->nbasis();
  std::string o;
  auto cob = [&](const Wavefunction& f, int off, int& nmo) {  // monomer orbitals in the dimer basis (columns)
    nmo = f.nmo();
    const int nb = f.basis->nbasis();
    Eigen::MatrixXd C = Eigen::MatrixXd::Zero(nball, nmo);
    if (f.kind == WfnKind::UnrestrictedSD) {
      o += " Note: MOs from" + fI(1, 8) + " to" + fI(nmo / 2, 8) + " are Alpha orbitals\n";
      o += " Note: MOs from" + fI(nmo / 2 + 1, 8) + " to" + fI(nmo, 8) + " are Beta orbitals\n";
    }
    for (int k = 0; k < nmo; ++k) C.block(off, k, nb, 1) = f.basis_coef.row(k).transpose();
    return C;
  };
  o += " The number of basis functions in monomer 1" + fI(nb1, 10) + "\n";
  int nmo1 = 0, nmo2 = 0;
  const Eigen::MatrixXd C1 = cob(m1, 0, nmo1);
  o += " \n";
  o += " The number of basis functions in monomer 2" + fI(nb2, 10) + "\n";
  if (nball != nb1 + nb2)
    return o + " Error: Sum of number of basis functions in the two monomers is inequivalent to that of the complex!\n Press ENTER button to exit\n";
  const Eigen::MatrixXd C2 = cob(m2, nb1, nmo2);
  for (int i = 0; i < dimer.natoms(); ++i) {
    const int z = i < m1.natoms() ? m1.atoms[static_cast<size_t>(i)].Z
                                  : (i - m1.natoms() < m2.natoms() ? m2.atoms[static_cast<size_t>(i - m1.natoms())].Z : -1);
    if (z != dimer.atoms[static_cast<size_t>(i)].Z)
      return o + " \n Error: The sequence of the atoms in the fragments is not consistent with that in complex, the result will be meaningless! Possible reasons:\n"
                 " 1 The fragment coordinates were not directly extracted from complex coordinate\n"
                 " 2 The loading sequence of the fragments is not identical to occurrence sequence of the fragments in complex\n"
                 " Press ENTER button to exit\n";
  }
  o += " \n Reloading the file initially loaded...\n";
  o += " \n Calculating the overlap matrix between MOs of the two monomers...\n";
  const Eigen::MatrixXd S = detail::basis_overlap(dimer);
  const Eigen::MatrixXd O = C1.transpose() * (S * C2);
  for (const std::string& q : queries) {
    o += " \n";
    if (!q.empty() && q[0] == 'o') {
      if (ovlpint) *ovlpint = showmat_1pe146(O, "", true);
      o += " Done! The matrix has been outputted to ovlpint.txt in current folder\n";
      o += " Note: The i,j element in the matrix corresponds to the overlap integral between MO i in monomer 1 and MO j in monomer 2\n";
      continue;
    }
    const auto c = q.find(',');
    const int i1 = std::stoi(q.substr(0, c)), i2 = std::stoi(q.substr(c + 1));
    if (i1 > nmo1 || i1 < 1) {
      o += " Input error! The MO range of monomer 1 is between" + fI(1, 8) + " and" + fI(nmo1, 8) + "\n";
      continue;
    }
    if (i2 > nmo2 || i2 < 1) {
      o += " Input error! The MO range of monomer 2 is between" + fI(1, 8) + " and" + fI(nmo2, 8) + "\n";
      continue;
    }
    o += " Overlap integral is" + fmt_F(O(i1 - 1, i2 - 1), 14, 8) + "\n";
  }
  return o;
}

std::string orbital_correspondence(const Wavefunction& w1, const Wavefunction& w2, std::array<int, 4> range,
                                   const std::vector<int>& queries, std::string* convmat_txt, std::string* snorm_txt,
                                   std::string* snorm2_txt, int nthreads) {
  const int radpot = 30, sphpot = 302;  // iautointgrid = 1
  const double radcut = 15.0;
  const int nmo1 = w1.nmo(), nmo2 = w2.nmo();
  auto unres = [](const Wavefunction& f) { return f.kind == WfnKind::UnrestrictedSD || f.kind == WfnKind::UnrestrictedMC; };
  auto isep = [](const Wavefunction& f) {
    int k = f.nmo();
    while (k >= 1 && f.spin[static_cast<size_t>(k - 1)] != Spin::Alpha) --k;
    return k;
  };
  std::string o;
  if (unres(w1)) o += " Note: Orbitals from" + fI(1, 6) + " to" + fI(isep(w1), 6) + " are alpha; from" + fI(isep(w1) + 1, 6) + " to" + fI(nmo1, 6) + " are beta\n";
  o += " \n";
  if (unres(w2))
    o += " Note: The orbitals from" + fI(1, 6) + " to" + fI(isep(w2), 6) + " are alpha; from" + fI(isep(w2) + 1, 6) + " to" + fI(nmo2, 6) + " are beta\n";
  const int s1 = range[0] > 0 ? range[0] : 1, e1 = range[0] > 0 ? range[1] : nmo1;
  const int s2 = range[2] > 0 ? range[2] : 1, e2 = range[2] > 0 ? range[3] : nmo2;
  o += " Radial points:" + fI(radpot, 5) + "    Angular points:" + fI(sphpot, 5) + "   Total:" + fI(radpot * sphpot, 10) + " per center\n";
  o += " Calculating, please wait...\n";
  const MolecularGrid g = becke_grid(w1, radpot, sphpot, radcut, nthreads);
  std::vector<int> o1, o2;
  for (int k = s1; k <= e1; ++k) o1.push_back(k - 1);
  for (int k = s2; k <= e2; ++k) o2.push_back(k - 1);
  EvalOptions eo;
  eo.nthreads = nthreads;
  const Eigen::MatrixXd V1 = orbital_values(w1, g.pts, o1, eo), V2 = orbital_values(w2, g.pts, o2, eo);
  Eigen::MatrixXd conv = Eigen::MatrixXd::Zero(nmo1, nmo2), sn = conv, sn2 = conv;
  const size_t np = g.pts.size();
  size_t p0 = 0;
  while (p0 < np) {  // per centre: partial sums over its points, then added (as the original)
    size_t p1 = p0;
    while (p1 < np && g.atom[p1] == g.atom[p0]) ++p1;
#pragma omp parallel for schedule(dynamic) num_threads(nthreads)
    for (int a = 0; a < static_cast<int>(o1.size()); ++a)
      for (int b = 0; b < static_cast<int>(o2.size()); ++b) {
        double t = 0, t2 = 0, t3 = 0;
        for (size_t p = p0; p < p1; ++p) {
          const double ww = g.w_becke[p] * g.w_grid[p];
          const double x = V1(static_cast<Eigen::Index>(p), a), y = V2(static_cast<Eigen::Index>(p), b);
          t = t + ww * x * y;
          t2 = t2 + ww * std::abs(x * y);
          t3 = t3 + ww * (x * x) * (y * y);
        }
        conv(o1[static_cast<size_t>(a)], o2[static_cast<size_t>(b)]) += t;
        sn(o1[static_cast<size_t>(a)], o2[static_cast<size_t>(b)]) += t2;
        sn2(o1[static_cast<size_t>(a)], o2[static_cast<size_t>(b)]) += t3;
      }
    p0 = p1;
  }
  o += " Calculation took up wall clock time" + fI(0, 10) + "s\n\n";
  double devmax = 0;
  int idevmax = 1;
  auto ro = [](const Wavefunction& f) { return f.kind == WfnKind::RestrictedSD || f.kind == WfnKind::RestrictedOpenShell; };
  if (ro(w1) && ro(w2))
    for (int i = s1; i <= e1; ++i) {
      const double tot = conv.row(i - 1).squaredNorm() * 100.0;
      if (std::abs(tot - 100.0) > devmax) devmax = std::abs(tot - 100.0), idevmax = i;
    }
  o += " The maximum deviation to normalization condition is" + fmt_F(devmax, 8, 3) + " % (Orbital" + fI(idevmax, 6) + ")\n";
  o += " Note: The first column below is the index of the orbitals in present wavefunction, the largest five contributions from the orbitals in the second wavefunction are shown at right side. If the dominative index is inconsistent to the first column, the row will be marked by asterisk\n \n";
  for (int i = s1; i <= e1; ++i) {
    std::vector<double> c(static_cast<size_t>(nmo2 + 1));
    std::vector<int> idx(static_cast<size_t>(nmo2 + 1));
    for (int k = 1; k <= nmo2; ++k) c[static_cast<size_t>(k)] = conv(i - 1, k - 1), idx[static_cast<size_t>(k)] = k;
    for (int a = s2; a <= e2; ++a)
      for (int b = a + 1; b <= e2; ++b)
        if (std::abs(c[static_cast<size_t>(a)]) > std::abs(c[static_cast<size_t>(b)])) {
          std::swap(c[static_cast<size_t>(a)], c[static_cast<size_t>(b)]);
          std::swap(idx[static_cast<size_t>(a)], idx[static_cast<size_t>(b)]);
        }
    o += std::string(idx[static_cast<size_t>(e2)] != i ? "*" : " ") + fI(i, 5) + ":  ";
    for (int k = e2; k >= std::max(1, e2 - 4); --k)
      o += fI(idx[static_cast<size_t>(k)], 5) + "(" + fmt_F(c[static_cast<size_t>(k)] * c[static_cast<size_t>(k)] * 100.0, 6, 2) + "%)";
    o += " \n";
  }
  o += " \n";
  auto listing = [&](const Eigen::MatrixXd& M, int fw, int fd) {
    std::string t;
    for (int i = s1; i <= e1; ++i)
      for (int j = s2; j <= e2; ++j) t += fI(i, 7) + fI(j, 7) + fmt_F(M(i - 1, j - 1), fw, fd) + "\n";
    return t;
  };
  for (const int q : queries) {
    if (q == -1) {
      if (convmat_txt) *convmat_txt = listing(conv, 12, 6);
      o += " The overlap integrals have been outputted to convmat.txt in current folder, the first and second columns correspond to the orbital indices in present and in the second wavefunctions, respectively\n\n";
    } else if (q == -2) {
      if (snorm_txt) *snorm_txt = listing(sn, 12, 6);
      o += " The overlap integrals of wavefunction norms have been outputted to Snormmat.txt in current folder, the first and second columns correspond to the orbital indices in present and in the second wavefunctions, respectively\n\n";
    } else if (q == -3) {
      if (snorm2_txt) *snorm2_txt = listing(sn2, 18, 12);
      o += " The overlap integrals of square of wavefunctions have been outputted to Snorm2mat.txt in current folder, the first and second columns correspond to the orbital indices in present and in the second wavefunctions, respectively\n\n";
    } else if (q < s1 || q > e1) {
      o += "Error: Exceeded valid range! The value should within" + fI(s1, 6) + " and" + fI(e1, 6) + "\n";
    } else {
      double tot = 0;
      for (int j = s2; j <= e2; ++j) {
        const double v = conv(q - 1, j - 1);
        tot = tot + v * v * 100.0;
        o += fI(j, 6) + "   Contribution:" + fmt_F(v * v * 100.0, 10, 3) + " %    Coefficient:" + fmt_F(v, 12, 6) + "\n";
      }
      o += " Total:" + fmt_F(tot, 10, 3) + " %\n \n";
    }
  }
  return o;
}

GridSpec grid_fixed_spacing(const Wavefunction& w, int sel, const std::vector<double>& v, double aug3D, std::string* screen) {
  GridSpec g;
  if (sel == 5) {
    double mn[3] = {1e300, 1e300, 1e300}, mx[3] = {-1e300, -1e300, -1e300};
    for (const auto& a : w.atoms)
      for (int c = 0; c < 3; ++c) mn[c] = std::min(mn[c], a.xyz_bohr[static_cast<size_t>(c)]), mx[c] = std::max(mx[c], a.xyz_bohr[static_cast<size_t>(c)]);
    g.org = {mn[0] - aug3D, mn[1] - aug3D, mn[2] - aug3D};
    g.dx = g.dy = g.dz = v.at(0);
    g.nx = static_cast<int>(std::nearbyint(((mx[0] + aug3D) - g.org[0]) / g.dx)) + 1;
    g.ny = static_cast<int>(std::nearbyint(((mx[1] + aug3D) - g.org[1]) / g.dy)) + 1;
    g.nz = static_cast<int>(std::nearbyint(((mx[2] + aug3D) - g.org[2]) / g.dz)) + 1;
  } else if (sel == 7) {
    g.org = {v.at(0), v.at(1), v.at(2)};
    g.dx = v.at(3), g.dy = v.at(4), g.dz = v.at(5);
    g.nx = static_cast<int>(v.at(6)), g.ny = static_cast<int>(v.at(7)), g.nz = static_cast<int>(v.at(8));
  } else {
    throw Unsupported("setgridfixspc option " + std::to_string(sel) + " (only 5 and 7)");
  }
  if (screen) {
    const double ex = g.org[0] + g.dx * (g.nx - 1) + 0.0 * (g.ny - 1) + 0.0 * (g.nz - 1);
    const double ey = g.org[1] + 0.0 * (g.nx - 1) + g.dy * (g.ny - 1) + 0.0 * (g.nz - 1);
    const double ez = g.org[2] + 0.0 * (g.nx - 1) + 0.0 * (g.ny - 1) + g.dz * (g.nz - 1);
    *screen += " Coordinate of origin in X,Y,Z is   " + fmt_F(g.org[0], 12, 6) + fmt_F(g.org[1], 12, 6) + fmt_F(g.org[2], 12, 6) + " Bohr\n";
    *screen += " Coordinate of end point in X,Y,Z is" + fmt_F(ex, 12, 6) + fmt_F(ey, 12, 6) + fmt_F(ez, 12, 6) + " Bohr\n";
    *screen += " Grid spacing in X,Y,Z is" + fmt_F(g.dx, 12, 6) + fmt_F(g.dy, 12, 6) + fmt_F(g.dz, 12, 6) + " Bohr\n";
    *screen += " Number of points in X,Y,Z is" + fI(g.nx, 5) + fI(g.ny, 5) + fI(g.nz, 5) + "   Total:" + fI(static_cast<long long>(g.size()), 12) + "\n";
  }
  return g;
}

std::string orbital_coulomb_exchange(const Wavefunction& w, int iorb, int jorb, const GridSpec& g, const std::vector<std::string>& actions,
                                     int nthreads) {
  std::string o = " Calculating grid data of orbital wavefunction...\n";
  FuncParams pi, pj;
  pi.orbital = iorb - 1;
  pj.orbital = jorb - 1;
  EvalOptions eo;
  eo.nthreads = nthreads;
  const Eigen::VectorXd vi = evaluate_grid(w, Func::OrbitalValue, g, pi, eo), vj = evaluate_grid(w, Func::OrbitalValue, g, pj, eo);
  const double dvol = std::abs(g.dx * g.dy * g.dz);
  const Eigen::Index n = static_cast<Eigen::Index>(g.size());
  const Eigen::VectorXd rii = vi.array().square(), rjj = vj.array().square(), rij = vi.array() * vj.array();
  std::vector<double> cx(static_cast<size_t>(g.nx)), cy(static_cast<size_t>(g.ny)), cz(static_cast<size_t>(g.nz));
  for (int i = 0; i < g.nx; ++i) cx[static_cast<size_t>(i)] = g.org[0] + i * g.dx;
  for (int j = 0; j < g.ny; ++j) cy[static_cast<size_t>(j)] = g.org[1] + j * g.dy;
  for (int k = 0; k < g.nz; ++k) cz[static_cast<size_t>(k)] = g.org[2] + k * g.dz;
  double coulcrit = 1e-6, exccrit = 1e-5;
  auto idx = [&](int i, int j, int k) { return static_cast<Eigen::Index>(i + g.nx * (j + g.ny * k)); };
  for (const std::string& act : actions) {
    o += " \n";
    if (act.rfind("2=", 0) == 0) {
      coulcrit = std::stod(act.substr(2));
      continue;
    }
    if (act.rfind("4=", 0) == 0) {
      exccrit = std::stod(act.substr(2));
      continue;
    }
    const bool coul = act == "1";
    if (!coul && act != "3") throw std::invalid_argument("--coul-exc action: 1, 3, 2=VALUE or 4=VALUE");
    o += " Calculating integrals, please wait...\n";
    const Eigen::VectorXd& outer = coul ? rii : rij;
    const Eigen::VectorXd& inner = coul ? rjj : rij;
    std::vector<Eigen::Index> sel;
    for (int k = 0; k < g.nz; ++k)
      for (int j = 0; j < g.ny; ++j)
        for (int i = 0; i < g.nx; ++i)
          if (coul ? outer(idx(i, j, k)) > coulcrit : std::abs(outer(idx(i, j, k))) > exccrit) sel.push_back(idx(i, j, k));
    std::vector<double> part(sel.size());
#pragma omp parallel for schedule(dynamic) num_threads(nthreads)
    for (long long s = 0; s < static_cast<long long>(sel.size()); ++s) {
      const Eigen::Index p = sel[static_cast<size_t>(s)];
      const int i = static_cast<int>(p % g.nx), j = static_cast<int>((p / g.nx) % g.ny), k = static_cast<int>(p / (static_cast<Eigen::Index>(g.nx) * g.ny));
      double t = 0;
      for (int kk = 0; kk < g.nz; ++kk) {
        const double z2 = (cz[static_cast<size_t>(k)] - cz[static_cast<size_t>(kk)]) * (cz[static_cast<size_t>(k)] - cz[static_cast<size_t>(kk)]);
        for (int jj = 0; jj < g.ny; ++jj) {
          const double y2 = (cy[static_cast<size_t>(j)] - cy[static_cast<size_t>(jj)]) * (cy[static_cast<size_t>(j)] - cy[static_cast<size_t>(jj)]);
          for (int ii = 0; ii < g.nx; ++ii) {
            const double x2 = (cx[static_cast<size_t>(i)] - cx[static_cast<size_t>(ii)]) * (cx[static_cast<size_t>(i)] - cx[static_cast<size_t>(ii)]);
            const double d = std::sqrt(x2 + y2 + z2);
            if (d == 0) continue;
            t = t + inner(idx(ii, jj, kk)) / d;
          }
        }
      }
      part[static_cast<size_t>(s)] = t;
    }
    double e = 0;
    for (size_t s = 0; s < sel.size(); ++s) e = e + outer(sel[s]) * part[s];
    e = e * dvol * dvol;
    o += " Calculation took up wall clock time" + fI(0, 10) + " s\n \n";
    o += coul ? " Coulomb integral (ii|jj): " + fmt_F(e, 12, 6) + " a.u.\n" : " Exchange integral (ij|ji):" + fmt_F(e, 12, 6) + " a.u.\n";
  }
  (void)n;
  return o;
}

std::string atomic_bond_dipoles(const Wavefunction& w, const std::vector<std::string>& actions, std::string* dipmat) {
  constexpr double b2a = kBohrToAngstrom;
  if (!w.basis)
    return " Error: No basis function information is provided in your input file! See Section 2.5 of Multiwfn manual for detail\n Press ENTER button to return\n";
  const auto D = detail::basis_dipole(w);  // Dbas (genDbas_curr)
  const Eigen::MatrixXd S = detail::basis_overlap(w), P = density_matrix(w, Spin::AlphaBeta);
  const int na = w.natoms();
  std::vector<int> bs(static_cast<size_t>(na), -1), be(static_cast<size_t>(na), -2);  // basstart/basend (0-based; -1 none)
  {
    int k = 0;
    for (const auto& sh : w.basis->shells) {
      if (bs[static_cast<size_t>(sh.center)] < 0) bs[static_cast<size_t>(sh.center)] = k;
      k += sh.size();
      be[static_cast<size_t>(sh.center)] = k - 1;
    }
  }
  auto line = [](double x, double y, double z) {
    return "  X=" + fmt_F(x, 12, 6) + "  Y=" + fmt_F(y, 12, 6) + "  Z=" + fmt_F(z, 12, 6) + "  Norm=" + fmt_F(std::sqrt(x * x + y * y + z * z), 12, 6) + "\n";
  };
  auto blk = [&](const Eigen::MatrixXd& M, int i0, int i1, int j0, int j1) {  // sum(Ptot(i0:i1,j0:j1)*M(i0:i1,j0:j1)), column-major
    double t = 0;
    for (int j = j0; j <= j1; ++j)
      for (int i = i0; i <= i1; ++i) t = t + P(i, j) * M(i, j);
    return t;
  };
  const int nb = w.basis->nbasis();
  std::string o = " Generating electric dipole moment integral matrix...\n";
  double nuc[3] = {0, 0, 0};
  for (int c = 0; c < 3; ++c)
    for (const auto& a : w.atoms) nuc[c] = nuc[c] + a.nuclear_charge * a.xyz_bohr[static_cast<size_t>(c)];
  double ele[3];
  for (int c = 0; c < 3; ++c) ele[c] = blk(D[static_cast<size_t>(c)], 0, nb - 1, 0, nb - 1);
  o += " Molecular nuclear dipole moment (a.u.):\n" + line(nuc[0], nuc[1], nuc[2]);
  o += " Molecular electron dipole moment (a.u.):\n" + line(ele[0], ele[1], ele[2]);
  o += " Molecular dipole moment (a.u.):\n" + line(nuc[0] + ele[0], nuc[1] + ele[1], nuc[2] + ele[2]);
  auto atom_report = [&](int ia, bool mulliken) {
    const Atom& a = w.atoms[static_cast<size_t>(ia)];
    o += " Result of atom" + fI(ia + 1, 8) + " (" + a2(a.symbol) + ")\n";
    double pop = 0, e[3] = {0, 0, 0};
    const int i0 = bs[static_cast<size_t>(ia)], i1 = be[static_cast<size_t>(ia)];
    if (!mulliken) {
      pop = blk(S, i0, i1, i0, i1);
      for (int c = 0; c < 3; ++c) e[c] = blk(D[static_cast<size_t>(c)], i0, i1, i0, i1);
    } else {
      for (int ja = 0; ja < na; ++ja) {
        if (bs[static_cast<size_t>(ja)] < 0) continue;
        const int j0 = bs[static_cast<size_t>(ja)], j1 = be[static_cast<size_t>(ja)];
        pop = pop + blk(S, i0, i1, j0, j1);
        for (int c = 0; c < 3; ++c) e[c] = e[c] + blk(D[static_cast<size_t>(c)], i0, i1, j0, j1);
      }
    }
    double ad[3], nd[3], td[3];
    for (int c = 0; c < 3; ++c) {
      ad[c] = e[c] + pop * a.xyz_bohr[static_cast<size_t>(c)];
      nd[c] = a.nuclear_charge * a.xyz_bohr[static_cast<size_t>(c)];
      td[c] = nd[c] + e[c];
    }
    o += (mulliken ? " Atomic Mulliken population number:" : " Atomic local population number:") + fmt_F(pop, 12, 6) + "\n";
    o += (mulliken ? " Atomic overall dipole moment (a.u.):\n" : " Atomic dipole moment (a.u.):\n") + line(ad[0], ad[1], ad[2]);
    o += " Contribution to system dipole moment due to nuclear charge (a.u.):\n" + line(nd[0], nd[1], nd[2]);
    o += " Contribution to system dipole moment due to electron (a.u.):\n" + line(e[0], e[1], e[2]);
    o += " Contribution to system dipole moment (a.u.):\n" + line(td[0], td[1], td[2]) + " \n";
  };
  std::vector<double> covr(200, 0.0);
  for (const auto& row : data_table("element_covr")) covr[static_cast<size_t>(row.at(0))] = row.at(1) / b2a;
  for (const std::string& act : actions) {
    o += " \n";
    const auto c = act.find(':');
    const std::string k = act.substr(0, c), v = c == std::string::npos ? "" : act.substr(c + 1);
    if (k == "1" || k == "3") {
      const int sel = std::stoi(v);
      if (sel > na) {
        o += " Atom index exceeded valid range! Input again\n";
        continue;
      }
      const int a0 = sel == -1 ? 0 : sel - 1, a1 = sel == -1 ? na - 1 : sel - 1;
      for (int ia = a0; ia <= a1; ++ia)
        if (bs[static_cast<size_t>(ia)] >= 0) atom_report(ia, k == "3");
    } else if (k == "2") {
      const bool all = v.find('b') != std::string::npos;
      int s1 = 0, s2 = 0;
      if (all) {
        o += " Notice that the bonds are determined according to distance criterion\n \n";
      } else {
        const auto cc = v.find(',');
        s1 = std::stoi(v.substr(0, cc));
        s2 = std::stoi(v.substr(cc + 1));
        if (s1 > na || s2 > na) {
          o += " Atom index exceeded valid range! Input again\n";
          continue;
        }
        if (s1 > s2) std::swap(s1, s2);
      }
      for (int ia = 0; ia < na; ++ia) {
        if (bs[static_cast<size_t>(ia)] < 0) continue;
        for (int ja = ia + 1; ja < na; ++ja) {
          if (bs[static_cast<size_t>(ja)] < 0) continue;
          const Atom &A = w.atoms[static_cast<size_t>(ia)], &B = w.atoms[static_cast<size_t>(ja)];
          const double dx = A.xyz_bohr[0] - B.xyz_bohr[0], dy = A.xyz_bohr[1] - B.xyz_bohr[1], dz = A.xyz_bohr[2] - B.xyz_bohr[2];
          const double d = std::sqrt(dx * dx + dy * dy + dz * dz);
          if (all) {
            if (d > (covr[static_cast<size_t>(A.Z)] + covr[static_cast<size_t>(B.Z)]) * 1.15) continue;
          } else if (ia + 1 != s1 || ja + 1 != s2) {
            continue;
          }
          const double cen[3] = {(A.xyz_bohr[0] + B.xyz_bohr[0]) / 2.0, (A.xyz_bohr[1] + B.xyz_bohr[1]) / 2.0, (A.xyz_bohr[2] + B.xyz_bohr[2]) / 2.0};
          o += " Result between atom" + fI(ia + 1, 7) + " (" + a2(A.symbol) + ")  and atom" + fI(ja + 1, 7) + " (" + a2(B.symbol) + "), distance:" + fmt_F(d * b2a, 10, 5) + " Ang\n";
          const int i0 = bs[static_cast<size_t>(ia)], i1 = be[static_cast<size_t>(ia)], j0 = bs[static_cast<size_t>(ja)], j1 = be[static_cast<size_t>(ja)];
          const double pop = 2 * blk(S, i0, i1, j0, j1);
          double t[3], bd[3];
          for (int cc = 0; cc < 3; ++cc) {
            t[cc] = 2 * blk(D[static_cast<size_t>(cc)], i0, i1, j0, j1);
            bd[cc] = t[cc] + pop * cen[cc];
          }
          o += " Bond population number (Overlap population):" + fmt_F(pop, 12, 6) + "\n";
          o += " Bond dipole moment (a.u.):\n" + line(bd[0], bd[1], bd[2]);
          o += " Contribution to system dipole moment (a.u.):\n" + line(t[0], t[1], t[2]) + " \n";
        }
      }
    } else if (k == "10") {
      if (dipmat)
        for (int cc = 0; cc < 3; ++cc) dipmat[cc] = showmat_1pe146_semi(P.cwiseProduct(D[static_cast<size_t>(cc)]));
      o += " X, Y and Z components of electron dipole moment matrix have been outputted to dipmatx, dipmaty and dipmatz.txt in current folder, respectively\n";
    } else {
      throw std::invalid_argument("--atm-bond-dip action: 1:ATOM, 2:I,J|2:b, 3:ATOM, 10");
    }
  }
  return o;
}

std::string multipole_moments(const Wavefunction& w) {
  constexpr double b2a = kBohrToAngstrom, au2debye = 2.5417462;
  std::string o;
  // m[0..2] dipole, [3..8] XX,YY,ZZ,XY,YZ,XZ, [9..18] XXX,YYY,ZZZ,YZZ,XZZ,XXZ,YYZ,XXY,XYY,XYZ,
  // [19..33] XXXX,YYYY,ZZZZ,XXXY,XXXZ,YYYX,YYYZ,ZZZX,ZZZY,XXYY,XXZZ,YYZZ,XXYZ,YYXZ,ZZXY
  double m[34] = {0};
  // the original multiplies the coordinates in the order the component is written (x*x*y*z*charge etc.)
  static const char* ord[31] = {"xx", "yy", "zz", "xy", "yz", "xz", "xxx", "yyy", "zzz", "yzz", "xzz", "xxz", "yyz", "xxy", "xyy", "xyz",
                                "xxxx", "yyyy", "zzzz", "xxxy", "xxxz", "yyyx", "yyyz", "zzzx", "zzzy", "xxyy", "xxzz", "yyzz", "xxyz", "yyxz", "zzxy"};
  auto nuc_add = [&](double* t) {
    for (const auto& a : w.atoms)
      for (int c = 0; c < 31; ++c) {
        double v = 1.0;
        bool first = true;
        for (const char* q = ord[c]; *q; ++q) {
          const double x = a.xyz_bohr[static_cast<size_t>(*q - 'x')];
          v = first ? x : v * x;
          first = false;
        }
        t[3 + c] = t[3 + c] + v * a.nuclear_charge;
      }
  };
  auto line3 = [](double x, double y, double z, int fw) { return fmt_F(x, fw, 6) + fmt_F(y, fw, 6) + fmt_F(z, fw, 6); };
  const bool charges = w.format == "chg";
  double ese[3] = {0, 0, 0};
  if (charges) {
    o += " Note: Wavefunction information is not available, the data will be evaluated based on atomic charges\n";
    double d[3] = {0, 0, 0};
    for (const auto& a : w.atoms)
      for (int c = 0; c < 3; ++c) d[c] = d[c] + a.xyz_bohr[static_cast<size_t>(c)] * a.nuclear_charge;
    o += " \n Dipole moment (a.u.): " + line3(d[0], d[1], d[2], 14) + "\n";
    o += " Dipole moment (Debye):" + line3(d[0] * au2debye, d[1] * au2debye, d[2] * au2debye, 14) + "\n";
    const double mag = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
    o += " Magnitude of dipole moment:" + fmt_F(mag, 14, 6) + " a.u." + fmt_F(mag * au2debye, 14, 6) + " Debye\n";
    nuc_add(m);
  } else {
    if (w.basis) {
      o += " Calculating electric dipole, quadruple, octopole and Hexadecapole moment integral matrix...\n";
      const auto M = detail::basis_multipoles(w);
      const Eigen::MatrixXd P = density_matrix(w, Spin::AlphaBeta);
      for (int c = 0; c < 34; ++c) {
        double t = 0;
        for (Eigen::Index j = 0; j < P.cols(); ++j)
          for (Eigen::Index i = 0; i < P.rows(); ++i) t = t + M[static_cast<size_t>(c)](i, j) * P(i, j);
        m[c] = t;
      }
    } else if (w.nprims() > 0) {
      o += " Calculating density matrix based on GTFs...\n";
      o += " Calculating electric dipole, quadruple, octopole and Hexadecapole moment integral matrix...\n";
      const int np = w.nprims();
      Eigen::MatrixXd P = Eigen::MatrixXd::Zero(np, np);
      for (int k = 0; k < w.nmo(); ++k) {
        const double oc = w.occ[static_cast<size_t>(k)];
        if (oc == 0) continue;
        P.noalias() += oc * w.gtf.coef.row(k).transpose() * w.gtf.coef.row(k);
      }
      std::vector<double> acc(34, 0.0);
#pragma omp parallel
      {
        std::vector<double> loc(34, 0.0);
        double D[3], Q[6], Oc[10], H[15];
#pragma omp for schedule(dynamic)
        for (int i = 0; i < np; ++i)
          for (int j = i; j < np; ++j) {
            detail::gtf_multipole(w, i, j, D, Q, Oc, H);
            const double f = (i == j ? 1.0 : 2.0) * P(i, j);
            for (int c = 0; c < 3; ++c) loc[static_cast<size_t>(c)] += f * D[c];
            for (int c = 0; c < 6; ++c) loc[static_cast<size_t>(3 + c)] += f * Q[c];
            for (int c = 0; c < 10; ++c) loc[static_cast<size_t>(9 + c)] += f * Oc[c];
            for (int c = 0; c < 15; ++c) loc[static_cast<size_t>(19 + c)] += f * H[c];
          }
#pragma omp critical
        for (int c = 0; c < 34; ++c) acc[static_cast<size_t>(c)] += loc[static_cast<size_t>(c)];
      }
      for (int c = 0; c < 34; ++c) m[c] = acc[static_cast<size_t>(c)];
    } else {
      return " Error: The current input file contain neither wavefunction information nor atomic charges, this function cannot be used!\n Press ENTER button to return\n";
    }
    for (int c = 0; c < 3; ++c) ese[c] = -m[3 + c];
    double nd[3] = {0, 0, 0}, sq = 0;
    for (const auto& a : w.atoms) {
      for (int c = 0; c < 3; ++c) nd[c] = nd[c] + a.xyz_bohr[static_cast<size_t>(c)] * a.nuclear_charge;
      sq += a.nuclear_charge;
    }
    nuc_add(m);
    const double ne = w.n_electrons();
    o += " \n X, Y, Z of center of positive charges (nuclear charges) in Angstrom\n" + line3(nd[0] / sq * b2a, nd[1] / sq * b2a, nd[2] / sq * b2a, 12) + "\n";
    o += " X, Y, Z of center of negative charges (electronic charges) in Angstrom\n" + line3(-m[0] / ne * b2a, -m[1] / ne * b2a, -m[2] / ne * b2a, 12) + "\n";
    o += " \n Dipole moment from nuclear charges (a.u.): " + fmt_F(nd[0], 11, 6) + fmt_F(nd[1], 11, 6) + fmt_F(nd[2], 11, 6) + "\n";
    o += " Dipole moment from electrons (a.u.):       " + fmt_F(m[0], 11, 6) + fmt_F(m[1], 11, 6) + fmt_F(m[2], 11, 6) + "\n";
    for (int c = 0; c < 3; ++c) m[c] = m[c] + nd[c];
    o += " \n Dipole moment (a.u.): " + line3(m[0], m[1], m[2], 14) + "\n";
    o += " Dipole moment (Debye):" + line3(m[0] * au2debye, m[1] * au2debye, m[2] * au2debye, 14) + "\n";
    const double mag = std::sqrt(m[0] * m[0] + m[1] * m[1] + m[2] * m[2]);
    o += " Magnitude of dipole moment:" + fmt_F(mag, 14, 6) + " a.u." + fmt_F(mag * au2debye, 14, 6) + " Debye\n";
  }
  const double xx = m[3], yy = m[4], zz = m[5], xy = m[6], yz = m[7], xz = m[8];
  const double xxx = m[9], yyy = m[10], zzz = m[11], yzz = m[12], xzz = m[13], xxz = m[14], yyz = m[15], xxy = m[16], xyy = m[17], xyz = m[18];
  const double rr = xx + yy + zz, rrx = xxx + xyy + xzz, rry = xxy + yyy + yzz, rrz = xxz + yyz + zzz;
  auto q3 = [](const char* a, double x, const char* b, double y, const char* c, double z) {
    return std::string(" ") + a + "=" + fmt_F(x, 12, 6) + "  " + b + "=" + fmt_F(y, 12, 6) + "  " + c + "=" + fmt_F(z, 12, 6) + "\n";
  };
  o += " \n Note: All units given below are in a.u.\n \n Quadrupole moments (Standard Cartesian form):\n";
  o += q3("XX", xx, "XY", xy, "XZ", xz) + q3("YX", xy, "YY", yy, "YZ", yz) + q3("ZX", xz, "ZY", yz, "ZZ", zz);
  o += " Quadrupole moments (Traceless Cartesian form):\n";
  const double QXX = (3 * xx - rr) / 2, QYY = (3 * yy - rr) / 2, QZZ = (3 * zz - rr) / 2, QXY = 3 * xy / 2, QXZ = 3 * xz / 2, QYZ = 3 * yz / 2;
  o += q3("XX", QXX, "XY", QXY, "XZ", QXZ) + q3("YX", QXY, "YY", QYY, "YZ", QYZ) + q3("ZX", QXZ, "ZY", QYZ, "ZZ", QZZ);
  o += " Magnitude of the traceless quadrupole moment tensor:" + fmt_F(std::sqrt(2.0 / 3.0 * (QXX * QXX + QYY * QYY + QZZ * QZZ)), 12, 6) + "\n";
  const double R20 = (3 * zz - rr) / 2.0, R2n1 = std::sqrt(3.0) * yz, R2p1 = std::sqrt(3.0) * xz, R2n2 = std::sqrt(3.0) * xy,
               R2p2 = std::sqrt(3.0) / 2.0 * (xx - yy);
  o += " Quadrupole moments (Spherical harmonic form):\n";
  o += " Q_2,0 =" + fmt_F(R20, 11, 6) + "   Q_2,-1=" + fmt_F(R2n1, 11, 6) + "   Q_2,1=" + fmt_F(R2p1, 11, 6) + "\n";
  o += " Q_2,-2=" + fmt_F(R2n2, 11, 6) + "   Q_2,2 =" + fmt_F(R2p2, 11, 6) + "\n";
  o += " Magnitude: |Q_2|=" + fmt_F(std::sqrt(R20 * R20 + R2n1 * R2n1 + R2p1 * R2p1 + R2n2 * R2n2 + R2p2 * R2p2), 12, 6) + "\n";
  const double R30 = (5 * zzz - 3 * rrz) / 2.0, R3n1 = std::sqrt(3.0 / 8.0) * (5 * yzz - rry), R3p1 = std::sqrt(3.0 / 8.0) * (5 * xzz - rrx),
               R3n2 = std::sqrt(15.0) * xyz, R3p2 = std::sqrt(15.0) * (xxz - yyz) / 2.0, R3n3 = std::sqrt(5.0 / 8.0) * (3 * xxy - yyy),
               R3p3 = std::sqrt(5.0 / 8.0) * (xxx - 3 * xyy);
  auto f104 = [](double v) { return fmt_F(v, 10, 4); };
  o += " \n Octopole moments (Cartesian form):\n";
  o += " XXX=" + f104(xxx) + "  YYY=" + f104(yyy) + "  ZZZ=" + f104(zzz) + "  XYY=" + f104(xyy) + "  XXY=" + f104(xxy) + "\n";
  o += " XXZ=" + f104(xxz) + "  XZZ=" + f104(xzz) + "  YZZ=" + f104(yzz) + "  YYZ=" + f104(yyz) + "  XYZ=" + f104(xyz) + "\n";
  o += " Octopole moments (Spherical harmonic form):\n";
  o += " Q_3,0 =" + fmt_F(R30, 11, 4) + "  Q_3,-1=" + fmt_F(R3n1, 11, 4) + "  Q_3,1 =" + fmt_F(R3p1, 11, 4) + "\n";
  o += " Q_3,-2=" + fmt_F(R3n2, 11, 4) + "  Q_3,2 =" + fmt_F(R3p2, 11, 4) + "  Q_3,-3=" + fmt_F(R3n3, 11, 4) + "  Q_3,3 =" + fmt_F(R3p3, 11, 4) + "\n";
  o += " Magnitude: |Q_3|=" +
       fmt_F(std::sqrt(R30 * R30 + R3n1 * R3n1 + R3p1 * R3p1 + R3n2 * R3n2 + R3p2 * R3p2 + R3n3 * R3n3 + R3p3 * R3p3), 12, 4) + "\n";
  static const char* hn[15] = {"XXXX", "YYYY", "ZZZZ", "XXXY", "XXXZ", "YYYX", "YYYZ", "ZZZX", "ZZZY", "XXYY", "XXZZ", "YYZZ", "XXYZ", "YYXZ", "ZZXY"};
  o += " \n Hexadecapole moments:\n";
  for (int r = 0; r < 5; ++r) {
    o += " ";
    for (int c = 0; c < 3; ++c) o += std::string(c ? "  " : "") + hn[3 * r + c] + "=" + fmt_F(m[19 + 3 * r + c], 16, 4);
    o += "\n";
  }
  if (w.nprims() > 0 && !charges) {
    o += " \n Electronic spatial extent <r^2>:" + fmt_F(ese[0] + ese[1] + ese[2], 16, 6) + "\n";
    o += " Components of <r^2>:  X=" + fmt_F(ese[0], 15, 6) + "  Y=" + fmt_F(ese[1], 15, 6) + "  Z=" + fmt_F(ese[2], 15, 6) + "\n";
  }
  return o;
}

std::string wfn_orbitals_as_basis(Wavefunction& w, bool lowdin) {
  if (!w.basis) return " Error: The input file must contain basis function information!\n Press ENTER button to return\n";
  const int nb = w.basis->nbasis();
  std::string o = " Please wait...\n";
  Eigen::MatrixXd C = Eigen::MatrixXd::Identity(nb, nb);
  if (lowdin) {
    // Loewdin orthogonalized basis functions: S^-1/2. (The original applies symmortho, i.e. S^1/2, and also sets Sbas
    // to the identity and transforms Ptot in memory; fixed, see ledger README.)
    const Eigen::MatrixXd S = detail::basis_overlap(w);
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(S);
    C = es.eigenvectors() * es.eigenvalues().array().sqrt().inverse().matrix().asDiagonal() * es.eigenvectors().transpose();
  }
  w.basis_coef.topRows(nb) = C.transpose();  // CObasa = C (columns = orbitals); beta orbitals unchanged
  detail::regenerate_gtf_coef(w);
  if (w.kind == WfnKind::RestrictedSD || w.kind == WfnKind::RestrictedOpenShell || w.kind == WfnKind::RestrictedMC)
    o += " Done! Now each orbital corresponds to a basis function, index of orbitals is identical to index of basis functions\n";
  else
    o += " Done! Now each alpha orbital corresponds to a basis function, index of alpha orbitals is identical to index of basis functions\n";
  return o;
}

std::string orbital_fragment_nuclear_attraction(const Wavefunction& w, int iorb, const std::vector<int>& atoms, int nthreads) {
  constexpr double au2kJ = 2625.5;
  const int radpot = 75, sphpot = 434;  // settings.ini (no iautointgrid adjustment here)
  std::string o = fI(static_cast<long long>(atoms.size()), 6) + " atoms are selected\n\n";
  o += " Radial points:" + fI(radpot, 5) + "    Angular points:" + fI(sphpot, 5) + "   Total:" + fI(radpot * sphpot, 10) + " per center\n";
  const MolecularGrid g = becke_grid(w, radpot, sphpot, 10.0, nthreads);
  FuncParams pf;
  pf.orbital = iorb - 1;
  EvalOptions eo;
  eo.nthreads = nthreads;
  const Eigen::VectorXd phi = evaluate(w, Func::OrbitalValue, g.pts, pf, eo);
  double iv = 0, ivold = 0;
  size_t p = 0;
  for (int ia = 0; ia < w.natoms(); ++ia) {
    o += " Processing center" + fI(ia + 1, 6) + "(" + a2(w.atoms[static_cast<size_t>(ia)].symbol) + ")   /" + fI(w.natoms(), 6) + "\n";
    for (; p < g.pts.size() && g.atom[p] == ia; ++p) {
      const Vec3& r = g.pts[p];
      double pot = 0;
      for (int ja : atoms) {
        const Atom& b = w.atoms[static_cast<size_t>(ja - 1)];
        pot = pot + b.nuclear_charge / std::sqrt((r[0] - b.xyz_bohr[0]) * (r[0] - b.xyz_bohr[0]) + (r[1] - b.xyz_bohr[1]) * (r[1] - b.xyz_bohr[1]) +
                                                 (r[2] - b.xyz_bohr[2]) * (r[2] - b.xyz_bohr[2]));
      }
      const double v = phi[static_cast<Eigen::Index>(p)];
      const double f = -pot * (v * v);
      iv = iv + f * g.w_grid[p] * g.w_becke[p];
    }
    o += " Accumulated value:" + fmt_F(iv, 20, 10) + "  Current center:" + fmt_F(iv - ivold, 20, 10) + "\n";
    ivold = iv;
  }
  o += " Final result:" + fmt_F(iv, 14, 6) + " Hartree  " + fmt_F(iv * au2kJ, 14, 3) + " kJ/mol\n";
  return o;
}

std::string wfn_swap_occupations_energies(Wavefunction& w) {
  for (int k = 0; k < w.nmo(); ++k) std::swap(w.occ[static_cast<size_t>(k)], w.energy[static_cast<size_t>(k)]);
  std::string o = " Done!\n";
  if (w.basis) o += " Updating density matrix...\n Density matrix has been updated\n";
  return o;
}

std::string edf_information(const Wavefunction& w) {
  if (w.edf.empty()) return " EDF field was not loaded\n";
  int ne = 0;
  for (int n : w.edf_core_electrons) ne += n;
  std::string o = " The number of inner-core electrons represented by EDFs:" + fI(ne, 6) + "\n";
  o += " Information of EDF primitives:\n Column 1: Index\n Column 2: Atom\n Column 3: Function type\n Column 4: Exponent\n Column 5: Coefficient\n";
  for (size_t k = 0; k < w.edf.size(); ++k)
    // type: the EDF library sets b_EDF%type = 0 (fileIO.f90:4101); .wfx EDFs are read as S (1)
    o += fI(static_cast<long long>(k + 1), 6) + fI(w.edf[k].center + 1, 6) + fI(w.edf_source == "wfx" ? 1 : 0, 6) + fmt_F(w.edf[k].exp, 20, 8) +
         fmt_F(w.edf[k].coef, 20, 8) + "\n";
  return o;
}

std::string wfn_sanity(const Wavefunction& w, int itype) {
  if (!w.basis) itype = 1;
  std::string o;
  double dev = 0, devint = 0;
  auto rep = [&](int k, double occ, double v) {
    o += " Orbital" + fI(k, 7) + "   Occ:" + fmt_F(occ, 10, 6) + "   Value:" + fmt_F(v, 16, 10) + "\n";
    dev = std::max(dev, std::abs(v - 1));
    devint = std::max(devint, std::abs(v - std::nearbyint(v)));
  };
  if (itype == 1) {
    if (w.cell.dims != 0) return " Error: This function is only available for non-periodic case\n Press ENTER button to return\n";
    const int np = w.nprims();
    Eigen::MatrixXd S(np, np);
    for (int i = 0; i < np; ++i)
      for (int j = i; j < np; ++j) S(i, j) = S(j, i) = detail::gtf_overlap(w, i, j);
    for (int k = 0; k < w.nmo(); ++k) {
      double t = 0;
      for (int i = 0; i < np; ++i) {
        const double ci = w.gtf.coef(k, i);
        double t2 = 0;
        for (int j = i + 1; j < np; ++j) t2 = t2 + w.gtf.coef(k, j) * S(i, j);
        t = t + (ci * ci * S(i, i) + 2 * ci * t2);
      }
      rep(k + 1, w.occ[static_cast<size_t>(k)], t);
    }
  } else if (itype == 2) {
    const int nb = w.basis->nbasis();
    const Eigen::MatrixXd S = detail::basis_overlap(w);
    if (w.kind == WfnKind::UnrestrictedSD || w.kind == WfnKind::UnrestrictedMC) o += " Note: The check is only conducted to alpha orbitals\n";
    for (int k = 0; k < nb; ++k) {
      if (w.basis_coef.row(k).isZero(0)) continue;
      double t = 0;
      for (int i = 0; i < nb; ++i) {
        const double ci = w.basis_coef(k, i);
        double t2 = 0;
        for (int j = i + 1; j < nb; ++j) t2 = t2 + w.basis_coef(k, j) * S(i, j);
        t = t + (ci * ci * S(i, i) + 2 * ci * t2);
      }
      rep(k + 1, w.occ[static_cast<size_t>(k)], t);
    }
  } else {
    const Eigen::MatrixXd S = detail::basis_overlap(w);
    auto tr = [&](const Eigen::MatrixXd& P) {
      double t = 0;
      for (Eigen::Index j = 0; j < P.cols(); ++j)
        for (Eigen::Index i = 0; i < P.rows(); ++i) t = t + P(i, j) * S(i, j);
      return t;
    };
    o += " Trace of density matrix multiplied by overlap matrix:" + fmt_F(tr(density_matrix(w, Spin::AlphaBeta)), 14, 6) + "\n";
    o += " Expected number of electrons:" + fI(std::lround(w.n_electrons()), 10) + "\n";
    if (w.kind == WfnKind::UnrestrictedSD) {
      o += " Trace of alpha density matrix multiplied by overlap matrix:" + fmt_F(tr(density_matrix(w, Spin::Alpha)), 14, 6) + "\n";
      o += " Expected number of alpha electrons:" + fI(std::lround(w.n_alpha()), 10) + "\n";
      o += " Trace of beta density matrix multiplied by overlap matrix: " + fmt_F(tr(density_matrix(w, Spin::Beta)), 14, 6) + "\n";
      o += " Expected number of beta electrons: " + fI(std::lround(w.n_beta()), 10) + "\n";
    }
    return o + " \n Press ENTER button to continue\n";
  }
  o += " Maximum deviation to 1:" + fmt_F(dev, 16, 10) + "\n";
  o += " Maximum deviation to integer:" + fmt_F(devint, 16, 10) + "\n";
  return o + " \n Press ENTER button to continue\n";
}

std::string promolecular_wavefunction(Wavefunction& w, const std::string& atomwfn_dir, bool replace) {
  const int na = w.natoms();
  std::string o = " All atom .wfn files needed have already presented in \"atomwfn\" folder, we will not calculate them\n";
  std::vector<Wavefunction> at;
  for (int i = 0; i < na; ++i) {
    const std::string path = atomwfn_dir + "/" + a2(w.atoms[static_cast<size_t>(i)].symbol) + ".wfn";
    Wavefunction a;
    try {
      a = read_wavefunction(path);
    } catch (const std::exception& e) {
      throw Unsupported("atomic wavefunction " + path + " is missing (the original would invoke Gaussian to calculate it)");
    }
    // setpromol moves the atom and writes it with outwfn (coordinates f12.8), then reads that file back
    for (int c = 0; c < 3; ++c)
      a.atoms[0].xyz_bohr[static_cast<size_t>(c)] = std::strtod(fmt_F(w.atoms[static_cast<size_t>(i)].xyz_bohr[static_cast<size_t>(c)], 12, 8).c_str(), nullptr);
    at.push_back(std::move(a));
  }
  int np = 0, nmo = 0;
  for (const auto& a : at) np += a.nprims(), nmo += a.nmo();
  const int np_org = w.nprims();
  if (np_org != 0 && np != np_org) {  // (the original's message says "must be different" but requires equal GTF counts)
    o += " \n Error: The basis set used for calculating atoms must be different to that originally used for calculating molecule!\n";
    o += " Number of GTFs of promolecular wavefunction:" + fI(np, 10) + "\n";
    o += " Number of GTFs of original wavefunction:    " + fI(np_org, 10) + "\n This situation is not supported. Press ENTER button to exit\n";
    return o;
  }
  PrimitiveExpansion g;
  g.prims.reserve(static_cast<size_t>(np));
  g.coef = Eigen::MatrixXd::Zero(nmo, np);
  std::vector<double> occ, ene;
  std::vector<Spin> sp;
  int ig = 0, im = 0;
  for (int i = 0; i < na; ++i) {
    const Wavefunction& a = at[static_cast<size_t>(i)];
    for (Primitive p : a.gtf.prims) {
      p.center = i;
      g.prims.push_back(p);
    }
    g.coef.block(im, ig, a.nmo(), a.nprims()) = a.gtf.coef;
    occ.insert(occ.end(), a.occ.begin(), a.occ.end());
    ene.insert(ene.end(), a.energy.begin(), a.energy.end());
    sp.insert(sp.end(), a.spin.begin(), a.spin.end());
    ig += a.nprims();
    im += a.nmo();
  }
  o += " \n Done! Promolecular wavefunction information has been successfully generated in memory!\n";
  if (replace) {
    if (np_org == 0) w.gtf.prims = g.prims;  // otherwise the molecule's GTFs are kept (as the original)
    w.gtf.coef = g.coef;
    w.occ = occ;
    w.energy = ene;
    w.spin = sp;
    o += " Done! The analysis you performed later will correspond to promolecular case. You can also use option 0 in main function 6 to export the promolecular wavefunction as a .wfn file\n";
  }
  return o;
}

}  // namespace openmtf

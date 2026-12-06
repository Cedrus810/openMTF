// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#include "openmtf/cda.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>

#include <Eigen/Dense>

#include "showmat.hpp"
#include "fortran_fmt.hpp"
#include "krout.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/errors.hpp"
#include "openmtf/integrals.hpp"
#include "openmtf/io.hpp"

namespace openmtf {

namespace {

using detail::fmt_F;

constexpr double kAu2eV = 27.2113838;  // define.f90 au2eV

std::string fI(long long v, int w) {
  return detail::fmt_I(v, w);
}

/// showmatgau(mat, label, 0, "f14.8"): full matrix in frames of 5 columns; an empty label prints no label line
std::string showmat_f148(const Eigen::MatrixXd& m, const std::string& label) {
  return detail::showmatgau(m, label, 0, "f14.8");
}

struct Part {  // one file (complex = 0, fragments 1..n): Multiwfn natmCDA, nmoCDA, naelecCDA, ..., cobasCDA
  int natm = 0, nmo = 0, na = 0, nb = 0;
  bool opsh = false, natorb = false, ro = false;
  std::vector<int> Z;
  std::vector<std::array<double, 3>> xyz;
  Eigen::VectorXd occ, occb, ene, eneb;  // length nmo
  Eigen::MatrixXd c, cb;                 // nbasis(file) x nmo (CObasa / CObasb)
};

}  // namespace

std::string cda_session(const std::string& complex_path, const std::vector<std::string>& frag_paths, const std::vector<std::string>& actions,
                        std::map<std::string, std::string>* files) {
  const int nfrag = static_cast<int>(frag_paths.size());
  if (nfrag < 2) throw std::invalid_argument("cda: at least two fragments are needed");
  std::string o;
  o += " Citation of generalized CDA method used in Multiwfn and original CDA method\n";
  o += " GCDA: Meng Xiao, Tian Lu, Generalized Charge Decomposition Analysis (GCDA) Method, J. Adv. Phys. Chem., 4, 111-124 (2015), "
       "http://dx.doi.org/10.12677/JAPC.2015.44013\n";
  o += " CDA: Stefan Dapprich, Gernot Frenking, J. Phys. Chem., 99, 9352-9362 (1995)\n \n";
  o += " How many fragments do you want to define?  e.g. 2\n";

  std::vector<Wavefunction> wf;
  std::vector<Part> P(static_cast<size_t>(nfrag + 1));
  Eigen::MatrixXd S;
  int nbasis = 0;
  // ---- basic information
  for (int f = 0; f <= nfrag; ++f) {
    if (f == 0) {
      o += " Loading basic information of complex... Please wait\n";
    } else {
      o += "\n Input .mwfn/.fch/.molden/.gms file of fragment" + fI(f, 4) + "\n e.g. C:\\mol\\CO.fch\n";
      o += " Loading basic information of this fragment... Please wait\n";
    }
    wf.push_back(read_wavefunction(f == 0 ? complex_path : frag_paths[static_cast<size_t>(f - 1)]));
    const Wavefunction& w = wf.back();
    if (!w.basis) throw Unsupported("cda: " + (f == 0 ? complex_path : frag_paths[static_cast<size_t>(f - 1)]) +
                                    " has no basis functions (the Gaussian-output mode is not implemented)");
    Part& p = P[static_cast<size_t>(f)];
    const int nb = w.basis->nbasis();
    p.natm = w.natoms();
    p.nmo = nb;
    p.na = static_cast<int>(std::lround(w.n_alpha()));
    p.nb = static_cast<int>(std::lround(w.n_beta()));
    for (const Atom& a : w.atoms) p.Z.push_back(a.Z), p.xyz.push_back(a.xyz_bohr);
    o += " Alpha electrons:" + fI(p.na, 7) + "     Beta electrons:" + fI(p.nb, 7) + "     Multiplicity:" + fI(p.na - p.nb + 1, 3) + "\n";
    if (f == 0) {
      S = overlap(*w.basis, w.atoms);
      nbasis = nb;
    }
    p.opsh = w.kind == WfnKind::UnrestrictedSD || w.kind == WfnKind::UnrestrictedMC;
    p.natorb = w.kind == WfnKind::RestrictedMC || w.kind == WfnKind::UnrestrictedMC;
    p.ro = w.kind == WfnKind::RestrictedOpenShell;
    if (w.nmo() != (p.opsh ? 2 * nb : nb)) throw Unsupported("cda: the number of orbitals differs from the number of basis functions (linear dependence)");
    if (f == 0) {
      o += " The number of atoms in complex:" + fI(p.natm, 10) + "\n";
      o += " The number of basis functions in complex:" + fI(p.nmo, 10) + "\n";
    } else {
      o += " The number of basis functions in this fragment:" + fI(p.nmo, 10) + "\n";
      o += " The number of atoms in this fragment:" + fI(p.natm, 10) + "\n";
    }
  }
  // ---- sanity checks
  int nat_sum = 0, nb_sum = 0;
  for (int f = 1; f <= nfrag; ++f) nat_sum += P[static_cast<size_t>(f)].natm, nb_sum += P[static_cast<size_t>(f)].nmo;
  if (nat_sum != P[0].natm) {
    o += " \n Error: The sum of the number of atoms in the fragments is not identical to complex!\n Press ENTER button to exit\n";
    return o;
  }
  {
    int k = 0;
    for (int f = 1; f <= nfrag; ++f)
      for (int i = 0; i < P[static_cast<size_t>(f)].natm; ++i, ++k)
        if (P[static_cast<size_t>(f)].Z[static_cast<size_t>(i)] != P[0].Z[static_cast<size_t>(k)]) {
          o += "\n Error: The sequence of the atoms in the fragments is not consistent with that in complex, the result will be meaningless! Possible reasons:\n"
               " 1 The fragment coordinates were not directly extracted from complex coordinate\n"
               " 2 The loading sequence of the fragments is not identical to occurrence sequence of the fragments in complex\n"
               " Press ENTER button to exit\n";
          return o;
        }
    double devmax = 0;  // all atoms of every fragment (the original skips the atoms of fragments 2, 3, ...)
    k = 0;
    for (int f = 1; f <= nfrag; ++f)
      for (int i = 0; i < P[static_cast<size_t>(f)].natm; ++i, ++k) {
        const auto& a = P[0].xyz[static_cast<size_t>(k)];
        const auto& b = P[static_cast<size_t>(f)].xyz[static_cast<size_t>(i)];
        devmax = std::max(devmax, std::sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2])));
      }
    if (devmax > 0.01) {
      o += "\n Maximum deviation of atomic coordinate between fragment and complex:" + fmt_F(devmax * kBohrToAngstrom, 10, 3) + " Angstrom\n";
      o += "\n Warning: The coordinate of the fragments deviates from the complex distinctly! The result may be fully meaningless. Please check "
           "input files of your quantum chemistry code to make the coordinate of the fragments fully consistent with the complex. If you are a "
           "Gaussian user, please do not forget to add \"nosymm\" to avoid automatically translating and rotating the system to standard orientation\n"
           " Press ENTER button to continue\n";
    }
  }
  if (nb_sum != P[0].nmo) {
    o += "\n Error: The sum of the number of basis functions in all fragments is inconsistent with complex! Please carefully check the basis set "
         "you used in each calculation\n Press ENTER button to exit\n";
    return o;
  }
  bool opshCDA = false, natorbCDA = false, anyRO = false;
  for (const Part& p : P) opshCDA = opshCDA || p.opsh, natorbCDA = natorbCDA || p.natorb, anyRO = anyRO || p.ro;
  // ---- orbitals
  size_t ia = 0;
  for (int f = 0; f <= nfrag; ++f) {
    o += f == 0 ? "\n Loading orbitals information for complex...\n" : "\n Loading orbitals information for fragment" + fI(f, 4) + "...\n";
    const Wavefunction& w = wf[static_cast<size_t>(f)];
    Part& p = P[static_cast<size_t>(f)];
    const int n = p.nmo;
    Eigen::Map<const Eigen::VectorXd> occ(w.occ.data(), static_cast<Eigen::Index>(w.occ.size()));
    Eigen::Map<const Eigen::VectorXd> ene(w.energy.data(), static_cast<Eigen::Index>(w.energy.size()));
    p.c = w.basis_coef.topRows(n).transpose();
    p.occ = occ.head(n);
    p.ene = ene.head(n) * kAu2eV;
    if (!p.opsh) {
      if (opshCDA) {
        p.occ /= 2.0;
        p.occb = p.occ, p.eneb = p.ene, p.cb = p.c;
      }
    } else {
      o += f == 0 ? " Note: The complex is an open-shell system\n" : " Note: This fragment is an open-shell system\n";
      p.cb = w.basis_coef.middleRows(n, n).transpose();
      p.eneb = ene.segment(n, n) * kAu2eV;
      p.occb = occ.segment(n, n);
      o += f == 0 ? " Flip electron spin of complex? (y/n)\n" : " Flip electron spin of fragment" + fI(f, 4) + "? (y/n)\n";
      std::string yn = "n";
      if (ia < actions.size() && actions[ia].rfind("flip=", 0) == 0) yn = actions[ia++].substr(5);
      if (yn == "y" || yn == "Y") {
        std::swap(p.na, p.nb);
        std::swap(p.occ, p.occb);
        std::swap(p.ene, p.eneb);
        std::swap(p.c, p.cb);
      }
    }
    if (f == nfrag) o += "\n Reloading " + complex_path + "\n";
  }
  while (ia < actions.size() && actions[ia].rfind("flip=", 0) == 0) ++ia;  // answers for closed-shell files are not asked
  if (!anyRO) {
    int sa = 0, sb = 0;
    for (int f = 1; f <= nfrag; ++f) sa += P[static_cast<size_t>(f)].na, sb += P[static_cast<size_t>(f)].nb;
    if (sa != P[0].na || sb != P[0].nb) {
      o += "\n Error: The sum of the number of alpha (beta) electrons of all fragments is unequal to the number of alpha (beta) electrons of the "
           "complex! Please check if electron spin flipping option was incorrectly set\n";
      return o;
    }
  }
  o += " \n Calculating, please wait...\n";
  // ---- FO overlap, coFO, compositions
  std::vector<int> fo0(static_cast<size_t>(nfrag + 1), 0);  // first FO (0-based) of fragment f
  for (int f = 2; f <= nfrag; ++f) fo0[static_cast<size_t>(f)] = fo0[static_cast<size_t>(f - 1)] + P[static_cast<size_t>(f - 1)].nmo;
  const int nmo = nbasis;
  Eigen::MatrixXd Sblk = S;
  auto build = [&](bool beta, Eigen::MatrixXd& FOovlp, Eigen::MatrixXd& coFO) {
    Eigen::MatrixXd T = Eigen::MatrixXd::Zero(nbasis, nbasis);
    for (int f = 1; f <= nfrag; ++f) {
      const Part& p = P[static_cast<size_t>(f)];
      T.block(fo0[static_cast<size_t>(f)], fo0[static_cast<size_t>(f)], p.nmo, p.nmo) = beta ? p.cb : p.c;
    }
    FOovlp = T.transpose() * (Sblk * T);
    for (int i = 0; i < nbasis; ++i) FOovlp(i, i) = 1;
    coFO = detail::invmat_krout(T) * (beta ? P[0].cb : P[0].c);
  };
  for (int f = 1; f <= nfrag; ++f)
    Sblk.block(fo0[static_cast<size_t>(f)], fo0[static_cast<size_t>(f)], P[static_cast<size_t>(f)].nmo, P[static_cast<size_t>(f)].nmo).setZero();
  Eigen::MatrixXd FOovlp, coFO, FOovlpb, coFOb;
  o += " Calculating overlap integral matrix between fragment orbitals\n";
  o += " Calculating coefficient matrix of complex orbitals in fragment orbital basis\n";
  build(false, FOovlp, coFO);
  if (opshCDA) build(true, FOovlpb, coFOb);
  o += " Calculating composition of complex orbitals...\n";
  o += " Note: Mulliken method is used. The method can be chosen by \"iCDAcomp\" parameter in settings.ini\n";  // iCDAcomp = 1
  auto mulliken = [&](const Eigen::MatrixXd& c, const Eigen::MatrixXd& ov) {
    Eigen::MatrixXd comp(nmo, nmo);
    for (int imo = 0; imo < nmo; ++imo)
      for (int i = 0; i < nmo; ++i) {
        double t = 0;
        for (int j = 0; j < nmo; ++j) t = t + c(j, imo) * ov(i, j);
        comp(i, imo) = c(i, imo) * t;
      }
    return comp;
  };
  const Eigen::MatrixXd FOcomp = mulliken(coFO, FOovlp);
  const Eigen::MatrixXd FOcompb = opshCDA ? mulliken(coFOb, FOovlpb) : Eigen::MatrixXd();
  const double compthresCDA = 1.0;  // settings.ini
  // ---- post-processing
  double outthres = 0;
  bool tofile = false;
  std::string cdatxt;
  auto range_lines = [&]() {
    std::string s;
    for (int f = 1; f <= nfrag; ++f)
      s += " FO from" + fI(fo0[static_cast<size_t>(f)] + 1, 7) + " to" + fI(fo0[static_cast<size_t>(f)] + P[static_cast<size_t>(f)].nmo, 7) +
           " correspond to the orbitals of fragment" + fI(f, 3) + "\n";
    return s;
  };
  bool single_det = true;
  for (int i = 0; i < nmo; ++i)
    if (P[0].occ[i] - std::nearbyint(P[0].occ[i]) != 0) single_det = false;
  auto cda = [&](int isel, int ifr, int jfr) {
    std::string& out = tofile ? cdatxt : o;
    if (tofile) cdatxt.clear();
    const double refocc = opshCDA ? 1.0 : 2.0;
    out += " Note: Only complex orbitals with contribution to d/b/r term larger than" + fmt_F(outthres, 8, 5) + " will be shown\n \n";
    out += "    ============= Charge decomposition analysis (CDA) result =============\n";
    out += " d = The number of electrons donated from fragment" + fI(ifr, 3) + " to fragment" + fI(jfr, 3) + "\n";
    out += " b = The number of electrons back donated from fragment" + fI(jfr, 3) + " to fragment" + fI(ifr, 3) + "\n";
    out += " r = The number of electrons involved in repulsive polarization\n";
    const Part &A = P[static_cast<size_t>(ifr)], &B = P[static_cast<size_t>(jfr)];
    const int a0 = fo0[static_cast<size_t>(ifr)], b0 = fo0[static_cast<size_t>(jfr)];
    std::array<double, 4> tot{};  // d, b, d-b, r over both spins
    for (int sp = 0; sp < (opshCDA ? 2 : 1); ++sp) {
      const bool be = sp == 1;
      const Eigen::VectorXd &oc = be ? P[0].occb : P[0].occ, &oa = be ? A.occb : A.occ, &ob = be ? B.occb : B.occ;
      const Eigen::MatrixXd &c = be ? coFOb : coFO, &ov = be ? FOovlpb : FOovlp;
      if (opshCDA) out += std::string("\n                     **** Result for ") + (be ? "beta" : "alpha") + " electrons ****\n";
      Eigen::VectorXd d = Eigen::VectorXd::Zero(nmo), b = d, r = d;
      out += " \n    Orb.      Occ.          d           b        d - b          r\n";
      const int nel = be ? P[0].nb : P[0].na;
      for (int io = 0; io < nmo; ++io) {
        for (int x = 0; x < A.nmo; ++x)
          for (int y = 0; y < B.nmo; ++y) {
            const int iA = a0 + x, iB = b0 + y;
            const double occfac = (oa[x] - ob[y]) / refocc;
            const double t = oc[io] * occfac * c(iA, io) * c(iB, io) * ov(iA, iB);
            const double t2 = oc[io] * 2 * std::min(oa[x], ob[y]) / refocc * c(iA, io) * c(iB, io) * ov(iA, iB);
            if (occfac > 0) d[io] = d[io] + t;
            if (occfac < 0) b[io] = b[io] - t;
            r[io] = r[io] + t2;
          }
        if (std::abs(d[io]) > outthres || std::abs(b[io]) > outthres || std::abs(r[io]) > outthres) {
          const std::string row = fI(io + 1, 8) + fmt_F(oc[io], 12, 6) + fmt_F(d[io], 12, 6) + fmt_F(b[io], 12, 6) + fmt_F(d[io] - b[io], 12, 6) + fmt_F(r[io], 12, 6) + "\n";
          if (isel == 1) {
            out += row;
          } else if (io + 1 < nel + 5 || io + 1 == nmo) {
            out += row;
          } else {
            out += "  ......\n";
            break;
          }
        }
      }
      double so = 0, sd = 0, sb = 0, sr = 0;
      for (int i = 0; i < nmo; ++i) so = so + oc[i], sd = sd + d[i], sb = sb + b[i], sr = sr + r[i];
      out += " -------------------------------------------------------------------\n";
      out += " Sum:   " + fmt_F(so, 12, 6) + fmt_F(sd, 12, 6) + fmt_F(sb, 12, 6) + fmt_F(sd - sb, 12, 6) + fmt_F(sr, 12, 6) + "\n";
      if (outthres != 0) o += " Note: The \"Sum\" includes all terms including those not printed above\n";
      tot[0] += sd, tot[1] += sb, tot[2] += sd - sb, tot[3] += sr;
      if (be) {
        out += " \n Result for all electrons:\n";
        out += " d=" + fmt_F(tot[0], 10, 6) + "  b=" + fmt_F(tot[1], 10, 6) + "  d - b =" + fmt_F(tot[2], 10, 6) + "  r=" + fmt_F(tot[3], 10, 6) + "\n";
      }
    }
    if (isel == 0 && natorbCDA)
      out += "\n Note: The summation for d,b,r only covers the contribution of the orbitals shown above, to obtain full result, select option 1\n";
    out += " \n";
    if (isel == 0) {
      if (natorbCDA) {
        out += " Note: Complex or fragments are described by natural orbitals, ECDA analysis is thus skipped\n";
      } else if (nfrag > 2) {
        out += " Note: ECDA is not applicable to more than two fragments cases, ECDA analysis is thus skipped\n";
      } else if (anyRO) {
        out += " Note: ECDA is not applicable to restricted open-shell case and thus the analysis is skipped\n";
      } else {
        out += " \n      ========== Extended Charge decomposition analysis (ECDA) ==========\n";
        double ct[2] = {0, 0};
        for (int sp = 0; sp < (opshCDA ? 2 : 1); ++sp) {
          const bool be = sp == 1;
          if (opshCDA) o += std::string("\n                     **** Result for ") + (be ? "beta" : "alpha") + " electrons ****\n";  // always to screen
          const Eigen::MatrixXd& comp = be ? FOcompb : FOcomp;
          const int nei = be ? A.nb : A.na, nej = be ? B.nb : B.na, nc = be ? P[0].nb : P[0].na;
          double s[8] = {0, 0, 0, 0, 0, 0, 0, 0};  // iocc_occ, ivir_occ, jocc_occ, jvir_occ, iocc_vir, ivir_vir, jocc_vir, jvir_vir
          auto rs = [&](int lo, int hi, int imo) {  // sum(FOcomp(lo:hi, imo)), 0-based inclusive lo, exclusive hi
            double t = 0;
            for (int i = lo; i < hi; ++i) t = t + comp(i, imo);
            return t;
          };
          for (int imo = 0; imo < nmo; ++imo) {
            const int k = imo + 1 <= nc ? 0 : 4;
            s[k + 0] = s[k + 0] + rs(a0, a0 + nei, imo);
            s[k + 1] = s[k + 1] + rs(a0 + nei, a0 + A.nmo, imo);
            s[k + 2] = s[k + 2] + rs(b0, b0 + nej, imo);
            s[k + 3] = s[k + 3] + rs(b0 + nej, b0 + B.nmo, imo);
          }
          auto ln = [&](int fr, double x, double y) {
            return " Occupied, virtual orbitals of fragment" + fI(fr, 3) + ": " + fmt_F(x * 100, 12, 4) + "%   " + fmt_F(y * 100, 12, 4) + "%\n";
          };
          out += "   Contribution to all occupied complex orbital:\n" + ln(ifr, s[0], s[1]) + ln(jfr, s[2], s[3]);
          out += "   Contribution to all virtual complex orbital:\n" + ln(ifr, s[4], s[5]) + ln(jfr, s[6], s[7]);
          const double m = be ? 1.0 : (opshCDA ? 1.0 : 2.0);  // the beta lines carry no factor in the original
          auto pl = [&](int f1, int f2, int f3, double x, int g1, int g2, int g3, double y) {
            return " PL(" + fI(f1, 2) + ") + CT(" + fI(f2, 2) + "->" + fI(f3, 2) + ") =" + fmt_F(x, 10, 4) + "      PL(" + fI(g1, 2) + ") + CT(" + fI(g2, 2) +
                   "->" + fI(g3, 2) + ") =" + fmt_F(y, 10, 4) + "\n";
          };
          out += pl(ifr, ifr, jfr, m * s[4], ifr, jfr, ifr, m * s[1]);
          out += pl(jfr, ifr, jfr, m * s[3], jfr, jfr, ifr, m * s[6]);
          out += " The net electrons obtained by frag." + fI(jfr, 2) + " = CT(" + fI(ifr, 2) + "->" + fI(jfr, 2) + ") - CT(" + fI(jfr, 2) + "->" +
                 fI(ifr, 2) + ") =" + fmt_F(m * (s[4] - s[1]), 10, 4) + "\n";
          ct[sp] = s[4] - s[1];
          if (be) {
            out += " \n";
            out += " CT(" + fI(ifr, 2) + "->" + fI(jfr, 2) + ") - CT(" + fI(jfr, 2) + "->" + fI(ifr, 2) + ") for all electrons:" + fmt_F(ct[0] + ct[1], 10, 4) + "\n";
          }
        }
      }
      out += " \n";
    }
    if (tofile) {
      if (files) (*files)["CDA.txt"] = cdatxt;
      o += " Done! The result has been outputted to CDA.txt in current folder\n \n";
    }
  };
  if (nfrag == 2) cda(0, 1, 2);
  for (size_t step = ia;; ++step) {
    o += " \n";
    o += std::string(" -3 Set threshold of printing CDA result in options 0 ") + (single_det ? "" : "and -1") + ", current:" + fmt_F(outthres, 8, 5) + "\n";
    o += std::string(" -2 Switch output destination (for options 0, 1, 6), current: ") + (tofile ? "CDA.txt" : "Screen") + "\n";
    o += " -1 Return to main menu\n 0 Print CDA result and ECDA result\n";
    if (!single_det) o += " 1 Print full CDA result (all high-lying orbitals can be shown)\n";
    o += " 2 Show fragment orbital contributions to specific complex orbital\n 3 Export coefficient matrix of complex orbitals in fragment orbital basis\n"
         " 4 Export overlap matrix between fragment orbitals\n 5 Plot orbital interaction diagram\n 6 Decompose complex orbital contribution to CDA\n";
    if (step >= actions.size()) break;  // -1
    const std::string& act = actions[step];
    const auto cpos = act.find(':');
    const std::string k = act.substr(0, cpos), v = cpos == std::string::npos ? "" : act.substr(cpos + 1);
    auto pair = [&](const std::string& s, int& i, int& j) {
      const auto c = s.find(',');
      i = std::stoi(s.substr(0, c)), j = std::stoi(s.substr(c + 1));
    };
    if (k == "thres") {
      o += " Input threshold of absolute value of d or b or r term in printing, e.g. 0.01\n";
      outthres = std::stod(v);
    } else if (k == "out") {
      tofile = !tofile;
      o += " \n";
    } else if (k == "cda" || k == "full") {
      int i = 1, j = 2;
      if (nfrag > 2) {
        o += " Perform the analysis between which two fragments?  e.g. 1,3\n";
        pair(v, i, j);
        if (i > nfrag || j > nfrag) {
          o += " Error: The index exceeded valid range!\n";
          continue;
        }
      }
      cda(k == "cda" ? 0 : 1, i, j);
    } else if (k == "comp") {
      std::vector<std::string> qs;
      std::stringstream ss(v);
      for (std::string q; std::getline(ss, q, '/');) qs.push_back(q);
      qs.push_back("0");
      for (const std::string& q : qs) {
        o += " Input the index of complex orbital you are interested in, e.g. 6\n To exit, input 0\n";
        o += " Note: If you want to obtain the composition of an orbital (e.g. orbital 5) of a fragment (e.g. fragment 2) in all complex orbitals, "
             "you can input e.g. 2,5\n";
        if (q.find(',') == std::string::npos) {
          const int io = std::stoi(q);
          if (io == 0) break;
          if (io < 0 || io > nmo) {
            o += " Error: Orbital index should between" + fI(1, 7) + " and" + fI(nmo, 7) + "\n\n";
            continue;
          }
          o += " Note: Only the fragment orbitals with contribution >" + fmt_F(compthresCDA, 5, 1) +
               " % will be shown below, the threshold can be changed by \"compthresCDA\" in settings.ini\n\n";
          for (int sp = 0; sp < (opshCDA ? 2 : 1); ++sp) {
            const bool be = sp == 1;
            const Eigen::MatrixXd& comp = be ? FOcompb : FOcomp;
            double sum = 0;
            if (!opshCDA) {
              o += " Occupation number of orbital" + fI(io, 6) + " of the complex:" + fmt_F(P[0].occ[io - 1], 12, 8) + "\n";
            } else {
              o += std::string("                            **** ") + (be ? "Beta" : "Alpha") + " orbitals ****\n";
              o += std::string(" Occupation number of ") + (be ? "beta orbital " : "alpha orbital") + fI(io, 6) + " of the complex:" +
                   fmt_F((be ? P[0].occb : P[0].occ)[io - 1], 12, 8) + "\n";
            }
            for (int f = 1; f <= nfrag; ++f)
              for (int x = 0; x < P[static_cast<size_t>(f)].nmo; ++x) {
                const double cv = comp(fo0[static_cast<size_t>(f)] + x, io - 1);
                if (std::abs(cv) * 100 >= compthresCDA) {
                  o += std::string(" ") + (!opshCDA ? "Orbital" : (be ? "Beta orbital " : "Alpha orbital")) + fI(x + 1, 6) + " of fragment" + fI(f, 3) +
                       ", Occ:" + fmt_F((be ? P[static_cast<size_t>(f)].occb : P[static_cast<size_t>(f)].occ)[x], 8, 5) + "    Contribution:" + fmt_F(cv * 100, 8, 2) + " %\n";
                  sum = sum + cv;
                }
              }
            o += " Sum of values shown above:" + fmt_F(sum * 100, 10, 2) + " %\n";
            if (opshCDA && !be) o += "\n";
          }
          o += " \n";
        } else {
          int fr = 0, fo = 0;
          pair(q, fr, fo);
          if (fr > nfrag) {
            o += " Error: The fragment index must <=" + fI(nfrag, 3) + "\n\n";
          } else if (fo <= 0 || fo > P[static_cast<size_t>(fr)].nmo) {
            o += " Error: The index of the fragment orbital exceeded valid range!\n\n";
          } else {
            o += " Composition of orbital" + fI(fo, 6) + " of fragment" + fI(fr, 3) + " in all complex orbitals:\n";
            const int ifo = fo0[static_cast<size_t>(fr)] + fo - 1;
            for (int sp = 0; sp < (opshCDA ? 2 : 1); ++sp) {
              const bool be = sp == 1;
              if (opshCDA) o += std::string("                            **** ") + (be ? "Beta" : "Alpha") + " orbitals ****\n";
              for (int io = 0; io < nmo; ++io)
                o += " Contribution to complex orbital" + fI(io + 1, 6) + " (Occ:" + fmt_F((be ? P[0].occb : P[0].occ)[io], 8, 5) + "):" +
                     fmt_F((be ? FOcompb : FOcomp)(ifo, io) * 100, 10, 4) + "%\n";
              if (opshCDA && !be) o += " \n";
            }
            o += " \n";
          }
        }
      }
    } else if (k == "cofo") {
      if (files)
        (*files)["coFO.txt"] = opshCDA ? showmat_f148(coFO, "Alpha coefficient matrix") + showmat_f148(coFOb, "Beta coefficient matrix") : showmat_f148(coFO, "");
      o += "Done! The coefficient matrix has been outputted to coFO.txt in current folder. The element (i,n) is the coefficient of fragment orbital i in "
           "complex orbital n.\n" + range_lines() + " \n";
    } else if (k == "ovlp") {
      if (files)
        (*files)["ovlpint.txt"] = opshCDA ? showmat_f148(FOovlp, "Overlap matrix between alpha FOs") + showmat_f148(FOovlpb, "Overlap matrix between beta FOs")
                                          : showmat_f148(FOovlp, "Overlap matrix between FOs");
      o += " Done! The matrix has been outputted to ovlpint.txt in current folder. The element (i,j) is the overlap integral between fragment orbital i and j\n" +
           range_lines() + " \n";
    } else if (k == "dec") {
      int ifr = 1, jfr = 2;
      std::string rest = v;
      if (nfrag > 2) {
        o += " Perform the analysis between which two fragments?  e.g. 1,3\n";
        const auto c2 = v.find(':');
        pair(v.substr(0, c2), ifr, jfr);
        rest = c2 == std::string::npos ? "" : v.substr(c2 + 1);
        if (ifr > nfrag || jfr > nfrag) {
          o += " Error: The index exceeded valid range!\n";
          continue;
        }
      }
      std::vector<std::string> qs;
      std::stringstream ss(rest);
      for (std::string q; std::getline(ss, q, '/');) qs.push_back(q);
      qs.push_back("0");
      const Part &A = P[static_cast<size_t>(ifr)], &B = P[static_cast<size_t>(jfr)];
      const int a0 = fo0[static_cast<size_t>(ifr)], b0 = fo0[static_cast<size_t>(jfr)];
      for (const std::string& q : qs) {
        o += " Input the index of complex orbital you are interested in, e.g. 6\n Input 0 can return\n";
        const auto e = q.find('=');
        const int io = std::stoi(q.substr(0, e));
        if (io < 0 || io > nmo) {
          o += " Error: Orbital index should between" + fI(1, 7) + " and" + fI(nmo, 7) + "\n\n";
          continue;
        }
        if (io == 0) break;
        o += " Set output threshold, e.g. 0.001. If contribution of a pair of fragment orbitals to any of d,b,r is larger than this value then it will "
             "be printed. If pressing ENTER button directly, 0.001 will be used\n";
        const std::string ts = e == std::string::npos ? "" : q.substr(e + 1);
        const double thres = ts.empty() ? 0.001 : std::stod(ts);
        if (tofile) cdatxt.clear();
        std::string& out = tofile ? cdatxt : o;
        o += " Occupation number of orbital" + fI(io, 6) + " of the complex:" + fmt_F(P[0].occ[io - 1], 12, 8) + "\n";
        const double refocc = opshCDA ? 1.0 : 2.0;
        for (int sp = 0; sp < (opshCDA ? 2 : 1); ++sp) {
          const bool be = sp == 1;
          const Eigen::VectorXd &oc = be ? P[0].occb : P[0].occ, &oa = be ? A.occb : A.occ, &ob = be ? B.occb : B.occ;
          const Eigen::MatrixXd &c = be ? coFOb : coFO, &ov = be ? FOovlpb : FOovlp;
          if (opshCDA) out += std::string("\n                     **** Result for ") + (be ? "beta" : "alpha") + " electrons ****\n";
          out += " FragA Orb(Occ.)  FragB Orb(Occ.)      d           b        d - b          r\n";
          double sd = 0, sb = 0, sr = 0;
          for (int x = 0; x < A.nmo; ++x)
            for (int y = 0; y < B.nmo; ++y) {
              const int iA = a0 + x, iB = b0 + y;
              double dt = 0, bt = 0;
              const double occfac = (oa[x] - ob[y]) / refocc;
              const double t = oc[io - 1] * occfac * c(iA, io - 1) * c(iB, io - 1) * ov(iA, iB);
              if (occfac > 0) dt = t;
              if (occfac < 0) bt = -t;
              const double rt = oc[io - 1] * 2 * std::min(oa[x], ob[y]) / refocc * c(iA, io - 1) * c(iB, io - 1) * ov(iA, iB);
              if (std::abs(dt) > thres || std::abs(bt) > thres || std::abs(rt) > thres) {
                out += fI(x + 1, 5) + "(" + fmt_F(oa[x], 7, 4) + ")   " + fI(y + 1, 5) + "(" + fmt_F(ob[y], 7, 4) + ")" + fmt_F(dt, 12, 6) + fmt_F(bt, 12, 6) +
                       fmt_F(dt - bt, 12, 6) + fmt_F(rt, 12, 6) + "\n";
                sd = sd + dt, sb = sb + bt, sr = sr + rt;
              }
            }
          out += " Sum of above terms:           " + fmt_F(sd, 12, 6) + fmt_F(sb, 12, 6) + fmt_F(sd - sb, 12, 6) + fmt_F(sr, 12, 6) + "\n";
        }
        o += " \n";
        if (tofile) {
          if (files) (*files)["CDA.txt"] = cdatxt;
          o += " Done! Information has been output to CDA.txt in current folder\n \n";
        }
      }
    } else {
      throw std::invalid_argument("cda: unknown action " + act);
    }
  }
  return o;
}

}  // namespace openmtf

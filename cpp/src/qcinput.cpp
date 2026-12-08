// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Fixed-template input files of quantum chemistry programs (fileIO.f90 outgjf, outGAMESSinp, outNWCheminp, outMOPACinp,
// outMRCCinp, outCFOURinp, outMolproinp, outmolcasinp, outQcheminp, outDaltoninp, outQEinp; Multiwfn.f90 1000 -> 13).
#include "openmtf/qcinput.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>

#include "basis_names.hpp"
#include "fortran_fmt.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/geometry.hpp"
#include "openmtf/tables.hpp"

namespace openmtf {

namespace {

constexpr double b2a = kBohrToAngstrom;
using detail::fmt_1PE;
using detail::fmt_E;
using detail::fmt_F;
std::string I(long long v, int w) { return detail::fmt_I(v, w); }
size_t U(long long i) { return static_cast<size_t>(i); }

std::string name2(const Atom& a) {  // a%name, character*2
  std::string s = a.symbol.empty() ? std::string(element_symbol(a.Z)) : a.symbol;
  s.resize(2, ' ');
  return s;
}
std::string trim(const std::string& s) {
  const size_t b = s.find_first_not_of(' ');
  if (b == std::string::npos) return "";
  return s.substr(b, s.find_last_not_of(' ') - b + 1);
}
std::string rtrim(const std::string& s) {
  const size_t e = s.find_last_not_of(' ');
  return e == std::string::npos ? "" : s.substr(0, e + 1);
}
std::string ind2name(int z) {
  std::string s(element_symbol(z));
  s.resize(2, ' ');
  return s;
}
std::string xyzA(const Atom& a, int w, int d) {
  return fmt_F(a.xyz_bohr[0] * b2a, w, d) + fmt_F(a.xyz_bohr[1] * b2a, w, d) + fmt_F(a.xyz_bohr[2] * b2a, w, d);
}
double sum_charge(const Wavefunction& w) {
  double s = 0;
  for (const Atom& a : w.atoms) s += a.nuclear_charge;
  return s;
}
/// netcharge = nint(sum(a%charge)-nelec), 0 when nelec==0 (no electron information)
long long netcharge(const Wavefunction& w) {
  const double nel = w.n_electrons();
  return nel == 0 ? 0 : std::lround(sum_charge(w) - nel);
}
long long mult(const Wavefunction& w) { return std::lround(w.n_alpha() - w.n_beta()) + 1; }
int kind(const Wavefunction& w) { return static_cast<int>(w.kind); }

std::vector<std::string> lines_of(const std::string& t) {
  std::vector<std::string> v;
  std::istringstream in(t);
  std::string l;
  while (std::getline(in, l)) {
    if (!l.empty() && l.back() == '\r') l.pop_back();
    if (l.size() > 200) l.resize(200);  // character c200tmp*200
    v.push_back(l);
  }
  return v;
}
std::string replace_name(std::string l, const std::string& stem) {
  const size_t p = l.find("[name]");
  if (p != std::string::npos) l = l.substr(0, p) + stem + rtrim(l.substr(p + 6));
  return l;
}

}  // namespace

std::string path_stem(const std::string& path) {
  size_t i = path.size();
  while (i > 0 && path[i - 1] != '/' && path[i - 1] != '\\') --i;
  std::string f = path.substr(i);
  const size_t d = f.find('.');
  return d == std::string::npos ? f : f.substr(0, d);
}

std::string gjf_text(const Wavefunction& w0, const GjfOptions& o) {
  Wavefunction w = w0;
  std::optional<int> loadcharge = w.load_charge, loadmulti = w.load_multi;
  std::vector<bool> ghost(U(w.natoms()), false);
  if (!o.atoms.empty()) {  // "custom": charge, multiplicity and a subset of atoms
    loadcharge = o.charge;
    loadmulti = o.multiplicity;
    std::vector<Atom> sub;
    for (int i : o.atoms) sub.push_back(w0.atoms.at(U(i - 1)));
    w.atoms = sub;
    ghost.assign(sub.size(), false);
  } else if (o.bq) {
    if (o.coord != 1) throw std::invalid_argument("Error: Only Cartesian coordinates can be used in this case");
    loadcharge = o.charge;
    loadmulti = o.multiplicity;
    ghost.assign(U(w.natoms()), true);
    for (int i : o.real_atoms) ghost.at(U(i - 1)) = false;
  }
  const bool guess = o.guess && w.basis && kind(w) <= 2;
  std::optional<std::vector<ZmatRow>> zm;
  if (std::abs(o.coord) == 2) {
    zm = zmatrix(w);
    if (!zm)
      throw std::invalid_argument(
          "Error: Generation of internal coordinate was failed! May be this system cannot be properly represented by internal coordinate");
  }
  const std::string stem = path_stem(o.out_path);
  const long long q = loadcharge ? *loadcharge : netcharge(w);
  const long long m = loadmulti ? *loadmulti : mult(w);
  std::string t;
  std::vector<std::string> tl = lines_of(o.template_text);
  size_t ti = 0;
  const bool tmpl = !o.template_text.empty();
  if (tmpl) {
    int nspace = 0;
    bool found = false;
    while (ti < tl.size()) {
      const std::string l = tl[ti++];
      const bool blank = trim(l).empty();
      if (blank && nspace < 2) ++nspace;
      if (nspace == 2) {
        if (loadmulti || w.nprims() > 0) {  // charge/multiplicity loaded or given, or wavefunction available
          ++ti;
          t += "\n" + I(q, 3) + I(m, 3) + "\n";
        } else {
          const std::string c = ti < tl.size() ? tl[ti++] : "";
          t += "\n" + rtrim(c) + "\n";
        }
        ++nspace;
        continue;
      }
      if (l.find("[geometry]") == std::string::npos && l.find("[GEOMETRY]") == std::string::npos) {
        t += rtrim(replace_name(l, stem)) + "\n";
      } else {
        found = true;
        break;
      }
    }
    if (!found)
      throw std::invalid_argument("Error: Unable to find [geometry] or [GEOMETRY] in template.gjf! The generated input file is meaningless!");
  } else {
    t += "%chk=" + stem + ".chk\n";
    t += std::string(guess ? "#P B3LYP/6-31G* guess=cards" : "#P B3LYP/6-31G*") + "\n\nGenerated by Multiwfn\n\n";
    t += I(q, 3) + I(m, 3) + "\n";
  }
  const int n = w.natoms();
  if (o.coord == 1) {
    for (int i = 0; i < n; ++i) {
      const Atom& a = w.atoms[U(i)];
      t += (ghost[U(i)] ? rtrim(name2(a)) + "-Bq" : name2(a)) + " " + xyzA(a, 14, 8) + "\n";
    }
  } else if (o.coord == 2) {
    std::vector<std::string> bs, as, ds;
    std::vector<double> bv, av, dv;
    t += name2(w.atoms[0]) + "\n";
    for (int i = 2; i <= n; ++i) {
      const ZmatRow& r = (*zm)[U(i - 1)];
      std::string l = name2(w.atoms[U(i - 1)]);
      std::string b = "B" + std::to_string(bs.size() + 1);
      b.resize(6, ' ');
      bs.push_back(b);
      bv.push_back(r.r * b2a);
      l += I(r.i1, 5) + "   " + b;
      if (i >= 3) {
        std::string a = "A" + std::to_string(as.size() + 1);
        a.resize(6, ' ');
        as.push_back(a);
        av.push_back(r.angle);
        l += "   " + I(r.i2, 5) + "   " + a;
        if (i >= 4) {
          std::string d = "D" + std::to_string(ds.size() + 1);
          d.resize(6, ' ');
          ds.push_back(d);
          dv.push_back(r.dihedral);
          l += "   " + I(r.i3, 5) + "   " + rtrim(d);
        }
      }
      t += l + "\n";
    }
    t += " \n";
    for (size_t k = 0; k < bs.size(); ++k) t += bs[k] + fmt_F(bv[k], 15, 8) + "\n";
    for (size_t k = 0; k < as.size(); ++k) t += as[k] + fmt_F(av[k], 15, 8) + "\n";
    for (size_t k = 0; k < ds.size(); ++k) t += ds[k] + fmt_F(dv[k], 15, 8) + "\n";
  } else {
    t += name2(w.atoms[0]) + "\n";
    for (int i = 2; i <= n; ++i) {
      const ZmatRow& r = (*zm)[U(i - 1)];
      std::string l = name2(w.atoms[U(i - 1)]) + I(r.i1, 5) + fmt_F(r.r * b2a, 12, 6);
      if (i >= 3) l += "   " + I(r.i2, 5) + fmt_F(r.angle, 10, 4);
      if (i >= 4) l += "   " + I(r.i3, 5) + fmt_F(r.dihedral, 10, 4);
      t += l + "\n";
    }
  }
  for (int k = 0; k < w.cell.dims; ++k)
    t += "Tv" + fmt_F(w.cell.v[U(k)][0] * b2a, 12, 6) + fmt_F(w.cell.v[U(k)][1] * b2a, 12, 6) + fmt_F(w.cell.v[U(k)][2] * b2a, 12, 6) + "\n";
  if (guess) {
    const int nb = w.basis->nbasis();
    t += "\n(5E16.9)\n-1\n";
    auto orb = [&](int row) {
      for (int j = 0; j < nb; j += 5) {
        for (int k = j; k < std::min(nb, j + 5); ++k) t += fmt_E(row < w.basis_coef.rows() ? w.basis_coef(row, k) : 0.0, 16, 9);
        t += "\n";
      }
    };
    const int wt = kind(w);
    for (int i = 0; i < nb; ++i) {
      const double occ = i < w.nmo() ? w.occ[U(i)] : 0.0;
      if (wt == 0 || wt == 2) t += "! Orbital:" + I(i + 1, 6) + " Occ:" + fmt_F(occ, 10, 6) + "\n";
      if (wt == 1) t += "! Alpha orbital:" + I(i + 1, 6) + " Occ:" + fmt_F(occ, 10, 6) + "\n";
      orb(i);
    }
    if (wt == 1) {
      t += "-1\n";
      for (int i = 0; i < nb; ++i) {
        t += "! Beta orbital:" + I(i + 1, 6) + " Occ:" + fmt_F(w.occ[U(nb + i)], 10, 6) + "\n";
        orb(nb + i);
      }
    }
    t += "0\n\n";
  }
  if (tmpl) {
    for (; ti < tl.size(); ++ti) t += rtrim(replace_name(tl[ti], stem)) + "\n";
  } else {
    t += " \n";
  }
  return t;
}

std::string gamess_text(const Wavefunction& w, bool guess) {
  guess = guess && w.basis;
  const long long q = netcharge(w), m = mult(w);
  const bool opsh = m != 1 || kind(w) == 1 || kind(w) == 4;
  std::string t = " $CONTRL SCFTYP=" + std::string(opsh ? "UHF" : "RHF") + " MULT=" + I(m, 1) + " ICHARG=" + I(q, 1) + " RUNTYP=ENERGY\n";
  t += " DFTTYP=B3LYPV1R ISPHER=0 MAXIT=60 NPRINT=-5 $END\n";
  t += " $BASIS GBASIS=N31 NGAUSS=6 NDFUNC=1 NPFUNC=0 DIFFSP=.F. DIFFS=.F. $END\n";
  t += " $SYSTEM MWORDS=200 $END\n $SCF DIRSCF=.T. $END\n $DFT IDCVER=4 $END\n";
  if (guess) t += " $GUESS GUESS=MOREAD NORB=" + I(w.basis->nbasis(), 5) + " $END\n";
  t += " $DATA\nGenerated by Multiwfn\nC1\n";
  for (const Atom& a : w.atoms) t += name2(a) + " " + fmt_F(static_cast<double>(a.Z), 5, 1) + " " + xyzA(a, 14, 8) + "\n";
  t += " $END\n";
  if (guess) {
    const int nb = w.basis->nbasis();
    t += " \n $VEC\n";
    auto block = [&](int off) {
      int idx = 1;
      for (int imo = 0; imo < nb; ++imo) {
        const int row = off + imo;
        for (int it = 0; it * 5 < nb; ++it) {
          t += I(idx, 2) + I(it + 1, 3);
          for (int k = it * 5; k < std::min(nb, it * 5 + 5); ++k) t += fmt_1PE(row < w.basis_coef.rows() ? w.basis_coef(row, k) : 0.0, 15, 8, 2);
          t += "\n";
        }
        if (++idx == 100) idx = 0;
      }
    };
    block(0);
    if (opsh) block(nb);
    t += " $END\n";
  }
  return t;
}

std::string nwchem_text(const Wavefunction& w) {
  std::string t = "start\n\ncharge" + I(netcharge(w), 3) + "\nGEOMETRY\n";
  for (const Atom& a : w.atoms) t += name2(a) + " " + xyzA(a, 14, 8) + "\n";
  t += "END\nBASIS\n  * library 6-31G*\nEND\nDFT\n  XC B3LYP\n  mult" + I(mult(w), 3) + "\nEND\nTASK DFT ENERGY\n";
  return t;
}

std::string mopac_text(const Wavefunction& w, const MopacOptions& o) {
  static const char* kw[5] = {"", "PM6", "PM6-DH+", "PM6-D3H4X", "PM7"};
  if (o.method < 1 || o.method > 4) throw std::invalid_argument("MOPAC method must be 1-4");
  std::vector<int> ifopt(U(w.natoms()), 1);
  for (int i : o.frozen) ifopt.at(U(i - 1)) = 0;
  std::string k = kw[o.method];
  if (o.mozyme) k += " MOZYME";
  if (o.task == 1) std::fill(ifopt.begin(), ifopt.end(), 0);
  else if (o.task == 2) k += " PRNT=2";
  else if (o.task == 3) k += " FORCE LET";
  if (o.eps) k += " eps=" + trim(fmt_F(*o.eps, 12, 4));
  const std::string cs = trim(I(netcharge(w), 4));
  const long long m = mult(w);
  if (m == 1) {
    k += " precise charge=" + cs;
  } else {
    static const char* ms[10] = {"", "", "doublet", "triplet", "quartet", "quintet", "sextet", "septet", "octet", "nonet"};
    if (m < 2 || m > 9) throw std::invalid_argument("spin multiplicity not supported by the MOPAC template (2-9)");
    k += " precise UHF charge=" + cs + " " + ms[m];
  }
  std::string t = k + "\nmolecule\nAll coordinates are Cartesian\n";
  for (int i = 0; i < w.natoms(); ++i) {
    const Atom& a = w.atoms[U(i)];
    const int f = ifopt[U(i)];
    t += name2(a) + " " + fmt_F(a.xyz_bohr[0] * b2a, 14, 8) + I(f, 2) + fmt_F(a.xyz_bohr[1] * b2a, 14, 8) + I(f, 2) +
         fmt_F(a.xyz_bohr[2] * b2a, 14, 8) + I(f, 2) + "\n";
  }
  return t;
}

std::string mrcc_text(const Wavefunction& w) {
  std::string t = "basis=cc-pVDZ\ncalc=CCSDT(Q)\ncharge=" + I(netcharge(w), 2) + "\nmult=" + I(mult(w), 2) + "\nmem=2500MB\n \ngeom=xyz\n";
  t += I(w.natoms(), 5) + "\n \n";
  for (const Atom& a : w.atoms) t += name2(a) + " " + xyzA(a, 14, 8) + "\n";
  return t;
}

std::string cfour_text(const Wavefunction& w) {
  std::string t = "mol\n";
  for (const Atom& a : w.atoms) t += name2(a) + " " + xyzA(a, 14, 8) + "\n";
  t += " \nCHARGE=" + I(netcharge(w), 3) + "\nMULTIPLICITY=" + I(mult(w), 3) + "\nFROZEN_CORE=ON\n";
  t += "*CFOUR(CALC=CCSD(T),BASIS=cc-pVTZ,COORD=CARTESIAN,CC_PROG=NCC,ABCDTYPE=AOBASIS)\n \n";
  return t;
}

std::string molpro_text(const Wavefunction& w) {
  std::string t = "angstrom\ngeometry={\n";
  for (const Atom& a : w.atoms)
    t += name2(a) + ",," + fmt_F(a.xyz_bohr[0] * b2a, 14, 8) + "," + fmt_F(a.xyz_bohr[1] * b2a, 14, 8) + "," + fmt_F(a.xyz_bohr[2] * b2a, 14, 8) + "\n";
  t += "}\nbasis=vtz\n{hf\nwf, charge=" + I(netcharge(w), 2) + ", spin=" + I(std::lround(w.n_alpha() - w.n_beta()), 2) + "\n}\nccsd(T)\n";
  return t;
}

std::string molcas_text(const Wavefunction& w) {
  std::string t = "&GATEWAY\nCoord\n" + I(w.natoms(), 5) + "\nGenerated by Multiwfn\n";
  for (const Atom& a : w.atoms) t += name2(a) + xyzA(a, 14, 8) + "\n";
  t += "basis=cc-pVDZ\n&SEWARD\n&SCF\n";
  t += w.n_alpha() == w.n_beta() ? "ksdft=b3lyp\n" : "uhf;ksdft=b3lyp\n";
  t += "charge=" + I(netcharge(w), 3) + "\nzspin=" + I(std::lround(w.n_alpha() - w.n_beta()), 3) + "\n";
  return t;
}

std::string qchem_text(const Wavefunction& w) {
  const long long q = std::lround(sum_charge(w) - w.n_electrons());  // no nelec==0 guard in outQcheminp
  std::string t = "$molecule\n" + I(q, 4) + I(mult(w), 4) + "\n";
  for (const Atom& a : w.atoms) t += name2(a) + " " + xyzA(a, 14, 8) + "\n";
  t += "$end\n \n$rem\nGUI 2    !Generate .fch file\nEXCHANGE B3LYP\nBASIS 6-31G*\nDFT_D D3_BJ\n$end\n";
  return t;
}

std::string dalton_dal_text(const Wavefunction& w, int fmt) {
  std::string t = "**DALTON INPUT\n.RUN WAVE FUNCTIONS\n**WAVE FUNCTIONS\n.DFT\n B3LYPg\n";
  if (fmt != 0 && w.basis) {
    const BasisSet& B = *w.basis;
    const std::vector<int> bt = detail::bastypes(B);
    const int nb = B.nbasis();
    if (std::any_of(bt.begin(), bt.end(), [](int x) { return x >= 5; }))
      throw std::invalid_argument(
          "Error: Some basis functions are Cartesian type, however, only spherical-harmonic basis functions are supported by this function");
    Eigen::MatrixXd C(nb, nb);  // CObasa(ibas, imo)
    for (int i = 0; i < nb; ++i)
      for (int j = 0; j < nb; ++j) C(i, j) = j < w.basis_coef.rows() ? w.basis_coef(j, i) : 0.0;
    static const int rd[5] = {5, 3, 1, 2, 4}, rf[7] = {7, 5, 3, 1, 2, 4, 6}, rg[9] = {9, 7, 5, 3, 1, 2, 4, 6, 8},
                     rh[11] = {11, 9, 7, 5, 3, 1, 2, 4, 6, 8, 10};
    Eigen::MatrixXd R = C;
    for (int ib = 0; ib < nb;) {
      const int ty = bt[U(ib)];
      const int* map = nullptr;
      int len = 1;
      if (ty >= -5 && ty <= -1) map = rd, len = 5;
      else if (ty >= -12 && ty <= -6) map = rf, len = 7;
      else if (ty >= -21 && ty <= -13) map = rg, len = 9;
      else if (ty >= -32 && ty <= -22) map = rh, len = 11;
      if (map)
        for (int k = 0; k < len; ++k) R.row(ib + k) = C.row(ib + map[k] - 1);
      ib += len;
    }
    // shells of each atom in S, P, D, F ... order (basstart/basend: the functions of an atom are contiguous)
    std::vector<int> cen;
    for (const auto& sh : B.shells)
      for (int k = 0; k < sh.size(); ++k) cen.push_back(sh.center);
    auto ang = [](int ty) {
      if (ty == 1) return 0;
      if (ty >= 2 && ty <= 4) return 1;
      if (ty >= -5 && ty <= -1) return 2;
      if (ty >= -12 && ty <= -6) return 3;
      if (ty >= -21 && ty <= -13) return 4;
      if (ty >= -32 && ty <= -22) return 5;
      return -1;
    };
    Eigen::MatrixXd R2 = R;
    int it = 0;
    std::vector<int> bstart(U(w.natoms()), -1), bend(U(w.natoms()), -2);
    for (int ib = 0; ib < nb; ++ib) {
      if (bstart[U(cen[U(ib)])] < 0) bstart[U(cen[U(ib)])] = ib;
      bend[U(cen[U(ib)])] = ib;
    }
    for (int ia = 0; ia < w.natoms(); ++ia)
      for (int l = 0; l <= 5; ++l)
        for (int ib = bstart[U(ia)]; ib <= bend[U(ia)] && ib >= 0; ++ib)
          if (ang(bt[U(ib)]) == l) R2.row(it++) = R.row(ib);
    t += "*ORBITAL\n.MOSTART\n FORM18\n**MOLORB (Punched by Multiwfn)\n";
    for (int imo = 0; imo < nb; ++imo) {
      std::vector<double> v;
      for (int z = 1; z <= kNumElements; ++z)
        for (int ia = 0; ia < w.natoms(); ++ia)
          if (w.atoms[U(ia)].Z == z)
            for (int ib = bstart[U(ia)]; ib <= bend[U(ia)] && ib >= 0; ++ib) v.push_back(R2(ib, imo));
      for (size_t k = 0; k < v.size(); k += 4) {
        for (size_t j = k; j < std::min(v.size(), k + 4); ++j) t += fmt == 1 ? fmt_F(v[j], 18, 14) : fmt_E(v[j], 20, 12);
        t += "\n";
      }
    }
  }
  return t + "**END OF INPUT\n";
}

std::string dalton_mol_text(const Wavefunction& w) {
  std::string t = "ATOMBASIS\ntest molecule\nGenerated by Multiwfn\n";
  int ntype = 0;
  for (int z = 1; z <= kNumElements; ++z)
    if (std::any_of(w.atoms.begin(), w.atoms.end(), [&](const Atom& a) { return a.Z == z; })) ++ntype;
  t += "Atomtypes=" + std::to_string(ntype) + " Angstrom Nosymmetry charge=" + trim(I(netcharge(w), 5)) + "\n";
  for (int z = 1; z <= kNumElements; ++z) {
    const long n = std::count_if(w.atoms.begin(), w.atoms.end(), [&](const Atom& a) { return a.Z == z; });
    if (n == 0) continue;
    t += "Charge=" + trim(fmt_F(static_cast<double>(z), 4, 1)) + " Atoms=" + std::to_string(n) + " Basis=6-31G*\n";
    int k = 0;
    for (const Atom& a : w.atoms)
      if (a.Z == z) t += rtrim(name2(a)) + std::to_string(++k) + xyzA(a, 14, 8) + "\n";
  }
  return t;
}

std::string qe_text(const Wavefunction& w, const std::string& prefix) {
  std::vector<int> ele;
  for (const Atom& a : w.atoms)
    if (std::find(ele.begin(), ele.end(), a.Z) == ele.end()) ele.push_back(a.Z);
  static const std::vector<double> wei = [] {
    std::vector<double> v(kNumElements + 1, 0.0);
    for (const auto& row : data_table("element_atmwei")) v[static_cast<size_t>(row.at(0))] = row.at(1);
    return v;
  }();
  std::string t = "&control\n calculation= 'scf'\n prefix= '" + prefix + "'\n pseudo_dir= './'\n/\n&system\n ibrav= 0\n";
  t += " nat=" + I(w.natoms(), 6) + "\n ntyp=" + I(static_cast<long long>(ele.size()), 5) + "\n ecutwfc= 44.0\n/\n&electrons\n/\n";
  t += "CELL_PARAMETERS angstrom\n";
  for (int k = 0; k < 3; ++k)
    t += fmt_F(w.cell.v[U(k)][0] * b2a, 14, 8) + fmt_F(w.cell.v[U(k)][1] * b2a, 14, 8) + fmt_F(w.cell.v[U(k)][2] * b2a, 14, 8) + "\n";
  t += "ATOMIC_SPECIES\n";
  for (int z : ele) t += ind2name(z) + fmt_F(wei[U(z)], 9, 4) + "  Pseudopotential_file\n";
  t += "ATOMIC_POSITIONS angstrom\n";
  for (const Atom& a : w.atoms) t += name2(a) + xyzA(a, 12, 6) + "\n";
  return t + "K_POINTS automatic\n3 3 3 0 0 0\n";
}

std::string orca_text(const Wavefunction& w, const OrcaOptions& o) {
  const int n = w.natoms();
  std::vector<std::string> bas = o.atom_basis;
  bas.resize(U(n));
  auto atom_line = [&](int i, bool ghost) {
    const Atom& a = w.atoms[U(i)];
    std::string l = name2(a) + (ghost ? ":" : "") + " " + xyzA(a, 14, 8);
    if (!trim(bas[U(i)]).empty()) l += " newGTO \"" + trim(bas[U(i)]) + "\" end";
    return l + "\n";
  };
  if (!o.template_text.empty()) {  // -100
    std::string t;
    for (const auto& l : lines_of(o.template_text)) {
      if (l.find("[geometry]") != std::string::npos || l.find("[GEOMETRY]") != std::string::npos)
        for (int i = 0; i < n; ++i) t += atom_line(i, false);
      else t += rtrim(l) + "\n";
    }
    return t;
  }
  int ilevel = 0;
  if (o.level == "1b") ilevel = 1001;
  else if (o.level == "6b") ilevel = 1006;
  else if (o.level == "7b") ilevel = 1007;
  else if (o.level == "6c") ilevel = 1008;
  else if (o.level == "7c") ilevel = 1009;
  else ilevel = std::stoi(o.level);
  const std::string g4 = o.version == 1 ? "" : " grid4 gridx4", g5 = o.version == 1 ? "" : " grid5 gridx5";
  std::string c;
  if (!o.diffuse) {
    switch (ilevel) {
      case 1: c = "! B97-3c"; break;
      case 1001: c = "! r2SCAN-3c"; break;
      case 2: c = "! BLYP D3 def2-TZVP def2/J"; break;
      case 3: c = "! B3LYP D3 def2-TZVP(-f) def2/J RIJCOSX"; break;
      case 4: c = "! B3LYP D3 def2-TZVP def2/J RIJCOSX"; break;
      case 5: c = "! wB97M-V def2-TZVP def2/J RIJCOSX strongSCF" + g5; break;
      case 6: c = "! PWPB95 D4 def2-TZVPP def2/J def2-TZVPP/C RIJCOSX tightSCF" + g4; break;
      case 7: c = "! PWPB95 D4 def2-QZVPP def2/J def2-QZVPP/C RIJCOSX tightSCF" + g4; break;
      case 1006: c = "! wB97X-2 D3 def2-TZVPP def2/J def2-TZVPP/C RIJCOSX tightSCF" + g4; break;
      case 1007: c = "! wB97X-2 D3 def2-QZVPP def2/J def2-QZVPP/C RIJCOSX tightSCF" + g4; break;
      case 1008: c = "! revDSD-PBEP86-D4/2021 def2-TZVPP def2/J def2-TZVPP/C RIJCOSX tightSCF" + g4; break;
      case 1009: c = "! revDSD-PBEP86-D4/2021 def2-QZVPP def2/J def2-QZVPP/C RIJCOSX tightSCF" + g4; break;
      case 8: c = "! DLPNO-CCSD(T) normalPNO RIJCOSX def2-TZVPP def2/J def2-TZVPP/C tightSCF"; break;
      case 9: c = "! DLPNO-CCSD(T) tightPNO RIJCOSX def2-TZVPP def2/J def2-TZVPP/C tightSCF"; break;
      case 10: c = "! CCSD(T) cc-pVTZ tightSCF"; break;
      case 11: c = "! CCSD(T)-F12/RI cc-pVDZ-F12 cc-pVDZ-F12-CABS cc-pVTZ/C tightSCF"; break;
      case 12: c = "! ExtrapolateEP2(3/4,cc,MP2) tightSCF"; break;
      case 13: c = "! DLPNO-CCSD(T) tightPNO Extrapolate(3/4,def2) def2-QZVPP/C RIJCOSX tightSCF"; break;
      case 14: c = "! CCSD(T) Extrapolate(3/4,cc) tightSCF"; break;
      case 20: c = "! wB97X-D3 def2-SV(P) def2/J RIJCOSX"; break;
      case 21: c = "! PBE0 def2-SV(P) def2/J def2-SVP/C RIJCOSX tightSCF" + g4; break;
      case 22: c = "! PBE0 def2-SV(P) def2/J RIJCOSX tightSCF" + g4; break;
      case 23: c = "! RSX-QIDH def2-TZVP def2/J def2-TZVP/C RIJCOSX tightSCF" + g4; break;
      case 231: c = "! DSD-PBEP86 def2-TZVP def2/J def2-TZVP/C RIJCOSX tightSCF" + g4; break;
      case 24: c = "! EOM-CCSD cc-pVTZ tightSCF"; break;
      case 25: c = "! STEOM-DLPNO-CCSD RIJCOSX def2-TZVP(-f) def2/J def2-TZVP/C tightSCF"; break;
      default: throw std::invalid_argument("unknown ORCA level " + o.level);
    }
  } else {
    if (ilevel == 1 || ilevel == 11) throw std::invalid_argument("Error: Diffuse functions cannot be added to this level!");
    switch (ilevel) {
      case 1001: c = "! r2SCAN-3c"; break;
      case 2: c = "! BLYP D3 ma-def2-TZVP autoaux"; break;
      case 3: c = "! B3LYP D3 ma-def2-TZVP(-f) autoaux RIJCOSX"; break;
      case 4: c = "! B3LYP D3 ma-def2-TZVP autoaux RIJCOSX"; break;
      case 5: c = "! wB97M-V ma-def2-TZVP autoaux RIJCOSX strongSCF" + g5; break;
      case 6: c = "! PWPB95 D4 ma-def2-TZVPP autoaux RIJCOSX tightSCF" + g4; break;
      case 7: c = "! PWPB95 D4 ma-def2-QZVPP autoaux RIJCOSX tightSCF" + g4; break;
      case 1006: c = "! wB97X-2 D3 ma-def2-TZVPP autoaux RIJCOSX tightSCF" + g4; break;
      case 1007: c = "! wB97X-2 D3 ma-def2-QZVPP autoaux RIJCOSX tightSCF" + g4; break;
      case 1008: c = "! revDSD-PBEP86-D4/2021 ma-def2-TZVPP autoaux RIJCOSX tightSCF" + g4; break;
      case 1009: c = "! revDSD-PBEP86-D4/2021 ma-def2-QZVPP autoaux RIJCOSX tightSCF" + g4; break;
      case 8: c = "! DLPNO-CCSD(T) normalPNO RIJCOSX ma-def2-TZVPP autoaux tightSCF"; break;
      case 9: c = "! DLPNO-CCSD(T) tightPNO RIJCOSX ma-def2-TZVPP autoaux tightSCF"; break;
      case 10: c = "! CCSD(T) aug-cc-pVTZ tightSCF"; break;
      case 12: c = "! ExtrapolateEP2(3/4,aug-cc,MP2) tightSCF"; break;
      case 14: c = "! CCSD(T) Extrapolate(3/4,aug-cc) tightSCF"; break;
      case 20: c = "! wB97X-D3 ma-def2-SV(P) autoaux RIJCOSX"; break;
      case 21: c = "! PBE0 ma-def2-SV(P) autoaux RIJCOSX tightSCF" + g4; break;
      case 22: c = "! PBE0 ma-def2-SV(P) autoaux RIJCOSX tightSCF" + g4; break;
      case 23: c = "! RSX-QIDH ma-def2-TZVP autoaux RIJCOSX tightSCF" + g4; break;
      case 231: c = "! DSD-PBEP86 ma-def2-TZVP autoaux RIJCOSX tightSCF" + g4; break;
      case 24: c = "! EOM-CCSD aug-cc-pVTZ tightSCF"; break;
      case 25: c = "! STEOM-DLPNO-CCSD RIJCOSX ma-def2-TZVP(-f) autoaux tightSCF"; break;
      default: throw std::invalid_argument("ORCA level " + o.level + " has no diffuse variant in the original");
    }
  }
  const int task = o.task;
  if (std::abs(task) == 7 && o.solvation != 0)
    throw std::invalid_argument("Error: It is meaningless to perform counterpoise calculation with solvation model!");
  if ((task == 2 || task == 3 || task == 4 || task == 5 || task == 8) && c.find("strongSCF") != std::string::npos)
    c = rtrim(c.substr(0, c.find("strongSCF")));
  const bool tight = c.find("tightSCF") != std::string::npos;
  std::string k;
  if (task == 2) {
    k = c + " opt";
    if (ilevel == 22 && !o.diffuse) k += " def2-SVP/C";
  } else if (task == 3) {
    k = c + (tight ? " freq" : " freq tightSCF");
  } else if (task == 4) {
    k = c + (tight ? " opt freq" : " opt freq tightSCF");
    if (ilevel == 22 && !o.diffuse) k += " def2-SVP/C";
  } else if (task == 5) {
    k = c + (tight ? " optTS freq" : " optTS freq tightSCF");
    if (ilevel == 22 && !o.diffuse) k += " def2-SVP/C";
  } else if (task == 8) {
    k = c + (tight ? " NMR" : " NMR tightSCF");
  } else {
    k = c;
  }
  k += " noautostart miniprint";
  const long long q = w.load_charge ? *w.load_charge : netcharge(w);
  const long long m = w.load_multi ? *w.load_multi : mult(w);
  const std::string d3 =
      "# DFT-D3(BJ) parameter for wB97X-2, see SI of PCCP, 20, 23175 (2018)\n%method\n  D3S6 0.547\n  D3A1 3.520\n  D3S8 0.0\n  D3A2 7.795\nend\n";
  const bool wb97x2 = ilevel == 1006 || ilevel == 1007;
  auto has = [](const std::vector<int>& v, int i) { return std::find(v.begin(), v.end(), i) != v.end(); };
  std::string t;
  if (task == 7 || task == -7) {
    t += "%pal nprocs" + I(o.nprocs, 4) + " end\n\n" + k + "\n";
    if (wb97x2) t += d3;
    t += "%maxcore" + I(o.maxcore, 9) + "\n* xyz" + I(q, 4) + I(m, 4) + "\n";
    for (int i = 0; i < n; ++i) t += atom_line(i, false);
    t += "*\n";
    for (int it = 1; it <= 2; ++it) {
      t += "\n$new_job\n" + k + " Pmodel\n";
      if (wb97x2) t += d3;
      t += "%maxcore" + I(o.maxcore, 9) + "\n* xyz" + I(q, 4) + I(m, 4) + "\n";
      for (int i = 0; i < n; ++i) t += atom_line(i, (it == 1 && has(o.frag2, i + 1)) || (it == 2 && has(o.frag1, i + 1)));
      t += "*\n";
    }
    if (task == -7)
      for (int it = 1; it <= 2; ++it) {
        t += "\n$new_job\n" + k + " Pmodel\n";
        if (wb97x2) t += d3;
        t += "%maxcore" + I(o.maxcore, 9) + "\n* xyz" + I(q, 4) + I(m, 4) + "\n";
        for (int i = 0; i < n; ++i)
          if ((it == 1 && has(o.frag1, i + 1)) || (it == 2 && has(o.frag2, i + 1))) t += name2(w.atoms[U(i)]) + " " + xyzA(w.atoms[U(i)], 14, 8) + "\n";
        t += "*\n";
      }
    return t;
  }
  t += k + "\n%maxcore" + I(o.maxcore, 9) + "\n%pal nprocs" + I(o.nprocs, 4) + " end\n";
  if (o.solvation == 2 && o.solvent != "custom") {
    t += "! CPCM(" + o.solvent + ")\n";
  } else if (o.solvation > 0) {
    t += "%cpcm\n";
    if (o.solvation == 1) t += "smd true\nSMDsolvent \"" + o.solvent + "\"\n";
    else t += "epsilon" + fmt_F(o.eps, 8, 2) + "\nrefrac" + fmt_F(o.refrac, 8, 2) + "\n";
    t += "end\n";
  }
  if (wb97x2) t += d3;
  if (task == 5) {
    t += "%geom Calc_Hess true end\n";
  } else if (task == 6) {
    t += "%md\n";
    t += "#restart ifexists  # Continue MD by reading [basename].mdrestart if it exists. In this case \"initvel\" should be commented\n";
    t += "#minimize  # Do minimization prior to MD simulation\n";
    t += " timestep 0.5_fs  # This stepsize is safe at several hundreds of Kelvin\n";
    t += " initvel 100_K no_overwrite # Assign velocity according to temperature for atoms whose velocities are not available\n";
    t += o.version == 0 ? " thermostat berendsen 298.15_K timecon 30.0_fs  # Target temperature and coupling time constant\n"
                        : " thermostat CSVR 298.15_K timecon 30.0_fs  # Target temperature and coupling time constant\n";
    t += " dump position stride 1 format xyz filename \"pos.xyz\"  # Dump position every \"stride\" steps\n";
    t += "#dump force stride 1 format xyz filename \"force.xyz\"  # Dump force every \"stride\" steps\n";
    t += "#dump velocity stride 1 format xyz filename \"vel.xyz\"  # Dump velocity every \"stride\" steps\n";
    t += "#dump gbw stride 20 filename \"wfn\"  # Dump wavefunction to \"wfn[step].gbw\" files every \"stride\" steps\n";
    if (o.version == 0) t += " constraint add center 0.." + std::to_string(n - 1) + "  # Fix center of mass at initial position\n run 2000  # Number of MD steps\n";
    else t += " run 2000 CenterCOM # Number of MD steps. Remove motion of center of mass\n";
    if (o.fix_h_bonds) {
      std::vector<double> covr(kNumElements + 1, 0.0);
      for (const auto& row : data_table("element_covr")) covr[U(static_cast<long long>(row.at(0)))] = row.at(1) / b2a;
      for (int i = 0; i < n; ++i) {
        if (w.atoms[U(i)].Z != 1) continue;
        for (int j = 0; j < n; ++j) {
          if (i == j) continue;
          if (w.atoms[U(j)].Z == 1 && j < i) continue;
          const Vec3& p = w.atoms[U(i)].xyz_bohr;
          const Vec3& r = w.atoms[U(j)].xyz_bohr;
          const double d = std::sqrt((p[0] - r[0]) * (p[0] - r[0]) + (p[1] - r[1]) * (p[1] - r[1]) + (p[2] - r[2]) * (p[2] - r[2]));
          const bool add = !w.connectivity.empty() ? w.connectivity[U(i)][U(j)] != 0
                                                   : d < (covr[U(w.atoms[U(i)].Z)] + covr[U(w.atoms[U(j)].Z)]) * 1.15;
          if (add) t += " constraint add distance" + I(i, 6) + I(j, 6) + "  target" + fmt_F(d * b2a, 9, 5) + "_A\n";
        }
      }
    }
    t += "end\n";
  }
  if (ilevel == 20) t += "%tddft\n  Mode sTDDFT\n  Ethresh 7.0\n  PThresh 1e-4\n  PTLimit 30\n  triplets false\n  maxcore 6000\nend\n";
  else if (ilevel == 21) t += "%tddft\n  nroots 10\n  mode riints_disk\nend\n";
  else if (ilevel == 22 || ilevel == 23 || ilevel == 231) t += "%tddft\n  nroots 10\n  TDA false\nend\n";
  else if (ilevel == 24 || ilevel == 25) t += "%mdci\n  nroots 3\nend\n";
  if ((task == 2 || task == 4 || task == 5) && (!o.frozen.empty() || o.opt_h_only)) {
    t += "%geom\n";
    if (!o.opt_h_only) {
      t += "  Constraints\n";
      for (int f : o.frozen) t += "  { C" + I(f - 1, 7) + " C }\n";
      t += "  end\n";
    } else {
      t += "  optimizeHydrogens true\n";
    }
    t += "end\n";
  }
  const bool ef = o.efield[0] != 0 || o.efield[1] != 0 || o.efield[2] != 0;
  if (task == 9 || ef) {
    t += "%scf\n";
    if (task == 9) t += "  STABPerform true\n  STABRestartUHFifUnstable true\n";
    if (ef) t += "  efield" + fmt_F(o.efield[0], 10, 6) + "," + fmt_F(o.efield[1], 10, 6) + "," + fmt_F(o.efield[2], 10, 6) + "\n";
    t += "end\n";
  }
  t += "* xyz" + I(q, 4) + I(m, 4) + "\n";
  for (int i = 0; i < n; ++i) t += atom_line(i, false);
  return t + "*\n";
}

std::string psi4_text(const Wavefunction& w, const Psi4Options& o) {
  const int n = w.natoms();
  auto atom = [&](int i) { return name2(w.atoms[U(i)]) + " " + xyzA(w.atoms[U(i)], 14, 8) + "\n"; };
  std::string t;
  if (o.kind == -1) {
    for (const auto& l : lines_of(o.template_text)) {
      if (l.find("[geometry]") != std::string::npos || l.find("[GEOMETRY]") != std::string::npos)
        for (int i = 0; i < n; ++i) t += atom(i);
      else t += rtrim(l) + "\n";
    }
    return t;
  }
  t = "memory 4 GB\n";
  const int s = o.level;
  if (o.kind == 1) {
    t += "\nmolecule dimer {\n0 1\n";
    for (int i : o.frag1) t += atom(i - 1);
    t += "--\n0 1\n";
    for (int i : o.frag2) t += atom(i - 1);
    t += "}\n\nset {\n    scf_type DF\n    freeze_core True\n";
    if (s == 1) t += "    basis jun-cc-pVDZ\n";
    if (s == 2 || s == 10) t += "    basis aug-cc-pVDZ\n";
    if (s == 3 || s == 11) t += "    basis aug-cc-pVTZ\n";
    if (s == 20) t += "    basis aug-cc-pVTZ\n    SAPT_DFT_FUNCTIONAL PBE0\n    sapt_dft_grac_shift_a 0.03\n    sapt_dft_grac_shift_b 0.05\n";
    t += "}\n\n";
    if (s == 1) t += "energy('sapt0')\n";
    if (s == 2) t += "energy('sapt2+')\n";
    if (s == 3) t += "energy('sapt2+(3)dmp2')\n";
    if (s == 10) t += "energy('sapt0-ct')\n";
    if (s == 11) t += "energy('sapt2+(3)-ct')\n";
    if (s == 20) t += "energy('sapt(dft)')\n";
    return t;
  }
  if (o.kind != 2 && o.kind != 3) throw std::invalid_argument("PSI4 kind must be -1, 1, 2 or 3");
  const long long q = netcharge(w), m = mult(w);
  t += "molecule mol {\n" + I(q, 4) + I(m, 4) + "\n";
  for (int i = 0; i < n; ++i) t += atom(i);
  if (s == 20 || s == 21 || o.kind == 22) t += "symmetry c1\n";  // the original tests isel==22 (always false) for EOM-CC3
  t += "}\n \nset {\n";
  if (s == 1 || s == 2) t += "  basis def2-SVP\n";
  else if (s == 4) t += "  basis def2-TZVP\n";
  else if (s == 5 || s == 9) t += "  basis cc-pVTZ\n  freeze_core true\n  scf_type df\n";
  else if (s == 10 || s == 11) {
    t += "  basis cc-pVTZ\n";
    if (!(o.kind == 3 && s == 10)) t += "  freeze_core true\n";
    if (s == 11) t += "  scf_type df\n  cc_type df\n";
  } else if (s == 12) t += "  basis cc-pVDZ\n  #NUM_ROOTS 3\n";
  else if (s == 19) t += "  basis cc-pVTZ\n  freeze_core true\n";  // the original writes no basis for 19 (bug, see ledger)
  else if (s == 20 || s == 21 || s == 22) {
    t += "  basis cc-pVTZ\n";
    if (!(o.kind == 3 && s == 21)) t += "  freeze_core true\n";
    t += "  ROOTS_PER_IRREP [3]\n";
  }
  if (m > 1) t += "  reference uhf\n";
  t += "}\n \n";
  const std::string task = o.kind == 2 ? "energy" : "opt";
  std::string meth;
  switch (s) {
    case 1: meth = "blyp-d3bj"; break;
    case 2: meth = "b3lyp-d3bj"; break;
    case 3: meth = "pbeh3c"; break;
    case 4: meth = "m06-2x"; break;
    case 5: meth = "pwpb95-d3bj"; break;
    case 9: meth = "mp2"; break;
    case 10: case 11: meth = "ccsd(t)"; break;
    case 12: meth = "fci"; break;
    case 19: meth = "adc(2)"; break;  // ADC(2)/cc-pVTZ with frozen core: the original leaves methodstr unset (bug)
    case 20: meth = "eom-cc2"; break;
    case 21: meth = "eom-ccsd"; break;
    case 22: meth = "eom-cc3"; break;
    default: throw std::invalid_argument("PSI4 level " + std::to_string(s) + " is not available (the original sets no method for it)");
  }
  if (!o.fch || o.kind != 2) {
    t += task + "('" + meth + "')\n";
  } else {
    if (s < 5) t += "energy, wfn = " + task + "('" + meth + "', return_wfn=True)\n";
    else t += "grad, wfn = gradient('" + meth + "', return_wfn=True)\n";
    t += "fchk_writer = psi4.FCHKWriter(wfn)\n";
    const size_t dot = o.out_path.find_last_of('.');
    t += "fchk_writer.write('" + (dot == std::string::npos ? rtrim(o.out_path) : o.out_path.substr(0, dot)) + ".fch')\n";
  }
  return t;
}

Eigen::MatrixXd read_bndmat(const std::string& path, int n) {
  std::ifstream in(path);
  if (!in) throw std::invalid_argument("Error: Cannot find the bndmat.txt in current folder!");
  std::vector<std::string> L;
  for (std::string l; std::getline(in, l);) {
    if (!l.empty() && l.back() == '\r') l.pop_back();
    L.push_back(l);
  }
  size_t p = L.size();
  for (size_t i = 0; i < L.size(); ++i)
    if (L[i].find("Bond order matrix for all electron") != std::string::npos) {
      p = i;
      break;
    }
  if (p == L.size())
    for (size_t i = 0; i < L.size(); ++i)
      if (L[i].find("***") != std::string::npos) {
        p = i;
        break;
      }
  if (p == L.size()) throw std::invalid_argument("bndmat.txt: matrix title not found");
  Eigen::MatrixXd m = Eigen::MatrixXd::Zero(n, n);
  size_t li = p + 1;  // skip the title line
  for (int ns = 0; ns < n; ns += 5) {
    const int ne = std::min(n, ns + 5);
    ++li;  // one header line per frame
    for (int k = 0; k < n; ++k, ++li) {
      const std::string l = li < L.size() ? L[li] : "";
      for (int j = ns; j < ne; ++j) {
        const size_t c = 6 + static_cast<size_t>(j - ns) * 14;
        const std::string f = c < l.size() ? l.substr(c, 14) : "";
        m(k, j) = trim(f).empty() ? 0.0 : std::stod(f);
      }
    }
  }
  return m;
}

std::string bndmat_gjf_text(const Wavefunction& w, const Eigen::MatrixXd& bo) {
  std::string t = "#P B3LYP/6-31G* geom=connectivity\n\nGenerated by Multiwfn\n\n" + I(netcharge(w), 3) + I(mult(w), 3) + "\n";
  for (const Atom& a : w.atoms) t += name2(a) + " " + xyzA(a, 14, 8) + "\n";
  t += " \n";
  const int n = w.natoms();
  std::vector<std::vector<int>> conn = w.connectivity;
  if (conn.empty()) {  // genconnmat(1,0)
    std::vector<double> covr(kNumElements + 1, 0.0);
    for (const auto& row : data_table("element_covr")) covr[U(static_cast<long long>(row.at(0)))] = row.at(1) / b2a;
    conn.assign(U(n), std::vector<int>(U(n), 0));
    for (int i = 0; i < n; ++i)
      for (int j = i + 1; j < n; ++j) {
        const Vec3& p = w.atoms[U(i)].xyz_bohr;
        const Vec3& q = w.atoms[U(j)].xyz_bohr;
        const double d = std::sqrt((p[0] - q[0]) * (p[0] - q[0]) + (p[1] - q[1]) * (p[1] - q[1]) + (p[2] - q[2]) * (p[2] - q[2]));
        if (d < 1.15 * (covr[U(w.atoms[U(i)].Z)] + covr[U(w.atoms[U(j)].Z)])) conn[U(i)][U(j)] = conn[U(j)][U(i)] = 1;
      }
  }
  for (int i = 0; i < n; ++i) {
    t += I(i + 1, 8);
    for (int j = i + 1; j < n; ++j)
      if (conn[U(i)][U(j)] != 0) t += I(j + 1, 8) + fmt_F(bo(i, j), 8, 4);
    t += "\n";
  }
  return t;
}

}  // namespace openmtf

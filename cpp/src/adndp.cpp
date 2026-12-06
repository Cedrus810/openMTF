// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#include "openmtf/adndp.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>

#include "showmat.hpp"
#include "str2arr.hpp"
#include "fortran_fmt.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/grids.hpp"
#include "openmtf/io.hpp"
#include "openmtf/realspace.hpp"
#include "gtf_build.hpp"
#include "openmtf/wfn_write.hpp"

extern "C" int LAPACKE_dsyev(int matrix_layout, char jobz, char uplo, int n, double* a, int lda, double* w);

namespace openmtf {

namespace {

using detail::fmt_F;

std::string fI(long long v, int w) {
  return detail::fmt_I(v, w);
}
std::string a2(const std::string& s) { return s.size() >= 2 ? s.substr(0, 2) : s + std::string(2 - s.size(), ' '); }

using detail::str2arr;

int elename2idx(std::string e) {
  while (!e.empty() && e.back() == ' ') e.pop_back();
  for (auto& c : e) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
  for (int z = 1; z <= 118; ++z) {
    std::string s(element_symbol(z));
    for (auto& c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    if (s == e) return z;
  }
  return 0;
}

/// showmatgau(mat, label, 0, "f12.6"): full matrix in frames of 5 columns with a centred label line
std::string showmat_f126(const Eigen::MatrixXd& m, const std::string& label) {
  return detail::showmatgau(m, label, 0, "f12.6");
}

/// checkAONAO + loadAONAO (NAONBO.f90): "NAOs in the AO basis:" read with readmatgau in fixed format f(w).4, w and the
/// number of skipped columns taken from the dash line, 5-8 columns per frame. Returns false with the original's error text.
bool load_aonao(const std::string& path, int numbas, int numnao, Eigen::MatrixXd& m, std::string& o) {
  std::ifstream in(path);
  std::vector<std::string> L;
  for (std::string l; std::getline(in, l);) {
    if (!l.empty() && l.back() == '\r') l.pop_back();
    L.push_back(l);
  }
  size_t t = 0;
  while (t < L.size() && L[t].find("NAOs in the AO basis:") == std::string::npos) ++t;
  if (t == L.size()) {
    o += " Error: Cannot found coefficient matrix of NAOs in AO basis in the input file! You must use \"AONAO\" keyword in NBO program!\n"
         " Press ENTER button to return\n";
    return false;
  }
  o += " Loading transformation matrix between original basis and NAO from input file...\n";
  auto rtrim = [](std::string x) {
    while (!x.empty() && x.back() == ' ') x.pop_back();
    return x;
  };
  const std::string dash = rtrim(L.at(t + 3)), head = L.at(t + 2);
  const size_t p = dash.find("- -");
  const int nskip = p == std::string::npos ? 0 : static_cast<int>(p) + 1;
  const int nwid = static_cast<int>(dash.size()) - (static_cast<int>(dash.rfind(' ')) + 1);
  const int w = nwid + 1;
  int ncol = 0;
  for (int c : {8, 7, 6, 5})
    if (head.find(static_cast<char>('0' + c)) != std::string::npos) {
      ncol = c;
      break;
    }
  if (ncol == 0) {
    o += " Error: Unable to load AONAO matrix!\n";
    return false;
  }
  m = Eigen::MatrixXd::Zero(numbas, numnao);
  size_t r = t + 1;  // title line skipped
  const int nf = static_cast<int>(std::ceil(static_cast<float>(numnao) / static_cast<float>(ncol)));
  for (int f = 1; f <= nf; ++f) {
    const int ns = (f - 1) * ncol + 1, ne = f != nf ? f * ncol : numnao;
    r += 3;
    for (int k = 1; k <= numbas; ++k, ++r) {
      const std::string& l = L.at(r);
      for (int j = ns; j <= ne; ++j) {
        const size_t a = static_cast<size_t>(nskip + (j - ns) * w);
        std::string fld = a < l.size() ? l.substr(a, static_cast<size_t>(w)) : "";
        fld.erase(std::remove(fld.begin(), fld.end(), ' '), fld.end());
        m(k - 1, j - 1) = fld.empty() ? 0.0 : std::stod(fld);
      }
    }
  }
  return true;
}

struct Cand {
  double occ = 0;
  Eigen::VectorXd vec;
  std::vector<int> atoms;  // 1-based
};

}  // namespace

std::string adndp_session(const std::string& path, const std::vector<std::string>& actions, std::map<std::string, std::string>* files) {
  const NaoInfo info = read_nbo_output(path);
  const int ncen = info.natoms, nnao = info.nnao;
  std::vector<std::string> name(static_cast<size_t>(ncen));
  std::vector<int> zat(static_cast<size_t>(ncen), 0);
  for (int i = 0; i < nnao; ++i) name[static_cast<size_t>(info.center[static_cast<size_t>(i)])] = a2(info.symbol[static_cast<size_t>(i)]);
  for (int a = 0; a < ncen; ++a) zat[static_cast<size_t>(a)] = elename2idx(name[static_cast<size_t>(a)]);
  auto init = [&](int a) { return info.atom_start[static_cast<size_t>(a - 1)]; };  // 0-based first NAO of atom a (1-based)
  auto nnaoat = [&](int a) { return info.atom_end[static_cast<size_t>(a - 1)] - info.atom_start[static_cast<size_t>(a - 1)]; };
  std::string o;
  int nbasis = nnao;  // assumed equal to the number of NAOs when the Gaussian part is absent
  // the number of basis functions from the Gaussian part
  {
    std::ifstream in(path);
    for (std::string l; std::getline(in, l);)
      if (l.find("basis functions,") != std::string::npos) {
        const int nb = std::stoi(l);
        nbasis = nb;
        o += " The number of basis functions:" + fI(nb, 6) + "\n";
        if (nb != nnao)
          o += " Warning: The number of basis functions is unequal to the number of NAOs, commonly this is because diffuse functions are used. "
               "If then Multiwfn fails to load data from the input file and crashes, or the result is weird, you should remove diffuse functions "
               "and regenerate the files, then try to redo the AdNDP analysis\n This situation is usually safe if NBO >=6.0 is used, while dangerous if NBO 3.1 is used\n";
        break;
      }
  }
  o += " Loading DMNAO matrix...\n \n";
  size_t ia = 0;
  int ispin = 0;
  double bndcrit = 1.7;
  Eigen::MatrixXd D = info.dmnao;
  if (info.open_shell) {
    if (ia < actions.size() && actions[ia].rfind("spin=", 0) == 0) ispin = std::stoi(actions[ia++].substr(5));
    o += " Use which density matrix for AdNDP analysis? 0=Total 1=Alpha 2=Beta\n";
    if (ispin == 1 || ispin == 2) bndcrit /= 2.0;
    if (ispin == 1) D = info.dmnao_alpha;
    if (ispin == 2) D = info.dmnao_beta;
  }
  double nele = 0;
  for (int i = 0; i < nnao; ++i) nele = nele + D(i, i);
  o += " Number of electrons of this density matrix:" + fmt_F(nele, 12, 5) + "\n";
  double rem = 0;
  for (int i = 0; i < nnao; ++i)
    if (info.set_spin[static_cast<size_t>(i)][static_cast<size_t>(ispin)] == "Cor") {
      D(i, i) = 0;
      rem = rem + info.occupancy[static_cast<size_t>(i)][static_cast<size_t>(ispin)];
    }
  o += " Note: Contributions from core NAOs to density matrix (" + fmt_F(rem, 10, 3) +
       " e) have been eliminated by setting corresponding diagonal terms of density matrix to zero\n";
  o += " Note: Default exhaustive search list is the entire system\n \n";
  o += "       ======== Adaptive natural density partitioning (AdNDP) ========\n";
  const int nlencandi = 100 * ncen;
  std::vector<Cand> candi, saved, oldsaved;
  Eigen::MatrixXd oldD;
  bool have_old = false;
  int ncenana = 1, oldncenana = 1, numprint = 100;
  bool detail = false;
  Eigen::MatrixXd aonao, fmat;  // loaded on first use (AONAO and Fmat stay allocated in the original)
  bool have_aonao = false, have_fmat = false;
  std::vector<int> search(static_cast<size_t>(ncen));
  for (int i = 0; i < ncen; ++i) search[static_cast<size_t>(i)] = i + 1;
  auto block_eig = [&](const std::vector<int>& atoms, Eigen::VectorXd& val, Eigen::MatrixXd& vec) {
    int n = 0;
    for (int a : atoms) n += nnaoat(a);
    Eigen::MatrixXd B(n, n);
    int r0 = 0;
    for (int a : atoms) {
      int c0 = 0;
      for (int b : atoms) {
        B.block(r0, c0, nnaoat(a), nnaoat(b)) = D.block(init(a), init(b), nnaoat(a), nnaoat(b));
        c0 += nnaoat(b);
      }
      r0 += nnaoat(a);
    }
    val.resize(n);
    LAPACKE_dsyev(102, 'V', 'U', n, B.data(), n, val.data());
    vec = B;
  };
  auto to_full = [&](const std::vector<int>& atoms, const Eigen::MatrixXd& vec, int col) {
    Eigen::VectorXd v = Eigen::VectorXd::Zero(nnao);
    int r = 0;
    for (int a : atoms) {
      v.segment(init(a), nnaoat(a)) = vec.block(r, col, nnaoat(a), 1);
      r += nnaoat(a);
    }
    return v;
  };
  auto atomlist = [&](const std::vector<int>& atoms) {
    std::string s;
    for (size_t k = 0; k < atoms.size(); ++k) {
      if (k > 0 && k % 9 == 0) s += "\n";
      s += fI(atoms[k], 4) + name[static_cast<size_t>(atoms[k] - 1)];
    }
    return s;
  };
  auto print_list = [&](const std::vector<int>& lst) {
    std::string s;
    for (size_t i = 0; i < lst.size(); ++i) {
      s += fI(lst[i], 5) + "(" + name[static_cast<size_t>(lst[i] - 1)] + ")";
      if ((i + 1) % 8 == 0) s += "\n";
    }
    return s + "\n";
  };
  int isel = 0;
  for (size_t step = ia; step <= actions.size(); ++step) {
    if (isel != 5 && isel != 13 && isel != 16) {  // sort candidates (full double-loop exchange) and print
      for (size_t i = 0; i < candi.size(); ++i)
        for (size_t j = 0; j < candi.size(); ++j)
          if (candi[i].occ > candi[j].occ) std::swap(candi[i], candi[j]);
      if (!candi.empty()) {
        if (static_cast<int>(candi.size()) > numprint)
          o += " Note: Only" + fI(numprint, 6) + " candidate orbitals with highest occupancy are printed (This threshold can be changed via suboption 2 of option -2\n";
        o += "   ---- Current candidate orbital list, sorted according to occupation ----\n";
        for (int i = std::min(static_cast<int>(candi.size()), numprint); i >= 1; --i)
          o += " #" + fI(i, 4) + " Occ:" + fmt_F(candi[static_cast<size_t>(i - 1)].occ, 7, 4) + " Atom:" + atomlist(candi[static_cast<size_t>(i - 1)].atoms) + "\n";
        o += " \n";
      } else {
        o += " Note: Candidate orbital list is empty currently\n";
      }
    }
    double re = 0;
    for (int a : search)
      for (int i = init(a); i < init(a) + nnaoat(a); ++i) re = re + D(i, i);
    o += " Residual valence electrons of all atoms in the search list:" + fmt_F(re, 12, 6) + "\n";
    if (step == actions.size()) break;  // -10: return
    const std::string& act = actions[step];
    const auto c = act.find(':');
    const std::string k = act.substr(0, c), v = c == std::string::npos ? "" : act.substr(c + 1);
    if (k == "pick") {
      isel = 0;
      std::vector<int> pk;
      if (v.find(',') != std::string::npos || v.find('-') != std::string::npos) {
        pk = str2arr(v);
        o += fI(static_cast<long long>(pk.size()), 5) + " orbitals are picked out\n";
      } else {
        for (int i = 1; i <= std::stoi(v); ++i) pk.push_back(i);
      }
      if (std::any_of(pk.begin(), pk.end(), [&](int x) { return x > static_cast<int>(candi.size()); })) {
        o += " Error: Index of any orbital to be picked out should not be larger than the total number of candidate orbitals!\n Press ENTER button to continue\n";
        continue;
      }
      for (int p : pk) {
        const Cand& cd = candi[static_cast<size_t>(p - 1)];
        saved.push_back(cd);
        D -= cd.occ * cd.vec * cd.vec.transpose();
      }
      for (size_t q = 0; q < pk.size(); ++q) {  // make the candidate list contiguous
        const int p = pk[q];
        candi.erase(candi.begin() + (p - 1));
        for (size_t r = q + 1; r < pk.size(); ++r)
          if (pk[r] > p) --pk[r];
      }
      std::vector<int> use(candi.size(), 0);
      for (size_t i = 0; i < candi.size(); ++i) {
        if (use[i]) continue;
        int s = 1;
        for (size_t j = 0; j < candi.size(); ++j)
          if (candi[j].atoms == candi[i].atoms) use[j] = s++;
      }
      for (size_t i = 0; i < candi.size(); ++i) {
        Eigen::VectorXd val;
        Eigen::MatrixXd vec;
        block_eig(candi[i].atoms, val, vec);
        const int iu = static_cast<int>(val.size()) - use[i];
        candi[i].occ = val[iu];
        candi[i].vec = to_full(candi[i].atoms, vec, iu);
      }
      o += fI(static_cast<long long>(candi.size()), 4) + " candidate orbitals remain\n";
    } else if (k == "comb" || k == "search") {
      isel = k == "comb" ? 1 : 2;
      std::vector<int> comb;
      if (isel == 1) {
        if (v.find('a') != std::string::npos) {
          ncenana = ncen;
          for (int i = 1; i <= ncen; ++i) comb.push_back(i);
        } else {
          comb = str2arr(v);
          if (std::any_of(comb.begin(), comb.end(), [&](int x) { return x > ncen || x <= 0; })) {
            o += " Error: Some inputted atom indices exceeded valid range!\n";
            continue;
          }
          ncenana = static_cast<int>(comb.size());
        }
      } else {
        o += " Exhaustively searching " + fI(ncenana, 2) + "-center orbitals, please wait...\n";
      }
      const int lens = static_cast<int>(search.size());
      std::vector<int> idx(static_cast<size_t>(ncenana));
      for (int i = 0; i < ncenana; ++i) idx[static_cast<size_t>(i)] = i + 1;
      if (isel == 2) {
        comb.assign(static_cast<size_t>(ncenana), 0);
        for (int i = 0; i < ncenana; ++i) comb[static_cast<size_t>(i)] = search[static_cast<size_t>(idx[static_cast<size_t>(i)] - 1)];
      }
      candi.clear();
      long long ntot = 0;
      int ipos = ncenana;
      bool doit = true, overflow = false;
      while (ipos > 0) {
        if (doit) {
          ++ntot;
          if (detail) {
            o += " Searching atom";
            for (int a : comb) o += fI(a, 5);
            o += "\n";
          }
          Eigen::VectorXd val;
          Eigen::MatrixXd vec;
          block_eig(comb, val, vec);
          if (isel == 2 && detail) {
            o += " Eigenvalues:\n";
            for (int q = 0; q < val.size(); q += 10) {
              for (int r = q; r < std::min(static_cast<int>(val.size()), q + 10); ++r) o += fmt_F(val[r], 7, 4);
              o += "\n";
            }
          }
          for (int q = static_cast<int>(val.size()) - 1; q >= 0; --q) {
            if (!(val[q] > bndcrit || isel == 1)) break;
            if (isel == 2 && detail) o += "Found the " + fI(static_cast<long long>(candi.size() + 1), 4) + "th candidate orbital with occupation:" + fmt_F(val[q], 8, 4) + "\n";
            if (static_cast<int>(candi.size()) + 1 > nlencandi) {
              o += " Error: Candidate orbital list is overflowed! The direct way of solving this problem is increasing \"nlencandi\" in AdNDP.f90 in Multiwfn "
                   "source code package and then recompile the code. However, it is more likely that you were searching AdNDP orbitals in an incorrect way, "
                   "such as occupation threshold is too low, high-occupancy orbitals with lower number of centers were not picked out, etc.\n Press ENTER button to continue\n";
              overflow = true;
              break;
            }
            Cand cd;
            cd.occ = val[q];
            cd.atoms = comb;
            cd.vec = to_full(comb, vec, q);
            candi.push_back(cd);
          }
          if (overflow) break;
          if (detail) o += " \n";
        }
        if (isel == 1) break;
        doit = false;
        ++idx[static_cast<size_t>(ipos - 1)];
        if (idx[static_cast<size_t>(ipos - 1)] > lens) {
          --ipos;
          continue;
        }
        if (ipos < ncenana) {
          ++ipos;
          idx[static_cast<size_t>(ipos - 1)] = idx[static_cast<size_t>(ipos - 2)];
          continue;
        }
        doit = true;
        for (int i = 0; i < ncenana; ++i) comb[static_cast<size_t>(i)] = search[static_cast<size_t>(idx[static_cast<size_t>(i)] - 1)];
      }
      if (isel == 2) o += " Tried" + fI(ntot, 9) + " combinations, totally found" + fI(static_cast<long long>(candi.size()), 9) + " candidate orbitals\n\n";
      if (ncenana < lens && isel == 2) ++ncenana;
    } else if (k == "ncen") {
      isel = 3;
      const int n = std::stoi(v);
      if (n > static_cast<int>(search.size())) o += " Error: The number of centers to be searched exceeds valid range!\n";
      else ncenana = n;
    } else if (k == "thres") {
      isel = 4;
      bndcrit = std::stod(v);
    } else if (k == "show") {
      isel = 5;
      o += "                          ---- AdNDP orbital list ----\n";
      double tot = 0;
      for (size_t i = 0; i < saved.size(); ++i) {
        o += " #" + fI(static_cast<long long>(i + 1), 5) + " Occ:" + fmt_F(saved[i].occ, 8, 4) + " Atom:" + atomlist(saved[i].atoms) + "\n";
        tot = tot + saved[i].occ;
      }
      o += " Total occupation number in above orbitals:" + fmt_F(tot, 10, 4) + "\n\n";
    } else if (k == "del") {
      isel = 6;
      const auto r = str2arr(v.substr(0, v.find(','))), r2 = str2arr(v.substr(v.find(',') + 1));
      const int lo = r.at(0), hi = r2.at(0);
      if (hi <= static_cast<int>(saved.size())) saved.erase(saved.begin() + (lo - 1), saved.begin() + hi);
      else o += " Error: Index exceeded valid range\n";
    } else if (k == "save") {
      isel = 11;
      oldD = D, oldsaved = saved, oldncenana = ncenana, have_old = true;
      o += " Done, current density matrix in NAO basis and AdNDP orbital list has been saved\n";
    } else if (k == "load") {
      isel = 12;
      if (!have_old) {
        o += " Error: Density matrix in NAO basis has not been saved before!\n";
      } else {
        D = oldD, saved = oldsaved, ncenana = oldncenana;
        o += " Done, the saved density matrix in NAO basis and AdNDP orbital list has been recovered\n \n";
      }
    } else if (k == "resid") {
      isel = 13;
      o += " Residual valence electrons on each atom in the search list:\n";
      for (int a : search) {
        double r = 0;
        for (int i = init(a); i < init(a) + nnaoat(a); ++i) r = r + D(i, i);
        o += fI(a, 8) + name[static_cast<size_t>(a - 1)] + ":" + fmt_F(r, 8, 4);
        if (a % 4 == 0) o += "\n";
      }
      o += " \n";
    } else if (k == "comp") {  // 15: composition of saved orbitals v ("i,j,..."), then 0 returns
      isel = 15;
      const double compthres = 0.5;  // settings.ini compthres
      auto lc = [](std::string x) {
        for (auto& ch : x) ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
        return x;
      };
      auto pad = [](std::string x, size_t n) { return x.size() >= n ? x.substr(0, n) : x + std::string(n - x.size(), ' '); };
      auto shn = [&](const std::string& x) { return lc(x.size() >= 3 ? x.substr(x.size() - 3) : std::string(3 - x.size(), ' ') + x); };
      const int nsh = static_cast<int>(info.shell_name.size());
      std::vector<int> sh_first(static_cast<size_t>(nsh), -1);
      for (int i = nnao - 1; i >= 0; --i) sh_first[static_cast<size_t>(info.shell_index[static_cast<size_t>(i)])] = i;
      std::vector<int> req;
      std::stringstream ss(v);
      for (std::string t; std::getline(ss, t, ',');) req.push_back(std::stoi(t));
      req.push_back(0);
      for (int io : req) {
        o += " \n Analyze which orbital? e.g. 5\n Input 0 can return\n";
        if (io == 0) break;
        if (io < 0 || io > static_cast<int>(saved.size())) {
          o += " Error: The orbital index should between  1 and" + fI(static_cast<long long>(saved.size()), 7) + "\n";
          continue;
        }
        o += " Terms whose absolute contribution > " + fmt_F(compthres, 6, 3) + " % are printed. This threshold can be changed by \"compthres\" in settings.ini\n \n";
        o += "    NAO#   Center   Label      Type    Composition\n";
        Eigen::VectorXd shcomp = Eigen::VectorXd::Zero(nsh), atmcomp = Eigen::VectorXd::Zero(ncen);
        double ryd = 0;
        const Eigen::VectorXd& sv = saved[static_cast<size_t>(io - 1)].vec;
        for (int i = 0; i < nnao; ++i) {
          const double tc = sv[i] * sv[i] * 100;
          const std::string& st = info.set_spin[static_cast<size_t>(i)][static_cast<size_t>(ispin)];
          if (st == "Ryd") ryd = ryd + tc;
          shcomp[info.shell_index[static_cast<size_t>(i)]] += tc;
          atmcomp[info.center[static_cast<size_t>(i)]] += tc;
          if (std::abs(tc) < compthres) continue;
          o += fI(i + 1, 8) + fI(info.center[static_cast<size_t>(i)] + 1, 5) + "(" + pad(info.symbol[static_cast<size_t>(i)], 2) + ")    " +
               pad(lc(info.type[static_cast<size_t>(i)]), 7) + "  " + st + "(" + shn(info.shell[static_cast<size_t>(i)]) + ")" + fmt_F(tc, 10, 3) + "%\n";
        }
        o += " \n Condensed NAO terms to shells:\n";
        for (int sh = 0; sh < nsh; ++sh) {
          if (std::abs(shcomp[sh]) < compthres) continue;
          const int ic = info.shell_center[static_cast<size_t>(sh)], f0 = sh_first[static_cast<size_t>(sh)];
          o += "   Atom:" + fI(ic + 1, 6) + "(" + name[static_cast<size_t>(ic)] + ")  Shell:" + fI(sh + 1, 6) + "(" + shn(info.shell[static_cast<size_t>(f0)]) + " " +
               info.set_spin[static_cast<size_t>(f0)][static_cast<size_t>(ispin)] + ")" + fmt_F(shcomp[sh], 10, 3) + "%\n";
        }
        o += " \n Condensed NAO terms to atoms:\n   Center   Composition\n";
        for (int a = 0; a < ncen; ++a) {
          if (std::abs(atmcomp[a]) < compthres) continue;
          o += fI(a + 1, 6) + "(" + name[static_cast<size_t>(a)] + ")" + fmt_F(atmcomp[a], 10, 3) + "%\n";
        }
        o += " \n Rydberg composition:" + fmt_F(ryd, 10, 3) + "%\n";
      }
    } else if (k == "ene") {  // 16: energies of saved orbitals; v = Fock file (lower triangle, or $FOCK of a .47 file)
      isel = 16;
      if (saved.empty()) {
        o += " Error: You need to pick out at least one orbital!\n \n";
        continue;
      }
      if (!have_fmat) {
        o += " Input the file recording Fock matrix in original basis functions in lower triangular form, e.g. C:\\fock.txt\n"
             " Note: If the suffix is .47, the Fock matrix will be directly loaded from it\n";
        std::ifstream fin(v);
        if (!fin) {
          o += " Error: Unable to find this file!\n";
          continue;
        }
        std::vector<std::string> fl;
        for (std::string l; std::getline(fin, l);) fl.push_back(l);
        size_t l0 = 0;
        if (v.find(".47") != std::string::npos) {
          while (l0 < fl.size() && fl[l0].find("$FOCK") == std::string::npos) ++l0;
          if (l0 == fl.size()) {
            o += " Error: Unable to find $FOCK field in this file!\n";
            continue;
          }
          ++l0;
          o += " Loading Fock matrix from .47 file...\n";
        }
        std::vector<double> num;  // list-directed reading of the following numbers
        const size_t need = static_cast<size_t>(nbasis) * static_cast<size_t>(nbasis + 1) / 2 * (info.open_shell && ispin == 2 ? 2 : 1);
        for (size_t l = l0; l < fl.size() && num.size() < need; ++l) {
          std::string x = fl[l];
          for (auto& ch : x)
            if (ch == ',') ch = ' ';
            else if (ch == 'D' || ch == 'd') ch = 'E';
          std::stringstream ls(x);
          for (std::string t; ls >> t && num.size() < need;) num.push_back(std::stod(t));
        }
        if (info.open_shell && ispin == 0) {
          // the original keeps the loaded (alpha) Fmat allocated after this error, so a later 16 would silently use it
          // (original bug, fixed: nothing is kept)
          o += " Error: This is an open-shell system but you selected analyzing total density, in this case orbital energy cannot be printed\n\n";
          continue;
        }
        if (num.size() < need) throw std::runtime_error("adndp: Fock matrix file is too short: " + v);
        fmat.resize(nbasis, nbasis);
        size_t q = info.open_shell && ispin == 2 ? need / 2 : 0;
        for (int i = 0; i < nbasis; ++i)
          for (int j = 0; j <= i; ++j) fmat(i, j) = fmat(j, i) = num[q++];
        have_fmat = true;
      }
      if (!have_aonao) {
        if (!load_aonao(path, nbasis, nnao, aonao, o)) continue;
        have_aonao = true;
      }
      Eigen::MatrixXd sv(nnao, static_cast<Eigen::Index>(saved.size()));
      for (size_t i = 0; i < saved.size(); ++i) sv.col(static_cast<Eigen::Index>(i)) = saved[i].vec;
      const Eigen::MatrixXd cb = aonao * sv;
      const Eigen::MatrixXd em = cb.transpose() * fmat * cb;
      o += "\n Energy of picked AdNDP orbitals:\n";
      for (size_t i = 0; i < saved.size(); ++i) {
        const double e = em(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(i));
        o += " Orbital:" + fI(static_cast<long long>(i + 1), 6) + "  Energy (a.u./eV):" + fmt_F(e, 12, 6) + fmt_F(e * 27.2113838, 12, 4) + "\n";
      }
      o += " \n";
    } else if (k == "mwfn" || k == "cubesaved" || k == "cubecandi") {
      // 14: all saved orbitals into AdNDP.mwfn; 9/10: saved/candidate orbitals as cube files (v = "GRID:LIST[:FCH]",
      // setgrid options 1-3). The basis comes from the .fch/.fchk beside the input file (else the path given).
      isel = k == "mwfn" ? 14 : (k == "cubesaved" ? 9 : 10);
      std::vector<std::string> vv;
      {
        std::stringstream ss(v);
        for (std::string t; std::getline(ss, t, ':');) vv.push_back(t);
      }
      const std::string given = isel == 14 ? v : (vv.size() > 2 ? vv[2] : "");
      std::string fch;
      auto exists = [](const std::string& f) { return static_cast<bool>(std::ifstream(f)); };
      const std::string stem = path.size() >= 3 ? path.substr(0, path.size() - 3) : path;
      if (exists(stem + "fch")) fch = stem + "fch";
      else if (exists(stem + "fchk")) fch = stem + "fchk";
      if (fch.empty()) {
        o += " Input path of corresponding .fch file, e.g. C:\\test.fch\n";
        if (!exists(given)) {
          o += " Error: File cannot be found! Hence orbitals cannot be visualized\n \n";
          continue;
        }
        fch = given;
      }
      if (!have_aonao) {
        if (!load_aonao(path, nbasis, nnao, aonao, o)) continue;
        have_aonao = true;
      }
      o += " Loading " + fch + "\n";
      Wavefunction w = read_fch(fch);
      if (isel != 14) {  // readfchadndp: GTF expansion of the AdNDP orbitals, then setgrid(0) and savecubmat(4)
        const std::vector<Cand>& src = isel == 9 ? saved : candi;
        const int nb = w.basis ? w.basis->nbasis() : 0;
        if (nb != nbasis) throw std::runtime_error("adndp: " + fch + " has " + std::to_string(nb) + " basis functions, the NBO output " + std::to_string(nbasis));
        Eigen::MatrixXd c(static_cast<Eigen::Index>(src.size()), nb);
        for (size_t i = 0; i < src.size(); ++i) c.row(static_cast<Eigen::Index>(i)) = (aonao * src[i].vec).transpose();
        w.basis_coef = c;
        w.occ.resize(src.size());
        for (size_t i = 0; i < src.size(); ++i) w.occ[i] = src[i].occ;
        w.energy.assign(src.size(), 0.0);
        w.spin.assign(src.size(), Spin::AlphaBeta);
        w.kind = WfnKind::RestrictedMC;
        detail::regenerate_gtf_coef(w);
        o += " \n Please select a method to set up grid\n"
             " -10 Set extension distance of grid range for mode 1~4, current:  6.000 Bohr\n"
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
        const int gsel = std::stoi(vv.at(0));
        if (gsel < 1 || gsel > 3) throw std::runtime_error("adndp: cube grid option " + vv.at(0) + " (only setgrid options 1-3)");
        const GridSpec g = grid_quality(w, gsel);
        const double ex = g.org[0] + g.dx * (g.nx - 1), ey = g.org[1] + g.dy * (g.ny - 1), ez = g.org[2] + g.dz * (g.nz - 1);
        o += " Coordinate of origin in X,Y,Z is   " + fmt_F(g.org[0], 12, 6) + fmt_F(g.org[1], 12, 6) + fmt_F(g.org[2], 12, 6) + " Bohr\n";
        o += " Coordinate of end point in X,Y,Z is" + fmt_F(ex, 12, 6) + fmt_F(ey, 12, 6) + fmt_F(ez, 12, 6) + " Bohr\n";
        o += " Grid spacing in X,Y,Z is" + fmt_F(g.dx, 12, 6) + fmt_F(g.dy, 12, 6) + fmt_F(g.dz, 12, 6) + " Bohr\n";
        o += " Number of points in X,Y,Z is" + fI(g.nx, 5) + fI(g.ny, 5) + fI(g.nz, 5) + "   Total:" + fI(static_cast<long long>(g.size()), 12) + "\n";
        o += std::string(" \n Input index range of ") + (isel == 9 ? "AdNDP" : "candidate") +
             " orbitals to be exported\n e.g. 1-3,8,10-12 corresponds to 1,2,3,8,10,11,12\n";
        const std::vector<int> lst = str2arr(vv.at(1));
        if (std::any_of(lst.begin(), lst.end(), [&](int x) { return x > static_cast<int>(src.size()); }))
          throw std::runtime_error("adndp: orbital index exceeds " + std::to_string(src.size()));  // the original asks again
        for (int io : lst) {
          o += " Calculating grid data for orbital" + fI(io, 6) + ", please wait...\n";
          FuncParams par;
          par.orbital = io - 1;
          Eigen::VectorXd val = evaluate_grid(w, Func::OrbitalValue, g, par);
          if (val.sum() < 0) val = -val;
          char nm[32];
          std::snprintf(nm, sizeof nm, "%s%04d.cub", isel == 9 ? "AdNDPorb" : "candiorb", io);
          if (files) (*files)[nm] = cube_text(w, g, val);
          o += std::string(" ") + nm + " has been exported to current folder\n";
        }
        o += " \n";
        continue;
      }
      const int nb = w.basis ? w.basis->nbasis() : 0;
      if (nb != nbasis) throw std::runtime_error("adndp: " + fch + " has " + std::to_string(nb) + " basis functions, the NBO output " + std::to_string(nbasis));
      // wfntype=3; CObasa(:,1:numsaved) = AONAO * savedvec^T, all other coefficients, occupations and energies zero; nmo = nbasis
      w.kind = WfnKind::RestrictedMC;
      Eigen::MatrixXd c = Eigen::MatrixXd::Zero(nb, nb);
      std::vector<double> occ(static_cast<size_t>(nb), 0.0);
      for (size_t i = 0; i < saved.size(); ++i) {
        c.row(static_cast<Eigen::Index>(i)) = (aonao * saved[i].vec).transpose();
        occ[i] = saved[i].occ;
      }
      w.basis_coef = c;
      w.occ = occ;
      w.energy.assign(static_cast<size_t>(nb), 0.0);
      w.spin.resize(static_cast<size_t>(nb));
      w.orbital_sym.clear();
      if (files) (*files)["AdNDP.mwfn"] = mwfn_text(w, 0);
      o += " Done! All AdNDP orbitals have been exported to AdNDP.mwfn in current folder\n \n";
    } else if (k == "detail") {
      isel = -2;
      detail = !detail;
    } else if (k == "nprint") {
      isel = -2;
      numprint = std::stoi(v);
    } else if (k == "dmnao") {
      isel = -2;
      if (files) (*files)["DMNAO.txt"] = showmat_f126(D, "Density matrix in NAO basis");
      o += " Done, density matrix in NAO basis has been saved to DMNAO.txt in current folder\n";
    } else if (k == "list") {  // adndpdeflist
      isel = -1;
      std::vector<int> tmp = search;
      auto cur = [&](bool nospace) {
        if (tmp.empty()) return std::string(" Current search list is empty\n");
        return std::string(nospace ? "Currently" : " Currently") + fI(static_cast<long long>(tmp.size()), 5) + " atoms are present in the search list:\n" + print_list(tmp);
      };
      o += cur(false) + " \n";
      std::stringstream ss(v);
      for (std::string cmd; std::getline(ss, cmd, '/');) {
        if (cmd == "list") {
          o += cur(false) + " \n";
        } else if (cmd == "q") {
          o += " \n";
          break;
        } else if (cmd == "x") {
          search = tmp;
          o += " Search list has been saved\n" + cur(true) + " \n";
          break;
        } else if (cmd == "addall") {
          tmp.clear();
          for (int i = 1; i <= ncen; ++i) tmp.push_back(i);
          o += " Done!\n";
        } else if (cmd == "clean") {
          tmp.clear();
          o += " Done!\n";
        } else if (cmd.rfind("ae", 0) == 0 || cmd.rfind("de", 0) == 0) {
          const std::string en = cmd.size() > 3 ? cmd.substr(3, 2) : "";
          const int z = elename2idx(en);
          if (z == 0) {
            o += " Error: Unrecognizable element name " + a2(en) + "\n";
            continue;
          }
          if (cmd[0] == 'a') {
            for (int i = 1; i <= ncen; ++i)
              if (zat[static_cast<size_t>(i - 1)] == z && std::find(tmp.begin(), tmp.end(), i) == tmp.end()) tmp.push_back(i);
          } else {
            tmp.erase(std::remove_if(tmp.begin(), tmp.end(), [&](int i) { return zat[static_cast<size_t>(i - 1)] == z; }), tmp.end());
          }
          o += " Done!\n";
        } else if (cmd.rfind("a ", 0) == 0 || cmd.rfind("d ", 0) == 0) {
          const auto lst = str2arr(cmd.substr(2));
          if (cmd[0] == 'a') {
            for (int x : lst)
              if (std::find(tmp.begin(), tmp.end(), x) == tmp.end()) tmp.push_back(x);
          } else {
            tmp.erase(std::remove_if(tmp.begin(), tmp.end(), [&](int i) { return std::find(lst.begin(), lst.end(), i) != lst.end(); }), tmp.end());
          }
          o += " Done!\n";
        } else {
          o += " Error: Unrecognizable input\n";
        }
      }
    } else {
      throw std::invalid_argument("adndp: unknown action " + act);
    }
  }
  return o;
}

}  // namespace openmtf

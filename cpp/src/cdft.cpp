// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#include "openmtf/cdft.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>

#include <Eigen/Dense>

#include "fortran_fmt.hpp"
#include "openmtf/density.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/errors.hpp"
#include "openmtf/fuzzy.hpp"
#include "openmtf/grids.hpp"
#include "openmtf/intgrid.hpp"
#include "openmtf/io.hpp"
#include "openmtf/orbloc.hpp"
#include "openmtf/realspace.hpp"
#include "homo.hpp"
#include "promol.hpp"

namespace openmtf {

namespace {

using detail::fmt_F;
using detail::fmt_I;
using detail::homo_index;
constexpr double kAu2eV = 27.2113838, kB2A = kBohrToAngstrom;

/// list-directed output of a character string: a leading blank, records of 80 columns
std::string ld(const std::string& s) {
  std::string o = " " + s.substr(0, std::min<size_t>(79, s.size())) + "\n";
  for (size_t p = 79; p < s.size(); p += 79) o += " " + s.substr(p, 79) + "\n";
  return o;
}

std::string name2(const Wavefunction& w, int i) {  // a(i)%name
  std::string s(element_symbol(w.atoms[static_cast<size_t>(i)].Z));
  s.resize(2, ' ');
  return s;
}

int wfntype(const Wavefunction& w) { return static_cast<int>(w.kind); }

double homo_energy(const Wavefunction& w, std::pair<int, int> h) {  // max(MOene(idxHOMO),MOene(idxHOMOb))
  auto e = [&](int i) { return i >= 1 && i <= w.nmo() ? w.energy[static_cast<size_t>(i - 1)] : -1e300; };
  const double v = std::max(e(h.first), e(h.second));
  return v == -1e300 ? 0.0 : v;
}

/// genHirshfeld (population.f90:5776): single-centre grids (all radpot*sphpot points), built-in free-atom densities
std::vector<double> gen_hirshfeld(const Wavefunction& w, int nthreads) {
  const int n = w.natoms();
  const MolecularGrid g = becke_grid(w, 75, 434, 0.0, nthreads);
  EvalOptions eo;
  eo.nthreads = nthreads;
  const Eigen::VectorXd rho = evaluate(w, Func::Rho, g.pts, {}, eo);
  std::vector<double> q(static_cast<size_t>(n), 0.0);
  std::vector<double> self(g.pts.size()), promol(g.pts.size());
#pragma omp parallel for num_threads(nthreads) schedule(dynamic, 256)
  for (size_t k = 0; k < g.pts.size(); ++k) {
    double pm = 0, sf = 0;
    for (int j = 0; j < n; ++j) {
      double r, gr[3];
      detail::promol_atom(w, j, g.pts[k], 1, r, gr);
      pm = pm + r;
      if (j == g.atom[k]) sf = r;
    }
    promol[k] = pm, self[k] = sf;
  }
  for (int i = 0; i < n; ++i) {
    double t = 0;
    for (size_t k = 0; k < g.pts.size(); ++k) {
      if (g.atom[k] != i || promol[k] == 0.0) continue;
      t = t - self[k] / promol[k] * rho(static_cast<Eigen::Index>(k)) * g.w_grid[k];
    }
    const Atom& a = w.atoms[static_cast<size_t>(i)];
    const int edf = w.edf_core_electrons.empty() ? 0 : w.edf_core_electrons[static_cast<size_t>(i)];
    q[static_cast<size_t>(i)] = a.nuclear_charge + edf + t;
  }
  return q;
}

std::string setgrid_text(const Wavefunction& w, double aug3D, int sel, GridSpec& g) {
  std::string o = " \n Please select a method to set up grid\n -10 Set extension distance of grid range for mode 1~4, current:" + fmt_F(aug3D, 7, 3) +
                  " Bohr\n"
                  " 1 Low-quality grid,    covering whole system, about 125000 points in total\n"
                  " 2 Medium-quality grid, covering whole system, about 512000 points in total\n"
                  " 3 High-quality grid,   covering whole system, about 1728000 points in total\n"
                  " 4 Input the number of points or grid spacing in X,Y,Z, covering whole system\n"
                  " 5 Input original point, grid spacings, and the number of points\n"
                  " 6 Input center coordinate, number of points and extension distance\n"
                  " 7 The same as 6, but input two atoms, the midpoint will be defined as center\n"
                  " 8 Use grid setting of another cube file\n"
                  " 10 Set box of grid data visually using a GUI window\n"
                  " 11 Select a set of atoms, set extension distance around them and grid spacing\n"
                  " 100 Load a set of points from external file\n";
  if (sel < 1 || sel > 3) throw Unsupported("cdft: setgrid option " + std::to_string(sel) + " (only 1-3)");
  g = grid_quality(w, sel, aug3D);
  const double ex = g.org[0] + g.dx * (g.nx - 1), ey = g.org[1] + g.dy * (g.ny - 1), ez = g.org[2] + g.dz * (g.nz - 1);
  o += " Coordinate of origin in X,Y,Z is   " + fmt_F(g.org[0], 12, 6) + fmt_F(g.org[1], 12, 6) + fmt_F(g.org[2], 12, 6) + " Bohr\n";
  o += " Coordinate of end point in X,Y,Z is" + fmt_F(ex, 12, 6) + fmt_F(ey, 12, 6) + fmt_F(ez, 12, 6) + " Bohr\n";
  o += " Grid spacing in X,Y,Z is" + fmt_F(g.dx, 12, 6) + fmt_F(g.dy, 12, 6) + fmt_F(g.dz, 12, 6) + " Bohr\n";
  o += " Number of points in X,Y,Z is" + fmt_I(g.nx, 5) + fmt_I(g.ny, 5) + fmt_I(g.nz, 5) + "   Total:" + fmt_I(static_cast<long long>(g.size()), 12) + "\n";
  return o;
}

std::vector<std::string> split(const std::string& s, char c) {
  std::vector<std::string> r;
  std::stringstream ss(s);
  for (std::string t; std::getline(ss, t, c);) r.push_back(t);
  return r;
}

/// coordinate consistency check of options 3 and 9 (the z of the state atom is printed correctly here)
std::string coord_check(const Wavefunction& ref, const Wavefunction& w, const std::string& state) {
  std::string o;
  for (int i = 0; i < std::min(ref.natoms(), w.natoms()); ++i) {
    const Vec3 &a = ref.atoms[static_cast<size_t>(i)].xyz_bohr, &b = w.atoms[static_cast<size_t>(i)].xyz_bohr;
    const double d = std::sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2])) * kB2A;
    if (d > 0.05) {
      o += " Warning: Coodinate of atom" + fmt_I(i + 1, 5) + " in " + state + " state file is different to that in N state file!\n";
      o += " X,Y,Z of the atom in N state file:  " + fmt_F(a[0] * kB2A, 11, 5) + fmt_F(a[1] * kB2A, 11, 5) + fmt_F(a[2] * kB2A, 11, 5) + " Angstrom\n";
      o += " X,Y,Z of the atom in " + state + " state file:" + fmt_F(b[0] * kB2A, 11, 5) + fmt_F(b[1] * kB2A, 11, 5) + fmt_F(b[2] * kB2A, 11, 5) +
           " Angstrom\n";
      o += " You need to carefully check input files of quantum chemistry program for generating the wavefunction files so that all atomic "
           "coordinates in these files are completely identical, otherwise the resulting density difference will be fully meaningless!\n"
           " Press ENTER button to continue\n";
      break;
    }
  }
  return o;
}

}  // namespace

std::string cdft_session(const std::string& path, const std::vector<std::string>& actions, std::map<std::string, std::string>* files, int nthreads) {
  Wavefunction cur = read_wavefunction(path);
  EvalOptions eo;
  eo.nthreads = nthreads;
  int np = 1, nq = 1, iwcubic = 0, iqc = 1;
  int npa = 1, npb = 1, nqa = 1, nqb = 1;  // 12 (DD_opsh) degeneracies
  double orbwei_delta = 0.1, cubfac = 1.0, aug3D = 6.0;
  std::string o;
  o += "\n !!! NOTE: If this module is used in your research, please NOT ONLY cite original papers of Multiwfn, BUT ALSO cite the following "
       "book chapter, which comprehensively introduced feature and implementation of this module:\n";
  o += " Tian Lu, Qinxue Chen. Realization of Conceptual Density Functional Theory and Information-Theoretic Approach in Multiwfn Program. In "
       "Conceptual Density Functional Theory, WILEY-VCH GmbH: Weinheim (2022); pp 631-647 DOI: 10.1002/9783527829941.ch31\n";
  auto exists = [](const std::string& f) { return static_cast<bool>(std::ifstream(f)); };
  for (size_t step = 0;; ++step) {
    const std::string c3p = "N+" + std::to_string(np), c3q = "N-" + std::to_string(nq);
    o += " \n           ========== Conceptual density functional theory ==========\n";
    if (np == 1 && nq == 1) o += ld("-3 Set degree of FMO degeneracy for options 1, 2 and 3, current: Nondegenerate");
    else
      o += " -3 Set degree of degeneracy for options 1, 2 and 3, current: Degeneracy of HOMO and LUMO are" + fmt_I(nq, 2) + " and" + fmt_I(np, 2) +
           ", respectively\n";
    o += ld(std::string("-2 Choose the quantum chemistry program used in option 1, current: ") + (iqc == 1 ? "Gaussian" : "ORCA"));
    if (np == 1 && nq == 1)
      o += ld(std::string("-1 Toggle calculating electrophilicity index (w_cubic) and electrophilic descriptor (epsilon) by option 2, current: ") +
              (iwcubic ? "Yes" : "No"));
    o += " 0 Return\n";
    if (iwcubic == 0) {
      o += np == 1 && nq == 1 ? " 1 Generate .wfn files for N, N+1, N-1 electrons states\n" : " 1 Generate .wfn files for various electrons states\n";
      o += " 2 Calculate various quantitative indices\n";
    } else {
      o += " 1 Generate .wfn files for N, N+1, N-1, N-2 electrons states\n 2 Calculate various quantitative indices including w_cubic and epsilon\n";
    }
    o += ld("3 Calculate grid data of Fukui function, dual descriptor and related functions");
    o += " 4 Set delta in orbital-weighted (OW) calculation, current:" + fmt_F(orbwei_delta, 7, 4) + " a.u.\n";
    o += ld("5 Print current orbital weights used in orbital-weighted (OW) calculation");
    o += " 6 Calculate condensed OW Fukui function and OW dual descriptor\n 7 Calculate grid data of OW Fukui function and OW dual descriptor\n"
         " 8 Calculate nucleophilic and electrophilic superdelocalizabilities\n 9 Calculate grid data of Fukui potential and dual descriptor potential\n"
         " 10 Calculate bond dual descriptor (BDD)\n 11 Calculate dual delocalization descriptor (DDD)\n";
    if (wfntype(cur) == 1) o += ld("12 Calculate Fukui function and dual descriptor based on formalism of conceptual spin-polarized DFT");
    if (step >= actions.size()) break;  // 0: return
    const std::string& act = actions[step];
    const auto eq = act.find('=');
    const std::string k = act.substr(0, eq), v = eq == std::string::npos ? "" : act.substr(eq + 1);
    // state files of 2/3/9/10
    std::vector<std::string> wfnfile(4);
    if (k == "indices" || k == "fukui" || k == "fukuipot" || k == "bdd") {
      std::vector<std::string> given = (k == "indices") ? split(v, '/') : std::vector<std::string>{};
      size_t ig = 0;
      bool bad = false;
      const std::string nm[4] = {"N", c3p, c3q, "N-2"};
      for (int s = 0; s < (iwcubic ? 4 : 3) && !bad; ++s) {
        const std::string f = nm[s] + ".wfn";
        if (exists(f)) {
          wfnfile[static_cast<size_t>(s)] = f;
          o += " " + f + " has been found in current folder\n";
          continue;
        }
        o += "\n Unable to find " + f + " in current folder. Please input path of .wfn/wfx/fch/mwfn file of " + nm[s] + " electrons state, e.g. /sob/" +
             nm[s] + ".mwfn\n";
        if (s == 0 && k == "indices") o += " Note: .molden file should not be used here, as it does not record energy\n";
        const std::string p = ig < given.size() ? given[ig++] : "";
        if (!exists(p)) {
          o += " Error: Unable to find this file!\n";
          bad = true;
        }
        wfnfile[static_cast<size_t>(s)] = p;
      }
      if (bad) continue;
    }
    auto grid_sub = [&](const std::vector<std::string>& sub, const std::vector<std::string>& labels, const std::vector<std::string>& fnames,
                        const std::vector<Eigen::VectorXd>& data, const GridSpec& g, const Wavefunction& wcube, bool scaled_label, const std::string& setval) {
      for (size_t i = 0; i <= sub.size(); ++i) {
        const std::string tag = scaled_label && cubfac != 1.0 ? " scaled" : "";
        o += " \n " + std::string(setval) + fmt_F(cubfac, 12, 6) + "\n 0 Return\n";
        for (int j = 0; j < 4; ++j) o += ld(std::to_string(j + 1) + " Visualize isosurface of" + tag + " " + labels[static_cast<size_t>(j)]);
        for (int j = 0; j < 4; ++j) o += ld(std::to_string(j + 5) + " Export grid data of" + tag + " " + fnames[static_cast<size_t>(j)]);
        if (i == sub.size()) break;  // 0
        const std::string& s = sub[i];
        if (s.rfind("-1", 0) == 0) {
          o += scaled_label ? " Input the scale factor, e.g. 0.325\n" : " Input the value, e.g. 0.325\n";
          cubfac = std::stod(s.substr(3));
          continue;
        }
        const int c = std::stoi(s);
        if (c < 5 || c > 8) throw Unsupported("cdft: isosurface display (choices 1-4) is not available");
        Eigen::VectorXd val = data[static_cast<size_t>(c - 5)] * cubfac;
        const std::string fn = fnames[static_cast<size_t>(c - 5)];
        const std::string file = fn.substr(fn.find(" as ") + 4, fn.find(".cub") + 4 - fn.find(" as ") - 4);
        if (files) (*files)[file] = cube_text(wcube, g, val);
        o += " Exporting finished!\n";
      }
    };
    auto setfmo = [&](int& pp, int& qq, const std::string& answers) {  // setFMOdegen(np, nq)
        const auto h = homo_index(cur, &o);
        const int ih = h.first, il = ih + 1, nmo = cur.nmo();
        auto e = [&](int i) { return cur.energy[static_cast<size_t>(i - 1)]; };
        std::vector<std::string> ans = split(answers, ',');
        int nsugg = 0;
        o += "\n" + fmt_I(std::min(nmo, il + 9) - il + 1, 3) + " lowest unoccupied orbitals:\n E_diff denotes difference of the orbital energy with respect to LUMO\n";
        for (int i = std::min(nmo, il + 9); i >= il; --i) {
          if (i == il) o += " Orbital" + fmt_I(i, 6) + " (LUMO  )   Energy:" + fmt_F(e(i) * kAu2eV, 10, 3) + " eV\n";
          else
            o += " Orbital" + fmt_I(i, 6) + " (LUMO+" + fmt_I(i - il, 1) + ")   Energy:" + fmt_F(e(i) * kAu2eV, 10, 3) + " eV  E_diff:" + fmt_F((e(i) - e(il)) * kAu2eV, 10, 3) +
                 " eV\n";
          if ((e(i) - e(il)) * kAu2eV < 0.01) ++nsugg;
        }
        o += " \n Please input degeneracy of LUMO, e.g. 3\n If you press ENTER button directly, suggested value (" + fmt_I(nsugg, 2) + ") will be used\n";
        pp = ans.size() > 0 && !ans[0].empty() ? std::stoi(ans[0]) : nsugg;
        auto range = [&](int& x) {
          if (x > 9 || x < 1) {
            o += x > 9 ? " Error: The degeneracy must be < 9! Press ENTER button to continue\n" : " Error: The degeneracy must be >=1! Press ENTER button to continue\n";
            x = 1;
            o += " NOTE: The degeneracy has be set to 1\n";
            return false;
          }
          return true;
        };
        if (range(pp)) {
          nsugg = 0;
          o += "\n" + fmt_I(ih - std::max(1, ih - 9) + 1, 3) + " highest occupied orbitals:\n E_diff denotes difference of the orbital energy with respect to HOMO\n";
          for (int i = ih; i >= std::max(1, ih - 9); --i) {
            if (i == ih) o += " Orbital" + fmt_I(i, 6) + " (HOMO  )   Energy:" + fmt_F(e(i) * kAu2eV, 10, 3) + " eV\n";
            else
              o += " Orbital" + fmt_I(i, 6) + " (HOMO" + fmt_I(i - ih, 2) + ")   Energy:" + fmt_F(e(i) * kAu2eV, 10, 3) + " eV  E_diff:" + fmt_F((e(i) - e(ih)) * kAu2eV, 10, 3) +
                   " eV\n";
            if ((e(ih) - e(i)) * kAu2eV < 0.01) ++nsugg;
          }
          o += " \n Please input degeneracy of HOMO, e.g. 3\n If you press ENTER button directly, suggested value (" + fmt_I(nsugg, 2) + ") will be used\n";
          qq = ans.size() > 1 && !ans[1].empty() ? std::stoi(ans[1]) : nsugg;
          range(qq);
        }
    };
    if (k == "degen") {  // -3
      if (wfntype(cur) != 0) {
        o += " Error: Nondegeneracy case is only available for closed-shell single-determinant wavefunction! Press ENTER button to return\n";
        continue;
      }
      setfmo(np, nq, v);
      if ((np != 1 || nq != 1) && iwcubic == 1) iwcubic = 0;
    } else if (k == "gen") {  // 1: input files of the N, N+p, N-q (N-2, N+1, N-1) states (CDFT.f90:166)
      const std::vector<std::string> f = split(v, '|');
      auto field = [&](size_t i) { return i < f.size() ? f[i] : std::string(); };
      auto blank = [](const std::string& x) { return x.find_first_not_of(' ') == std::string::npos; };
      auto two = [&](const std::string& x, int& a, int& b) {  // list-directed read of two integers
        std::string y = x;
        for (char& ch : y)
          if (ch == ',') ch = ' ';
        std::istringstream in(y);
        if (!(in >> a >> b)) throw std::invalid_argument("cdft gen: expected \"charge multiplicity\": " + x);
      };
      std::string kw = field(0);
      if (iqc == 1) {
        o += " Input Gaussian keywords used for single point task, e.g. PBE1PBE/def2SVP\n You can also meantime add some keywords for facilitating SCF "
             "convergence\n If press ENTER button directly, B3LYP/6-31G* will be employed\n";
        if (blank(kw)) kw = "B3LYP/6-31G* SCF=conver=7";
        if (kw.find("gen") != std::string::npos && !exists("basis.txt")) {
          o += " Error: \"gen\" keyword is found, but basis.txt cannot be found in current folder!\n Press ENTER button to exit\n";
          break;
        }
        kw = "#P " + kw.substr(0, kw.find_last_not_of(' ') + 1) + " out=wfn";
      } else {
        o += " Input ORCA keywords used single point task, e.g. PBE0 def2-TZVP\n You can also meantime add some keywords for facilitating SCF convergence\n"
             " If press ENTER button directly, B3LYP/G 6-31G* will be employed\n";
        if (blank(kw)) kw = "B3LYP/G 6-31G* autoaux";
      }
      int charge[6] = {0}, spin[6] = {0};
      o += " \n Input the net charge and spin multiplicity for N electrons state, e.g. 0 1\n";
      size_t fi = 1;
      const std::string first = field(fi++);
      if (blank(first)) {
        if (np == 1 && nq == 1) {
          charge[0] = 0, spin[0] = 1, charge[1] = -1, spin[1] = 2, charge[2] = 1, spin[2] = 2;
          if (iwcubic == 1) charge[3] = 2, spin[3] = 1;
        } else {
          charge[0] = 0, spin[0] = 1, charge[1] = -np, spin[1] = np + 1, charge[2] = nq, spin[2] = nq + 1;
        }
      } else {
        two(first, charge[0], spin[0]);
        two(field(fi++), charge[1], spin[1]);
        two(field(fi++), charge[2], spin[2]);
        if (iwcubic == 1) two(field(fi++), charge[3], spin[3]);
      }
      if (np != 1) {
        const std::string x = field(fi++);
        if (!blank(x)) two(x, charge[4], spin[4]);
      }
      if (nq != 1) {
        const std::string x = field(fi++);
        if (!blank(x)) two(x, charge[5], spin[5]);
      }
      const std::string sname[6] = {"N", c3p, c3q, "N-2", "N+1", "N-1"};
      const bool gen = iqc == 1 && kw.find("gen") != std::string::npos;
      std::string basis_lines;
      if (gen) {
        std::ifstream bf("basis.txt");
        for (std::string l; std::getline(bf, l);) {
          if (!l.empty() && l.back() == '\r') l.pop_back();
          if (blank(l)) break;
          basis_lines += l.substr(0, l.find_last_not_of(' ') + 1) + "\n";
        }
      }
      auto atoms = [&]() {
        std::string t;
        for (const Atom& a : cur.atoms) {
          std::string nm = a.symbol;
          nm.resize(2, ' ');
          t += nm + " " + fmt_F(a.xyz_bohr[0] * kBohrToAngstrom, 14, 8) + fmt_F(a.xyz_bohr[1] * kBohrToAngstrom, 14, 8) +
               fmt_F(a.xyz_bohr[2] * kBohrToAngstrom, 14, 8) + "\n";
        }
        return t;
      };
      for (int st = 0; st < 6; ++st) {
        if (spin[st] == 0) continue;
        std::string t;
        if (iqc == 1) {
          const std::string name = sname[st] + ".gjf";
          o += " Generating " + name + "...\n";
          t += kw + "\n \nGenerated by Multiwfn (http://sobereva.com/multiwfn)\n \n" + fmt_I(charge[st], 3) + fmt_I(spin[st], 3) + "\n" + atoms();
          if (gen) t += " \n" + basis_lines;
          t += " \n" + sname[st] + ".wfn\n \n \n";
          if (files) (*files)[name] = t;
        } else {
          const std::string name = sname[st] + ".inp";
          o += " Generating " + name + "...\n";
          t += "! " + kw.substr(0, kw.find_last_not_of(' ') + 1) + " aim\n%pal nprocs" + fmt_I(nthreads, 4) + " end\n%maxcore" + fmt_I(1000, 6) + "\n* xyz " +
               fmt_I(charge[st], 3) + fmt_I(spin[st], 3) + "\n" + atoms() + "*\n";
          if (files) (*files)[name] = t;
        }
      }
      o += iqc == 1 ? " Gaussian input files for all states have been generated in current folder\n"
                    : " ORCA input files for all states have been generated in current folder\n \n";
    } else if (k == "opsh-degen" || k == "opsh-gen") {  // 12 -> 1 / 12 -> 2 (DD_opsh, CDFT.f90:1349)
      if (wfntype(cur) != 1) {
        o += "\n Error: You must load a file containing all orbitals of an unrestricted wavefunction to use this function. Press ENTER button to return\n";
        continue;
      }
      if (k == "opsh-degen") {  // setFMOdegen_opsh
        const auto h = homo_index(cur, &o);
        const int ia = h.first, ib = h.second, nb = cur.basis ? cur.basis->nbasis() : cur.nmo() / 2, nmo = cur.nmo();
        auto e = [&](int i) { return cur.energy[static_cast<size_t>(i - 1)] * kAu2eV; };
        const std::vector<std::string> ans = split(v, ',');
        auto pick = [&](size_t i, int sugg) { return i < ans.size() && !ans[i].empty() ? std::stoi(ans[i]) : sugg; };
        auto lumo = [&](int il, int top, const std::string& sp, size_t ai) {
          o += " \n" + fmt_I(top - il + 1, 3) + " lowest unoccupied " + sp + " orbitals:\n E_diff denotes difference of the orbital energy w.r.t. LUMO(" + sp + ")\n";
          int ns = 0;
          for (int i = top; i >= il; --i) {
            if (i == il) o += " Orbital" + fmt_I(i, 6) + " (" + sp + "_LUMO  )   E:" + fmt_F(e(i), 10, 3) + " eV\n";
            else o += " Orbital" + fmt_I(i, 6) + " (" + sp + "_LUMO+" + fmt_I(i - il, 1) + ")   E:" + fmt_F(e(i), 10, 3) + " eV  E_diff:" + fmt_F(e(i) - e(il), 10, 3) + " eV\n";
            if (e(i) - e(il) < 0.01) ++ns;
          }
          o += " \n Please input degeneracy of LUMO(" + sp + "), e.g. 3\n If you press ENTER button directly, suggested value (" + fmt_I(ns, 2) + ") will be used\n";
          return pick(ai, ns);
        };
        auto homo = [&](int ih, int bottom, const std::string& sp, size_t ai) {
          o += " \n" + fmt_I(ih - bottom + 1, 3) + " highest occupied " + sp + " orbitals:\n E_diff denotes difference of the orbital energy w.r.t. HOMO(" + sp + ")\n";
          int ns = 0;
          for (int i = ih; i >= bottom; --i) {
            if (i == ih) o += " Orbital" + fmt_I(i, 6) + " (" + sp + "_HOMO  )   E:" + fmt_F(e(i), 10, 3) + " eV\n";
            else o += " Orbital" + fmt_I(i, 6) + " (" + sp + "_HOMO" + fmt_I(i - ih, 2) + ")   E:" + fmt_F(e(i), 10, 3) + " eV  E_diff:" + fmt_F(e(i) - e(ih), 10, 3) + " eV\n";
            if (e(ih) - e(i) < 0.01) ++ns;
          }
          o += " \n Please input degeneracy of HOMO(" + sp + "), e.g. 3\n If you press ENTER button directly, suggested value (" + fmt_I(ns, 2) + ") will be used\n";
          return pick(ai, ns);
        };
        o += " *** Now set degeneracy of frontier MOs of alpha spin ***\n";
        npa = lumo(ia + 1, std::min(nb, ia + 10), "alpha", 0);
        nqa = homo(ia, std::max(1, ia - 9), "alpha", 1);
        o += " \n *** Now set degeneracy of frontier MOs of beta spin ***\n";
        npb = lumo(ib + 1, std::min(nmo, ib + 10), "beta", 2);
        nqb = homo(ib, std::max(nb + 1, ib - 9), "beta", 3);
        o += " \n Summary:\n Degeneracy of LUMO(alpha):" + fmt_I(npa, 3) + "\n Degeneracy of HOMO(alpha):" + fmt_I(nqa, 3) + "\n Degeneracy of LUMO(beta): " +
             fmt_I(npb, 3) + "\n Degeneracy of HOMO(beta): " + fmt_I(nqb, 3) + "\n";
        continue;
      }
      // gengjf_DD_opsh
      const int nspin = static_cast<int>(std::lround(cur.n_alpha() - cur.n_beta())) + 1;
      const int charge[5] = {0, -npa, -npb, nqa, nqb}, spin[5] = {nspin, nspin + npa, nspin - npb, nspin - nqa, nspin + nqb};
      std::string sname[5];
      o += " \n Summary of states to be calculated:\n";
      for (int st = 0; st < 5; ++st) {
        o += fmt_I(st + 1, 3) + "   charge:" + fmt_I(charge[st], 4) + "    spin multiplicity:" + fmt_I(spin[st], 4) + "\n";
        sname[st] = "state" + std::to_string(charge[st]) + "_" + std::to_string(spin[st]);
      }
      o += " \n Input Gaussian keywords used for single point task, e.g. PBE1PBE/def2SVP\n You can also meantime add some keywords for facilitating SCF "
           "convergence\n If press ENTER button directly, B3LYP/6-31G* will be employed\n";
      std::string kw = v.find_first_not_of(' ') == std::string::npos ? "B3LYP/6-31G* SCF=conver=7" : v;
      const bool gen = kw.find("gen") != std::string::npos;
      if (gen && !exists("basis.txt")) {
        o += " Error: \"gen\" keyword is found, but basis.txt cannot be found in current folder!\n Press ENTER button to exit\n";
        continue;
      }
      kw = "#P " + kw.substr(0, kw.find_last_not_of(' ') + 1) + " out=wfn";
      std::string basis_lines;
      if (gen) {
        std::ifstream bf("basis.txt");
        for (std::string l; std::getline(bf, l);) {
          if (!l.empty() && l.back() == '\r') l.pop_back();
          if (l.find_first_not_of(' ') == std::string::npos) break;
          basis_lines += l.substr(0, l.find_last_not_of(' ') + 1) + "\n";
        }
      }
      for (int st = 0; st < 5; ++st) {
        const std::string name = sname[st] + ".gjf";
        o += " Generating " + name + "...\n";
        std::string t = kw + "\n \nGenerated by Multiwfn (http://sobereva.com/multiwfn)\n \n" + fmt_I(charge[st], 3) + fmt_I(spin[st], 3) + "\n";
        for (const Atom& a : cur.atoms) {
          std::string nm = a.symbol;
          nm.resize(2, ' ');
          t += nm + " " + fmt_F(a.xyz_bohr[0] * kBohrToAngstrom, 14, 8) + fmt_F(a.xyz_bohr[1] * kBohrToAngstrom, 14, 8) +
               fmt_F(a.xyz_bohr[2] * kBohrToAngstrom, 14, 8) + "\n";
        }
        if (gen) t += " \n" + basis_lines;
        t += " \n" + sname[st] + ".wfn\n \n \n";
        if (files) (*files)[name] = t;
      }
      o += " Gaussian input files for all states have been generated in current folder\n";
    } else if (k == "prog") {
      o += " Select the program for which the input files will be generated by option 1\n 1 Gaussian\n 2 ORCA\n";
      iqc = std::stoi(v);
    } else if (k == "wcubic") {
      iwcubic = 1 - iwcubic;
    } else if (k == "indices") {  // 2
      o += "\n Radial grids:" + fmt_I(75, 5) + "    Angular grids:" + fmt_I(434, 5) + "   Total:" + fmt_I(75 * 434, 10) + "\n";
      double ene[19] = {0}, ehomo[19] = {0};  // index +9
      std::vector<std::vector<double>> chg(3);
      const int slot[3] = {0, np, -nq};
      const std::string lbl[3] = {" Calculating Hirshfeld charges for N electrons state...\n", " Calculating Hirshfeld charges for N+" + std::to_string(np) + " electrons state...\n",
                                  " Calculating Hirshfeld charges for N-" + std::to_string(nq) + " electrons state...\n"};
      for (int s = 0; s < 3; ++s) {
        const Wavefunction ws = read_wavefunction(wfnfile[static_cast<size_t>(s)]);
        ene[slot[s] + 9] = ws.total_energy;
        ehomo[slot[s] + 9] = homo_energy(ws, homo_index(ws, &o));
        o += lbl[s];
        chg[static_cast<size_t>(s)] = gen_hirshfeld(ws, nthreads);
      }
      if (iwcubic) {
        const Wavefunction ws = read_wavefunction(wfnfile[3]);
        ene[-2 + 9] = ws.total_energy;
        ehomo[-2 + 9] = homo_energy(ws, homo_index(ws, &o));
      }
      bool ipea = true;
      for (int s : {1, -1}) {
        if ((s == 1 && np == 1) || (s == -1 && nq == 1)) continue;
        const std::string f = s == 1 ? "N+1.wfn" : "N-1.wfn";
        o += " \n";
        if (exists(f)) {
          o += " " + f + " has been found in current folder\n";
          const Wavefunction ws = read_wavefunction(f);
          ene[s + 9] = ws.total_energy;
          ehomo[s + 9] = homo_energy(ws, homo_index(ws, &o));
        } else {
          o += " " + f + " is not available in current folder\n";
          ipea = false;
        }
      }
      if (!ipea) o += " NOTE: Quantities related to first VIP and VEA will not be given because energy of E(N+1) or E(N-1) is not available\n";
      o += " \n Reloading the file initially loaded after booting up Multiwfn...\n \n";
      cur = read_wavefunction(path);
      const int n = cur.natoms();
      double VIP = 0, VEA = 0, eleneg = 0, chempot = 0, hard = 0, soft = 0, electphi = 0;
      if (ipea) {
        VIP = ene[-1 + 9] - ene[9];
        VEA = ene[9] - ene[1 + 9];
        eleneg = (VIP + VEA) / 2.0;
        chempot = -eleneg;
        hard = VIP - VEA;
        soft = 1 / hard;
        electphi = chempot * chempot / (2 * hard);
      }
      const double nucleophi = ehomo[9] - (-0.335198);
      std::vector<double> fneg(static_cast<size_t>(n)), fpos = fneg, cdd = fneg, f0 = fneg;
      for (size_t i = 0; i < static_cast<size_t>(n); ++i) {
        fneg[i] = (chg[2][i] - chg[0][i]) / nq;
        fpos[i] = (chg[0][i] - chg[1][i]) / np;
        cdd[i] = fpos[i] - fneg[i];
        f0[i] = (fpos[i] + fneg[i]) / 2;
      }
      double VIP2 = 0, w_cubic = 0, eps = 0, c_miu = 0, c_eta = 0, c_gamma = 0;
      if (iwcubic) {
        VIP2 = ene[-2 + 9] - ene[-1 + 9];
        c_miu = (-2 * VEA - 5 * VIP + VIP2) / 6;
        c_eta = hard;
        c_gamma = 2 * VIP - VIP2 - VEA;
        w_cubic = c_miu * c_miu / (2 * c_eta) * (1 + c_miu * c_gamma / 3 / (c_eta * c_eta));
        const double vea = -VEA;
        const double c_parm = (VIP2 - 2 * VIP + vea) / (2 * VIP2 - VIP - vea);
        const double b_parm = (VIP - vea) / 2 - ((VIP + vea) / 2) * c_parm;
        const double a_parm = -(VIP + vea) / 2 + ((VIP - vea) / 2) * c_parm;
        c_miu = a_parm;
        c_eta = 2 * (b_parm - a_parm * c_parm);
        c_gamma = -3 * c_parm * (b_parm - a_parm * c_parm);
        const double phi = std::sqrt(c_eta * c_eta - 2 * c_gamma * c_miu) - c_eta;
        eps = (-c_miu) * (phi / c_gamma) - (phi / c_gamma) * (phi / c_gamma) * (c_eta / 2 + phi / 6);
      }
      const int wt = wfntype(cur);
      std::string t;
      t += wt <= 2 ? " Note: the E(HOMO) of TCE used for evaluating nucleophilicity index is the value evaluated at B3LYP/6-31G* level\n"
                   : " Note: Nucleophilicity index was not calculated because E(HOMO) is not available at present theoretical method\n";
      t += " \n Hirshfeld charges, condensed Fukui functions and condensed dual descriptors\n Units used below are \"e\" (elementary charge)\n";
      t += "     Atom     q(N)    q(" + c3p + ")   q(" + c3q + ")     f-       f+       f0      CDD\n";
      for (int i = 0; i < n; ++i) {
        const size_t a = static_cast<size_t>(i);
        t += fmt_I(i + 1, 6) + "(" + name2(cur, i) + ")" + fmt_F(chg[0][a], 9, 4) + fmt_F(chg[1][a], 9, 4) + fmt_F(chg[2][a], 9, 4) + fmt_F(fneg[a], 9, 4) +
             fmt_F(fpos[a], 9, 4) + fmt_F(f0[a], 9, 4) + fmt_F(cdd[a], 9, 4) + "\n";
      }
      if (ipea) {
        t += " \n Condensed local electrophilicity/nucleophilicity index (e*eV)\n     Atom              Electrophilicity          Nucleophilicity\n";
        for (int i = 0; i < n; ++i)
          t += fmt_I(i + 1, 6) + "(" + name2(cur, i) + ")" + fmt_F(fpos[static_cast<size_t>(i)] * electphi * kAu2eV, 25, 5) +
               fmt_F(fneg[static_cast<size_t>(i)] * nucleophi * kAu2eV, 25, 5) + "\n";
        if (iwcubic) {
          t += " \n Condensed local cubic electrophilicity index (e*eV)\n     Atom              Value\n";
          for (int i = 0; i < n; ++i) t += fmt_I(i + 1, 6) + "(" + name2(cur, i) + ")" + fmt_F(fpos[static_cast<size_t>(i)] * w_cubic * kAu2eV, 19, 5) + "\n";
        }
        t += " \n Condensed local softness (e/Hartree), relative electrophilicity/nucleophilicity (dimensionless) and condensed local hyper-softness "
             "(e/Hartree^2)\n";
        t += "     Atom         s-          s+          s0        s+/s-       s-/s+       s(2)\n";
        for (int i = 0; i < n; ++i) {
          const size_t a = static_cast<size_t>(i);
          const double sn = fneg[a] * soft, sp = fpos[a] * soft, s0 = f0[a] * soft, s2 = cdd[a] * soft * soft;
          t += fmt_I(i + 1, 6) + "(" + name2(cur, i) + ")" + fmt_F(sn, 12, 4) + fmt_F(sp, 12, 4) + fmt_F(s0, 12, 4) + fmt_F(sp / sn, 12, 4) + fmt_F(sn / sp, 12, 4) +
               fmt_F(s2, 12, 4) + "\n";
        }
      }
      t += " \n";
      auto hl = [&](const std::string& lab, double x) { return lab + fmt_F(x, 12, 6) + " Hartree," + fmt_F(x * kAu2eV, 10, 4) + " eV\n"; };
      t += " E(N):  " + fmt_F(ene[9], 14, 6) + " Hartree\n";
      for (int s = 1; s <= 9; ++s)
        if (ene[s + 9] != 0) t += " E(N+" + fmt_I(s, 1) + "):  " + fmt_F(ene[s + 9], 14, 6) + " Hartree\n";
      for (int s = -1; s >= -9; --s)
        if (ene[s + 9] != 0) t += " E(N" + fmt_I(s, 2) + "):  " + fmt_F(ene[s + 9], 14, 6) + " Hartree\n";
      if (wt <= 2) {
        t += hl(" E_HOMO(N):  ", ehomo[9]);
        for (int s = 1; s <= 9; ++s)
          if (ehomo[s + 9] != 0) t += hl(" E_HOMO(N+" + fmt_I(s, 1) + "):", ehomo[s + 9]);
        for (int s = -1; s >= -9; --s)
          if (ehomo[s + 9] != 0) t += hl(" E_HOMO(N" + fmt_I(s, 2) + "):", ehomo[s + 9]);
      }
      if (ipea) {
        t += hl(" First vertical IP: ", VIP);
        if (iwcubic) t += hl(" Second vertical IP:", VIP2);
        t += hl(" First vertical EA: ", VEA);
        t += hl(" Mulliken electronegativity: ", eleneg);
        t += hl(" Chemical potential:         ", chempot);
        t += hl(" Hardness (=fundamental gap):", hard);
        t += " Softness:  " + fmt_F(soft, 12, 6) + " Hartree^-1," + fmt_F(soft / kAu2eV, 10, 4) + " eV^-1\n";
        t += " Softness^2:" + fmt_F(soft * soft, 12, 6) + " Hartree^-2," + fmt_F((soft / kAu2eV) * (soft / kAu2eV), 10, 4) + " eV^-2\n";
        t += hl(" Electrophilicity index:", electphi);
      }
      if (wt <= 2) t += hl(" Nucleophilicity index: ", nucleophi);
      if (iwcubic) {
        t += hl(" Cubic electrophilicity index (w_cubic):", w_cubic);
        if (c_eta * c_eta - 2 * c_gamma * c_miu < 0)
          t += "\n Warning: Electrophilic descriptor (epsilon) cannot be calculated for this system, because the sqrt(eta**2 - 2*gamma*miu) term "
               "involved in epsilon is imaginary!\n";
        else
          t += hl(" Electrophilic descriptor (epsilon):    ", eps);
      }
      if (files) (*files)["CDFT.txt"] = t;
      o += " Done! Data have been outputted to CDFT.txt in current folder!\n";
    } else if (k == "fukui" || k == "fukuipot") {  // 3 / 9
      const auto parts = split(v, '/');
      const bool pot = k == "fukuipot";
      GridSpec g;
      if (pot) aug3D = 6.0;  // option 9 sets aug3D permanently
      o += " \n" + setgrid_text(cur, pot ? 6.0 : 3.0, std::stoi(parts.at(0)), g);
      std::vector<Eigen::VectorXd> fld(3);
      std::vector<Wavefunction> st;
      const std::string nm[3] = {"N", c3p, c3q};
      FuncParams par;
      par.esp_code = EspCode::Libreta;
      for (int s = 0; s < 3; ++s) {
        st.push_back(read_wavefunction(wfnfile[static_cast<size_t>(s)]));
        if (s > 0) o += coord_check(st[0], st.back(), nm[s]);
        if (pot) o += " \n Calculating ESP grid data for " + nm[s] + " electrons state...\n";
        else o += " Calculating electron density grid data for " + nm[s] + " electrons state...\n";
        fld[static_cast<size_t>(s)] = evaluate_grid(st.back(), pot ? Func::EspTotal : Func::Rho, g, par, eo);
      }
      o += pot ? " \n Reloading N electrons state wavefunction file...\n" : "\n Reloading N electrons state wavefunction file...\n";
      cur = st[0];
      const Eigen::VectorXd &N = fld[0], &Np = fld[1], &Nq = fld[2];
      std::vector<Eigen::VectorXd> data;
      if (!pot) {
        const Eigen::VectorXd fp = (Np - N) / np, fn = (N - Nq) / nq;
        data = {fp, fn, ((Np - N) / np + (N - Nq) / nq) / 2, (Np - N) / np - (N - Nq) / nq};
        grid_sub({parts.begin() + 1, parts.end()}, {"f+", "f-", "f0", "dual descriptor"},
                 {"f+ as f+.cub in current folder", "f- as f-.cub in current folder", "f0 as f0.cub in current folder", "dual descriptor as DD.cub in current folder"},
                 data, g, cur, true, "-1 Set the scale factor to various grid data, current:");
      } else {
        data = {(N - Np) / np, (Nq - N) / nq, ((N - Np) / np + (Nq - N) / nq) / 2, (N - Np) / np - (Nq - N) / nq};
        grid_sub({parts.begin() + 1, parts.end()}, {"f+ potential", "f- potential", "f0 potential", "dual descriptor potential"},
                 {"f+ potential as f+P.cub in current folder", "f- potential as f-P.cub in current folder", "f0 potential as f0P.cub in current folder",
                  "dual descriptor potential as DDP.cub in current folder"},
                 data, g, cur, true, "-1 Set the scale factor to various grid data, current:");
      }
    } else if (k == "delta") {  // 4
      o += " Input delta parameter, e.g. 0.015 (in Hartree)\n";
      orbwei_delta = std::stod(v);
    } else if (k == "owweights" || k == "owcond" || k == "superdeloc" || k == "owgrid") {  // 5-8
      if (!cur.basis) {
        o += " Error: Only mwfn/fch/molden/gms file can be used for this function. Press ENTER button to return\n";
        continue;
      }
      if (wfntype(cur) != 0) {
        o += " Error: Only closed-shell single-determinant wavefunction is supported by this function. Press ENTER button to return\n";
        continue;
      }
      const int nmo = cur.nmo();
      auto e = [&](int i) { return cur.energy[static_cast<size_t>(i - 1)]; };
      if (k == "owweights" || k == "owcond") {
        const int ih = homo_index(cur, &o).first, il = ih + 1;
        const double chempot = (e(ih) + e(il)) / 2;
        std::vector<double> ex(static_cast<size_t>(nmo) + 1);
        for (int i = 1; i <= nmo; ++i) ex[static_cast<size_t>(i)] = std::exp(-((chempot - e(i)) / orbwei_delta) * ((chempot - e(i)) / orbwei_delta));
        double dpos = 0, dneg = 0;
        for (int i = il; i <= nmo; ++i) dpos = dpos + ex[static_cast<size_t>(i)];
        for (int i = 1; i <= ih; ++i) dneg = dneg + ex[static_cast<size_t>(i)];
        if (k == "owweights") {
          o += " HOMO energy:" + fmt_F(e(ih), 12, 6) + " a.u." + fmt_F(e(ih) * kAu2eV, 12, 3) + " eV\n";
          o += " LUMO energy:" + fmt_F(e(il), 12, 6) + " a.u." + fmt_F(e(il) * kAu2eV, 12, 3) + " eV\n";
          o += " Chemical potential:" + fmt_F(chempot, 12, 6) + " a.u." + fmt_F(chempot * kAu2eV, 12, 3) + " eV\n";
          o += " Delta parameter:   " + fmt_F(orbwei_delta, 12, 6) + " a.u." + fmt_F(orbwei_delta * kAu2eV, 12, 3) + " eV\n";
          o += " The \"E_diff\" in below output denotes difference between orbital energy with respect to chemical potential\n \n";
          o += " 10 Highest weights in orbital-weighted f+\n";
          double tot = 0;
          for (int i = il; i <= std::min(nmo, ih + 9); ++i) {
            const double wv = ex[static_cast<size_t>(i)] / dpos;
            if (i == il) o += " Orbital" + fmt_I(i, 6) + " (LUMO  )   Weight:" + fmt_F(wv * 100, 7, 2) + " %   E_diff:" + fmt_F((e(i) - chempot) * kAu2eV, 10, 3) + " eV\n";
            else
              o += " Orbital" + fmt_I(i, 6) + " (LUMO+" + fmt_I(i - il, 1) + ")   Weight:" + fmt_F(wv * 100, 7, 2) + " %   E_diff:" + fmt_F((e(i) - chempot) * kAu2eV, 10, 3) +
                   " eV\n";
            tot = tot + wv;
          }
          o += " Total weight of above listed orbitals:" + fmt_F(tot * 100, 7, 2) + " %\n \n 10 Highest weights in orbital-weighted f-\n";
          tot = 0;
          for (int i = ih; i >= std::max(1, ih - 9); --i) {
            const double wv = ex[static_cast<size_t>(i)] / dneg;
            if (i == ih) o += " Orbital" + fmt_I(i, 6) + " (HOMO  )   Weight:" + fmt_F(wv * 100, 7, 2) + " %   E_diff:" + fmt_F((e(i) - chempot) * kAu2eV, 10, 3) + " eV\n";
            else
              o += " Orbital" + fmt_I(i, 6) + " (HOMO" + fmt_I(i - ih, 2) + ")   Weight:" + fmt_F(wv * 100, 7, 2) + " %   E_diff:" + fmt_F((e(i) - chempot) * kAu2eV, 10, 3) +
                   " eV\n";
            tot = tot + wv;
          }
          o += " Total weight of above listed orbitals:" + fmt_F(tot * 100, 7, 2) + " %\n";
        } else {  // 6: iautointgrid -> 30 x 302 (radcut 15 is not used: all points of each atom are integrated)
          o += " Radial points:" + fmt_I(30, 5) + "    Angular points:" + fmt_I(302, 5) + "   Total:" + fmt_I(30 * 302, 10) + " per center\n \n";
          o += "  Atom index       OW f+          OW f-          OW f0          OW DD\n";
          const MolecularGrid g = becke_grid(cur, 30, 302, 0.0, nthreads);
          std::vector<int> all(static_cast<size_t>(nmo));
          for (int i = 0; i < nmo; ++i) all[static_cast<size_t>(i)] = i;
          const Eigen::MatrixXd ov = orbital_values(cur, g.pts, all, eo);
          const int n = cur.natoms();
          double sumpos = 0, sumneg = 0;
          for (int ia = 0; ia < n; ++ia) {
            double cp = 0, cn = 0;
            for (size_t q = 0; q < g.pts.size(); ++q) {
              if (g.atom[q] != ia) continue;
              double pm = 0, sf = 0;
              for (int j = 0; j < n; ++j) {
                double r, gr[3];
                detail::promol_atom(cur, j, g.pts[q], 1, r, gr);
                pm = pm + r;
                if (j == ia) sf = r;
              }
              if (pm == 0.0) continue;
              double fp = 0, fn = 0;
              for (int i = il; i <= nmo; ++i) fp = fp + ex[static_cast<size_t>(i)] / dpos * (ov(static_cast<Eigen::Index>(q), i - 1) * ov(static_cast<Eigen::Index>(q), i - 1));
              for (int i = 1; i <= ih; ++i) fn = fn + ex[static_cast<size_t>(i)] / dneg * (ov(static_cast<Eigen::Index>(q), i - 1) * ov(static_cast<Eigen::Index>(q), i - 1));
              const double wei = sf / pm * g.w_grid[q];
              cp = cp + wei * fp;
              cn = cn + wei * fn;
            }
            sumpos = sumpos + cp, sumneg = sumneg + cn;
            o += fmt_I(ia + 1, 6) + "(" + name2(cur, ia) + ")" + fmt_F(cp, 15, 5) + fmt_F(cn, 15, 5) + fmt_F((cp + cn) / 2, 15, 5) + fmt_F(cp - cn, 15, 5) + "\n";
          }
          o += "\n Sum of orbital weighted f+" + fmt_F(sumpos, 12, 6) + "\n Sum of orbital weighted f-" + fmt_F(sumneg, 12, 6) + "\n";
        }
      } else if (k == "owgrid") {  // 7: orbwei_Fukui (user functions 95/96)
        const auto parts = split(v, '/');
        GridSpec g;
        o += setgrid_text(cur, 3.0, std::stoi(parts.at(0)), g);
        const int ih = static_cast<int>(std::lround(cur.n_alpha())), il = ih + 1;  // idxHOMO=nint(naelec)
        const double chempot = (e(ih) + e(il)) / 2;
        auto wexp = [&](int i) { return std::exp(-((chempot - e(i)) / orbwei_delta) * ((chempot - e(i)) / orbwei_delta)); };
        int cutp = nmo, cutn = 1;  // all orbitals when no weight is below 0.001 (undefined in the original)
        for (int i = il; i <= nmo; ++i)
          if (wexp(i) < 0.001) {
            cutp = i - 1;
            break;
          }
        for (int i = ih; i >= 1; --i)
          if (wexp(i) < 0.001) {
            cutn = i + 1;
            break;
          }
        double dp = 0, dn = 0;
        for (int i = il; i <= cutp; ++i) dp = dp + wexp(i);
        for (int i = cutn; i <= ih; ++i) dn = dn + wexp(i);
        std::vector<Vec3> pts(g.size());
        for (int i = 0; i < g.nx; ++i)
          for (int j = 0; j < g.ny; ++j)
            for (int kk = 0; kk < g.nz; ++kk) {
              const Vec3 p{g.org[0] + i * g.dx, g.org[1] + j * g.dy, g.org[2] + kk * g.dz};
              pts[static_cast<size_t>(i + g.nx * (j + g.ny * kk))] = {detail::round_D20_13(p[0]), detail::round_D20_13(p[1]), detail::round_D20_13(p[2])};
            }
        std::vector<int> op, on;
        for (int i = il; i <= cutp; ++i) op.push_back(i - 1);
        for (int i = cutn; i <= ih; ++i) on.push_back(i - 1);
        o += " \n Calculating grid data of orbital-weighted f+...\n";
        o += " Note: All exponential functions exp(x) with x<" + fmt_F(-40.0, 8, 3) + " will be ignored \n";
        const Eigen::MatrixXd vp = orbital_values(cur, pts, op, eo);
        o += " \n Calculating grid data of orbital-weighted f-...\n";
        o += " Note: All exponential functions exp(x) with x<" + fmt_F(-40.0, 8, 3) + " will be ignored \n";
        const Eigen::MatrixXd vn = orbital_values(cur, pts, on, eo);
        Eigen::VectorXd fpos(static_cast<Eigen::Index>(pts.size())), fneg(static_cast<Eigen::Index>(pts.size()));
        for (size_t q = 0; q < pts.size(); ++q) {
          double a = 0, b = 0;
          for (size_t m = 0; m < op.size(); ++m) {
            const double x = vp(static_cast<Eigen::Index>(q), static_cast<Eigen::Index>(m));
            a = a + wexp(op[m] + 1) / dp * (x * x);
          }
          for (size_t m = 0; m < on.size(); ++m) {
            const double x = vn(static_cast<Eigen::Index>(q), static_cast<Eigen::Index>(m));
            b = b + wexp(on[m] + 1) / dn * (x * x);
          }
          fpos(static_cast<Eigen::Index>(q)) = a, fneg(static_cast<Eigen::Index>(q)) = b;
        }
        grid_sub({parts.begin() + 1, parts.end()}, {"orbital-weighted f+", "orbital-weighted f-", "orbital-weighted f0", "orbital-weighted dual descriptor"},
                 {"orbital-weighted f+ as OW_f+.cub", "orbital-weighted f- as OW_f-.cub", "orbital-weighted f0 as OW_f0.cub", "orbital-weighted dual descriptor as OW_DD.cub"},
                 {fpos, fneg, (fpos + fneg) / 2, fpos - fneg}, g, cur, false, "-1 Set the value multiplied to all grid data, current:");
      } else {  // 8: superdelocalizabilities
        const int ih = homo_index(cur, &o).first, il = ih + 1;
        const double alpha = (e(ih) + e(il)) / 2;
        o += " Calculating atomic contributions to orbitals by Hirshfeld method...\n" + fmt_I(30 * 302, 7) + " integration points are used for each atom\n";
        o += " Note: You can manually define the number of radial and angular points by setting \"iautointgrid\" in settings.ini to 0 and setting "
             "\"radpot\" and \"sphpot\"\n";
        o += " Generating Hirshfeld atomic weighting functions at all grids...\n Calculating orbital compositions, please wait...\n";
        std::vector<int> all(static_cast<size_t>(nmo));
        for (int i = 0; i < nmo; ++i) all[static_cast<size_t>(i)] = i;
        const Eigen::MatrixXd comp = orbital_atom_composition(cur, 1, all, nthreads, 1);
        o += " \n Schuurmann' alpha parameter:" + fmt_F(alpha, 16, 6) + " Hartree\n";
        o += "   All superdelocalizabilities given below are in Hartree^-1\n D_N: Nucleophilic superdelocalizability\n D_E: Electrophilic superdelocalizability\n";
        o += " D_N_0: Nucleophilic superdelocalizability without alpha parameter\n D_E_0: Electrophilic superdelocalizability without alpha parameter\n \n";
        o += "     Atom           D_N              D_E              D_N_0            D_E_0\n";
        double sN = 0, sE = 0, sN0 = 0, sE0 = 0;
        for (int ia = 0; ia < cur.natoms(); ++ia) {
          double DE = 0, DN = 0, DE0 = 0, DN0 = 0;
          for (int i = 1; i <= ih; ++i) {
            DE = DE + comp(ia, i - 1) / (e(i) - alpha);
            DE0 = DE0 + comp(ia, i - 1) / e(i);
          }
          DE = DE * 2, DE0 = DE0 * 2;
          for (int i = il; i <= nmo; ++i) {
            DN = DN + comp(ia, i - 1) / (alpha - e(i));
            if (e(i) != 0) DN0 = DN0 + comp(ia, i - 1) / (-e(i));
          }
          DN = DN * 2, DN0 = DN0 * 2;
          o += fmt_I(ia + 1, 6) + "(" + name2(cur, ia) + ")" + fmt_F(DN, 17, 5) + fmt_F(DE, 17, 5) + fmt_F(DN0, 17, 5) + fmt_F(DE0, 17, 5) + "\n";
          sN = sN + DN, sE = sE + DE, sN0 = sN0 + DN0, sE0 = sE0 + DE0;
        }
        o += "\n Sum of D_N:  " + fmt_F(sN, 16, 5) + " /Hartree\n Sum of D_E:  " + fmt_F(sE, 16, 5) + " /Hartree\n";
        o += " Sum of D_N_0:" + fmt_F(sN0, 16, 5) + " /Hartree\n Sum of D_E_0:" + fmt_F(sE0, 16, 5) + " /Hartree\n";
      }
    } else if (k == "bdd") {  // 10
      const int n = cur.natoms();
      std::vector<Eigen::MatrixXd> bo(3);
      const std::string lab[3] = {"N", c3p, c3q};
      for (int s = 0; s < 3; ++s) {
        const Wavefunction ws = read_wavefunction(wfnfile[static_cast<size_t>(s)]);
        o += s == 0 ? " \n Calculating fuzzy bond order for N electrons state...\n" : " Calculating fuzzy bond order for " + lab[s] + " electrons state...\n";
        FuzzyOptions fo;
        fo.nthreads = nthreads;
        bo[static_cast<size_t>(s)] = fuzzy_lidi(ws, fo).matrix;
        o += " Calculation took up       0 seconds wall clock time\n \n";
      }
      o += " Reloading N electrons state wavefunction file...\n";
      cur = read_wavefunction(wfnfile[0]);
      const Eigen::MatrixXd B = bo[1] + bo[2] - 2 * bo[0];
      o += " \n";
      std::vector<double> arr;
      std::vector<int> l1, l2;
      for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j) arr.push_back(B(i, j)), l1.push_back(i + 1), l2.push_back(j + 1);
      const size_t nt = arr.size();
      for (size_t i = 0; i + 1 < nt; ++i)  // sortr8 "val": exchange sort, ascending
        for (size_t j = i + 1; j < nt; ++j)
          if (arr[i] > arr[j]) std::swap(arr[i], arr[j]), std::swap(l1[i], l1[j]), std::swap(l2[i], l2[j]);
      auto row = [&](size_t b, int d) {
        return fmt_I(l1[b], 6) + "(" + name2(cur, l1[b] - 1) + ")" + fmt_I(l2[b], 6) + "(" + name2(cur, l2[b] - 1) + "):" + fmt_F(arr[b], 10, d) + "\n";
      };
      o += nt > 10 ? " 10 most negative BDD values:\n" : " Most negative BDD values:\n";
      for (size_t b = 0; b < std::min<size_t>(10, nt); ++b) o += row(b, 3);
      o += nt > 10 ? " \n 10 most positive BDD values:\n" : " \n Most positive BDD values:\n";
      for (size_t c = 0; c < std::min<size_t>(10, nt); ++c) o += row(nt - 1 - c, 3);
      o += " \n Do you want to export BDD of all bonds before and after sorting to BDD.txt and BDD_sorted.txt respectively in current folder? (y/n)\n";
      if (v == "y" || v == "Y") {
        std::string a, b;
        for (int i = 0; i < n; ++i)
          for (int j = i + 1; j < n; ++j)
            a += fmt_I(i + 1, 6) + "(" + name2(cur, i) + ")" + fmt_I(j + 1, 6) + "(" + name2(cur, j) + "):" + fmt_F(B(i, j), 10, 5) + "\n";
        for (size_t q = 0; q < nt; ++q) b += row(q, 3);
        if (files) (*files)["BDD.txt"] = a, (*files)["BDD_sorted.txt"] = b;
        o += " Exporting finished!\n";
      }
    } else if (k == "ddd") {  // 11: v = "SRC|LUMODEG,HOMODEG|I,J/I,J..." (SRC 2 = fuzzyana(3); 3,DIM,FILE = AOM.txt)
      const auto parts = split(v, '|');
      o += " \n      ---------- Calculate dual delocalization descriptor (DDD) ----------\n";
      o += " Reference: Samir Kenouche, Phys. Chem. Chem. Phys., 28, 19133 (2026)\n \n";
      const int wt = wfntype(cur);
      if (wt == 1 || wt == 2 || wt == 4)  // the original does not return here
        o += " Error: Only closed-shell case is supported but this is an open-shell system\n Press ENTER button to return\n";
      o += " Choose how to generate atomic overlap matrix (AOM)\n 0 Exit\n 1 Calculate AOM via AIM partition\n 2 Calculate AOM via Hirshfeld partition\n"
           " 3 Load AOM from a .txt file that exported by Multiwfn\n";
      const auto src = split(parts.at(0), ',');
      const int iaom = std::stoi(src.at(0));
      if (iaom == 0) continue;
      std::vector<Eigen::MatrixXd> aom;
      if (iaom == 1) {
        throw Unsupported("cdft: DDD with AIM basins (option 1) is not implemented");
      } else if (iaom == 2) {  // fuzzyana(3) with ispecial = 3 (all orbitals); partition as fuzzyana's default (Becke)
        FuzzyOptions fo;
        fo.nthreads = nthreads;
        fo.all_orbitals = true;
        const FuzzyResult r = fuzzy_aom(cur, fo);
        std::string rep = r.report;
        const auto x = rep.rfind(" \n Exporting AOM.txt in current folder...");
        if (x != std::string::npos) rep.erase(x);
        const std::string wb = " \n Warning: The integration is not very accurate\n";  // silent when fuzzyana is called with iwork = 3
        const auto y = rep.find(wb), z = rep.find(" (4) If diffuse functions were heavily employed, remove them\n");
        if (y != std::string::npos && z != std::string::npos) rep.erase(y, z + 62 - y);
        o += rep + " \n";
        aom = r.aom;
      } else {
        o += " Input actual dimension of the AOM, e.g. 168\n If pressing ENTER button directly, it is assumed that the dimension is equal to total "
             "number of orbitals of present wavefunction\n";
        const int dim = src.size() > 1 && !src[1].empty() ? std::stoi(src[1]) : cur.nmo();
        o += " Input path of the .txt file containing AOM of all atoms in this system\n e.g. D:\\Besiktas\\AOM.txt\n";
        const std::string fn = src.size() > 2 ? src[2] : "";
        if (!exists(fn)) throw std::runtime_error("cdft: cannot find " + fn);
        o += " Loading AOM...\n";
        std::ifstream in(fn);
        std::vector<std::string> L;
        for (std::string l; std::getline(in, l);) L.push_back(l);
        size_t r = 0;
        for (int ia = 0; ia < cur.natoms(); ++ia) {  // readmatgau(10,AOM,1,"f14.8",6,5) then one record
          Eigen::MatrixXd m = Eigen::MatrixXd::Zero(dim, dim);
          ++r;  // title
          const int nf = static_cast<int>(std::ceil(dim / 5.0));
          for (int f = 1; f <= nf; ++f) {
            const int ns = (f - 1) * 5 + 1, ne = f != nf ? f * 5 : dim;
            ++r;  // column indices
            for (int kk = 1; kk <= dim; ++kk) {
              if (kk < ns) continue;
              const std::string& l = L.at(r++);
              for (int j = ns; j <= std::min(ne, kk); ++j) m(kk - 1, j - 1) = m(j - 1, kk - 1) = std::stod(l.substr(static_cast<size_t>(6 + 14 * (j - ns)), 14));
            }
          }
          ++r;  // read(10,*)
          aom.push_back(m);
        }
        o += " Loading finished!\n";
      }
      const int ih = homo_index(cur, &o).first, il = ih + 1;
      o += "\n HOMO index:" + fmt_I(ih, 6) + "    LUMO index:" + fmt_I(il, 6) + "\n";
      auto e = [&](int i) { return cur.energy[static_cast<size_t>(i - 1)]; };
      int nl = 1, nh = 1;
      if ((e(ih) - e(ih - 1)) * kAu2eV < 0.01 || (e(il + 1) - e(il)) * kAu2eV < 0.01) {
        o += " \n Frontier molecular orbitals are likely degenerated, please set degeneracy\n";
        setfmo(nl, nh, parts.size() > 1 ? parts[1] : "");
      }
      const auto pairs = parts.size() > 2 ? split(parts[2], '/') : std::vector<std::string>{};
      for (size_t q = 0; q <= pairs.size(); ++q) {
        o += " \n Input indices of two atoms in a bond, e.g. 3,5\n Input \"q\" can return\n";
        if (q == pairs.size()) break;
        const auto ij = split(pairs[q], ',');
        const int ia = std::stoi(ij.at(0)), ja = std::stoi(ij.at(1));
        const Eigen::MatrixXd &A = aom.at(static_cast<size_t>(ia - 1)), &B = aom.at(static_cast<size_t>(ja - 1));
        double f1n = 0, f1p = 0, gn = 0, gp = 0;
        for (int h = ih; h >= ih - nh + 1; --h) {
          for (int m = 1; m <= ih - nh; ++m) f1n = f1n + 4 * A(h - 1, m - 1) * B(h - 1, m - 1);
          gn = gn + 2 * A(h - 1, h - 1) * B(h - 1, h - 1);
        }
        f1n = f1n / nh, gn = gn / nh;
        for (int l = il; l <= il + nl - 1; ++l) {
          for (int m = 1; m <= ih; ++m) f1p = f1p + 4 * A(l - 1, m - 1) * B(l - 1, m - 1);
          gp = gp + A(l - 1, l - 1) * B(l - 1, l - 1);
        }
        f1p = f1p / nl, gp = gp / nl;
        const double dn = f1n + 1.5 * gn, dp = f1p + gp;
        o += " Result of" + fmt_I(ia, 5) + "(" + name2(cur, ia - 1) + ")   --" + fmt_I(ja, 5) + "(" + name2(cur, ja - 1) + ")\n";
        o += " f-:  " + fmt_F(f1n, 12, 6) + "\n f+:  " + fmt_F(f1p, 12, 6) + "\n g-:  " + fmt_F(gn, 12, 6) + "\n g+:  " + fmt_F(gp, 12, 6) + "\n";
        o += " f(1):" + fmt_F(f1p - f1n, 12, 6) + "\n f(2):" + fmt_F(dp - dn, 12, 6) + "\n";
      }
    } else {
      throw std::invalid_argument("cdft: unknown action " + act);
    }
  }
  return o;
}

}  // namespace openmtf

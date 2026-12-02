// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// openmtf info  <file> [--json]
// openmtf point <file> (--xyz X Y Z | --points-file F) [--unit bohr|angstrom] [--deriv 0|1|2]
//               [--orbitals i,j,...] [--nthreads N] [--json]
//   --points-file: one point per line "x y z" or "x,y,z"; orbital indices are 1-based (as in Multiwfn).
#include <cmath>
#include <algorithm>
#include <limits>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "fortran_fmt.hpp"
#include "openmtf/density.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/errors.hpp"
#include "openmtf/gtf.hpp"
#include "openmtf/integrals.hpp"
#include "openmtf/io.hpp"
#include "openmtf/matrix_analysis.hpp"
#include "openmtf/nbo.hpp"
#include "openmtf/cmbis.hpp"
#include "openmtf/fuzzy_bond.hpp"
#include "openmtf/esp_fit.hpp"
#include "openmtf/grids.hpp"
#include "openmtf/gridproc.hpp"
#include "openmtf/weak.hpp"
#include "openmtf/intgrid.hpp"
#include "openmtf/realspace.hpp"
#include "openmtf/point_report.hpp"

using namespace openmtf;

namespace {

void usage() {
  std::fprintf(stderr,
               "usage:\n"
               "  openmtf info  <file> [--json] [--with-coef]\n"
               "  openmtf orthonorm <file> [--json]     (T4: max |C S C^T - I| over orbitals present in the file)\n"
               "  openmtf point <file> (--xyz X Y Z | --points-file F) [--unit bohr|angstrom] [--deriv 0|1|2]\n"
               "                [--orbitals i,j,...] [--nthreads N] [--json]\n"
               "  openmtf func  <file> --func N (--xyz X Y Z | --points-file F) [--unit bohr|angstrom]\n"
               "                [--orbital k] [--edr-d D] [--esp-code libreta|old] [--nthreads N] [--json]\n"
               "                (Multiwfn real-space function N = 1..25 or 44; k is 1-based as in Multiwfn)\n"
               "  openmtf point-report <file> (--xyz X Y Z [--unit bohr|angstrom] | --atom N) [--func N]\n"
               "                [--orbital k] [--alie-decomp] [--json]\n"
               "  openmtf integrate <file> --func N [--radpot 75] [--sphpot 434] [--radcut 10] [--per-atom] [--nthreads N] [--json]\n"
               "  openmtf intgrid   <file> [--radpot 75] [--sphpot 434] [--radcut 10] [--out intpt.txt]\n"
               "  openmtf line  <file> --func N (--atoms a,b [--aug 1.5] | --points x1,y1,z1,x2,y2,z2[A]) [--unit bohr|angstrom]\n"
               "                [--npts N] [--out line.txt]\n"
               "  openmtf plane <file> --func N (--points \"P1;P2;P3\" | --atoms a,b,c | --axis xy|xz|yz --at V)\n"
               "                [--unit bohr|angstrom] [--n 100,100] [--aug 4.5] [--parallel-atoms a,b,c --distance D --length L] [--out plane.txt]\n"
               "  openmtf grid  <file> --func N (--quality low|medium|high | --counts nx,ny,nz | --origin x,y,z --spacing d[,dy,dz] --n nx,ny,nz)\n"
               "                [--unit bohr|angstrom] [--aug 6] [--cube out.cub] [--stats]\n"
               "                (common: --orbital k --esp-code --nthreads N)\n"
                "  openmtf charge <file> --method 1|2|5|6|7|8|9|10|11|12|13|15|16|-16|17|18|19|20|21|22|23|24 [--frag1 1,3-5] [--atmrad DIR] [--chg FILE] [--net-charge Q] [--eem-set 1-4] [--qeq-variant 1-3] [--eqeq] [--atoms LIST] [--esp-type 1|2] [--fit-radii 1|2] [--mk-density D] [--mk-layers a,b,..] [--chelpg-spacing B] [--chelpg-extension B] [--resp-one-stage] [--resp-grid 1|2] [--resp-eqv 0|2] [--resp-eqv-file F] [--resp-chgcons-file F] [--cmbis-grid Q] [--cmbis-constraint N] [--cmbis-dblint] [--cmbis-plot FILE] [--cmbis-mpl] [--nthreads N] [--json]\n"
                "  openmtf orbcomp <file> --method 1|2|3|4|5|6|8|9|10|100 [--orbitals 1,2] [--loba-threshold P] [--mloba] [--frag1 ...] [--frag2 ...] [--atmrad DIR] [--nthreads N] [--json]\n"
                "  openmtf chgint <file.chg> --frag1 LIST --frag2 LIST [--json]\n"
                "  openmtf aom <file> [--out AOM.txt] [--nthreads N]\n"
                "  openmtf bondorder <file> --method 1|2|3|4|5|6|7|8|10|11|20 [--atoms ...] [--bod-mode 1-4] [--bod-file F] [--ibsi-grid 1-5] [--ibsi-igm 1|2|-1] [--out bndmat.txt] [--mcbo-type 0|1|2] [--frag1 ...] [--frag2 ...] [--nthreads N] [--json]\n"
                "  openmtf nbo <NBO-output> [--json]\n"
                "  openmtf weak <file> --option 1|2|4|5 [--grid-quality 1-3] [--scatter] [--cubes] [--set-within lo,hi,v]\n"
                "                [--set-outside lo,hi,v] [--restore] [--screen-covalent] [--f2-range lo,hi] [--nthreads N]\n"
                "  openmtf igm <file> --type 1|-1|2 --frag LIST [--frag LIST ...] [--sl2r 1|2] [--grid-quality 1-3] [--vdwscl S]\n"
                "                [--screen-intra lo,hi] [--set-dg lo,hi,v] [--set-dginter lo,hi,v] [--scatter] [--cubes]\n"
                "                [--pairs i,j] [--pair-grid 1-5] [--pdb] [--nthreads N]   (main menu 20 -> 10/-10/11)\n"
                "  openmtf aigm <traj.xyz> --type 1|-1 --frag LIST --frag LIST [...] [--frames first,last] [--grid-quality 1-3]\n"
                "                [--vdwscl S] [--scatter] [--cubes] [--avgrdg] [--tfi] [--std] [--nthreads N]   (main menu 20 -> 12/-12)\n"
                "  openmtf anci <traj.xyz> [--frames first,last] [--grid-quality 1-3] [--scatter] [--cubes] [--tfi] [--avgdens]\n"
                "                [--nthreads N]   (main menu 20 -> 3)\n"
                "  openmtf vdwpot <file> [--probe Z] [--grid-quality 1-3] [--cubes] [--nthreads N]   (main menu 20 -> 6)\n"
                "  openmtf gridproc <file.cub> --option 0-20 [--value V] [--value2 V] [--range a,b] [--range2 a,b] [--file2 F]\n"
                "                [--calc 1-22] [--var X|Y|Z] [--atoms LIST] [--frag1 LIST] [--frag2 LIST] [--points 9 numbers]\n"
                "                [--tol T] [--no-project] [--region 0-3] [--vrange a,b] [--cyl 7 numbers] [--sphere 4 numbers]\n"
                "                [--dir X|Y|Z] [--interp curve,pos] [--fractions a,b,c] [--wrap] [--dup n1,n2,n3] [--dup-atoms]\n"
                "                [--export out.cub]   (main menu 13; lengths in Angstrom as in the original prompts)\n");
}

std::string g17(double x) {
  char b[40];
  std::snprintf(b, sizeof b, "%.17g", x);
  return b;
}

std::string json_str(const std::string& s) {
  std::string o = "\"";
  for (char c : s) {
    if (c == '"' || c == '\\') o += '\\';
    if (static_cast<unsigned char>(c) < 0x20) {
      char b[8];
      std::snprintf(b, sizeof b, "\\u%04x", c);
      o += b;
      continue;
    }
    o += c;
  }
  return o + "\"";
}

int cmd_info(const Wavefunction& w, bool json, bool with_coef) {
  if (!json) {
    std::printf("format: %s\ntitle: %s\n%s\n", w.format.c_str(), w.title.c_str(), to_string(w.kind));
    std::printf("atoms: %d  basis functions: %d  GTFs: %d  orbitals: %d\n", w.natoms(),
                w.basis ? w.basis->nbasis() : 0, w.nprims(), w.nmo());
    for (const auto& msg : w.warnings) std::printf("warning: %s\n", msg.c_str());
    std::printf("electrons total/alpha/beta: %.4f %.4f %.4f\n", w.n_electrons(), w.n_alpha(), w.n_beta());
    std::printf("total energy: %.12f  virial ratio: %.8f\n", w.total_energy, w.virial_ratio);
    if (w.has_edf())
      std::printf("EDF: %zu primitives from %s\n", w.edf.size(), w.edf_source.c_str());
    else if (w.needs_edf())
      std::printf("note: ECP atoms present but no EDF was supplied\n");
    for (int i = 0; i < w.natoms(); ++i) {
      const auto& a = w.atoms[static_cast<size_t>(i)];
      std::printf("%5d %-2s Z=%3d q=%6.2f %16.8f %16.8f %16.8f\n", i + 1, a.symbol.c_str(), a.Z, a.nuclear_charge,
                  a.xyz_bohr[0], a.xyz_bohr[1], a.xyz_bohr[2]);
    }
    return 0;
  }
  std::string o = "{";
  o += "\"format\":" + json_str(w.format) + ",\"title\":" + json_str(w.title);
  o += ",\"kind\":" + std::to_string(static_cast<int>(w.kind)) + ",\"kind_name\":" + json_str(to_string(w.kind));
  o += ",\"natoms\":" + std::to_string(w.natoms()) + ",\"nprims\":" + std::to_string(w.nprims()) +
       ",\"nmo\":" + std::to_string(w.nmo());
  o += ",\"nbasis\":" + std::to_string(w.basis ? w.basis->nbasis() : 0);
  o += ",\"nelec\":" + g17(w.n_electrons()) + ",\"nalpha\":" + g17(w.n_alpha()) + ",\"nbeta\":" + g17(w.n_beta());
  o += ",\"total_energy\":" + g17(w.total_energy) + ",\"virial_ratio\":" + g17(w.virial_ratio);
  o += std::string(",\"needs_edf\":") + (w.needs_edf() ? "true" : "false");
  o += ",\"edf_prims\":" + std::to_string(w.edf.size()) + ",\"edf_source\":" + json_str(w.edf_source);
  o += ",\"atoms\":[";
  for (int i = 0; i < w.natoms(); ++i) {
    const auto& a = w.atoms[static_cast<size_t>(i)];
    o += (i ? "," : "") + std::string("{\"Z\":") + std::to_string(a.Z) + ",\"symbol\":" + json_str(a.symbol) +
         ",\"charge\":" + g17(a.nuclear_charge) + ",\"xyz\":[" + g17(a.xyz_bohr[0]) + "," + g17(a.xyz_bohr[1]) +
         "," + g17(a.xyz_bohr[2]) + "]}";
  }
  o += "],\"gtf\":[";
  for (int j = 0; j < w.nprims(); ++j) {
    const auto& g = w.gtf.prims[static_cast<size_t>(j)];
    o += (j ? "," : "") + std::string("[") + std::to_string(g.center + 1) + "," + json_str(std::string(gtf_name(g.type))) +
         "," + g17(g.exp) + "]";
  }
  o += "],\"orbitals\":[";
  for (int i = 0; i < w.nmo(); ++i) {
    o += (i ? "," : "") + std::string("[") + g17(w.energy[static_cast<size_t>(i)]) + "," +
         g17(w.occ[static_cast<size_t>(i)]) + "," + std::to_string(static_cast<int>(w.spin[static_cast<size_t>(i)])) +
         "]";
  }
  o += "]";
  if (with_coef) {  // GTF-level orbital coefficients, row per orbital (diagnostics)
    o += ",\"gtf_coef\":[";
    for (int i = 0; i < w.nmo(); ++i) {
      o += i ? ",[" : "[";
      for (int j = 0; j < w.nprims(); ++j) o += (j ? "," : "") + g17(w.gtf.coef(i, j));
      o += "]";
    }
    o += "]";
  }
  o += "}\n";
  std::fputs(o.c_str(), stdout);
  return 0;
}

// T4: orthonormality of the orbitals in the file's basis. Pass criterion per orbital pair (same spin):
//   |M_ij - delta_ij| <= B_ij,  M = C S C^T, with the first-order worst-case effect of the print rounding of every
//   number the file gives:
//   B = dC |S C^T| + |C S| dC^T                                   (MO coefficients)
//     + sum_p eps_a(p) |C (dS/da_p) C^T| + eps_d(p) |C (dS/dd_p) C^T|   (exponents a_p, contraction coefs d_p)
//     + 1e-12                                                      (floor for integral accuracy)
//   dS/dx by central differences of the libcint overlap. Print precisions:
//   fch/fchk/mwfn: 1PE16.8 (9 significant digits) -> relative 5e-9 for MO coefs, exponents, contraction coefs;
//   molden (ORCA orca_2mkl): MO coefs 12 decimals -> abs 5e-13; exponents and contraction coefs 10 decimals -> abs 5e-11.
int cmd_orthonorm(const Wavefunction& w, bool json) {
  if (!w.basis) throw std::invalid_argument("orthonorm: this format has no basis-function layer");
  const BasisSet& B0 = *w.basis;
  const Eigen::MatrixXd S = overlap(B0, w.atoms);
  const Eigen::MatrixXd& C = w.basis_coef;
  const Eigen::MatrixXd M = C * S * C.transpose();
  const bool molden = (w.format == "molden");
  const Eigen::MatrixXd dC = molden ? Eigen::MatrixXd::Constant(C.rows(), C.cols(), 5e-13)
                                    : Eigen::MatrixXd(5e-9 * C.cwiseAbs());
  Eigen::MatrixXd Bnd = dC * (S * C.transpose()).cwiseAbs() + (C * S).cwiseAbs() * dC.transpose();
  for (size_t ish = 0; ish < B0.shells.size(); ++ish) {
    for (size_t p = 0; p < B0.shells[ish].exps.size(); ++p) {
      for (int which = 0; which < 2; ++which) {  // 0: exponent, 1: contraction coefficient
        const double x = which == 0 ? B0.shells[ish].exps[p] : B0.shells[ish].coefs[p];
        if (x == 0) continue;
        const double eps = molden ? 5e-11 : 5e-9 * std::abs(x);
        const double h = 1e-5 * std::abs(x);
        BasisSet Bp = B0, Bm = B0;
        (which == 0 ? Bp.shells[ish].exps[p] : Bp.shells[ish].coefs[p]) = x + h;
        (which == 0 ? Bm.shells[ish].exps[p] : Bm.shells[ish].coefs[p]) = x - h;
        const Eigen::MatrixXd dS = (overlap(Bp, w.atoms) - overlap(Bm, w.atoms)) / (2 * h);
        Bnd += eps * (C * dS * C.transpose()).cwiseAbs();
      }
    }
  }
  Bnd.array() += 1e-12;
  std::vector<int> present, occd;
  for (int i = 0; i < w.nmo(); ++i)
    if (C.row(i).squaredNorm() > 0) {
      present.push_back(i);
      if (w.occ[static_cast<size_t>(i)] != 0) occd.push_back(i);
    }
  struct Res {
    double dev = 0, ratio = 0, dev_at = 0, bnd_at = 0;
    int a = -1, b = -1;
  };
  auto scan = [&](const std::vector<int>& idx) {
    Res r;
    for (int a : idx)
      for (int b : idx) {
        const Spin sa = w.spin[static_cast<size_t>(a)], sb = w.spin[static_cast<size_t>(b)];
        if (sa != sb && sa != Spin::AlphaBeta && sb != Spin::AlphaBeta) continue;
        const double d = std::abs(M(a, b) - (a == b ? 1.0 : 0.0));
        r.dev = std::max(r.dev, d);
        const double q = d / Bnd(a, b);
        if (q > r.ratio) {
          r.ratio = q;
          r.a = a;
          r.b = b;
          r.dev_at = d;
          r.bnd_at = Bnd(a, b);
        }
      }
    return r;
  };
  const Res all = scan(present), occ = scan(occd);
  const double smin = S.diagonal().minCoeff(), smax = S.diagonal().maxCoeff();
  if (json)
    std::printf("{\"nbasis\":%d,\"n_present\":%zu,\"n_occupied\":%zu,\"max_dev_present\":%.17g,"
                "\"max_dev_occupied\":%.17g,\"max_ratio_present\":%.17g,\"worst_pair\":[%d,%d],"
                "\"dev_at_worst\":%.17g,\"bound_at_worst\":%.17g,"
                "\"max_ratio_occupied\":%.17g,\"diagS_min\":%.17g,\"diagS_max\":%.17g,\"pass\":%s}\n",
                static_cast<int>(S.rows()), present.size(), occd.size(), all.dev, occ.dev, all.ratio, all.a + 1,
                all.b + 1, all.dev_at, all.bnd_at, occ.ratio, smin, smax, all.ratio <= 1.0 ? "true" : "false");
  else
    std::printf("nbasis %d  orbitals present %zu (occupied %zu)\nmax |CSC^T - I|: present %.3e  occupied %.3e\n"
                "worst |CSC^T - I| / bound: %.3f at orbitals %d,%d (|dev| %.3e, bound %.3e); occupied %.3f -> %s\n"
                "diag(S) range: %.15f .. %.15f\n",
                static_cast<int>(S.rows()), present.size(), occd.size(), all.dev, occ.dev, all.ratio, all.a + 1,
                all.b + 1, all.dev_at, all.bnd_at, occ.ratio, all.ratio <= 1.0 ? "PASS" : "FAIL", smin, smax);
  return 0;
}

std::vector<Vec3> read_points(const std::string& f) {
  std::ifstream in(f);
  if (!in) throw std::runtime_error("cannot open points file " + f);
  std::vector<Vec3> pts;
  std::string line;
  while (std::getline(in, line)) {
    for (char& c : line)
      if (c == ',') c = ' ';
    std::istringstream ss(line);
    Vec3 p;
    if (ss >> p[0] >> p[1] >> p[2]) pts.push_back(p);
  }
  return pts;
}

int cmd_point(const Wavefunction& w, std::vector<Vec3> pts, double unit, int deriv, const std::vector<int>& orbs1,
              int nthreads, bool json) {
  for (auto& p : pts)
    for (double& x : p) x *= unit;
  EvalOptions opt;
  opt.nthreads = nthreads;
  auto D = density(w, pts, deriv, opt);
  std::vector<int> orbs0;
  for (int k : orbs1) orbs0.push_back(k - 1);
  Eigen::MatrixXd Oscale;
  Eigen::MatrixXd O = orbital_values(w, pts, orbs0, opt, &Oscale);
  if (!json) {
    for (size_t p = 0; p < pts.size(); ++p) {
      const auto i = static_cast<Eigen::Index>(p);
      std::printf("point %zu (Bohr): %.10f %.10f %.10f\n", p + 1, pts[p][0], pts[p][1], pts[p][2]);
      std::printf("  rho %.10E  alpha %.10E  beta %.10E  spin %.10E\n", D.rho(i), D.rho_alpha(i), D.rho_beta(i),
                  D.rho_alpha(i) - D.rho_beta(i));
      if (deriv >= 1) std::printf("  grad %.10E %.10E %.10E\n", D.grad(i, 0), D.grad(i, 1), D.grad(i, 2));
      if (deriv >= 2) {
        const auto& H = D.hess[p];
        std::printf("  laplacian %.10E\n", H.trace());
        for (int r = 0; r < 3; ++r) std::printf("  hess %.10E %.10E %.10E\n", H(r, 0), H(r, 1), H(r, 2));
      }
      for (size_t k = 0; k < orbs1.size(); ++k)
        std::printf("  orbital %d: %.10E\n", orbs1[k], O(i, static_cast<Eigen::Index>(k)));
    }
    return 0;
  }
  std::string o = "{\"npoints\":" + std::to_string(pts.size()) + ",\"points\":[";
  auto arr = [&](auto get) {
    std::string s = "[";
    for (size_t p = 0; p < pts.size(); ++p) s += (p ? "," : "") + get(static_cast<Eigen::Index>(p));
    return s + "]";
  };
  for (size_t p = 0; p < pts.size(); ++p)
    o += (p ? "," : "") + std::string("[") + g17(pts[p][0]) + "," + g17(pts[p][1]) + "," + g17(pts[p][2]) + "]";
  o += "],\"rho\":" + arr([&](auto i) { return g17(D.rho(i)); });
  o += ",\"rho_alpha\":" + arr([&](auto i) { return g17(D.rho_alpha(i)); });
  o += ",\"rho_beta\":" + arr([&](auto i) { return g17(D.rho_beta(i)); });
  if (deriv >= 1)
    o += ",\"grad\":" + arr([&](auto i) {
      return "[" + g17(D.grad(i, 0)) + "," + g17(D.grad(i, 1)) + "," + g17(D.grad(i, 2)) + "]";
    });
  if (deriv >= 2)
    o += ",\"hess\":" + arr([&](auto i) {
      const auto& H = D.hess[static_cast<size_t>(i)];
      std::string s = "[";
      for (int r = 0; r < 3; ++r)
        for (int c = 0; c < 3; ++c) s += (r || c ? "," : "") + g17(H(r, c));
      return s + "]";
    });
  o += ",\"orbitals\":{";
  for (size_t k = 0; k < orbs1.size(); ++k)
    o += (k ? "," : "") + std::string("\"") + std::to_string(orbs1[k]) +
         "\":" + arr([&](auto i) { return g17(O(i, static_cast<Eigen::Index>(k))); });
  o += "},\"orbital_abs_scale\":{";
  for (size_t k = 0; k < orbs1.size(); ++k)
    o += (k ? "," : "") + std::string("\"") + std::to_string(orbs1[k]) +
         "\":" + arr([&](auto i) { return g17(Oscale(i, static_cast<Eigen::Index>(k))); });
  o += "}}\n";
  std::fputs(o.c_str(), stdout);
  return 0;
}

// Fortran Ew.d output (0.ddddE+xx; 3-digit exponents drop the 'E' as Fortran does), right-justified to width w
std::string fortran_E(double x, int w, int d) { return detail::fmt_E(x, w, d); }  // Fortran Ew.d

int cmd_integrate(const Wavefunction& w, int func, const FuncParams& par, int radpot, int sphpot, double radcut,
                  int nthreads, bool json) {
  if (!is_standard_func(func)) throw std::invalid_argument("--func must be 1..25 or 44");
  const MolecularGrid g = becke_grid(w, radpot, sphpot, radcut, nthreads);
  EvalOptions opt;
  opt.nthreads = nthreads;
  const IntegralResult R = integrate(w, static_cast<Func>(func), g, par, opt);
  if (json) {
    std::string o = "{\"func\":" + std::to_string(func) + ",\"radpot\":" + std::to_string(radpot) +
                    ",\"sphpot\":" + std::to_string(sphpot) + ",\"iradcut\":" + std::to_string(g.iradcut) +
                    ",\"npoints\":" + std::to_string(g.pts.size()) + ",\"total\":" + g17(R.total) + ",\"per_atom\":[";
    for (size_t i = 0; i < R.per_atom.size(); ++i) o += (i ? "," : "") + g17(R.per_atom[i]);
    o += "],\"accumulated\":[";
    for (size_t i = 0; i < R.accumulated.size(); ++i) o += (i ? "," : "") + g17(R.accumulated[i]);
    o += "]";
    if (func == 9 || func == 10) o += ",\"elf_sqr\":" + g17(R.elf_sqr) + ",\"elf_sqr_r2\":" + g17(R.elf_sqr_r2);
    o += "}\n";
    std::fputs(o.c_str(), stdout);
    return 0;
  }
  std::printf(" Radial points:%5d    Angular points:%5d   Total:%10d per center\n", radpot, sphpot, radpot * sphpot);
  for (size_t i = 0; i < R.per_atom.size(); ++i)
    std::printf(" Accumulated value:%20.10f  Current center:%20.10f\n", R.accumulated[i], R.per_atom[i]);
  std::printf("\n Final result:%20.10f\n", R.total);
  if (func == 9 || func == 10) {  // intfunc extra lines for ELF / LOL
    const char* nm = func == 9 ? "ELF" : "LOL";
    std::printf("\n int(%s*r2*%s):%s Bohr\n", nm, nm, detail::fmt_E(R.elf_sqr_r2, 14, 6).c_str());
    std::printf(" int(%s*%s):   %s\n", nm, nm, detail::fmt_E(R.elf_sqr, 14, 6).c_str());
    std::printf(" Spherically symmetric average %s:%s Bohr\n", nm,
                detail::fmt_F(std::sqrt(R.elf_sqr_r2 / R.elf_sqr), 12, 6).c_str());
  }
  return 0;
}

int cmd_intgrid(const Wavefunction& w, int radpot, int sphpot, double radcut, int nthreads, const std::string& out) {
  const MolecularGrid g = becke_grid(w, radpot, sphpot, radcut, nthreads);
  std::FILE* f = out.empty() ? stdout : std::fopen(out.c_str(), "w");
  if (!f) throw std::runtime_error("cannot open " + out);
  for (size_t o = 0; o < g.pts.size(); ++o)  // outBeckeintpt: (i6,5E16.8)
    std::fprintf(f, "%6d%s%s%s%s%s\n", g.atom[o] + 1, fortran_E(g.pts[o][0], 16, 8).c_str(),
                 fortran_E(g.pts[o][1], 16, 8).c_str(), fortran_E(g.pts[o][2], 16, 8).c_str(),
                 fortran_E(g.w_grid[o], 16, 8).c_str(), fortran_E(g.w_becke[o], 16, 8).c_str());
  if (f != stdout) std::fclose(f);
  return 0;
}

std::string detail_F(double x) {  // f10.5
  char b[32];
  std::snprintf(b, sizeof b, "%10.5f", x);
  return b;
}

std::vector<double> parse_list(std::string s) {  // "1,2,3" or "1 2 3"
  for (char& c : s)
    if (c == ',' || c == 'A' || c == 'a') c = ' ';
  std::istringstream ss(s);
  std::vector<double> v;
  double x;
  while (ss >> x) v.push_back(x);
  return v;
}

Vec3 vec3_arg(const std::string& s, double unit) {  // "x,y,z" in Bohr, or with an A/a suffix in Angstrom
  auto v = parse_list(s);
  if (v.size() != 3) throw std::invalid_argument("expected x,y,z: " + s);
  const bool suffix_angstrom = s.find_first_of("Aa") != std::string::npos;
  const double f = suffix_angstrom ? 1.0 / kBohrToAngstrom : unit;
  Vec3 r{v[0] * f, v[1] * f, v[2] * f};
  return r;
}

FuncParams func_params(const Wavefunction& w, int func, int orbital1, FuncParams fpar) {
  if (!is_standard_func(func)) throw std::invalid_argument("--func must be 1..25 or 44");
  if (func == 4 || func == 44) {
    if (orbital1 < 1 || orbital1 > w.nmo()) throw std::invalid_argument("--orbital out of range");
    fpar.orbital = orbital1 - 1;
  }
  return fpar;
}

std::string num_json(double x) {  // JSON number; non-finite as NaN/Infinity (accepted by Python's json)
  if (std::isnan(x)) return "NaN";
  if (std::isinf(x)) return x > 0 ? "Infinity" : "-Infinity";
  return g17(x);
}

int cmd_func(const Wavefunction& w, std::vector<Vec3> pts, double unit, int func, const FuncParams& par, int nthreads,
             bool json) {
  if (!is_standard_func(func)) throw std::invalid_argument("--func must be 1..25 or 44");
  for (auto& p : pts)
    for (double& c : p) c *= unit;
  EvalOptions opt;
  opt.nthreads = nthreads;
  const Eigen::VectorXd v = evaluate(w, static_cast<Func>(func), pts, par, opt);
  if (!json) {
    for (Eigen::Index i = 0; i < v.size(); ++i) std::printf("%.17g\n", v(i));
    return 0;
  }
  std::string o = "{\"func\":" + std::to_string(func) + ",\"values\":[";
  for (Eigen::Index i = 0; i < v.size(); ++i) o += (i ? "," : "") + num_json(v(i));
  o += "]}\n";
  std::fputs(o.c_str(), stdout);
  return 0;
}

int cmd_point_report(const Wavefunction& w, Vec3 p, PointReportOptions opt, bool json) {
  const PointReport r = point_report(w, p, opt);
  if (!json) {
    std::fputs(format_point_report(r, opt).c_str(), stdout);
    return 0;
  }
  auto arr3 = [](const auto& v) {
    return "[" + g17(v[0]) + "," + g17(v[1]) + "," + g17(v[2]) + "]";
  };
  auto mat3 = [](const Eigen::Matrix3d& m) {
    std::string s = "[";
    for (int i = 0; i < 3; ++i) {
      if (i) s += ",";
      s += "[" + g17(m(i, 0)) + "," + g17(m(i, 1)) + "," + g17(m(i, 2)) + "]";
    }
    return s + "]";
  };
  std::printf("{\"rho\":%s,\"rho_alpha\":%s,\"rho_beta\":%s,\"spin\":%s,"
              "\"kinetic_g\":%s,\"kinetic_g_xyz\":%s,\"kinetic_k\":%s,\"potential_energy\":%s,"
              "\"energy_density\":%s,\"laplacian\":%s,\"elf\":%s,\"lol\":%s,\"info_entropy\":%s,"
              "\"iri\":%s,\"rdg\":%s,\"rdg_promol\":%s,\"sign_l2_rho\":%s,\"sign_l2_rho_promol\":%s,"
              "\"pair\":%s,\"source\":%s,\"orbital_value\":%s,\"alie\":%s,\"vdw\":%s,"
              "\"delta_g_promol\":%s,\"delta_g_hirshfeld\":%s,\"user_function\":1,"
              "\"esp_nuclear\":%s,\"esp_electrons\":%s,\"esp_total\":%s,\"esp_total_skip\":%s,"
              "\"grad\":%s,\"hess\":%s,\"hessian_eigenvalues\":%s,\"hessian_eigenvectors\":%s,"
              "\"hessian_determinant\":%s,\"ellipticity\":%s,\"eta\":%s,\"stiffness\":%s,"
              "\"stress\":%s,\"stress_eigenvalues\":%s,\"stress_eigenvectors\":%s,"
              "\"stress_stiffness\":%s,\"stress_polarizability\":%s}\n",
              num_json(r.rho).c_str(), num_json(r.rho_alpha).c_str(), num_json(r.rho_beta).c_str(),
              num_json(r.spin).c_str(), num_json(r.kinetic_g).c_str(),
              ("[" + g17(r.kinetic_g_xyz[0]) + "," + g17(r.kinetic_g_xyz[1]) + "," + g17(r.kinetic_g_xyz[2]) + "]").c_str(),
              num_json(r.kinetic_k).c_str(), num_json(r.potential_energy).c_str(),
              num_json(r.energy_density).c_str(), num_json(r.laplacian).c_str(), num_json(r.elf).c_str(),
              num_json(r.lol).c_str(), num_json(r.info_entropy).c_str(), num_json(r.iri).c_str(),
              num_json(r.rdg).c_str(), num_json(r.rdg_promol).c_str(), num_json(r.sign_l2_rho).c_str(),
              num_json(r.sign_l2_rho_promol).c_str(), num_json(r.pair).c_str(), num_json(r.source).c_str(),
              num_json(r.orbital_value).c_str(), num_json(r.alie).c_str(), num_json(r.vdw).c_str(),
              num_json(r.delta_g_promol).c_str(), num_json(r.delta_g_hirshfeld).c_str(),
              num_json(r.esp_nuclear).c_str(), num_json(r.esp_electrons).c_str(), num_json(r.esp_total).c_str(),
              num_json(r.esp_total_skip).c_str(), arr3(r.selected.grad).c_str(), mat3(r.selected.hess).c_str(),
              arr3(r.hessian_eigenvalues).c_str(), mat3(r.hessian_eigenvectors).c_str(),
              num_json(r.hessian_determinant).c_str(), num_json(r.ellipticity).c_str(), num_json(r.eta).c_str(),
              num_json(r.stiffness).c_str(), mat3(r.stress).c_str(), arr3(r.stress_eigenvalues).c_str(),
              mat3(r.stress_eigenvectors).c_str(), num_json(r.stress_stiffness).c_str(),
              num_json(r.stress_polarizability).c_str());
  return 0;
}

std::string vec_json(const Eigen::VectorXd& v) {
  std::string s = "[";
  for (Eigen::Index i = 0; i < v.size(); ++i) s += (i ? "," : "") + num_json(v(i));
  return s + "]";
}
std::string mat_json(const Eigen::MatrixXd& m) {
  std::string s = "[";
  for (Eigen::Index i = 0; i < m.rows(); ++i) {
    if (i) s += ",";
    s += "[";
    for (Eigen::Index j = 0; j < m.cols(); ++j) s += (j ? "," : "") + num_json(m(i, j));
    s += "]";
  }
  return s + "]";
}
Fragment fragment_arg(const std::string& s) {
  // Multiwfn str2arr syntax: comma-separated indices and ranges, e.g. 1,3-6,8
  Fragment f;
  std::stringstream ss(s);
  std::string tok;
  while (std::getline(ss, tok, ',')) {
    if (tok.empty()) continue;
    const size_t dash = tok.find('-', 1);
    try {
      size_t used = 0;
      const int a = std::stoi(tok, &used);
      if (dash == std::string::npos) {
        if (used != tok.size() || a < 1) throw std::invalid_argument("");
        f.push_back(a);
      } else {
        const int b = std::stoi(tok.substr(dash + 1), &used);
        if (used != tok.size() - dash - 1 || a < 1 || b < a) throw std::invalid_argument("");
        for (int k = a; k <= b; ++k) f.push_back(k);
      }
    } catch (const std::exception&) {
      throw std::invalid_argument("fragment indices must be positive integers or ranges such as 3-6: " + tok);
    }
  }
  return f;
}

int cmd_nbo(const std::string& file, bool json) {
const NaoInfo info = read_nbo_output(file);
    if (!json) {
      std::printf("NBO output: %d atoms, %d NAOs, %d MOs, %s\n", info.natoms, info.nnao, info.nmo,
                  info.open_shell ? "open shell" : "closed shell");
      for (int i = 0; i < info.nnao; ++i)
        std::printf("%5d %-2s %5d %-4s %-3s %-4s occ=%12.6f\n", i + 1,
                    info.symbol[static_cast<size_t>(i)].c_str(), info.center[static_cast<size_t>(i)] + 1,
                    info.type[static_cast<size_t>(i)].c_str(), info.set[static_cast<size_t>(i)].c_str(),
                    info.shell[static_cast<size_t>(i)].c_str(), info.occupancy[static_cast<size_t>(i)][0]);
    } else {
      std::string o = "{\"natoms\":" + std::to_string(info.natoms) + ",\"nnao\":" + std::to_string(info.nnao) +
                      ",\"nmo\":" + std::to_string(info.nmo) + ",\"open_shell\":" +
                      (info.open_shell ? "true" : "false") + ",\"naos\":[";
      for (int i = 0; i < info.nnao; ++i) {
        if (i) o += ",";
        o += "{\"index\":" + std::to_string(i + 1) + ",\"symbol\":" + json_str(info.symbol[static_cast<size_t>(i)]) +
             ",\"atom\":" + std::to_string(info.center[static_cast<size_t>(i)] + 1) +
             ",\"type\":" + json_str(info.type[static_cast<size_t>(i)]) +
             ",\"set\":" + json_str(info.set[static_cast<size_t>(i)]) +
             ",\"shell\":" + json_str(info.shell[static_cast<size_t>(i)]) +
             ",\"occupancy\":" + g17(info.occupancy[static_cast<size_t>(i)][0]) + "}";
      }
      o += "],\"dmnao\":" + mat_json(info.dmnao) + ",\"naomo\":" + mat_json(info.naomo);
      if (info.open_shell) o += ",\"dmnao_alpha\":" + mat_json(info.dmnao_alpha) +
                                ",\"dmnao_beta\":" + mat_json(info.dmnao_beta) +
                                ",\"naomo_beta\":" + mat_json(info.naomo_beta);
      if (info.aonao.size()) o += ",\"aonao\":" + mat_json(info.aonao);
      std::printf("%s}\n", o.c_str());
    }
    return 0;
  }

}  // namespace

// Main menu 20 options 12 / -12 (aIGM, amIGM) on a multi-frame .xyz trajectory. Fragments: repeated --frag LIST ("c" =
// atoms not in the previous fragments). Outputs: --scatter (2), --cubes (3: avgdg_inter.cub, avgsl2r.cub), --avgrdg (4),
// --tfi (5: thermflu.cub), --std (8: stddg_inter.cub, TFI_amIGM.cub).
int cmd_aigm(int argc, char** argv) {
  const std::string file = argv[2];
  int quality = 1;
  bool scatter = false, cubes = false, avgrdg = false, tfi = false, stdd = false;
  AigmOptions o;
  std::vector<std::string> frags;
  for (int i = 3; i < argc; ++i) {
    const std::string a = argv[i];
    auto next = [&]() -> std::string {
      if (i + 1 >= argc) throw std::invalid_argument("missing value after " + a);
      return argv[++i];
    };
    if (a == "--type") o.type = std::stoi(next());
    else if (a == "--frag") frags.push_back(next());
    else if (a == "--frames") {
      const auto v = parse_list(next());
      if (v.size() != 2) throw std::invalid_argument("--frames needs first,last");
      o.first = static_cast<int>(v[0]);
      o.last = static_cast<int>(v[1]);
    } else if (a == "--grid-quality") quality = std::stoi(next());
    else if (a == "--vdwscl") o.vdw_scale = std::stod(next());
    else if (a == "--nthreads") o.nthreads = std::stoi(next());
    else if (a == "--scatter") scatter = true;
    else if (a == "--cubes") cubes = true;
    else if (a == "--avgrdg") avgrdg = true;
    else if (a == "--tfi") tfi = true;
    else if (a == "--std") stdd = true;
    else throw std::invalid_argument("unknown option " + a);
  }
  auto write_file = [](const std::string& path, const std::string& text) {
    std::ofstream out(path);
    if (!out) throw std::runtime_error("cannot write " + path);
    out << text;
  };
  const auto frames = read_xyz_frames(file);
  const int nat = static_cast<int>(frames.front().size());
  for (const std::string& f : frags) {
    std::vector<int> atoms;
    if (f.find('c') != std::string::npos) {
      for (int i = 1; i <= nat; ++i) {
        bool used = false;
        for (const auto& prev : o.fragments) used = used || std::find(prev.begin(), prev.end(), i) != prev.end();
        if (!used) atoms.push_back(i);
      }
      std::printf("%5d atoms have been selected as fragment%3d\n", static_cast<int>(atoms.size()), static_cast<int>(o.fragments.size() + 1));
    } else {
      for (int x : fragment_arg(f)) atoms.push_back(x);
    }
    o.fragments.push_back(atoms);
  }
  const AigmResult r = aigm(frames, anci_grid(frames.front(), quality), o);
  std::fputs(r.report.c_str(), stdout);
  const GridSpec& g = r.grid;
  std::printf(" Grid spacing in X,Y,Z is%s%s%s Bohr\n", detail::fmt_F(g.dx, 12, 6).c_str(), detail::fmt_F(g.dy, 12, 6).c_str(),
              detail::fmt_F(g.dz, 12, 6).c_str());
  if (scatter) write_file("output.txt", aigm_scatter_text(r));
  if (cubes) {
    write_file("avgdg_inter.cub", aigm_cube_text(r, "avgdg_inter"));
    write_file("avgsl2r.cub", aigm_cube_text(r, "avgsl2r"));
  }
  if (avgrdg) write_file("avgRDG.cub", aigm_cube_text(r, "avgRDG"));
  if (tfi) write_file("thermflu.cub", aigm_tfi_cube_text(frames, r, o.nthreads));
  if (stdd) {
    const auto two = aigm_std_cube_texts(frames, r, o.nthreads);
    write_file("stddg_inter.cub", two.first);
    write_file("TFI_amIGM.cub", two.second);
  }
  return 0;
}

// Main menu 20 option 3 (aNCI) on a multi-frame .xyz trajectory: --scatter (5, output.txt), --cubes (6, avgRDG.cub and
// avgsl2r.cub), --tfi (7, thermflu.cub), --avgdens (9, avgdens.cub).
int cmd_anci(int argc, char** argv) {
  const std::string file = argv[2];
  int quality = 1, nthreads = 1, first = 1, last = 0;
  bool scatter = false, cubes = false, tfi = false, avgdens = false;
  for (int i = 3; i < argc; ++i) {
    const std::string a = argv[i];
    auto next = [&]() -> std::string {
      if (i + 1 >= argc) throw std::invalid_argument("missing value after " + a);
      return argv[++i];
    };
    if (a == "--frames") {
      const auto v = parse_list(next());
      if (v.size() != 2) throw std::invalid_argument("--frames needs first,last");
      first = static_cast<int>(v[0]);
      last = static_cast<int>(v[1]);
    } else if (a == "--grid-quality") quality = std::stoi(next());
    else if (a == "--nthreads") nthreads = std::stoi(next());
    else if (a == "--scatter") scatter = true;
    else if (a == "--cubes") cubes = true;
    else if (a == "--tfi") tfi = true;
    else if (a == "--avgdens") avgdens = true;
    else throw std::invalid_argument("unknown option " + a);
  }
  auto write_file = [](const std::string& path, const std::string& text) {
    std::ofstream o(path);
    if (!o) throw std::runtime_error("cannot write " + path);
    o << text;
  };
  const auto frames = read_xyz_frames(file);
  if (last == 0) last = static_cast<int>(frames.size());
  const AnciResult r = anci(frames, anci_grid(frames.front(), quality), first, last, nthreads);
  const GridSpec& g = r.grid;
  std::printf(" Selected%8d frames, frames from%8d to%8d will be processed\n", last - first + 1, first, last);
  std::printf(" Grid spacing in X,Y,Z is%s%s%s Bohr\n", detail::fmt_F(g.dx, 12, 6).c_str(), detail::fmt_F(g.dy, 12, 6).c_str(),
              detail::fmt_F(g.dz, 12, 6).c_str());
  if (scatter) write_file("output.txt", anci_scatter_text(r));
  if (cubes) {
    write_file("avgRDG.cub", anci_cube_text(r, "avgRDG"));
    write_file("avgsl2r.cub", anci_cube_text(r, "avgsl2r"));
  }
  if (tfi) write_file("thermflu.cub", anci_tfi_cube_text(frames, r, nthreads));
  if (avgdens) write_file("avgdens.cub", anci_cube_text(r, "avgdens"));
  return 0;
}

// Main menu 20 option 6: van der Waals potential of a probe atom on a setgrid grid (aug3D = 8); --cubes writes
// repul.cub, disp.cub and vdW.cub.
int cmd_vdwpot(int argc, char** argv) {
  const std::string file = argv[2];
  int quality = 1, probe = 6, nthreads = 1;
  bool cubes = false;
  for (int i = 3; i < argc; ++i) {
    const std::string a = argv[i];
    auto next = [&]() -> std::string {
      if (i + 1 >= argc) throw std::invalid_argument("missing value after " + a);
      return argv[++i];
    };
    if (a == "--grid-quality") quality = std::stoi(next());
    else if (a == "--probe") probe = std::stoi(next());
    else if (a == "--nthreads") nthreads = std::stoi(next());
    else if (a == "--cubes") cubes = true;
    else throw std::invalid_argument("unknown option " + a);
  }
  const Wavefunction w = read_wavefunction(file);
  const VdwPotentialGrids v = vdw_potential(w, vdw_grid(w, quality), probe, nthreads);
  std::fputs(v.report.c_str(), stdout);
  const GridSpec& g = v.grid;
  std::printf(" Grid spacing in X,Y,Z is%s%s%s Bohr\n", detail::fmt_F(g.dx, 12, 6).c_str(), detail::fmt_F(g.dy, 12, 6).c_str(),
              detail::fmt_F(g.dz, 12, 6).c_str());
  if (cubes)
    for (const char* n : {"repul", "disp", "vdW"}) {
      std::ofstream o(std::string(n) + ".cub");
      if (!o) throw std::runtime_error(std::string("cannot write ") + n + ".cub");
      o << vdw_cube_text(w, v, n);
    }
  return 0;
}

// Main menu 20 options 10 / -10 / 11 (IGM, mIGM, IGMH). Fragments: repeated --frag LIST ("a" = whole system for a single
// fragment, "c" = atoms not in the previous fragments, last fragment only). Post-processing in this order:
// --screen-intra (5), --set-dg (7), --set-dginter (8), then --scatter (2: output.txt), --cubes (3), --pairs i,j (6).
int cmd_igm(int argc, char** argv) {
  const std::string file = argv[2];
  int type = 1, quality = 1, sl2r = 0, nthreads = 1, pair_grid = 2;
  double vdwscl = 0;
  bool scatter = false, cubes = false, pdb = false;
  std::vector<std::string> frags;
  std::string screen, setdg, setinter, pairs;
  for (int i = 3; i < argc; ++i) {
    const std::string a = argv[i];
    auto next = [&]() -> std::string {
      if (i + 1 >= argc) throw std::invalid_argument("missing value after " + a);
      return argv[++i];
    };
    if (a == "--type") type = std::stoi(next());
    else if (a == "--frag") frags.push_back(next());
    else if (a == "--sl2r") sl2r = std::stoi(next());
    else if (a == "--grid-quality") quality = std::stoi(next());
    else if (a == "--vdwscl") vdwscl = std::stod(next());
    else if (a == "--nthreads") nthreads = std::stoi(next());
    else if (a == "--scatter") scatter = true;
    else if (a == "--cubes") cubes = true;
    else if (a == "--screen-intra") screen = next();
    else if (a == "--set-dg") setdg = next();
    else if (a == "--set-dginter") setinter = next();
    else if (a == "--pairs") pairs = next();
    else if (a == "--pair-grid") pair_grid = std::stoi(next());
    else if (a == "--pdb") pdb = true;
    else throw std::invalid_argument("unknown option " + a);
  }
  auto write_file = [](const std::string& path, const std::string& text) {
    std::ofstream o(path);
    if (!o) throw std::runtime_error("cannot write " + path);
    o << text;
  };
  const Wavefunction w = read_wavefunction(file);
  IgmOptions o;
  o.type = type;
  o.sl2r = sl2r;
  o.vdw_scale = vdwscl;
  o.nthreads = nthreads;
  if (frags.empty()) throw std::invalid_argument("define fragments with --frag");
  for (size_t f = 0; f < frags.size(); ++f) {
    std::vector<int> atoms;
    if (frags[f].find('a') != std::string::npos) {
      for (int i = 1; i <= w.natoms(); ++i) atoms.push_back(i);
    } else if (frags[f].find('c') != std::string::npos && frags.size() > 1 && f + 1 == frags.size()) {
      for (int i = 1; i <= w.natoms(); ++i) {
        bool used = false;
        for (const auto& prev : o.fragments) used = used || std::find(prev.begin(), prev.end(), i) != prev.end();
        if (!used) atoms.push_back(i);
      }
      std::printf("%5d atoms have been selected as fragment%3d\n", static_cast<int>(atoms.size()), static_cast<int>(f + 1));
    } else {
      for (int x : fragment_arg(frags[f])) atoms.push_back(x);
    }
    o.fragments.push_back(atoms);
  }
  IgmResult r = igm_analysis(w, igm_grid(w, quality), o);
  const GridSpec& g = r.grid;
  std::printf(" Grid spacing in X,Y,Z is%s%s%s Bohr\n", detail::fmt_F(g.dx, 12, 6).c_str(), detail::fmt_F(g.dy, 12, 6).c_str(),
              detail::fmt_F(g.dz, 12, 6).c_str());
  std::fputs(r.report.c_str(), stdout);
  auto three = [](const std::string& spec, const char* what) {
    const auto v = parse_list(spec);
    if (v.size() != 3) throw std::invalid_argument(std::string(what) + " needs low,high,value");
    return v;
  };
  if (!screen.empty()) {
    const auto v = parse_list(screen);
    if (v.size() != 2) throw std::invalid_argument("--screen-intra needs low,high");
    igm_screen_intra(r, v[0], v[1]);
  }
  if (!setdg.empty()) {
    const auto v = three(setdg, "--set-dg");
    igm_set_outside(r, false, v[0], v[1], v[2]);
  }
  if (!setinter.empty()) {
    const auto v = three(setinter, "--set-dginter");
    igm_set_outside(r, true, v[0], v[1], v[2]);
  }
  if (scatter) write_file("output.txt", igm_scatter_text(r));
  if (cubes) {
    write_file("sl2r.cub", igm_cube_text(w, r, "sl2r"));
    write_file("dg_inter.cub", igm_cube_text(w, r, "dg_inter"));
    if (vdwscl == 0) {
      write_file("dg_intra.cub", igm_cube_text(w, r, "dg_intra"));
      write_file("dg.cub", igm_cube_text(w, r, "dg"));
    }
  }
  if (!pairs.empty()) {
    const auto v = parse_list(pairs);
    if (v.size() != 2) throw std::invalid_argument("--pairs needs i,j");
    const int fi = static_cast<int>(v[0]), fj = static_cast<int>(v[1]);
    const IgmAtomPairs ap = igm_atom_pairs(w, r, fi, fj, pair_grid);
    write_file("atmdg.txt", ap.atmdg_txt);
    write_file("IBSIW.txt", ap.ibsiw_txt);
    if (pdb) write_file("atmdg.pdb", ap.atmdg_pdb);
  }
  return 0;
}

// Main menu 20 options 1/2/4/5 (funcvsfunc): grid of sign(lambda2)rho and RDG / IRI / DORI, then the post-processing
// steps in this order: --set-within (-2), --set-outside (-3), --restore (-4), --screen-covalent (9), outputs
// (--scatter: output.txt (2), --cubes: func1.cub/func2.cub (3), --f2-range: output.txt (8)).
int cmd_weak(int argc, char** argv) {
  const std::string file = argv[2];
  int option = 0, quality = 1, nthreads = 1;
  bool scatter = false, cubes = false, restore = false, screen = false;
  std::string within, outside, f2range;
  for (int i = 3; i < argc; ++i) {
    const std::string a = argv[i];
    auto next = [&]() -> std::string {
      if (i + 1 >= argc) throw std::invalid_argument("missing value after " + a);
      return argv[++i];
    };
    if (a == "--option") option = std::stoi(next());
    else if (a == "--grid-quality") quality = std::stoi(next());
    else if (a == "--nthreads") nthreads = std::stoi(next());
    else if (a == "--scatter") scatter = true;
    else if (a == "--cubes") cubes = true;
    else if (a == "--set-within") within = next();
    else if (a == "--set-outside") outside = next();
    else if (a == "--restore") restore = true;
    else if (a == "--screen-covalent") screen = true;
    else if (a == "--f2-range") f2range = next();
    else throw std::invalid_argument("unknown option " + a);
  }
  auto write_file = [](const std::string& path, const std::string& text) {
    std::ofstream o(path);
    if (!o) throw std::runtime_error("cannot write " + path);
    o << text;
  };
  const Wavefunction w = read_wavefunction(file);
  EvalOptions eo;
  eo.nthreads = nthreads;
  WeakScatter sc = weak_scatter(w, option, weak_grid(w, quality), {}, eo);
  const GridSpec& g = sc.grid;
  std::printf(" Grid spacing in X,Y,Z is%s%s%s Bohr\n", detail::fmt_F(g.dx, 12, 6).c_str(), detail::fmt_F(g.dy, 12, 6).c_str(),
              detail::fmt_F(g.dz, 12, 6).c_str());
  auto setf = [&](const std::string& spec, bool in) {
    const auto v = parse_list(spec);
    if (v.size() != 3) throw std::invalid_argument("--set-within/--set-outside need low,high,value");
    weak_set_f2(sc, in, v[0], v[1], v[2]);
  };
  if (!within.empty()) setf(within, true);
  if (!outside.empty()) setf(outside, false);
  if (restore) weak_restore_f2(sc);
  if (screen) weak_screen_covalent(sc);
  if (scatter) write_file("output.txt", weak_scatter_text(sc));
  if (cubes) {
    write_file("func1.cub", weak_cube_text(w, sc, 1));
    write_file("func2.cub", weak_cube_text(w, sc, 2));
  }
  if (!f2range.empty()) {
    const auto v = parse_list(f2range);
    if (v.size() != 2) throw std::invalid_argument("--f2-range needs low,high");
    const GridProcText r = weak_points_in_f2_range(sc, v[0], v[1]);
    write_file("output.txt", r.file);
    std::fputs(r.report.c_str(), stdout);
  }
  return 0;
}

// Main menu 13 (procgriddata) on a cube file: one option per run; the files the original writes (output.txt, grid.xyz,
// intcurve.txt, locintcurve.txt, pleavgcurve.txt) go to the current folder, --export writes the grid afterwards.
int cmd_gridproc(int argc, char** argv) {
  const std::string file = argv[2];
  int option = -100, calc = -1, region = 0, nthreads_unused = 1;
  (void)nthreads_unused;
  double value = 0, value2 = 0, tol = 0;
  bool project = true, wrap = false, dup_atoms = false, have_value = false, have_value2 = false;
  std::string file2, var = "X", atoms, frag1, frag2, points, range, range2, vrange, cyl, sphere, dir = "Z", fractions,
      dup, exportpath;
  std::vector<std::string> interps;
  for (int i = 3; i < argc; ++i) {
    const std::string a = argv[i];
    auto next = [&]() -> std::string {
      if (i + 1 >= argc) throw std::invalid_argument("missing value after " + a);
      return argv[++i];
    };
    if (a == "--option") option = std::stoi(next());
    else if (a == "--calc") calc = std::stoi(next());
    else if (a == "--value") value = std::stod(next()), have_value = true;
    else if (a == "--value2") value2 = std::stod(next()), have_value2 = true;
    else if (a == "--file2") file2 = next();
    else if (a == "--var") var = next();
    else if (a == "--atoms") atoms = next();
    else if (a == "--frag1") frag1 = next();
    else if (a == "--frag2") frag2 = next();
    else if (a == "--points") points = next();
    else if (a == "--tol") tol = std::stod(next());
    else if (a == "--no-project") project = false;
    else if (a == "--range") range = next();
    else if (a == "--range2") range2 = next();
    else if (a == "--vrange") vrange = next();
    else if (a == "--region") region = std::stoi(next());
    else if (a == "--cyl") cyl = next();
    else if (a == "--sphere") sphere = next();
    else if (a == "--dir") dir = next();
    else if (a == "--interp") interps.push_back(next());
    else if (a == "--fractions") fractions = next();
    else if (a == "--wrap") wrap = true;
    else if (a == "--dup") dup = next();
    else if (a == "--dup-atoms") dup_atoms = true;
    else if (a == "--export") exportpath = next();
    else if (a == "--nthreads") nthreads_unused = std::stoi(next());
    else throw std::invalid_argument("unknown option " + a);
  }
  auto pair_arg = [](const std::string& s, const char* what) {
    const auto v = parse_list(s);
    if (v.size() != 2) throw std::invalid_argument(std::string(what) + " needs two numbers");
    return std::pair<double, double>{v[0], v[1]};
  };
  auto ints = [](const std::string& s) {
    std::vector<int> r;
    for (int x : fragment_arg(s)) r.push_back(x);
    return r;
  };
  auto write_file = [](const std::string& path, const std::string& text) {
    std::ofstream o(path);
    if (!o) throw std::runtime_error("cannot write " + path);
    o << text;
  };
  Cube c = read_cube(file);
  GridProcText r;
  if (option == 0) {
    if (exportpath.empty()) throw std::invalid_argument("option 0 needs --export PATH");
  } else if (option == 1) {
    r = gridproc_all_points(c);
  } else if (option >= 2 && option <= 4) {
    if (!have_value) throw std::invalid_argument("options 2-4 need --value (Angstrom)");
    r = gridproc_plane(c, option, value);
  } else if (option >= 5 && option <= 7) {
    const auto p = pair_arg(range, "--range");
    r = gridproc_plane_average(c, option, p.first, p.second);
  } else if (option == 8) {
    const auto v = ints(atoms);
    if (v.size() != 3) throw std::invalid_argument("option 8 needs --atoms i,j,k");
    r = gridproc_plane_atoms(c, {v[0], v[1], v[2]}, tol, project);
  } else if (option == 9) {
    const auto v = parse_list(points);
    if (v.size() != 9) throw std::invalid_argument("option 9 needs --points x1,y1,z1,x2,y2,z2,x3,y3,z3 (Angstrom)");
    r = gridproc_plane_points(c, {Vec3{v[0], v[1], v[2]}, Vec3{v[3], v[4], v[5]}, Vec3{v[6], v[7], v[8]}}, tol, project);
  } else if (option == 10) {
    const auto p = pair_arg(range, "--range");
    r = gridproc_value_range(c, p.first, p.second);
  } else if (option == 11) {
    std::optional<Cube> other;
    if (!file2.empty()) other = read_cube(file2);
    r = gridproc_calculate(c, calc, value, other ? &*other : nullptr, var.empty() ? 'X' : var[0]);
  } else if (option == 12) {
    if (file2.empty() || !have_value || !have_value2)
      throw std::invalid_argument("option 12 needs --value V --value2 DEVIATION% --file2 F");
    r = gridproc_map_isosurface(c, value, value2, read_cube(file2));
  } else if (option == 13) {
    r = gridproc_set_by_atom_distance(c, value, value2, ints(atoms));
  } else if (option == 14) {
    r = gridproc_set_outside_overlap(c, value, value2, ints(frag1), ints(frag2));
  } else if (option == 15) {
    const auto p = pair_arg(range, "--range");
    r = gridproc_set_range(c, p.first, p.second, value2);
  } else if (option == 16) {
    const auto p = pair_arg(range, "--range"), q = pair_arg(range2, "--range2");
    r = gridproc_scale_range(c, p.first, p.second, q.first, q.second);
  } else if (option == 17) {
    GridStatOptions o;
    o.region = region;
    if (!vrange.empty()) o.value_range = pair_arg(vrange, "--vrange");
    if (region == 2) {
      const auto v = parse_list(cyl);
      if (v.size() != 7) throw std::invalid_argument("--cyl x1,y1,z1,x2,y2,z2,radius (Angstrom)");
      o.cylinder_end1_angstrom = {v[0], v[1], v[2]};
      o.cylinder_end2_angstrom = {v[3], v[4], v[5]};
      o.cylinder_radius_angstrom = v[6];
    } else if (region == 3) {
      const auto v = parse_list(sphere);
      if (v.size() != 4) throw std::invalid_argument("--sphere x,y,z,radius (Angstrom)");
      o.sphere_center_angstrom = {v[0], v[1], v[2]};
      o.sphere_radius_angstrom = v[3];
    }
    r = gridproc_statistics(c, o);
    if (region != 0) write_file("grid.xyz", r.file);
    r.file.clear();
  } else if (option == 18) {
    std::optional<std::pair<double, double>> rg;
    if (!range.empty()) rg = pair_arg(range, "--range");
    const IntegralCurves ic = gridproc_integral_curves(c, dir.empty() ? 'Z' : dir[0], rg);
    r.report = ic.report;
    write_file("intcurve.txt", ic.intcurve_txt);
    write_file("locintcurve.txt", ic.locintcurve_txt);
    write_file("pleavgcurve.txt", ic.pleavgcurve_txt);
    for (const std::string& s : interps) {  // "curve,position_bohr"
      const auto p = pair_arg(s, "--interp");
      r.report += " The value is " + detail::fmt_1PE(ic.interpolate(static_cast<int>(p.first), p.second), 18, 8, 2) + "\n";
    }
  } else if (option == 19) {
    const auto v = parse_list(fractions);
    if (v.size() != 3) throw std::invalid_argument("option 19 needs --fractions a,b,c (0 = no translation)");
    r = gridproc_translate(c, v[0], v[1], v[2], wrap);
  } else if (option == 20) {
    const auto v = parse_list(dup);
    if (v.size() != 3) throw std::invalid_argument("option 20 needs --dup n1,n2,n3");
    r = gridproc_duplicate(c, static_cast<int>(v[0]), static_cast<int>(v[1]), static_cast<int>(v[2]), dup_atoms);
  } else {
    throw std::invalid_argument("--option must be 0-20");
  }
  if (!r.file.empty()) write_file("output.txt", r.file);
  std::fputs(r.report.c_str(), stdout);
  if (!exportpath.empty()) {
    const GridProcText e = gridproc_export_cube(c);
    std::fputs(e.report.c_str(), stdout);
    write_file(exportpath, e.file);
  }
  return 0;
}

int main(int argc, char** argv) {
  if (argc < 3) {
    usage();
    return 2;
  }
  std::string cmd = argv[1], file = argv[2];
  if (cmd == "aigm") {
    try {
      return cmd_aigm(argc, argv);
    } catch (const std::exception& e) {
      std::fprintf(stderr, "%s\n", e.what());
      return 1;
    }
  }
  if (cmd == "anci") {
    try {
      return cmd_anci(argc, argv);
    } catch (const std::exception& e) {
      std::fprintf(stderr, "%s\n", e.what());
      return 1;
    }
  }
  if (cmd == "vdwpot") {
    try {
      return cmd_vdwpot(argc, argv);
    } catch (const std::exception& e) {
      std::fprintf(stderr, "%s\n", e.what());
      return 1;
    }
  }
  if (cmd == "igm") {
    try {
      return cmd_igm(argc, argv);
    } catch (const std::exception& e) {
      std::fprintf(stderr, "%s\n", e.what());
      return 1;
    }
  }
  if (cmd == "weak") {
    try {
      return cmd_weak(argc, argv);
    } catch (const std::exception& e) {
      std::fprintf(stderr, "%s\n", e.what());
      return 1;
    }
  }
  if (cmd == "gridproc") {
    try {
      return cmd_gridproc(argc, argv);
    } catch (const std::exception& e) {
      std::fprintf(stderr, "%s\n", e.what());
      return 1;
    }
  }
  bool json = false, with_coef = false, alie_decomp = false;
  double unit = 1.0;
  int deriv = 2, nthreads = 1;
  std::vector<Vec3> pts;
  std::vector<int> orbs;
  int func = 0, orbital1 = 0, radpot = 75, sphpot = 434, npts = 0, atom1 = 0;
  std::string atoms_arg, points_arg, axis_arg, quality, counts_arg, spacing_arg, origin_arg, n2d = "100,100", cubepath;
  std::string parallel_atoms_arg;
  double aug = std::numeric_limits<double>::quiet_NaN(), plane_distance = 0, plane_length = 0;  // aug may be negative
  std::string at_arg = "0";
  double radcut = 10.0;
  std::string outpath, frag1_arg, frag2_arg, atmrad_arg, cmbis_plot_arg, chg_arg, net_charge_arg;
  int eem_set = 2, qeq_variant = 1;
  int esp_type = 1, fit_radii = 1;
  int resp_grid = 1, resp_eqv = 2;
  bool mloba = false;
  int bod_mode = 1;
  std::string bod_file;
  double loba_threshold = 0;
  bool resp_one_stage = false;
  std::string resp_eqv_file, resp_chgcons_file;
  double mk_density = 0, chelpg_spacing = 0, chelpg_extension = 0;
  std::string mk_layers_arg;
  bool eqeq = false;
  int cmbis_grid = 0, cmbis_constraint = 0, ibsi_grid = 2, ibsi_igm = 0;
  bool cmbis_dblint = false, cmbis_mpl = false;
  int method = 0, mcbo_type = 0;
  FuncParams fpar;
  try {
    for (int i = 3; i < argc; ++i) {
      std::string a = argv[i];
      auto need = [&](int n) {
        if (i + n >= argc) throw std::invalid_argument("missing value after " + a);
      };
      if (a == "--json") json = true;
      else if (a == "--with-coef") with_coef = true;
      else if (a == "--alie-decomp") alie_decomp = true;
      else if (a == "--stats" || a == "--per-atom") {  // retained output is always enabled
      }
      else if (a == "--xyz") {
        need(3);
        pts.push_back({std::stod(argv[i + 1]), std::stod(argv[i + 2]), std::stod(argv[i + 3])});
        i += 3;
      } else if (a == "--points-file") {
        need(1);
        auto more = read_points(argv[++i]);
        pts.insert(pts.end(), more.begin(), more.end());
      } else if (a == "--unit") {
        need(1);
        std::string u = argv[++i];
        if (u == "bohr") unit = 1.0;
        else if (u == "angstrom") unit = 1.0 / kBohrToAngstrom;
        else throw std::invalid_argument("--unit must be bohr or angstrom");
      } else if (a == "--deriv") {
        need(1);
        deriv = std::stoi(argv[++i]);
      } else if (a == "--nthreads") {
        need(1);
        nthreads = std::stoi(argv[++i]);
      } else if (a == "--orbitals") {
        need(1);
        std::string s = argv[++i];
        for (char& c : s)
          if (c == ',') c = ' ';
        std::istringstream ss(s);
        int k;
        while (ss >> k) orbs.push_back(k);
      } else if (a == "--func") {
        need(1);
        func = std::stoi(argv[++i]);
      } else if (a == "--method") {
        need(1);
        method = std::stoi(argv[++i]);
      } else if (a == "--cmbis-grid") {
        need(1);
        cmbis_grid = std::stoi(argv[++i]);
      } else if (a == "--cmbis-constraint") {
        need(1);
        cmbis_constraint = std::stoi(argv[++i]);
      } else if (a == "--cmbis-dblint") {
        cmbis_dblint = true;
      } else if (a == "--chg") {
        need(1);
        chg_arg = argv[++i];
      } else if (a == "--bod-mode") {
        need(1);
        bod_mode = std::stoi(argv[++i]);
      } else if (a == "--bod-file") {
        need(1);
        bod_file = argv[++i];
      } else if (a == "--mloba") {
        mloba = true;
      } else if (a == "--loba-threshold") {
        need(1);
        loba_threshold = std::stod(argv[++i]);
      } else if (a == "--resp-one-stage") {
        resp_one_stage = true;
      } else if (a == "--resp-grid") {
        need(1);
        resp_grid = std::stoi(argv[++i]);
      } else if (a == "--resp-eqv") {
        need(1);
        resp_eqv = std::stoi(argv[++i]);
      } else if (a == "--resp-eqv-file") {
        need(1);
        resp_eqv_file = argv[++i];
      } else if (a == "--resp-chgcons-file") {
        need(1);
        resp_chgcons_file = argv[++i];
      } else if (a == "--esp-type") {
        need(1);
        esp_type = std::stoi(argv[++i]);
      } else if (a == "--fit-radii") {
        need(1);
        fit_radii = std::stoi(argv[++i]);
      } else if (a == "--mk-density") {
        need(1);
        mk_density = std::stod(argv[++i]);
      } else if (a == "--mk-layers") {
        need(1);
        mk_layers_arg = argv[++i];
      } else if (a == "--chelpg-spacing") {
        need(1);
        chelpg_spacing = std::stod(argv[++i]);
      } else if (a == "--chelpg-extension") {
        need(1);
        chelpg_extension = std::stod(argv[++i]);
      } else if (a == "--net-charge") {
        need(1);
        net_charge_arg = argv[++i];
      } else if (a == "--eem-set") {
        need(1);
        eem_set = std::stoi(argv[++i]);
      } else if (a == "--qeq-variant") {
        need(1);
        qeq_variant = std::stoi(argv[++i]);
      } else if (a == "--eqeq") {
        eqeq = true;
      } else if (a == "--ibsi-grid") {
        need(1);
        ibsi_grid = std::stoi(argv[++i]);
      } else if (a == "--ibsi-igm") {
        need(1);
        ibsi_igm = std::stoi(argv[++i]);
      } else if (a == "--cmbis-mpl") {
        cmbis_mpl = true;
      } else if (a == "--cmbis-plot") {
        need(1);
        cmbis_plot_arg = argv[++i];
      } else if (a == "--atmrad") {
        need(1);
        atmrad_arg = argv[++i];
      } else if (a == "--frag1") {
        need(1);
        frag1_arg = argv[++i];
      } else if (a == "--frag2") {
        need(1);
        frag2_arg = argv[++i];
      } else if (a == "--mcbo-type") {
        need(1);
        mcbo_type = std::stoi(argv[++i]);
      } else if (a == "--orbital") {
        need(1);
        orbital1 = std::stoi(argv[++i]);
      } else if (a == "--atom") {
        need(1);
        atom1 = std::stoi(argv[++i]);
      } else if (a == "--parallel-atoms") {
        need(1);
        parallel_atoms_arg = argv[++i];
      } else if (a == "--distance") {
        need(1);
        plane_distance = std::stod(argv[++i]);
      } else if (a == "--length") {
        need(1);
        plane_length = std::stod(argv[++i]);
      } else if (a == "--atoms") {
        need(1);
        atoms_arg = argv[++i];
      } else if (a == "--points") {
        need(1);
        points_arg = argv[++i];
      } else if (a == "--axis") {
        need(1);
        axis_arg = argv[++i];
      } else if (a == "--at") {
        need(1);
        at_arg = argv[++i];
      } else if (a == "--npts") {
        need(1);
        npts = std::stoi(argv[++i]);
      } else if (a == "--n") {
        need(1);
        n2d = argv[++i];
      } else if (a == "--quality") {
        need(1);
        quality = argv[++i];
      } else if (a == "--counts") {
        need(1);
        counts_arg = argv[++i];
      } else if (a == "--origin") {
        need(1);
        origin_arg = argv[++i];
      } else if (a == "--spacing") {
        need(1);
        spacing_arg = argv[++i];
      } else if (a == "--aug") {
        need(1);
        aug = std::stod(argv[++i]);
      } else if (a == "--cube") {
        need(1);
        cubepath = argv[++i];
      } else if (a == "--radpot") {
        need(1);
        radpot = std::stoi(argv[++i]);
      } else if (a == "--sphpot") {
        need(1);
        sphpot = std::stoi(argv[++i]);
      } else if (a == "--radcut") {
        need(1);
        radcut = std::stod(argv[++i]);
      } else if (a == "--out") {
        need(1);
        outpath = argv[++i];
      } else if (a == "--esp-code") {
        need(1);
        const std::string c = argv[++i];
        if (c == "libreta") fpar.esp_code = EspCode::Libreta;
        else if (c == "old") fpar.esp_code = EspCode::Old;
        else throw std::invalid_argument("--esp-code must be libreta or old");
      } else if (a == "--edr-d") {
        need(1);
        fpar.edr_d = std::stod(argv[++i]);
      } else throw std::invalid_argument("unknown option " + a);
    }
    if (cmd == "nbo") return cmd_nbo(file, json);
    if (cmd == "chgint") {  // population menu 7 -> -2 on a .chg file
      if (frag1_arg.empty() || frag2_arg.empty()) throw std::invalid_argument("chgint requires --frag1 and --frag2");
      const auto at = read_chg_file(file);
      const ChargeInteraction r = fragment_charge_interaction(at, fragment_arg(frag1_arg), fragment_arg(frag2_arg));
      if (!json)
        std::fputs(r.report.c_str(), stdout);
      else
        std::printf("{\"hartree\":%s,\"kj_mol\":%s,\"kcal_mol\":%s}\n", g17(r.hartree).c_str(), g17(r.kj_mol).c_str(),
                    g17(r.kcal_mol).c_str());
      return 0;
    }
    Wavefunction w = read_wavefunction(file);
    if (cmd == "info") return cmd_info(w, json, with_coef);
    if (cmd == "orthonorm") return cmd_orthonorm(w, json);
    if (cmd == "point-report") {
      Vec3 p{};
      if (atom1 > 0) {
        if (atom1 > w.natoms()) throw std::invalid_argument("--atom out of range");
        p = w.atoms[static_cast<size_t>(atom1 - 1)].xyz_bohr;
      } else {
        if (pts.empty()) throw std::invalid_argument("point-report: give --xyz or --atom");
        p = pts.front();
        for (double& x : p) x *= unit;
      }
      PointReportOptions opt;
      opt.iprintfunc = func > 0 ? func : 1;
      opt.par = fpar;
      opt.skip_nucleus = atom1;
      opt.alie_decompose = alie_decomp;
      if (orbital1 > 0) {
        opt.orbital = orbital1;
        opt.par.orbital = orbital1 - 1;
      }
      if (opt.iprintfunc == 4 || opt.iprintfunc == 44) {
        if (opt.orbital < 1) opt.orbital = 1;
        if (opt.orbital > w.nmo()) throw std::invalid_argument("--orbital out of range");
      }
      return cmd_point_report(w, p, opt, json);
    }
    if (cmd == "point") {
      if (pts.empty()) throw std::invalid_argument("point: give --xyz or --points-file");
      for (int k : orbs)
        if (k < 1 || k > w.nmo()) throw std::invalid_argument("orbital index out of range 1.." + std::to_string(w.nmo()));
      return cmd_point(w, pts, unit, deriv, orbs, nthreads, json);
    }
    if (cmd == "integrate") {
      if (func == 4 || func == 44) {
        if (orbital1 < 1 || orbital1 > w.nmo()) throw std::invalid_argument("--orbital out of range");
        fpar.orbital = orbital1 - 1;
      }
      return cmd_integrate(w, func, fpar, radpot, sphpot, radcut, nthreads, json);
    }
    if (cmd == "intgrid") return cmd_intgrid(w, radpot, sphpot, radcut, nthreads, outpath);
    if (cmd == "line" || cmd == "plane" || cmd == "grid") {
      const FuncParams par = func_params(w, func, orbital1, fpar);
      EvalOptions opt;
      opt.nthreads = nthreads;
      if (cmd == "line") {
        const int n = npts > 0 ? npts : (func == 12 ? 3000 / 6 : 3000);  // num1Dpoints, /6 for ESP
        LineSpec ls;
        if (!atoms_arg.empty()) {
          auto v = parse_list(atoms_arg);
          if (v.size() != 2) throw std::invalid_argument("--atoms a,b");
          ls = line_from_atoms(w, static_cast<int>(v[0]) - 1, static_cast<int>(v[1]) - 1, n, std::isnan(aug) ? 1.5 : aug);
        } else {
          auto v = parse_list(points_arg);
          if (v.size() != 6) throw std::invalid_argument("--points x1,y1,z1,x2,y2,z2[A]");
          const bool suffix_angstrom = points_arg.find_first_of("Aa") != std::string::npos;
          const double f = suffix_angstrom ? 1.0 / kBohrToAngstrom : unit;
          for (double& x : v) x *= f;
          ls = line_from_points({v[0], v[1], v[2]}, {v[3], v[4], v[5]}, n);
        }
        const Eigen::VectorXd val = evaluate(w, static_cast<Func>(func), line_points(ls), par, opt);
        const LineStats st = line_stats(ls, val);
        std::printf("\n Minimal/Maximum value:%s%s\n", fortran_E(st.min, 16, 8).c_str(), fortran_E(st.max, 16, 8).c_str());
        std::printf(" Summing up all values:%s  Integration value:%s\n", fortran_E(st.sum, 18, 8).c_str(),
                    fortran_E(st.integral, 18, 8).c_str());
        if (!outpath.empty()) write_line_txt(outpath, ls, val);
        return 0;
      }
      if (cmd == "plane") {
        auto nn = parse_list(n2d);
        if (nn.size() != 2) throw std::invalid_argument("--n n1,n2");
        const int n1 = static_cast<int>(nn[0]), n2 = static_cast<int>(nn[1]);
        const double a2 = std::isnan(aug) ? 4.5 : aug;
        PlaneSpec ps;
        if (!parallel_atoms_arg.empty()) {
          auto v = parse_list(parallel_atoms_arg);
          if (v.size() < 2) throw std::invalid_argument("--parallel-atoms needs at least two indices");
          std::vector<int> idx;
          for (double x : v) idx.push_back(static_cast<int>(x) - 1);
          ps = plane_parallel(w, idx, plane_distance, plane_length, n1, n2);
        } else if (!axis_arg.empty()) {
          const int t = axis_arg == "xy" ? 1 : axis_arg == "xz" ? 2 : axis_arg == "yz" ? 3 : 0;
          if (!t) throw std::invalid_argument("--axis xy|xz|yz");
          // plane types 1-3: a lowercase 'a' suffix means Angstrom (study2dim: index(c200tmp,'a')/=0 -> /b2a)
          const size_t suffix = at_arg.find_first_of("Aa");
          double at_value = std::stod(at_arg.substr(0, suffix));
          at_value *= suffix != std::string::npos ? 1.0 / kBohrToAngstrom : unit;
          ps = plane_axis(w, t, at_value, n1, n2, a2);
        } else if (!atoms_arg.empty()) {
          auto v = parse_list(atoms_arg);
          if (v.size() != 3) throw std::invalid_argument("--atoms a,b,c");
          const int i1 = static_cast<int>(v[0]), i2 = static_cast<int>(v[1]), i3 = static_cast<int>(v[2]);
          if (i1 == i2 || i1 == i3 || i2 == i3 || std::min({i1, i2, i3}) < 1 || std::max({i1, i2, i3}) > w.natoms())
            throw std::invalid_argument("--atoms: three different atoms in 1.." + std::to_string(w.natoms()));
          auto A = [&](int k) { return w.atoms.at(static_cast<size_t>(k) - 1).xyz_bohr; };
          ps = plane_three_points(A(i1), A(i2), A(i3), n1, n2, a2, 0, 0, 0, 4);
        } else {
          std::istringstream ss(points_arg);  // "P1;P2;P3"
          std::string t;
          std::vector<Vec3> P;
          while (std::getline(ss, t, ';')) P.push_back(vec3_arg(t, unit));
          if (P.size() != 3) throw std::invalid_argument("--points \"x1,y1,z1;x2,y2,z2;x3,y3,z3\"");
          ps = plane_three_points(P[0], P[1], P[2], n1, n2, a2, 0, 0, 0, 5);
        }
        const Eigen::VectorXd val = func == 12 ? evaluate_plane_esp(w, ps, par.esp_code, opt)
                                               : evaluate(w, static_cast<Func>(func), plane_points(ps), par, opt);
        std::printf(" The minimum of data: %.17g\n The maximum of data: %.17g\n", val.minCoeff(), val.maxCoeff());
        if (!outpath.empty()) write_plane_txt(outpath, ps, val);
        return 0;
      }
      const double a3 = std::isnan(aug) ? 6.0 : aug;
      GridSpec gs;
      if (!quality.empty()) {
        const int q = quality == "low" ? 1 : quality == "medium" ? 2 : quality == "high" ? 3 : 0;
        if (!q) throw std::invalid_argument("--quality must be low, medium or high");
        gs = grid_quality(w, q, a3);
      } else if (!origin_arg.empty()) {
        auto org = parse_list(origin_arg);
        auto n = parse_list(counts_arg.empty() ? n2d : counts_arg);
        auto d = parse_list(spacing_arg);
        if (org.size() != 3 || n.size() != 3) throw std::invalid_argument("--origin/--n require three values");
        if (d.size() == 1) d = {d[0], d[0], d[0]};
        if (d.size() != 3) throw std::invalid_argument("--spacing requires one or three values");
        for (double& x : org) x *= unit;
        for (double& x : d) x *= unit;
        gs = grid_box({org[0], org[1], org[2]}, d[0], d[1], d[2], static_cast<int>(n[0]), static_cast<int>(n[1]),
                      static_cast<int>(n[2]));
      } else if (!counts_arg.empty()) {
        auto v = parse_list(counts_arg);
        gs = grid_counts(w, static_cast<int>(v.at(0)), static_cast<int>(v.at(1)), static_cast<int>(v.at(2)), a3);
      } else {
        auto v = parse_list(spacing_arg);
        if (v.size() == 1) v = {v[0], v[0], v[0]};
        gs = grid_spacing(w, v.at(0), v.at(1), v.at(2), a3);
      }
      const Eigen::VectorXd val = evaluate_grid(w, static_cast<Func>(func), gs, par, opt);
      const GridStats st = grid_stats(gs, val);
      std::printf("\n The minimum is%s at%s%s%s Bohr\n", fortran_E(st.min, 16, 8).c_str(), detail_F(st.min_at[0]).c_str(),
                  detail_F(st.min_at[1]).c_str(), detail_F(st.min_at[2]).c_str());
      std::printf(" The maximum is%s at%s%s%s Bohr\n", fortran_E(st.max, 16, 8).c_str(), detail_F(st.max_at[0]).c_str(),
                  detail_F(st.max_at[1]).c_str(), detail_F(st.max_at[2]).c_str());
      std::printf(" Summing up all value and multiply differential element:\n %.17g\n", st.sum);
      std::printf(" Summing up positive value and multiply differential element:\n %.17g\n", st.sum_pos);
      std::printf(" Summing up negative value and multiply differential element:\n %.17g\n", st.sum_neg);
      if (!cubepath.empty()) write_cube(cubepath, w, gs, val);
      return 0;
    }
    if (cmd == "charge" && method == 18) {
      RespOptions ro;
      ro.points.nthreads = nthreads;
      ro.two_stage = !resp_one_stage;
      ro.grid_type = resp_grid;
      ro.equivalence = resp_eqv;
      if (!frag1_arg.empty()) ro.points.fragment = fragment_arg(frag1_arg);
      ro.points.esp_type = esp_type;
      ro.points.radii = fit_radii;
      ro.points.mk_density = mk_density;
      ro.points.chelpg_spacing = chelpg_spacing;
      ro.points.chelpg_extension = chelpg_extension;
      if (!mk_layers_arg.empty())
        for (double x : parse_list(mk_layers_arg)) ro.points.mk_layers.push_back(x);
      if (!resp_eqv_file.empty()) {  // one group per line, e.g. 1,3-5 (str2arr syntax)
        std::ifstream in(resp_eqv_file);
        if (!in) throw std::runtime_error("cannot open " + resp_eqv_file);
        std::string line;
        while (std::getline(in, line))
          if (line.find_first_not_of(" \t\r") != std::string::npos) {
            line.erase(std::remove(line.begin(), line.end(), ' '), line.end());
            ro.equivalence_groups.push_back(fragment_arg(line));
          }
        ro.equivalence = 1;
      }
      if (!resp_chgcons_file.empty()) {  // "atoms value" per line, atoms in str2arr syntax
        std::ifstream in(resp_chgcons_file);
        if (!in) throw std::runtime_error("cannot open " + resp_chgcons_file);
        std::string line;
        while (std::getline(in, line)) {
          while (!line.empty() && (line.back() == ' ' || line.back() == '\r')) line.pop_back();
          if (line.empty()) continue;
          const size_t sp = line.rfind(' ');
          if (sp == std::string::npos) throw std::runtime_error("bad charge constraint line: " + line);
          std::string at = line.substr(0, sp);
          at.erase(std::remove(at.begin(), at.end(), ' '), at.end());
          ro.charge_constraints.push_back({fragment_arg(at), std::stod(line.substr(sp + 1))});
        }
      }
      const RespResult r = resp_charges(w, ro);
      if (!chg_arg.empty()) {
        std::ofstream cs(chg_arg);
        if (!cs) throw std::runtime_error("cannot write " + chg_arg);
        cs << chg_file_text(w, r.charge);
      }
      if (!json) {
        std::fputs(r.report.c_str(), stdout);
      } else {
        std::printf("{\"method\":18,\"charge\":%s,\"npoints\":%zu,\"rmse\":%s,\"rrmse\":%s}\n", vec_json(r.charge).c_str(),
                    r.points.size(), g17(r.rmse).c_str(), g17(r.rrmse).c_str());
      }
      return 0;
    }
    if (cmd == "charge" && (method == 12 || method == 13)) {
      EspFitOptions eo;
      eo.nthreads = nthreads;
      if (!frag1_arg.empty()) eo.fragment = fragment_arg(frag1_arg);
      if (!atoms_arg.empty()) eo.atoms = fragment_arg(atoms_arg);
      eo.esp_type = esp_type;
      eo.radii = fit_radii;
      eo.mk_density = mk_density;
      eo.chelpg_spacing = chelpg_spacing;
      eo.chelpg_extension = chelpg_extension;
      if (!mk_layers_arg.empty())
        for (double x : parse_list(mk_layers_arg)) eo.mk_layers.push_back(x);
      const EspFitResult r = esp_fit_charges(w, method, eo);
      if (!chg_arg.empty()) {
        std::ofstream cs(chg_arg);
        if (!cs) throw std::runtime_error("cannot write " + chg_arg);
        cs << chg_file_text(w, r.charge);
      }
      if (!json) {
        std::fputs(r.report.c_str(), stdout);
      } else {
        std::printf("{\"method\":%d,\"charge\":%s,\"npoints\":%zu,\"rmse\":%s,\"rrmse\":%s}\n", method,
                    vec_json(r.charge).c_str(), r.points.size(), g17(r.rmse).c_str(), g17(r.rrmse).c_str());
      }
      return 0;
    }
    if (cmd == "charge") {
      if (method == 21 || method == 22 || method == 23) {
        CmbisOptions co;
        co.nthreads = nthreads;
        co.grid_quality = cmbis_grid;
        co.constraint = cmbis_constraint;
        co.double_integration = cmbis_dblint;
        if (!cmbis_plot_arg.empty()) {
          std::ifstream pin(cmbis_plot_arg);
          if (!pin) throw std::runtime_error("fort.80 file not found: " + cmbis_plot_arg);
          std::ostringstream ss;
          ss << pin.rdbuf();
          co.plot_input = ss.str();
        }
        const CmbisResult r = method == 21 ? cmbis(w, co) : (method == 22 ? embis(w, co) : aembis(w, co));
        if (!chg_arg.empty()) {
          std::ofstream cs(chg_arg);
          if (!cs) throw std::runtime_error("cannot write " + chg_arg);
          cs << chg_file_text(w, r.charge);  // imode=0: printatmchg prints the raw charges, not normalized
        }
        if (cmbis_mpl) {
          // eoutatommpl/outatommpl: <name>.<ext> in the current folder, name = file name up to the first '.'
          std::string stem = file.substr(file.find_last_of('/') == std::string::npos ? 0 : file.find_last_of('/') + 1);
          if (stem.find('.') != std::string::npos) stem.erase(stem.find('.'));
          auto save = [&](const std::string& text, const char* ext) {
            const std::string fn = stem + "." + ext;
            std::ofstream out(fn);
            if (!out) throw std::runtime_error("cannot write " + fn);
            out << text;
            std::fprintf(stderr, " Atomic multipoles have been saved to %s in current folder\n", fn.c_str());
          };
          save(r.mpl_file, method == 21 ? "mbis_mpl" : (method == 22 ? "embis_mpl" : "aembis_mpl"));
          if (r.has_constrained) save(r.constrained_mpl_file, method == 21 ? "cmbis_mpl" : "cembis_mpl");
        }
        if (!json) {
          std::fputs(r.report.c_str(), stdout);
          if (!r.plot_output.empty()) std::fputs(r.plot_output.c_str(), stdout);
        } else {
          auto mpl = [&](const MbisMultipoles& m) {
            return "{\"achg\":" + mat_json(m.achg) + ",\"adip\":" + mat_json(m.adip) + ",\"aquad\":" + mat_json(m.aquad) +
                   ",\"aquadt\":" + mat_json(m.aquadt) + ",\"aoct\":" + mat_json(m.aoct) + ",\"aoctt\":" + mat_json(m.aoctt) +
                   ",\"ahex\":" + mat_json(m.ahex) + ",\"ahext\":" + mat_json(m.ahext) + ",\"mchg\":" + g17(m.mchg) +
                   ",\"mdip\":" + mat_json(m.mdip) + ",\"mquad\":" + mat_json(m.mquad) + ",\"mquadt\":" + mat_json(m.mquadt) +
                   ",\"moct\":" + mat_json(m.moct) + ",\"moctt\":" + mat_json(m.moctt) + ",\"mhex\":" + mat_json(m.mhex) +
                   ",\"mhext\":" + mat_json(m.mhext) + ",\"tsum1\":" + g17(m.tsum1) + ",\"tsum2\":" + g17(m.tsum2) + "}";
          };
          std::string o = "{\"method\":" + std::to_string(method) + ",\"cycles\":" + std::to_string(r.cycles) +
                          ",\"converged\":" + (r.converged ? "true" : "false") + ",\"charge\":" + vec_json(r.charge) +
                          ",\"atomic_volume\":" + vec_json(r.atomic_volume) + ",\"bond_order\":" + mat_json(r.bond_order) +
                          ",\"dsinfo\":" + g17(r.dsinfo) + ",\"multipoles\":" + mpl(r.mpl);
          if (r.has_dblint)
            o += ",\"dblint\":{\"nelec\":" + g17(r.dbl_nelec) + ",\"vnn\":" + g17(r.dbl_vnn) + ",\"vne\":" + g17(r.dbl_vne) +
                 ",\"jee\":" + g17(r.dbl_jee) + ",\"vaa_total\":" + g17(r.dbl_vaa_total) + ",\"vaa\":" + mat_json(r.dbl_vaa) + "}";
          if (r.has_constrained) {
            Eigen::VectorXd kap(static_cast<Eigen::Index>(r.kappa.size()));
            for (size_t k = 0; k < r.kappa.size(); ++k) kap[static_cast<Eigen::Index>(k)] = r.kappa[k];
            o += ",\"constrained\":{\"multipoles\":" + mpl(r.constrained_mpl) + ",\"dsinfo\":" + g17(r.constrained_dsinfo) +
                 ",\"kappa\":" + vec_json(kap) + "}";
          }
          std::printf("%s}\n", o.c_str());
        }
        return 0;
      }
      if (method != 1 && method != 2 && (method < 5 || method > 9) && method != 10 && method != 11 &&
          (method != 15 && method != 16 && method != -16) && method != 20 && method != 21 && method != 22 && method != 24 && method != 17 &&
          method != 19)
        throw std::invalid_argument("charge: unsupported --method");
      ChargeOptions opt;
      opt.nthreads = nthreads;
      if (!frag1_arg.empty()) opt.fragment = fragment_arg(frag1_arg);
      opt.atmrad_dir = atmrad_arg;
      if (!net_charge_arg.empty()) opt.net_charge = std::stod(net_charge_arg);
      opt.eem_parameter_set = eem_set;
      opt.qeq_variant = qeq_variant;
      opt.eqeq = eqeq;
      const ChargeResult r = compute_charges(w, static_cast<ChargeMethod>(method), opt);
      if (!chg_arg.empty()) {
        std::ofstream cs(chg_arg);
        if (!cs) throw std::runtime_error("cannot write " + chg_arg);
        cs << chg_file_text(w, chg_charges(r));
      }
      if (!json) {
        const std::string text = r.report.empty() ? format_charge_report(w, r) : r.report;
        std::fputs(text.c_str(), stdout);
        if (!outpath.empty()) {
          std::ofstream os(outpath);
          os << text;
        }
      } else {
        std::string o = "{\"method\":" + std::to_string(method) +
                        (r.iterations ? ",\"iterations\":" + std::to_string(r.iterations) : "") +
                        ",\"population\":" + vec_json(r.population) +
                        ",\"alpha_population\":" + vec_json(r.alpha_population) +
                        ",\"beta_population\":" + vec_json(r.beta_population) +
                        ",\"spin_population\":" + vec_json(r.spin_population) + ",\"charge\":" + vec_json(r.charge) +
                        (r.normalized_charge.size() ? ",\"normalized_charge\":" + vec_json(r.normalized_charge) : "") +
                        ",\"basis_population\":" + vec_json(r.basis_population) +
                        ",\"basis_alpha_population\":" + vec_json(r.basis_alpha_population) +
                        ",\"basis_beta_population\":" + vec_json(r.basis_beta_population) +
                        ",\"basis_spin_population\":" + vec_json(r.basis_spin_population) +
                        ",\"shell_population\":" + vec_json(r.shell_population) +
                        ",\"shell_alpha_population\":" + vec_json(r.shell_alpha_population) +
                        ",\"shell_beta_population\":" + vec_json(r.shell_beta_population) +
                        ",\"shell_spin_population\":" + vec_json(r.shell_spin_population) +
                        ",\"gross_atom\":" + mat_json(r.gross_atom);
        if (r.fragment_charge) o += ",\"fragment_charge\":" + g17(*r.fragment_charge);
        if (r.fragment_population) o += ",\"fragment_population\":" + g17(*r.fragment_population);
        if (r.fragment_spin_population) o += ",\"fragment_spin_population\":" + g17(*r.fragment_spin_population);
        std::printf("%s}\n", o.c_str());
      }
      return 0;
    }
    if (cmd == "orbcomp" && method == 100) {
      LobaOptions lo;
      lo.nthreads = nthreads;
      lo.mloba = mloba;
      if (loba_threshold > 0) lo.threshold_percent = loba_threshold;
      if (!frag1_arg.empty()) lo.fragment = fragment_arg(frag1_arg);
      const LobaResult r = loba(w, lo);
      if (!json) {
        std::fputs(r.report.c_str(), stdout);
      } else {
        std::string o = "{\"method\":100,\"oxidation_state\":[";
        for (size_t i = 0; i < r.oxidation_state.size(); ++i) o += (i ? "," : "") + std::to_string(r.oxidation_state[i]);
        o += "],\"sum\":" + std::to_string(r.sum) + ",\"atom_composition\":" + mat_json(r.atom_composition);
        if (r.fragment_oxidation_state) o += ",\"fragment\":" + std::to_string(*r.fragment_oxidation_state);
        std::printf("%s}\n", o.c_str());
      }
      return 0;
    }
    if (cmd == "orbcomp") {
      if (method < 1 || method > 10) throw std::invalid_argument("orbcomp: unsupported --method");
      std::vector<int> selected;
      for (int k : orbs) {
        if (k < 1 || k > w.nmo()) throw std::invalid_argument("orbital index out of range");
        selected.push_back(k - 1);
      }
      OrbCompOptions opt;
      opt.nthreads = nthreads;
      opt.method = static_cast<OrbCompMethod>(method);
      opt.atmrad_dir = atmrad_arg;
      if (!frag1_arg.empty()) opt.fragment1 = fragment_arg(frag1_arg);
      if (!frag2_arg.empty()) opt.fragment2 = fragment_arg(frag2_arg);
      const OrbCompResult r = orbital_composition(w, selected, opt);
      if (!json) {
        std::fputs(format_orbital_composition(w, r, opt).c_str(), stdout);
      } else {
        std::string o = "{\"method\":" + std::to_string(method) + ",\"orbitals\":[";
        for (size_t k = 0; k < r.orbitals.size(); ++k) {
          const auto& x = r.orbitals[k];
          if (k) o += ",";
          o += "{\"orbital\":" + std::to_string(x.orbital + 1) + ",\"basis_local\":" + vec_json(x.basis_local) +
               ",\"basis_cross\":" + vec_json(x.basis_cross) + ",\"basis_total\":" + vec_json(x.basis_total) +
               ",\"shell_total\":" + vec_json(x.shell_total) + ",\"atom_total\":" + vec_json(x.atom_total) +
               ",\"fragment1\":" + g17(100.0 * (x.fragment1 + x.fragment_internal_cross + x.fragment_external_cross)) +
               ",\"fragment12_total\":" + g17(100.0 * x.fragment12_total) +
               ",\"delocalization_index\":" + g17(x.delocalization_index) +
               ",\"sum_before_normalization\":" + g17(x.sum_before_normalization) + "}";
        }
        std::printf("%s]}\n", o.c_str());
      }
      return 0;
    }
    if (cmd == "bondorder" && (method == 7 || method == 8)) {
      FuzzyBondOptions fo;
      fo.nthreads = nthreads;
      if (!frag1_arg.empty()) fo.fragment1 = fragment_arg(frag1_arg);
      if (!frag2_arg.empty()) fo.fragment2 = fragment_arg(frag2_arg);
      const FuzzyBondResult r = method == 7 ? fuzzy_bond_order(w, fo) : laplacian_bond_order(w, fo);
      if (!json) {
        std::fputs(r.report.c_str(), stdout);
        if (!outpath.empty()) {
          std::ofstream out(outpath);
          out << r.matrix_file;
        }
      } else {
        std::string o = "{\"method\":" + std::to_string(method) + ",\"total\":" + mat_json(r.total);
        if (r.spin_resolved) o += ",\"alpha\":" + mat_json(r.alpha) + ",\"beta\":" + mat_json(r.beta);
        if (method == 7) o += ",\"aom_error\":" + g17(r.aom_error);
        if (r.fragment_total) o += ",\"fragment_total\":" + g17(*r.fragment_total);
        std::printf("%s}\n", o.c_str());
      }
      return 0;
    }
    if (cmd == "aom") {  // fuzzy atomic space analysis 15 -> 3 (Becke, atomic grids)
      FuzzyBondOptions ao;
      ao.nthreads = nthreads;
      const AomResult r = atomic_overlap_matrices(w, ao);
      std::fputs(r.report.c_str(), stdout);
      const std::string fn = outpath.empty() ? "AOM.txt" : outpath;
      std::ofstream out(fn);
      if (!out) throw std::runtime_error("cannot write " + fn);
      out << r.file_text;
      return 0;
    }
    if (cmd == "bondorder" && method == 20) {
      BodOptions bo;
      bo.mode = bod_mode;
      bo.file = bod_file;
      if (bod_mode == 1 || bod_mode == 2) {
        const Fragment c = fragment_arg(atoms_arg);
        if (c.size() != 2) throw std::invalid_argument("BOD modes 1/2 need --atoms i,j");
        bo.center1 = c[0];
        bo.center2 = c[1];
      } else if (bod_mode == 3) {
        bo.fragment1 = fragment_arg(frag1_arg);
        bo.fragment2 = fragment_arg(frag2_arg);
      }
      const BodResult r = bod_nado(w, bo);
      if (!json) {
        std::fputs(r.report.c_str(), stdout);
      } else {
        std::string o = "{\"method\":20,\"eigenvalues\":" + vec_json(r.eigenvalues);
        if (r.eigenvalues_beta.size()) o += ",\"eigenvalues_beta\":" + vec_json(r.eigenvalues_beta);
        std::printf("%s}\n", o.c_str());
      }
      return 0;
    }
    if (cmd == "bondorder" && method == 10) {
      IbsiOptions io;
      io.nthreads = nthreads;
      io.grid = ibsi_grid;
      io.igm_type = ibsi_igm;
      if (!frag1_arg.empty()) io.fragment1 = fragment_arg(frag1_arg);
      if (!frag2_arg.empty()) io.fragment2 = fragment_arg(frag2_arg);
      for (double x : parse_list(atoms_arg)) io.atoms.push_back(static_cast<int>(x));
      const IbsiResult r = ibsi(w, io);
      if (!json) {
        std::fputs(r.report.c_str(), stdout);
      } else {
        std::printf("{\"method\":10,\"dg_pair\":%s,\"ibsi\":%s}\n", mat_json(r.dg_pair).c_str(), mat_json(r.ibsi).c_str());
      }
      return 0;
    }
    if (cmd == "bondorder") {
      if (method != 1 && method != 2 && method != 3 && method != 4 && method != 5 && method != 6 && method != 11)
        throw std::invalid_argument("bondorder: P3-M1 supports --method 1|2|3|4|5|6|7|8|10|11");
      Fragment atoms;
      for (double x : parse_list(atoms_arg)) {
        if (x < 1 || x != std::floor(x)) throw std::invalid_argument("--atoms must contain positive integers");
        atoms.push_back(static_cast<int>(x));
      }
      if (method == 2 || method == 11) {
        if (atoms.empty()) throw std::invalid_argument("this bond-order method requires --atoms");
        if (method == 2) {
          McboOptions mo;
          mo.type = mcbo_type;
          const McboResult r = multicenter_bond_order(w, atoms, mo);
          if (!json) {
            std::printf("The multicenter bond order: %.10f\n", r.mixed);
            std::printf("The normalized multicenter bond order: %.10f\n", r.normalized_mixed);
            if (r.total != r.mixed) {
              std::printf("Alpha: %.7f\nBeta: %.7f\nTotal: %.7f\n", r.alpha, r.beta, r.total);
              std::printf("Normalized total: %.7f\n", r.normalized_total);
            }
          } else {
            std::printf("{\"method\":2,\"mixed\":%s,\"alpha\":%s,\"beta\":%s,\"total\":%s,"
                        "\"normalized_mixed\":%s,\"normalized_total\":%s}\n",
                        g17(r.mixed).c_str(), g17(r.alpha).c_str(), g17(r.beta).c_str(), g17(r.total).c_str(),
                        g17(r.normalized_mixed).c_str(), g17(r.normalized_total).c_str());
          }
        } else {
          const Av1245Result r = av1245(w, atoms);
          if (!json) {
            for (size_t i = 0; i < r.four_center.size(); ++i)
              std::printf("4-center electron sharing index of %d %d %d %d: %.8f\n",
                          atoms[i], atoms[(i + 1) % atoms.size()], atoms[(i + 3) % atoms.size()],
                          atoms[(i + 4) % atoms.size()], r.four_center[i]);
            std::printf("AV1245 times 1000 for the selected atoms is %.8f\n", r.av1245 * 1000.0);
            std::printf("AVmin times 1000 for the selected atoms is %.6f\n", r.avmin * 1000.0);
          } else {
            std::string o = "{\"method\":11,\"four_center\":[";
            for (size_t i = 0; i < r.four_center.size(); ++i) o += (i ? "," : "") + g17(r.four_center[i]);
            o += "],\"av1245\":" + g17(r.av1245) + ",\"avmin\":" + g17(r.avmin) + ",\"avmin_atoms\":[";
            for (size_t i = 0; i < r.avmin_atoms.size(); ++i) o += (i ? "," : "") + std::to_string(r.avmin_atoms[i]);
            std::printf("%s]}\n", o.c_str());
          }
        }
        return 0;
      }
      if (method == 5 || method == 6) {
        if (atoms.size() != 2) throw std::invalid_argument("this bond-order method requires --atoms a,b");
        if (method == 5) {
          std::vector<BondOrderOrbitalContribution> rows;
          if (orbital1 > 0) rows.push_back(decompose_mulliken_bond_order(w, atoms[0], atoms[1], orbital1 - 1));
          else for (int i = 0; i < w.nmo(); ++i)
            if (w.occ[static_cast<size_t>(i)] != 0.0)
              rows.push_back(decompose_mulliken_bond_order(w, atoms[0], atoms[1], i));
          if (!json) {
            for (const auto& r : rows)
              std::printf("Orbital %6d Occ: %10.6f Energy: %12.6f contributes %14.8f\n",
                          r.orbital + 1, r.occupancy, r.energy, r.value);
          } else {
            std::string o = "{\"method\":5,\"contributions\":[";
            for (size_t i = 0; i < rows.size(); ++i) {
              if (i) o += ",";
              o += "{\"orbital\":" + std::to_string(rows[i].orbital + 1) + ",\"occ\":" + g17(rows[i].occupancy) +
                   ",\"energy\":" + g17(rows[i].energy) + ",\"value\":" + g17(rows[i].value) + "}";
            }
            std::printf("%s]}\n", o.c_str());
          }
        } else {
          const OrbitalPerturbationResult r = orbital_perturbed_mayer(w, atoms[0], atoms[1]);
          if (!json) {
            std::printf("Mayer bond order before orbital occupancy-perturbation: %.6f\n", r.before_total);
            for (const auto& p : r.perturbations)
              std::printf("%6d %12.5f %11.5f %12.6f %12.6f\n", p.orbital + 1, p.occupancy, p.energy,
                          p.total, p.variance);
            std::printf("Summing up occupancy perturbation from all orbitals: %.5f\n", r.summed_variance);
          } else {
            std::string o = "{\"method\":6,\"before\":" + g17(r.before_total) + ",\"perturbations\":[";
            for (size_t i = 0; i < r.perturbations.size(); ++i) {
              const auto& p = r.perturbations[i];
              if (i) o += ",";
              o += "{\"orbital\":" + std::to_string(p.orbital + 1) + ",\"occ\":" + g17(p.occupancy) +
                   ",\"energy\":" + g17(p.energy) + ",\"total\":" + g17(p.total) +
                   ",\"variance\":" + g17(p.variance) + "}";
            }
            std::printf("%s],\"summed_variance\":%s}\n", o.c_str(), g17(r.summed_variance).c_str());
          }
        }
        return 0;
      }
      BondOrderOptions opt;
      if (!frag1_arg.empty()) opt.fragment1 = fragment_arg(frag1_arg);
      if (!frag2_arg.empty()) opt.fragment2 = fragment_arg(frag2_arg);
      const BondOrderResult r = bond_order_matrix(w, static_cast<BondOrderMethod>(method), opt);
      if (!json) std::fputs(format_bond_order_report(w, r, opt).c_str(), stdout);
      else {
        std::string o = "{\"method\":" + std::to_string(method) + ",\"total\":" + mat_json(r.total) +
                        ",\"alpha\":" + mat_json(r.alpha) + ",\"beta\":" + mat_json(r.beta) +
                        ",\"valence\":" + vec_json(r.valence) + ",\"free_valence\":" + vec_json(r.free_valence);
        if (r.fragment_total) o += ",\"fragment_total\":" + g17(*r.fragment_total);
        std::printf("%s}\n", o.c_str());
      }
      return 0;
    }
    if (cmd == "func") {
      if (pts.empty()) throw std::invalid_argument("func: give --xyz or --points-file");
      if (func == 4 || func == 44) {
        if (orbital1 < 1 || orbital1 > w.nmo())
          throw std::invalid_argument("func 4/44: --orbital must be in 1.." + std::to_string(w.nmo()));
        fpar.orbital = orbital1 - 1;
      }
      return cmd_func(w, pts, unit, func, fpar, nthreads, json);
    }
    usage();
    return 2;
  } catch (const std::exception& e) {
    std::fprintf(stderr, "openmtf: error: %s\n", e.what());
    return 1;
  }
}

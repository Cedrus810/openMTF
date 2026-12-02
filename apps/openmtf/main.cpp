// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// openmtf info  <file> [--json]
// openmtf point <file> (--xyz X Y Z | --points-file F) [--unit bohr|angstrom] [--deriv 0|1|2]
//               [--orbitals i,j,...] [--nthreads N] [--json]
//   --points-file: one point per line "x y z" or "x,y,z"; orbital indices are 1-based (as in Multiwfn).
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "openmtf/density.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/errors.hpp"
#include "openmtf/gtf.hpp"
#include "openmtf/integrals.hpp"
#include "openmtf/io.hpp"
#include "openmtf/realspace.hpp"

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
               "                [--orbital k] [--edr-d D] [--nthreads N] [--json]\n"
               "                (Multiwfn real-space function N = 1..25 or 44; k is 1-based as in Multiwfn)\n");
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

}  // namespace

int main(int argc, char** argv) {
  if (argc < 3) {
    usage();
    return 2;
  }
  std::string cmd = argv[1], file = argv[2];
  bool json = false, with_coef = false;
  double unit = 1.0;
  int deriv = 2, nthreads = 1;
  std::vector<Vec3> pts;
  std::vector<int> orbs;
  int func = 0, orbital1 = 0;
  FuncParams fpar;
  try {
    for (int i = 3; i < argc; ++i) {
      std::string a = argv[i];
      auto need = [&](int n) {
        if (i + n >= argc) throw std::invalid_argument("missing value after " + a);
      };
      if (a == "--json") json = true;
      else if (a == "--with-coef") with_coef = true;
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
      } else if (a == "--orbital") {
        need(1);
        orbital1 = std::stoi(argv[++i]);
      } else if (a == "--edr-d") {
        need(1);
        fpar.edr_d = std::stod(argv[++i]);
      } else throw std::invalid_argument("unknown option " + a);
    }
    Wavefunction w = read_wavefunction(file);
    if (cmd == "info") return cmd_info(w, json, with_coef);
    if (cmd == "orthonorm") return cmd_orthonorm(w, json);
    if (cmd == "point") {
      if (pts.empty()) throw std::invalid_argument("point: give --xyz or --points-file");
      for (int k : orbs)
        if (k < 1 || k > w.nmo()) throw std::invalid_argument("orbital index out of range 1.." + std::to_string(w.nmo()));
      return cmd_point(w, pts, unit, deriv, orbs, nthreads, json);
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

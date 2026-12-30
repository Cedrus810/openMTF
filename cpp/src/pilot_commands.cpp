// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#include "openmtf/pilot_commands.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>

#include "openmtf/elements.hpp"
#include "openmtf/gtf.hpp"
#include "openmtf/integrals.hpp"
#include "openmtf/realspace.hpp"
#include "command_util.hpp"

namespace openmtf {
using namespace command_util;

Vec3 parse_reference_point(const std::string& text) {
  std::string s = text;
  const bool angstrom = s.find('A') != std::string::npos;
  for (char& ch : s)
    if (ch == ',' || ch == 'A') ch = ' ';
  std::istringstream in(s);
  Vec3 r{};
  if (!(in >> r[0] >> r[1] >> r[2])) throw std::invalid_argument("--ref needs x,y,z (Bohr) or \"x,y,z A\"");
  if (angstrom)
    for (double& x : r) x /= kBohrToAngstrom;
  return r;
}

FuncParams checked_func_params(const Wavefunction& w, int func, int orbital1, FuncParams par) {
  if (func == 4 || func == 44) {
    if (orbital1 < 1 || orbital1 > w.nmo())
      throw std::invalid_argument("func 4/44: --orbital must be in 1.." + std::to_string(w.nmo()));
    par.orbital = orbital1 - 1;
  }
  return par;
}

void check_orbital_list(const Wavefunction& w, const std::vector<int>& orbitals1) {
  for (int k : orbitals1)
    if (k < 1 || k > w.nmo()) throw std::invalid_argument("orbital index out of range 1.." + std::to_string(w.nmo()));
}

Result<InfoResult> run_info(const Wavefunction& w, bool with_coef) {
  Result<InfoResult> result;
  result.meta = make_meta("info", w, {{"with_coef", with_coef ? "true" : "false"}});
  auto& out = result.value;
  out.format = w.format;
  out.title = w.title;
  out.kind = static_cast<int>(w.kind);
  out.kind_name = to_string(w.kind);
  out.natoms = w.natoms();
  out.nprims = w.nprims();
  out.nmo = w.nmo();
  out.nbasis = w.basis ? w.basis->nbasis() : 0;
  out.nelec = w.n_electrons();
  out.nalpha = w.n_alpha();
  out.nbeta = w.n_beta();
  out.total_energy = w.total_energy;
  out.virial_ratio = w.virial_ratio;
  out.needs_edf = w.needs_edf();
  out.edf_prims = w.edf.size();
  out.edf_source = w.edf_source;
  out.warnings = w.warnings;
  for (const auto& warning : w.warnings)
    result.diagnostics.push_back({DiagnosticSeverity::warning, "wavefunction_warning", warning});
  for (const auto& atom : w.atoms)
    out.atoms.push_back({atom.Z, atom.symbol, atom.nuclear_charge, atom.xyz_bohr});
  for (const auto& gtf : w.gtf.prims)
    out.gtf.push_back({gtf.center + 1, std::string(gtf_name(gtf.type)), gtf.exp});
  for (int i = 0; i < w.nmo(); ++i)
    out.orbitals.push_back({w.energy[static_cast<std::size_t>(i)], w.occ[static_cast<std::size_t>(i)],
                            static_cast<int>(w.spin[static_cast<std::size_t>(i)])});
  out.with_coef = with_coef;
  if (with_coef) out.gtf_coef = w.gtf.coef;
  note_nonfinite(result.diagnostics, "result.nelec", out.nelec);
  note_nonfinite(result.diagnostics, "result.total_energy", out.total_energy);
  note_nonfinite(result.diagnostics, "result.virial_ratio", out.virial_ratio);
  return result;
}

Result<OrthonormResult> run_orthonorm(const Wavefunction& w) {
  if (!w.basis) throw std::invalid_argument("orthonorm: this format has no basis-function layer");
  Result<OrthonormResult> result;
  result.meta = make_meta("orthonorm", w);
  const BasisSet& B0 = *w.basis;
  const Eigen::MatrixXd S = overlap(B0, w.atoms);
  const Eigen::MatrixXd& C = w.basis_coef;
  const Eigen::MatrixXd M = C * S * C.transpose();
  const bool molden = (w.format == "molden");
  const Eigen::MatrixXd dC = molden ? Eigen::MatrixXd::Constant(C.rows(), C.cols(), 5e-13)
                                    : Eigen::MatrixXd(5e-9 * C.cwiseAbs());
  Eigen::MatrixXd Bnd = dC * (S * C.transpose()).cwiseAbs() + (C * S).cwiseAbs() * dC.transpose();
  for (std::size_t ish = 0; ish < B0.shells.size(); ++ish) {
    for (std::size_t p = 0; p < B0.shells[ish].exps.size(); ++p) {
      for (int which = 0; which < 2; ++which) {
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
  std::vector<int> present, occupied;
  for (int i = 0; i < w.nmo(); ++i) {
    if (C.row(i).squaredNorm() > 0) {
      present.push_back(i);
      if (w.occ[static_cast<std::size_t>(i)] != 0) occupied.push_back(i);
    }
  }
  struct Scan {
    double dev = 0, ratio = 0, dev_at = 0, bound_at = 0;
    int a = -1, b = -1;
  };
  auto scan = [&](const std::vector<int>& indices) {
    Scan out;
    for (int a : indices) {
      for (int b : indices) {
        const Spin sa = w.spin[static_cast<std::size_t>(a)];
        const Spin sb = w.spin[static_cast<std::size_t>(b)];
        if (sa != sb && sa != Spin::AlphaBeta && sb != Spin::AlphaBeta) continue;
        const double deviation = std::abs(M(a, b) - (a == b ? 1.0 : 0.0));
        out.dev = std::max(out.dev, deviation);
        const double ratio = deviation / Bnd(a, b);
        if (ratio > out.ratio) {
          out.ratio = ratio;
          out.a = a;
          out.b = b;
          out.dev_at = deviation;
          out.bound_at = Bnd(a, b);
        }
      }
    }
    return out;
  };
  const Scan all = scan(present), occ = scan(occupied);
  auto& out = result.value;
  out.nbasis = static_cast<int>(S.rows());
  out.n_present = present.size();
  out.n_occupied = occupied.size();
  out.max_dev_present = all.dev;
  out.max_dev_occupied = occ.dev;
  out.max_ratio_present = all.ratio;
  out.max_ratio_occupied = occ.ratio;
  out.worst_a = all.a + 1;
  out.worst_b = all.b + 1;
  out.dev_at_worst = all.dev_at;
  out.bound_at_worst = all.bound_at;
  out.diagS_min = S.diagonal().minCoeff();
  out.diagS_max = S.diagonal().maxCoeff();
  out.pass = all.ratio <= 1.0;
  note_nonfinite(result.diagnostics, "result.max_dev_present", out.max_dev_present);
  note_nonfinite(result.diagnostics, "result.max_dev_occupied", out.max_dev_occupied);
  note_nonfinite(result.diagnostics, "result.max_ratio_present", out.max_ratio_present);
  note_nonfinite(result.diagnostics, "result.max_ratio_occupied", out.max_ratio_occupied);
  return result;
}

Result<PointResult> run_point(const Wavefunction& w, std::vector<Vec3> points, double unit, int deriv,
                              const std::vector<int>& orbitals, int nthreads) {
  for (auto& point : points)
    for (double& x : point) x *= unit;
  EvalOptions opt;
  opt.nthreads = nthreads;
  Result<PointResult> result;
  result.meta = make_meta("point", w,
                          {{"deriv", std::to_string(deriv)}, {"nthreads", std::to_string(nthreads)}},
                          {{"coordinates", "bohr"}});
  auto& out = result.value;
  out.points = points;
  out.deriv = deriv;
  out.density = density(w, points, deriv, opt);
  std::vector<int> orbitals0;
  for (int orbital : orbitals) orbitals0.push_back(orbital - 1);
  out.orbitals = orbitals;
  out.values = orbital_values(w, points, orbitals0, opt, &out.abs_scale);
  for (Eigen::Index i = 0; i < out.density.rho.size(); ++i) {
    note_nonfinite(result.diagnostics, "result.rho[" + std::to_string(i) + "]", out.density.rho(i));
    note_nonfinite(result.diagnostics, "result.rho_alpha[" + std::to_string(i) + "]", out.density.rho_alpha(i));
    note_nonfinite(result.diagnostics, "result.rho_beta[" + std::to_string(i) + "]", out.density.rho_beta(i));
  }
  for (Eigen::Index i = 0; i < out.values.size(); ++i)
    note_nonfinite(result.diagnostics, "result.orbitals[" + std::to_string(i) + "]", out.values(i));
  return result;
}

Result<FuncResult> run_func(const Wavefunction& w, std::vector<Vec3> points, double unit, int func,
                            const FuncParams& par, int nthreads) {
  if (!is_real_space_func(func)) throw std::invalid_argument("--func must be 1..25, 44 or 100");
  for (auto& point : points)
    for (double& x : point) x *= unit;
  EvalOptions opt;
  opt.nthreads = nthreads;
  Result<FuncResult> result;
  result.meta = make_meta("func", w,
                          {{"func", std::to_string(func)}, {"nthreads", std::to_string(nthreads)}},
                          {{"coordinates", "bohr"}});
  result.value.func = func;
  result.value.values = evaluate(w, static_cast<Func>(func), points, par, opt);
  for (Eigen::Index i = 0; i < result.value.values.size(); ++i)
    note_nonfinite(result.diagnostics, "result.values[" + std::to_string(i) + "]", result.value.values(i));
  return result;
}

Result<IntegrateCommandResult> run_integrate(const Wavefunction& w, int func, const FuncParams& par, int radpot,
                                             int sphpot, double radcut, int nthreads) {
  if (!is_real_space_func(func)) throw std::invalid_argument("--func must be 1..25, 44 or 100");
  const MolecularGrid grid = becke_grid(w, radpot, sphpot, radcut, nthreads);
  EvalOptions opt;
  opt.nthreads = nthreads;
  Result<IntegrateCommandResult> result;
  result.meta = make_meta("integrate", w,
                          {{"func", std::to_string(func)}, {"radpot", std::to_string(radpot)},
                           {"sphpot", std::to_string(sphpot)}, {"radcut", std::to_string(radcut)},
                           {"nthreads", std::to_string(nthreads)}},
                          {{"coordinates", "bohr"}});
  auto& out = result.value;
  out.func = func;
  out.radpot = radpot;
  out.sphpot = sphpot;
  out.iradcut = grid.iradcut;
  out.npoints = grid.pts.size();
  out.integral = integrate(w, static_cast<Func>(func), grid, par, opt);
  note_nonfinite(result.diagnostics, "result.total", out.integral.total);
  for (std::size_t i = 0; i < out.integral.per_atom.size(); ++i) {
    note_nonfinite(result.diagnostics, "result.per_atom[" + std::to_string(i) + "]", out.integral.per_atom[i]);
    note_nonfinite(result.diagnostics, "result.accumulated[" + std::to_string(i) + "]", out.integral.accumulated[i]);
  }
  return result;
}

}  // namespace openmtf

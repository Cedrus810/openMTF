// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#include "openmtf/batch5_commands.hpp"

#include <algorithm>
#include <cmath>
#include <cstdarg>
#include <cstdio>
#include <fstream>
#include <filesystem>
#include <limits>
#include <optional>
#include <sstream>

#include "fortran_fmt.hpp"
#include "showmat.hpp"
#include "render_util.hpp"
#include "command_util.hpp"
#include "openmtf/export.hpp"
#include "openmtf/cp2k_input.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/excitation.hpp"
#include "openmtf/excitation_analysis.hpp"
#include "openmtf/geometry.hpp"
#include "openmtf/gtf.hpp"
#include "openmtf/io.hpp"
#include "openmtf/matrix_analysis.hpp"
#include "openmtf/pilot_commands.hpp"
#include "openmtf/threads.hpp"
#include "openmtf/wfn_write.hpp"
#include "openmtf/fuzzy.hpp"
#include "openmtf/fuzzy_bond.hpp"
#include "openmtf/grids.hpp"
#include "openmtf/intgrid.hpp"
#include "openmtf/nbo.hpp"
#include "openmtf/orbtools.hpp"
#include "openmtf/point_report.hpp"
#include "openmtf/qcinput.hpp"
#include "openmtf/scfmon.hpp"
#include "openmtf/spectrum.hpp"
#include "openmtf/weak.hpp"

namespace openmtf {
namespace {

using render_util::g17;
using render_util::json_quote;
using render_util::legacy_number;
using render_util::strict_number;

std::string strf(const char* fmt, ...) {
  char b[512];
  va_list ap;
  va_start(ap, fmt);
  std::vsnprintf(b, sizeof b, fmt, ap);
  va_end(ap);
  return b;
}

std::vector<double> parse_list(std::string s) {
  for (char& c : s)
    if (c == ',' || c == 'A' || c == 'a') c = ' ';
  std::istringstream ss(s);
  std::vector<double> v;
  for (double x; ss >> x;) v.push_back(x);
  return v;
}

Vec3 vec3_arg(const std::string& s, double unit) {
  auto v = parse_list(s);
  if (v.size() != 3) throw std::invalid_argument("expected x,y,z: " + s);
  const double f = s.find_first_of("Aa") != std::string::npos ? 1.0 / kBohrToAngstrom : unit;
  return {v[0] * f, v[1] * f, v[2] * f};
}

PointCharge point_charge_arg(const std::string& s) {
  const auto v = parse_list(s);
  if (v.size() != 4) throw std::invalid_argument("expected point charge x,y,z,q: " + s);
  for (double x : v)
    if (!std::isfinite(x)) throw std::invalid_argument("point charge values must be finite: " + s);
  return PointCharge{Vec3{v[0] / kBohrToAngstrom, v[1] / kBohrToAngstrom, v[2] / kBohrToAngstrom}, v[3]};
}

Fragment fragment_arg(const std::string& s) {
  Fragment f;
  std::stringstream ss(s);
  for (std::string tok; std::getline(ss, tok, ',');) {
    if (tok.empty()) continue;
    const auto dash = tok.find('-', 1);
    try {
      std::size_t used = 0;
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

void set_user_function(FuncParams& par, const ArgValues& v) {
  par.user.id = v.integer("--user");
  for (const auto& x : v.all("--user-par")) set_user_parameter(par, x);
}

FuncParams func_params(const Wavefunction& w, const ArgValues& v) {
  const int func = v.integer("--func");
  if (!is_real_space_func(func)) throw std::invalid_argument("--func must be 1..25, 44 or 100");
  FuncParams par;
  par.edr_d = v.real("--edr-d");
  par.ref = parse_reference_point(v.text("--ref"));
  set_user_function(par, v);
  par.esp_code = v.text("--esp-code") == "old" ? EspCode::Old : EspCode::Libreta;
  if (func == 4 || func == 44) {
    const int orbital = v.integer("--orbital");
    if (orbital < 1 || orbital > w.nmo()) throw std::invalid_argument("--orbital out of range");
    par.orbital = orbital - 1;
  }
  return par;
}

void artifact(Result<Batch5CommandResult>& r, const std::string& name, const std::string& content) {
  r.artifacts.push_back({name, command_util::media_type(name), content});
}

std::string point_payload(const PointReport& r, bool strict) {
  auto num = [&](double x) { return strict ? strict_number(x) : legacy_number(x); };
  auto arr3 = [&](const auto& v) {
    return "[" + num(v[0]) + "," + num(v[1]) + "," + num(v[2]) + "]";
  };
  auto mat3 = [&](const Eigen::Matrix3d& m) {
    std::string s = "[";
    for (int i = 0; i < 3; ++i) {
      if (i) s += ",";
      s += "[" + num(m(i, 0)) + "," + num(m(i, 1)) + "," + num(m(i, 2)) + "]";
    }
    return s + "]";
  };
  return "{\"rho\":" + num(r.rho) + ",\"rho_alpha\":" + num(r.rho_alpha) + ",\"rho_beta\":" + num(r.rho_beta) +
         ",\"spin\":" + num(r.spin) + ",\"kinetic_g\":" + num(r.kinetic_g) + ",\"kinetic_g_xyz\":" + arr3(r.kinetic_g_xyz) +
         ",\"kinetic_k\":" + num(r.kinetic_k) + ",\"potential_energy\":" + num(r.potential_energy) +
         ",\"energy_density\":" + num(r.energy_density) + ",\"laplacian\":" + num(r.laplacian) +
         ",\"elf\":" + num(r.elf) + ",\"lol\":" + num(r.lol) + ",\"info_entropy\":" + num(r.info_entropy) +
         ",\"iri\":" + num(r.iri) + ",\"rdg\":" + num(r.rdg) + ",\"rdg_promol\":" + num(r.rdg_promol) +
         ",\"sign_l2_rho\":" + num(r.sign_l2_rho) + ",\"sign_l2_rho_promol\":" + num(r.sign_l2_rho_promol) +
         ",\"pair\":" + num(r.pair) + ",\"source\":" + num(r.source) + ",\"orbital_value\":" + num(r.orbital_value) +
         ",\"alie\":" + num(r.alie) + ",\"vdw\":" + num(r.vdw) + ",\"delta_g_promol\":" + num(r.delta_g_promol) +
         ",\"delta_g_hirshfeld\":" + num(r.delta_g_hirshfeld) + ",\"user_function\":1,\"esp_nuclear\":" +
         num(r.esp_nuclear) + ",\"esp_electrons\":" + num(r.esp_electrons) + ",\"esp_total\":" + num(r.esp_total) +
         ",\"esp_total_skip\":" + num(r.esp_total_skip) + ",\"grad\":" + arr3(r.selected.grad) +
         ",\"hess\":" + mat3(r.selected.hess) + ",\"hessian_eigenvalues\":" + arr3(r.hessian_eigenvalues) +
         ",\"hessian_eigenvectors\":" + mat3(r.hessian_eigenvectors) + ",\"hessian_determinant\":" +
         num(r.hessian_determinant) + ",\"ellipticity\":" + num(r.ellipticity) + ",\"eta\":" + num(r.eta) +
         ",\"stiffness\":" + num(r.stiffness) + ",\"stress\":" + mat3(r.stress) +
         ",\"stress_eigenvalues\":" + arr3(r.stress_eigenvalues) + ",\"stress_eigenvectors\":" +
         mat3(r.stress_eigenvectors) + ",\"stress_stiffness\":" + num(r.stress_stiffness) +
         ",\"stress_polarizability\":" + num(r.stress_polarizability) + "}";
}

}  // namespace

Result<Batch5CommandResult> run_point_report(const std::string& path, const ArgValues& v) {
  Result<Batch5CommandResult> r;
  r.meta = command_util::make_meta("point-report", path);
  return command_util::guarded(r, [&] {
    const Wavefunction w = read_wavefunction(path);
    const int atom = v.integer("--atom");
    Vec3 p{};
    if (atom > 0) {
      if (atom > w.natoms()) throw std::invalid_argument("--atom out of range");
      p = w.atoms[static_cast<std::size_t>(atom - 1)].xyz_bohr;
    } else {
      if (!v.has("--xyz")) throw std::invalid_argument("point-report: give --xyz or --atom");
      p = vec3_arg(v.text("--xyz"), v.text("--unit") == "angstrom" ? 1.0 / kBohrToAngstrom : 1.0);
    }
    PointReportOptions opt;
    opt.iprintfunc = v.has("--func") ? v.integer("--func") : 1;
    opt.skip_nucleus = atom;
    set_user_function(opt.par, v);
    opt.alie_decompose = v.flag("--alie-decomp");
    if (v.has("--orbital")) {
      opt.orbital = v.integer("--orbital");
      opt.par.orbital = opt.orbital - 1;
    }
    if (opt.iprintfunc == 4 || opt.iprintfunc == 44) {
      if (opt.orbital < 1) opt.orbital = 1;
      if (opt.orbital > w.nmo()) throw std::invalid_argument("--orbital out of range");
    }
    const PointReport value = point_report(w, p, opt);
    r.report = format_point_report(value, opt);
    r.value.legacy_json = point_payload(value, false) + "\n";
    r.value.result_json = point_payload(value, true);
  });
}

Result<Batch5CommandResult> run_intgrid(const std::string& path, const ArgValues& v) {
  Result<Batch5CommandResult> r;
  r.meta = command_util::make_meta("intgrid", path);
  return command_util::guarded(r, [&] {
    const Wavefunction w = read_wavefunction(path);
    const MolecularGrid g = becke_grid(w, v.integer("--radpot"), v.integer("--sphpot"), v.real("--radcut"),
                                       resolve_nthreads(v.integer("--nthreads")));
    std::string text;
    for (std::size_t i = 0; i < g.pts.size(); ++i)
      text += strf("%6d%s%s%s%s%s\n", g.atom[i] + 1, detail::fmt_E(g.pts[i][0], 16, 8).c_str(),
                   detail::fmt_E(g.pts[i][1], 16, 8).c_str(), detail::fmt_E(g.pts[i][2], 16, 8).c_str(),
                   detail::fmt_E(g.w_grid[i], 16, 8).c_str(), detail::fmt_E(g.w_becke[i], 16, 8).c_str());
    if (v.has("--out")) artifact(r, v.text("--out"), text);
    else r.report = text;
    r.value.result_json = "{\"npoints\":" + std::to_string(g.pts.size()) + "}";
  });
}

Result<Batch5CommandResult> run_line(const std::string& path, const ArgValues& v) {
  Result<Batch5CommandResult> r;
  r.meta = command_util::make_meta("line", path);
  return command_util::guarded(r, [&] {
    const Wavefunction w = read_wavefunction(path);
    const int func = v.integer("--func");
    const FuncParams par = func_params(w, v);
    EvalOptions opt;
    opt.nthreads = resolve_nthreads(v.integer("--nthreads"));
    const int n = v.has("--npts") ? v.integer("--npts") : (func == 12 ? 500 : 3000);
    const double unit = v.text("--unit") == "angstrom" ? 1.0 / kBohrToAngstrom : 1.0;
    LineSpec ls;
    if (v.has("--atoms")) {
      const auto a = parse_list(v.text("--atoms"));
      if (a.size() != 2) throw std::invalid_argument("--atoms a,b");
      ls = line_from_atoms(w, static_cast<int>(a[0]) - 1, static_cast<int>(a[1]) - 1, n,
                           v.has("--aug") ? v.real("--aug") : 1.5);
    } else {
      auto p = parse_list(v.text("--points"));
      if (p.size() != 6) throw std::invalid_argument("--points x1,y1,z1,x2,y2,z2[A]");
      const double f = v.text("--points").find_first_of("Aa") != std::string::npos ? 1.0 / kBohrToAngstrom : unit;
      for (double& x : p) x *= f;
      ls = line_from_points({p[0], p[1], p[2]}, {p[3], p[4], p[5]}, n);
    }
    const Eigen::VectorXd val = evaluate(w, static_cast<Func>(func), line_points(ls), par, opt);
    const LineStats st = line_stats(ls, val);
    r.report = strf("\n Minimal/Maximum value:%s%s\n", detail::fmt_E(st.min, 16, 8).c_str(),
                    detail::fmt_E(st.max, 16, 8).c_str()) +
               strf(" Summing up all values:%s  Integration value:%s\n", detail::fmt_E(st.sum, 18, 8).c_str(),
                    detail::fmt_E(st.integral, 18, 8).c_str());
    if (v.has("--out")) artifact(r, v.text("--out"), line_txt(ls, val));
    r.value.result_json = "{\"func\":" + std::to_string(func) + ",\"npoints\":" + std::to_string(n) +
                          ",\"min\":" + strict_number(st.min) + ",\"max\":" + strict_number(st.max) +
                          ",\"sum\":" + strict_number(st.sum) + ",\"integral\":" + strict_number(st.integral) +
                          ",\"values\":" + render_util::values_json(val) + "}";
  });
}

Result<Batch5CommandResult> run_plane(const std::string& path, const ArgValues& v) {
  Result<Batch5CommandResult> r;
  r.meta = command_util::make_meta("plane", path);
  return command_util::guarded(r, [&] {
    const Wavefunction w = read_wavefunction(path);
    const int func = v.integer("--func");
    const FuncParams par = func_params(w, v);
    EvalOptions opt;
    opt.nthreads = resolve_nthreads(v.integer("--nthreads"));
    const auto nn = parse_list(v.text("--n"));
    if (nn.size() != 2) throw std::invalid_argument("--n n1,n2");
    const int n1 = static_cast<int>(nn[0]), n2 = static_cast<int>(nn[1]);
    const double a2 = v.has("--aug") ? v.real("--aug") : 4.5;
    const double unit = v.text("--unit") == "angstrom" ? 1.0 / kBohrToAngstrom : 1.0;
    PlaneSpec ps;
    if (v.has("--parallel-atoms")) {
      auto idx = fragment_arg(v.text("--parallel-atoms"));
      for (int& i : idx) --i;
      ps = plane_parallel(w, idx, v.real("--distance"), v.real("--length"), n1, n2);
    } else if (v.has("--axis")) {
      const std::string& axis = v.text("--axis");
      const int t = axis == "xy" ? 1 : axis == "xz" ? 2 : axis == "yz" ? 3 : 0;
      if (!t) throw std::invalid_argument("--axis xy|xz|yz");
      const std::string at = v.text("--at");
      const auto suffix = at.find_first_of("Aa");
      double value = std::stod(at.substr(0, suffix));
      value *= suffix != std::string::npos ? 1.0 / kBohrToAngstrom : unit;
      ps = plane_axis(w, t, value, n1, n2, a2);
    } else if (v.has("--atoms")) {
      const auto a = fragment_arg(v.text("--atoms"));
      if (a.size() != 3 || a[0] == a[1] || a[0] == a[2] || a[1] == a[2] ||
          *std::min_element(a.begin(), a.end()) < 1 || *std::max_element(a.begin(), a.end()) > w.natoms())
        throw std::invalid_argument("--atoms: three different atoms in 1.." + std::to_string(w.natoms()));
      auto A = [&](int k) { return w.atoms.at(static_cast<std::size_t>(k - 1)).xyz_bohr; };
      ps = plane_three_points(A(a[0]), A(a[1]), A(a[2]), n1, n2, a2, 0, 0, 0, 4);
    } else {
      std::istringstream ss(v.text("--points"));
      std::vector<Vec3> p;
      for (std::string s; std::getline(ss, s, ';');) p.push_back(vec3_arg(s, unit));
      if (p.size() != 3) throw std::invalid_argument("--points \"x1,y1,z1;x2,y2,z2;x3,y3,z3\"");
      ps = plane_three_points(p[0], p[1], p[2], n1, n2, a2, 0, 0, 0, 5);
    }
    const Eigen::VectorXd val = func == 12 ? evaluate_plane_esp(w, ps, par.esp_code, opt)
                                           : evaluate(w, static_cast<Func>(func), plane_points(ps), par, opt);
    r.report = strf(" The minimum of data: %.17g\n The maximum of data: %.17g\n", val.minCoeff(), val.maxCoeff());
    if (v.has("--out")) artifact(r, v.text("--out"), plane_txt(ps, val));
    r.value.result_json = "{\"func\":" + std::to_string(func) + ",\"n\":[" + std::to_string(n1) + "," +
                          std::to_string(n2) + "],\"min\":" + strict_number(val.minCoeff()) +
                          ",\"max\":" + strict_number(val.maxCoeff()) + ",\"values\":" +
                          render_util::values_json(val) + "}";
  });
}

Result<Batch5CommandResult> run_grid(const std::string& path, const ArgValues& v) {
  Result<Batch5CommandResult> r;
  r.meta = command_util::make_meta("grid", path);
  return command_util::guarded(r, [&] {
    const Wavefunction w = read_wavefunction(path);
    const int func = v.integer("--func");
    const FuncParams par = func_params(w, v);
    EvalOptions opt;
    opt.nthreads = resolve_nthreads(v.integer("--nthreads"));
    const double unit = v.text("--unit") == "angstrom" ? 1.0 / kBohrToAngstrom : 1.0;
    const double a3 = v.has("--aug") ? v.real("--aug") : 6.0;
    GridSpec gs;
    const bool pbc = w.cell.dims > 0;
    if (v.has("--quality")) {
      const std::string& q = v.text("--quality");
      const int quality = q == "low" ? 1 : q == "medium" ? 2 : q == "high" ? 3 : 0;
      if (!quality) throw std::invalid_argument("--quality must be low, medium or high");
      gs = pbc ? grid_pbc(w, quality) : grid_quality(w, quality, a3);
    } else if (pbc && v.has("--lengths")) {
      auto org = parse_list(v.has("--origin") ? v.text("--origin") : "0,0,0");
      auto len = parse_list(v.text("--lengths"));
      if (org.size() != 3 || len.size() != 3) throw std::invalid_argument("--origin/--lengths require three values");
      for (double& x : org) x *= unit;
      for (double& x : len) x *= unit;
      gs = grid_pbc(w, 9, v.has("--spacing") ? v.real("--spacing") * unit : 0.0,
                    Vec3{org[0], org[1], org[2]}, Vec3{len[0], len[1], len[2]});
    } else if (pbc && !v.has("--origin") && !v.has("--counts") && v.has("--spacing")) {
      gs = grid_pbc(w, 4, v.real("--spacing") * unit);
    } else if (v.has("--origin")) {
      auto org = parse_list(v.text("--origin"));
      auto n = parse_list(v.has("--counts") ? v.text("--counts") : v.text("--n"));
      auto d = parse_list(v.text("--spacing"));
      if (org.size() != 3 || n.size() != 3) throw std::invalid_argument("--origin/--n require three values");
      if (d.size() == 1) d = {d[0], d[0], d[0]};
      if (d.size() != 3) throw std::invalid_argument("--spacing requires one or three values");
      for (double& x : org) x *= unit;
      for (double& x : d) x *= unit;
      gs = grid_box({org[0], org[1], org[2]}, d[0], d[1], d[2], static_cast<int>(n[0]), static_cast<int>(n[1]),
                    static_cast<int>(n[2]));
    } else if (v.has("--counts")) {
      const auto n = parse_list(v.text("--counts"));
      gs = grid_counts(w, static_cast<int>(n.at(0)), static_cast<int>(n.at(1)), static_cast<int>(n.at(2)), a3);
    } else {
      auto d = parse_list(v.text("--spacing"));
      if (d.size() == 1) d = {d[0], d[0], d[0]};
      gs = grid_spacing(w, d.at(0), d.at(1), d.at(2), a3);
    }
    r.report = grid_setup_text(gs);
    const Eigen::VectorXd val = evaluate_grid(w, static_cast<Func>(func), gs, par, opt);
    const GridStats st = grid_stats(gs, val);
    auto detail_F = [](double x) { return detail::fmt_F(x, 10, 5); };
    r.report += strf("\n The minimum is%s at%s%s%s Bohr\n", detail::fmt_E(st.min, 16, 8).c_str(),
                     detail_F(st.min_at[0]).c_str(), detail_F(st.min_at[1]).c_str(), detail_F(st.min_at[2]).c_str());
    r.report += strf(" The maximum is%s at%s%s%s Bohr\n", detail::fmt_E(st.max, 16, 8).c_str(),
                     detail_F(st.max_at[0]).c_str(), detail_F(st.max_at[1]).c_str(), detail_F(st.max_at[2]).c_str());
    r.report += strf(" Summing up all value and multiply differential element:\n %.17g\n", st.sum);
    r.report += strf(" Summing up positive value and multiply differential element:\n %.17g\n", st.sum_pos);
    r.report += strf(" Summing up negative value and multiply differential element:\n %.17g\n", st.sum_neg);
    if (v.has("--cube")) artifact(r, v.text("--cube"), cube_text(w, gs, val));
    if (v.has("--vti")) artifact(r, v.text("--vti"), vti_text(gs, val));
    if (v.has("--vasp")) {
      std::string stem = path.substr(path.find_last_of('/') == std::string::npos ? 0 : path.find_last_of('/') + 1);
      if (stem.find('.') != std::string::npos) stem = stem.substr(0, stem.find_last_of('.'));
      artifact(r, v.text("--vasp"), vasp_grid_text(w, gs, val, stem));
    }
    r.value.result_json = "{\"func\":" + std::to_string(func) + ",\"n\":[" + std::to_string(gs.nx) + "," +
                          std::to_string(gs.ny) + "," + std::to_string(gs.nz) + "],\"min\":" +
                          strict_number(st.min) + ",\"max\":" + strict_number(st.max) + ",\"sum\":" +
                          strict_number(st.sum) + ",\"sum_pos\":" + strict_number(st.sum_pos) +
                          ",\"sum_neg\":" + strict_number(st.sum_neg) + "}";
  });
}

Result<Batch5CommandResult> run_aom(const std::string& path, const ArgValues& v) {
  Result<Batch5CommandResult> r;
  r.meta = command_util::make_meta("aom", path);
  return command_util::guarded(r, [&] {
    const Wavefunction w = read_wavefunction(path);
    FuzzyBondOptions o;
    o.nthreads = resolve_nthreads(v.integer("--nthreads"));
    if (v.has("--pbc-spacing")) o.pbc_spacing = v.real("--pbc-spacing");
    const AomResult value = atomic_overlap_matrices(w, o);
    r.report = value.report;
    artifact(r, v.has("--out") ? v.text("--out") : "AOM.txt", value.file_text);
    r.value.result_json = "{\"task\":3}";
  });
}

Result<Batch5CommandResult> run_scfmon(const std::string& path, const ArgValues& v) {
  Result<Batch5CommandResult> r;
  r.meta = command_util::make_meta("scfmon", path);
  return command_util::guarded(r, [&] {
    const int last = v.has("--last") ? v.integer("--last") : 0;
    r.report = scf_monitor_text(path, last);
    r.value.result_json = "{\"last\":" + std::to_string(last) + "}";
  });
}

Result<Batch5CommandResult> run_nbo(const std::string& path, const ArgValues&) {
  Result<Batch5CommandResult> r;
  r.meta = command_util::make_meta("nbo", path);
  return command_util::guarded(r, [&] {
    const NaoInfo info = read_nbo_output(path);
    r.report = strf("NBO output: %d atoms, %d NAOs, %d MOs, %s\n", info.natoms, info.nnao, info.nmo,
                    info.open_shell ? "open shell" : "closed shell");
    for (int i = 0; i < info.nnao; ++i)
      r.report += strf("%5d %-2s %5d %-4s %-3s %-4s occ=%12.6f\n", i + 1,
                       info.symbol[static_cast<std::size_t>(i)].c_str(), info.center[static_cast<std::size_t>(i)] + 1,
                       info.type[static_cast<std::size_t>(i)].c_str(), info.set[static_cast<std::size_t>(i)].c_str(),
                       info.shell[static_cast<std::size_t>(i)].c_str(), info.occupancy[static_cast<std::size_t>(i)][0]);
    auto payload = [&](bool strict) {
      auto num = [&](double x) { return strict ? strict_number(x) : legacy_number(x); };
      std::string s = "{\"natoms\":" + std::to_string(info.natoms) + ",\"nnao\":" + std::to_string(info.nnao) +
                      ",\"nmo\":" + std::to_string(info.nmo) + ",\"open_shell\":" +
                      (info.open_shell ? "true" : "false") + ",\"naos\":[";
      for (int i = 0; i < info.nnao; ++i) {
        if (i) s += ",";
        s += "{\"index\":" + std::to_string(i + 1) + ",\"symbol\":" + json_quote(info.symbol[static_cast<std::size_t>(i)]) +
             ",\"atom\":" + std::to_string(info.center[static_cast<std::size_t>(i)] + 1) +
             ",\"type\":" + json_quote(info.type[static_cast<std::size_t>(i)]) +
             ",\"set\":" + json_quote(info.set[static_cast<std::size_t>(i)]) +
             ",\"shell\":" + json_quote(info.shell[static_cast<std::size_t>(i)]) +
             ",\"occupancy\":" + num(info.occupancy[static_cast<std::size_t>(i)][0]) + "}";
      }
      s += "],\"dmnao\":" + render_util::mat_json(info.dmnao, strict) +
           ",\"naomo\":" + render_util::mat_json(info.naomo, strict);
      if (info.open_shell)
        s += ",\"dmnao_alpha\":" + render_util::mat_json(info.dmnao_alpha, strict) +
             ",\"dmnao_beta\":" + render_util::mat_json(info.dmnao_beta, strict) +
             ",\"naomo_beta\":" + render_util::mat_json(info.naomo_beta, strict);
      if (info.aonao.size()) s += ",\"aonao\":" + render_util::mat_json(info.aonao, strict);
      return s + "}";
    };
    r.value.legacy_json = payload(false) + "\n";
    r.value.result_json = payload(true);
  });
}

Result<Batch5CommandResult> run_excitation(const std::string& path, const ArgValues& v) {
  Result<Batch5CommandResult> r;
  r.meta = command_util::make_meta("excitation", path);
  return command_util::guarded(r, [&] {
    const int state = v.integer("--state");
    std::optional<DensityDifferenceResult> ct;
    if (v.flag("--ct")) {
      ct = density_difference_ct(read_grid_file(path));
      r.report = ct->report;
      if (v.flag("--ct-cubes")) {
        artifact(r, "Cpos.cub", ct->positive_cube);
        artifact(r, "Cneg.cub", ct->negative_cube);
      }
    }
    const bool matrix_file = !ct && v.has("--transition-matrix") && is_transition_matrix_file(path);
    ExcitationData data;
    if (!ct && !matrix_file) {
      data = read_excitations(path);
      r.report = format_excitation_summary(data);
    }
    for (const auto& edit : v.all("--set-coeff")) r.report += set_coefficients(data, state, edit);
    if (v.has("--pairs")) r.report += "\n" + orbital_pair_table(data, state, v.real("--pairs"));
    if (v.has("--export-state")) artifact(r, v.text("--export-state"), excited_state_text(data, state));
    if (v.flag("--details")) {
      for (const auto& s : data.states) {
        r.report += strf("\nState %d: %.6f eV, multiplicity %s, %zu transitions\n", s.index, s.energy_ev,
                         s.multiplicity > 0 ? std::to_string(s.multiplicity).c_str() : "?",
                         s.transitions.size());
        for (const auto& t : s.transitions) {
          auto spin = [](Spin sp) { return sp == Spin::Alpha ? 'A' : sp == Spin::Beta ? 'B' : ' '; };
          r.report += strf("  %6d%c %s %6d%c  %12.8f\n", t.left, spin(t.left_spin),
                           t.direction == ExcitationDirection::Forward ? "->" : "<-", t.right,
                           spin(t.right_spin), t.coefficient);
        }
      }
    }

    std::optional<TransitionDensityMatrices> tdm;
    std::optional<NtoResult> nto;
    std::optional<DeltaRResult> delta_r;
    std::optional<TransitionDipoleDecomposition> dipole;
    std::optional<IfctResult> ifct;
    std::optional<CtsResult> cts;
    std::optional<AtomicTransitionCharges> transcharge;
    std::optional<MajorTransitionsResult> major;
    std::optional<LambdaResult> lambda;
    std::optional<GhostHunterResult> ghost;
    std::optional<HoleElectronResult> he;
    std::optional<HoleElectronContributions> he_mo, he_basis;
    std::optional<HoleElectronAtoms> he_atoms;
    std::optional<TransitionMatrixResult> tmat;
    std::optional<DensityPolarizationResult> polar;
    std::optional<StateDipoles> moments;
    std::optional<Wavefunction> natural;
    std::optional<DissymmetryResult> dissymmetry;
    std::vector<std::vector<int>> fragments;
    for (const auto& f : v.all("--frag")) fragments.push_back(fragment_arg(f));
    const std::string wfn_path = v.text("--wfn");
    const bool need_wfn = v.flag("--tdm") || v.flag("--nto") || v.flag("--delta-r") ||
                          v.flag("--dipole-decomp") || v.flag("--ifct") || v.flag("--cts") ||
                          v.flag("--transcharge") || v.flag("--major-transitions") || v.flag("--lambda") ||
                          v.flag("--ghost-hunter") || v.flag("--density-polarization") ||
                          v.flag("--state-dipoles") || v.flag("--natural-orbitals") || v.flag("--hole-electron") ||
                          v.flag("--he-mo") || v.flag("--he-basis") || v.has("--he-atoms") ||
                          v.has("--transition-matrix");
    if (need_wfn && wfn_path.empty())
      throw std::invalid_argument("--tdm, --nto, --delta-r, --dipole-decomp, --ifct, --cts, --transcharge, "
                                  "--major-transitions, --lambda, --ghost-hunter, --density-polarization, --state-dipoles, "
                                  "--natural-orbitals, --hole-electron, --he-mo, --he-basis, --he-atoms and "
                                  "--transition-matrix require --wfn");
    if (v.has("--g-factor")) {
      dissymmetry = dissymmetry_factors(path, v.text("--g-factor") == "cpl");
      r.report += "\n" + dissymmetry->report;
      artifact(r, std::filesystem::path(path).filename().stem().string() + "_tran.vmd", dissymmetry->vmd_script);
    }
    if (!wfn_path.empty()) {
      const Wavefunction w = read_wavefunction(wfn_path);
      const std::string symmetry = v.text("--tdm-symmetrize");
      const TdmSymmetry tdm_symmetry = symmetry == "mean"    ? TdmSymmetry::Mean
                                       : symmetry == "sqrt2" ? TdmSymmetry::Sqrt2
                                                             : TdmSymmetry::None;
      if (v.flag("--tdm")) {
        r.report += "\nGenerating transition density matrix...\n";
        tdm = transition_density_matrices(w, data, state, static_cast<TransitionDensityType>(v.integer("--tdm-type")));
        symmetrize(*tdm, tdm_symmetry);
        const std::string out = v.text("--tdm-out");
        if (tdm->beta.size() == 0) {
          artifact(r, out, detail::showmatgau(tdm->alpha, "Transition density matrix", 0, "f14.8"));
        } else {
          artifact(r, out, detail::showmatgau(tdm->alpha + tdm->beta, "Total transition density matrix", 0, "f14.8"));
          const std::filesystem::path p(out);
          const std::filesystem::path pa = p.parent_path() / (p.stem().string() + "a.txt");
          const std::filesystem::path pb = p.parent_path() / (p.stem().string() + "b.txt");
          artifact(r, pa.string(), detail::showmatgau(tdm->alpha, "Alpha transition density matrix", 0, "f14.8"));
          artifact(r, pb.string(), detail::showmatgau(tdm->beta, "Beta transition density matrix", 0, "f14.8"));
        }
        r.report += "Done!\n";
      }
      if (v.has("--transition-matrix")) {
        const int contraction = v.integer("--transition-matrix");
        Eigen::MatrixXd atoms;
        if (matrix_file) {
          atoms = read_transition_matrix(path, w, contraction);
        } else {
          TransitionDensityMatrices p = transition_density_matrices(w, data, state);
          symmetrize(p, tdm_symmetry);
          const std::string spin = v.text("--tm-spin");
          if (spin != "total" && !p.beta.size())
            throw std::invalid_argument("--tm-spin alpha and beta need an unrestricted wavefunction");
          if (p.beta.size()) p.alpha = spin == "beta" ? p.beta : spin == "alpha" ? p.alpha : Eigen::MatrixXd(p.alpha + p.beta);
          atoms = atom_transition_matrix(w, p.alpha, contraction);
        }
        tmat = transition_matrix_map(w, atoms, fragments, v.flag("--tm-hydrogens"), v.flag("--tm-normalize"));
        r.report += "\n" + tmat->report;
        artifact(r, "tmat.txt", tmat->text);
      }
      if (v.flag("--nto")) {
        nto = natural_transition_orbitals(w, data, state);
        r.report += "\n" + nto->report;
        artifact(r, v.text("--nto-out"), mwfn_text(nto->orbitals, 0));
      }
      if (v.flag("--delta-r")) {
        delta_r = delta_r_index(w, data, state);
        r.report += "\n" + delta_r->report;
        std::ostringstream text;
        text << delta_r->report
             << " Note: The configuration coefficients shown below have combined both excitation and de-excitation parts\n"
             << " Sum of square of configuration coefficients: " << detail::fmt_F(delta_r->coefficient_sum_squares, 12, 6)
             << "\n   #Pair     Orbitals      Coefficient     Contribution (Bohr and Angstrom)\n";
        for (const auto& c : delta_r->contributions) {
          auto spin = [](Spin sp) { return sp == Spin::Alpha ? 'A' : sp == Spin::Beta ? 'B' : ' '; };
          const auto& t = data.states[static_cast<std::size_t>(state - 1)].transitions[static_cast<std::size_t>(c.pair - 1)];
          text << detail::fmt_I(c.pair, 8) << detail::fmt_I(t.left, 7) << spin(c.left_spin) << " -> "
               << detail::fmt_I(t.right, 7) << spin(c.right_spin)
               << detail::fmt_F(c.coefficient, 16, 7) << "  " << detail::fmt_F(c.value_bohr, 16, 7) << "  "
               << detail::fmt_F(c.value_angstrom, 16, 7) << "\n";
        }
        artifact(r, v.text("--delta-r-out"), text.str());
      }
      if (v.flag("--dipole-decomp")) {
        const bool magnetic = v.text("--dipole-type") == "magnetic";
        if (v.has("--state2") && magnetic)
          throw std::invalid_argument("the magnetic transition dipole moment between two excited states is not decomposed");
        dipole = v.has("--state2") ? decompose_state_pair_dipole(w, data, state, v.integer("--state2"))
                 : magnetic ? decompose_magnetic_transition_dipole(w, data, state)
                            : decompose_electric_transition_dipole(w, data, state);
        r.report += "\n" + dipole->report;
        std::ostringstream transdip;
        transdip << " #Pair   Orbital trans. Coefficient      Transition dipole X/Y/Z   Norm (a.u.)\n";
        for (std::size_t i = 0; i < dipole->orbital_pairs.size(); ++i) {
          const auto& d = dipole->orbital_pairs[i];
          const auto& t = data.states[static_cast<std::size_t>(state - 1)].transitions[i];
          auto spin = [](Spin sp) { return sp == Spin::Alpha ? 'A' : sp == Spin::Beta ? 'B' : ' '; };
          transdip << detail::fmt_I(d.pair, 7) << detail::fmt_I(t.left, 7) << spin(d.left_spin) << " "
                   << (t.direction == ExcitationDirection::Forward ? "->" : "<-") << " " << detail::fmt_I(t.right, 7)
                   << spin(d.right_spin) << detail::fmt_F(d.coefficient, 11, 6) << detail::fmt_F(d.dipole[0], 11, 6)
                   << detail::fmt_F(d.dipole[1], 11, 6) << detail::fmt_F(d.dipole[2], 11, 6)
                   << detail::fmt_F(d.norm, 11, 6) << "\n";
        }
        if (!v.has("--state2")) artifact(r, v.text("--transdip-out"), transdip.str());

        const BasisLayout layout = basis_layout(w);
        std::ostringstream trdip;
        trdip << " Contribution of basis functions to transition dipole moment (X,Y,Z, in a.u.) derived by Mulliken partition:\n";
        for (int i = 0; i < w.basis->nbasis(); ++i) {
          const int atm = layout.basis_atom[static_cast<std::size_t>(i)];
          trdip << detail::fmt_I(i + 1, 5) << "#    Shell:" << detail::fmt_I(layout.basis_shell[static_cast<std::size_t>(i)] + 1, 5)
                << "   Center:" << detail::fmt_I(atm + 1, 5) << "(" << w.atoms[static_cast<std::size_t>(atm)].symbol
                << ")   Type:" << gtf_name(layout.basis_type[static_cast<std::size_t>(i)])
                << detail::fmt_F(dipole->basis_contribution(0, i), 12, 6)
                << detail::fmt_F(dipole->basis_contribution(1, i), 12, 6)
                << detail::fmt_F(dipole->basis_contribution(2, i), 12, 6) << "\n";
        }
        trdip << "\n Contribution from atoms to transition dipole moment (X,Y,Z, in a.u.) derived by Mulliken partition:\n";
        for (int i = 0; i < w.natoms(); ++i)
          trdip << detail::fmt_I(i + 1, 5) << "(" << w.atoms[static_cast<std::size_t>(i)].symbol
                << "):" << detail::fmt_F(dipole->atom_contribution(0, i), 12, 6)
                << detail::fmt_F(dipole->atom_contribution(1, i), 12, 6)
                << detail::fmt_F(dipole->atom_contribution(2, i), 12, 6) << "\n";
        trdip << "\n Transition dipole moment in X/Y/Z" << detail::fmt_F(dipole->total[0], 12, 6)
              << detail::fmt_F(dipole->total[1], 12, 6) << detail::fmt_F(dipole->total[2], 12, 6) << " a.u.\n";
        artifact(r, v.text("--trdip-out"), trdip.str());
        if (v.flag("--atom-dipole-matrix")) {
          static const char* axis[3] = {"X", "Y", "Z"};
          for (std::size_t k = 0; k < 3; ++k)
            artifact(r, std::string("AAtrdip") + axis[k] + ".txt",
                     detail::showmatgau(dipole->atom_matrices[k], std::string("Atom transition dipole moment matrix (") + axis[k] + " component)", 0, "f14.8"));
          artifact(r, "AAtrdip.txt", detail::showmatgau(dipole->atom_total_matrix, "Atom transition dipole moment matrix (total)", 0, "f14.8"));
        }
      }
      if (v.flag("--state-dipoles")) {
        moments = state_dipoles(w, data, v.text("--dipole-type") == "magnetic", v.flag("--ground-only"));
        const std::string text = moments->text();
        r.report += "\n" + text;
        artifact(r, "transdipmom.txt", text);
        if (const std::string s = moments->sos_text(); !s.empty()) artifact(r, "SOS.txt", s);
        if (const std::string s = moments->state_text(); !s.empty()) artifact(r, "dipmom.txt", s);
      }
      if (v.flag("--natural-orbitals")) {
        natural = excited_state_natural_orbitals(w, data, state, v.real("--no-threshold"));
        const std::string name = strf("NO_%04d.mwfn", state);
        r.report += "\n Natural orbitals of excited state" + detail::fmt_I(state, 5) + " are exported to " + name + "\n Occupation numbers:\n";
        for (std::size_t i = 0; i < natural->occ.size(); ++i)
          r.report += detail::fmt_F(natural->occ[i], 12, 6) + ((i + 1) % 6 == 0 || i + 1 == natural->occ.size() ? "\n" : "");
        artifact(r, name, mwfn_text(*natural, 0));
      }
      if (v.flag("--ifct")) {
        if (fragments.empty()) throw std::invalid_argument("--ifct requires at least one --frag");
        ifct = interfragment_charge_transfer(w, data, state, fragments);
        r.report += "\n" + ifct->report;
        artifact(r, v.text("--ifct-out"), ifct->report);
        artifact(r, "atmCTmat.txt", detail::showmatgau(ifct->atom_ct_matrix, "atom-atom charge transfer matrix", 0, "f14.8"));
      }
      if (v.flag("--cts")) {
        if (fragments.size() < 2) throw std::invalid_argument("--cts requires at least two --frag options");
        cts = charge_transfer_spectrum(w, data, fragments);
        r.report += "\n" + cts->report;
        artifact(r, "IFCTdata.txt", cts->ifct_data);
        artifact(r, "IFCTmajor.txt", cts->ifct_major);
        for (const auto& [name, text] : cts->files) artifact(r, name, text);
      }
      if (v.flag("--transcharge")) {
        transcharge = mulliken_transition_charges(w, data, state);
        r.report += "\n" + transcharge->report;
        if (transcharge->open_shell) {
          artifact(r, "atmtrchga.chg", transcharge->alpha_file);
          artifact(r, "atmtrchgb.chg", transcharge->beta_file);
        } else {
          artifact(r, "atmtrchg.chg", transcharge->alpha_file);
        }
      }
      if (v.flag("--major-transitions")) {
        major = major_mo_transitions(w, data, v.real("--major-threshold"));
        r.report += "\n" + major->report;
        std::string out = v.text("--major-out");
        if (out.empty()) out = std::filesystem::path(path).filename().stem().string() + "_exc.txt";
        artifact(r, out, major->file_text);
      }
      if (v.flag("--lambda")) {
        lambda = lambda_index(w, data, state, v.real("--lambda-threshold"));
        r.report += "\n" + lambda->report;
        artifact(r, v.text("--lambda-out"), lambda->file_text);
      }
      if (v.flag("--ghost-hunter")) {
        ghost = ghost_hunter_index(w, data, state, v.integer("--ghost-grid-quality"), v.real("--ghost-aug3d"),
                                   v.real("--ghost-cross-threshold"), resolve_nthreads(v.integer("--ghost-nthreads")),
                                   v.flag("--ghost-cubes"));
        r.report += "\n" + ghost->report;
        artifact(r, v.text("--ghost-out"), ghost->report);
        for (const auto& [name, text] : ghost->cubes) artifact(r, name, text);
      }
      if (v.flag("--hole-electron")) {
        std::vector<std::string> grids;
        if (v.text("--he-cubes") == "all") {
          for (const auto& name : hole_electron_grid_names())
            if (v.flag("--he-magnetic") || name.rfind("magdip", 0) != 0) grids.push_back(name);
        } else {
          std::istringstream list(v.text("--he-cubes"));
          for (std::string name; std::getline(list, name, ',');) grids.push_back(name);
        }
        HoleElectronOptions o;
        o.grid_quality = v.integer("--ghost-grid-quality");
        o.aug3d = v.real("--ghost-aug3d");
        o.cross_threshold = v.real("--ghost-cross-threshold");
        o.nthreads = resolve_nthreads(v.integer("--ghost-nthreads"));
        o.magnetic = v.flag("--he-magnetic");
        o.coulomb = v.flag("--he-coulomb");
        const auto& known = hole_electron_grid_names();
        for (const auto& name : grids) {
          if (std::find(known.begin(), known.end(), name) == known.end()) {
            std::string all;
            for (const auto& k : known) all += " " + k;
            throw std::invalid_argument("--he-cubes: unknown grid '" + name + "'; known:" + all);
          }
          if (name.rfind("magdip", 0) == 0) o.magnetic = true;
        }
        he = hole_electron_analysis(w, data, state, o);
        r.report += "\n" + he->report;
        artifact(r, v.text("--he-out"), he->report);
        for (const auto& name : grids) artifact(r, hole_electron_cube_name(name), cube_text(w, he->grid, he->values(name)));
      }
      if (v.flag("--he-mo")) {
        he_mo = hole_electron_orbitals(w, data, state, v.real("--he-threshold"));
        r.report += "\n" + he_mo->report;
      }
      if (v.flag("--he-basis")) {
        he_basis = hole_electron_basis(w, data, state, v.real("--he-threshold"));
        r.report += "\n" + he_basis->report;
      }
      if (v.has("--he-atoms")) {
        const auto composition = v.text("--he-atoms") == "mulliken"
                                     ? hole_electron_mulliken(w, data, state)
                                     : hole_electron_hirshfeld(w, data, state, resolve_nthreads(v.integer("--ghost-nthreads")));
        he_atoms = hole_electron_atoms(w, composition, fragments);
        r.report += "\n" + he_atoms->report;
        artifact(r, "he_atm.txt", he_atoms->atom_text);
        artifact(r, "he_atmnoh.txt", he_atoms->heavy_atom_text);
        if (!fragments.empty()) artifact(r, "he_frag.txt", he_atoms->fragment_text);
      }
      if (v.flag("--density-polarization")) {
        std::vector<PointCharge> charges;
        for (const auto& text : v.all("--charge")) charges.push_back(point_charge_arg(text));
        if (charges.empty()) throw std::invalid_argument("--density-polarization requires at least one --charge");
        const GridSpec grid = grid_fixed_spacing(w, 5, {v.real("--polar-spacing")}, v.real("--polar-aug3d"));
        polar = density_polarization(w, data, charges, grid, v.integer("--polar-state"),
                                     resolve_nthreads(v.integer("--polar-nthreads")), v.flag("--polar-cubes"));
        r.report += "\n" + polar->report;
        artifact(r, v.text("--polar-out"), polar->report);
        for (const auto& [name, text] : polar->cubes) artifact(r, name, text);
      }
    }

    auto payload = [&](bool strict) {
      auto num = [&](double x) { return strict ? strict_number(x) : legacy_number(x); };
      const char* program = excitation_program_name(data.program);
      std::string s = "{\"program\":" + json_quote(program) + ",\"nstates\":" +
                      std::to_string(data.states.size()) + ",\"states\":[";
      for (std::size_t i = 0; i < data.states.size(); ++i) {
        if (i) s += ",";
        const auto& st = data.states[i];
        s += "{\"index\":" + std::to_string(st.index) + ",\"multiplicity\":" +
             std::to_string(st.multiplicity) + ",\"energy_ev\":" + num(st.energy_ev) +
             ",\"energy_hartree\":" + num(st.energy_hartree) + ",\"wavelength_nm\":" +
             num(st.wavelength_nm) + ",\"oscillator_strength\":" + num(st.oscillator_strength) +
             ",\"label\":" + json_quote(st.label) + ",\"electric_dipole\":[" +
             num(st.electric_dipole[0]) + "," + num(st.electric_dipole[1]) + "," +
             num(st.electric_dipole[2]) + "],\"transitions\":[";
        for (std::size_t k = 0; k < st.transitions.size(); ++k) {
          if (k) s += ",";
          const auto& t = st.transitions[k];
          s += "{\"left\":" + std::to_string(t.left) + ",\"right\":" + std::to_string(t.right) +
               ",\"coefficient\":" + num(t.coefficient) + ",\"direction\":" +
               json_quote(t.direction == ExcitationDirection::Forward ? "forward" : "backward") +
               ",\"left_spin\":" + std::to_string(static_cast<int>(t.left_spin)) +
               ",\"right_spin\":" + std::to_string(static_cast<int>(t.right_spin)) + "}";
        }
        s += "]}";
      }
      s += "]";
      if (tdm || nto || delta_r || dipole || ifct || cts || transcharge || major || lambda || ghost || polar || moments ||
          natural || dissymmetry || he || he_mo || he_basis || he_atoms || tmat || ct) {
        s += ",\"analysis\":{\"state\":" + std::to_string(v.integer("--state"));
        if (tdm) {
          s += ",\"tdm_type\":" + std::to_string(v.integer("--tdm-type")) +
               ",\"tdm_alpha\":" + render_util::mat_json(tdm->alpha, strict);
          if (tdm->beta.size()) s += ",\"tdm_beta\":" + render_util::mat_json(tdm->beta, strict);
        }
        if (nto) {
          s += ",\"nto_occupied_alpha\":" + render_util::values_json(nto->occupied_eigenvalues_alpha, strict) +
               ",\"nto_pairs_alpha\":" + render_util::values_json(nto->pair_eigenvalues_alpha, strict);
          if (nto->pair_eigenvalues_beta.size())
            s += ",\"nto_occupied_beta\":" + render_util::values_json(nto->occupied_eigenvalues_beta, strict) +
                 ",\"nto_pairs_beta\":" + render_util::values_json(nto->pair_eigenvalues_beta, strict);
        }
        if (moments) {
          s += std::string(",\"state_dipoles\":{\"type\":") + (moments->magnetic ? "\"magnetic\"" : "\"electric\"") + ",\"moment\":[";
          for (std::size_t k = 0; k < 3; ++k) s += (k ? "," : "") + render_util::mat_json(moments->moment[k], strict);
          s += "],\"nuclear\":[" + num(moments->nuclear[0]) + "," + num(moments->nuclear[1]) + "," + num(moments->nuclear[2]) + "]}";
        }
        if (natural)
          s += ",\"natural_occupations\":" +
               render_util::values_json(Eigen::Map<const Eigen::VectorXd>(natural->occ.data(), static_cast<Eigen::Index>(natural->occ.size())), strict);
        if (dissymmetry) {
          s += ",\"dissymmetry\":[";
          for (std::size_t i = 0; i < dissymmetry->states.size(); ++i) {
            const auto& d = dissymmetry->states[i];
            auto vec = [&](const std::array<double, 3>& x) { return "[" + num(x[0]) + "," + num(x[1]) + "," + num(x[2]) + "]"; };
            s += std::string(i ? "," : "") + "{\"wavelength_nm\":" + num(d.wavelength_nm) + ",\"electric\":" + vec(d.electric) + ",\"magnetic\":" + vec(d.magnetic) +
                 ",\"angle\":" + num(d.angle_degree) + ",\"rotatory_strength\":" + num(d.rotatory_strength) + ",\"dipole_strength\":" + num(d.dipole_strength) +
                 ",\"g\":" + num(d.g) + "}";
          }
          s += "]";
        }
        if (delta_r) {
          s += ",\"delta_r\":{\"value_bohr\":" + num(delta_r->value_bohr) +
               ",\"value_angstrom\":" + num(delta_r->value_angstrom) +
               ",\"coefficient_sum_squares\":" + num(delta_r->coefficient_sum_squares) +
               ",\"contributions\":[";
          for (std::size_t i = 0; i < delta_r->contributions.size(); ++i) {
            if (i) s += ",";
            const auto& c = delta_r->contributions[i];
            s += "{\"pair\":" + std::to_string(c.pair) + ",\"left\":" + std::to_string(c.left) +
                 ",\"right\":" + std::to_string(c.right) +
                 ",\"left_spin\":" + std::to_string(static_cast<int>(c.left_spin)) +
                 ",\"right_spin\":" + std::to_string(static_cast<int>(c.right_spin)) +
                 ",\"coefficient\":" + num(c.coefficient) +
                 ",\"distance_bohr\":" + num(c.distance_bohr) + ",\"value_bohr\":" + num(c.value_bohr) +
                 ",\"value_angstrom\":" + num(c.value_angstrom) + "}";
          }
          s += "]}";
        }
        if (dipole) {
          s += ",\"dipole\":{\"total\":[" + num(dipole->total[0]) + "," + num(dipole->total[1]) + "," +
               num(dipole->total[2]) + "],\"norm\":" + num(dipole->norm) +
               ",\"oscillator_strength\":" + num(dipole->oscillator_strength) +
               ",\"basis_contribution\":" + render_util::mat_json(dipole->basis_contribution, strict) +
               ",\"atom_contribution\":" + render_util::mat_json(dipole->atom_contribution, strict) +
               ",\"atom_matrices\":[";
          for (int k = 0; k < 3; ++k) {
            if (k) s += ",";
            s += render_util::mat_json(dipole->atom_matrices[static_cast<std::size_t>(k)], strict);
          }
          s += "],\"atom_total_matrix\":" + render_util::mat_json(dipole->atom_total_matrix, strict) +
               ",\"orbital_pairs\":[";
          for (std::size_t i = 0; i < dipole->orbital_pairs.size(); ++i) {
            if (i) s += ",";
            const auto& d = dipole->orbital_pairs[i];
            s += "{\"pair\":" + std::to_string(d.pair) + ",\"left\":" + std::to_string(d.left) +
                 ",\"right\":" + std::to_string(d.right) +
                 ",\"left_spin\":" + std::to_string(static_cast<int>(d.left_spin)) +
                 ",\"right_spin\":" + std::to_string(static_cast<int>(d.right_spin)) +
                 ",\"coefficient\":" + num(d.coefficient) +
                 ",\"dipole\":[" + num(d.dipole[0]) + "," + num(d.dipole[1]) + "," + num(d.dipole[2]) +
                 "],\"norm\":" + num(d.norm) + "}";
          }
          s += "]}";
        }
        auto ifct_json = [&](const IfctResult& x) {
          std::string j = "{\"fragment_hole\":" + render_util::values_json(x.fragment_hole, strict) +
                          ",\"fragment_electron\":" + render_util::values_json(x.fragment_electron, strict) +
                          ",\"ct_matrix\":" + render_util::mat_json(x.ct_matrix, strict) +
                          ",\"population_variation\":" + render_util::values_json(x.population_variation, strict) +
                          ",\"intrinsic_ct\":" + num(x.intrinsic_ct) + ",\"intrinsic_le\":" + num(x.intrinsic_le);
          if (x.apparent_ct) j += ",\"apparent_ct\":" + num(*x.apparent_ct);
          if (x.apparent_le) j += ",\"apparent_le\":" + num(*x.apparent_le);
          j += ",\"atom_ct_matrix\":" + render_util::mat_json(x.atom_ct_matrix, strict) + "}";
          return j;
        };
        if (ifct) s += ",\"ifct\":" + ifct_json(*ifct);
        if (cts) {
          s += ",\"cts\":{\"states\":[";
          for (std::size_t i = 0; i < cts->states.size(); ++i) {
            if (i) s += ",";
            s += ifct_json(cts->states[i]);
          }
          s += "],\"ifct_data\":" + json_quote(cts->ifct_data) + ",\"ifct_major\":" + json_quote(cts->ifct_major) + "}";
        }
        if (transcharge) {
          s += ",\"transcharge\":{\"open_shell\":" + std::string(transcharge->open_shell ? "true" : "false") +
               ",\"alpha\":" + render_util::values_json(transcharge->alpha, strict);
          if (transcharge->open_shell) s += ",\"beta\":" + render_util::values_json(transcharge->beta, strict);
          s += ",\"report\":" + json_quote(transcharge->report) + "}";
        }
        if (major) {
          s += ",\"major_transitions\":{\"threshold_percent\":" + num(major->threshold_percent) + ",\"states\":[";
          for (std::size_t i = 0; i < major->states.size(); ++i) {
            if (i) s += ",";
            s += "[";
            for (std::size_t j = 0; j < major->states[i].size(); ++j) {
              if (j) s += ",";
              const auto& m = major->states[i][j];
              s += "{\"pair\":" + std::to_string(m.pair) + ",\"left\":" + std::to_string(m.left) +
                    ",\"right\":" + std::to_string(m.right) +
                    ",\"left_spin\":" + std::to_string(static_cast<int>(m.left_spin)) +
                    ",\"right_spin\":" + std::to_string(static_cast<int>(m.right_spin)) +
                    ",\"coefficient\":" + num(m.coefficient) +
                   ",\"contribution_percent\":" + num(m.contribution_percent) + ",\"direction\":" +
                   json_quote(m.direction == ExcitationDirection::Forward ? "forward" : "backward") + "}";
            }
            s += "]";
          }
          s += "],\"report\":" + json_quote(major->report) + ",\"file_text\":" + json_quote(major->file_text) + "}";
        }
        if (lambda) {
          s += ",\"lambda\":{\"value\":" + num(lambda->value) +
               ",\"coefficient_sum_squares\":" + num(lambda->coefficient_sum_squares) +
               ",\"threshold\":" + num(lambda->threshold) + ",\"contributions\":[";
          for (std::size_t i = 0; i < lambda->contributions.size(); ++i) {
            if (i) s += ",";
            const auto& c = lambda->contributions[i];
            s += "{\"pair\":" + std::to_string(c.pair) + ",\"left\":" + std::to_string(c.left) +
                 ",\"right\":" + std::to_string(c.right) +
                 ",\"left_spin\":" + std::to_string(static_cast<int>(c.left_spin)) +
                 ",\"right_spin\":" + std::to_string(static_cast<int>(c.right_spin)) +
                 ",\"coefficient\":" + num(c.coefficient) +
                 ",\"overlap\":" + num(c.overlap) + ",\"contribution\":" + num(c.contribution) + "}";
          }
          s += "],\"report\":" + json_quote(lambda->report) + ",\"file_text\":" + json_quote(lambda->file_text) + "}";
        }
        if (ghost) {
          s += ",\"ghost_hunter\":{\"hole_integral\":" + num(ghost->hole_integral) +
               ",\"electron_integral\":" + num(ghost->electron_integral) +
               ",\"transition_integral\":" + num(ghost->transition_integral) +
               ",\"sm_index\":" + num(ghost->sm_index) + ",\"sr_index\":" + num(ghost->sr_index) +
               ",\"distance_bohr\":" + num(ghost->distance_bohr) +
               ",\"distance_angstrom\":" + num(ghost->distance_angstrom) +
               ",\"ghost_index_ev\":" + num(ghost->ghost_index_ev) +
               ",\"ghost_first_ev\":" + num(ghost->ghost_first_ev) +
               ",\"ghost_second_ev\":" + num(ghost->ghost_second_ev) +
               ",\"excitation_energy_ev\":" + num(ghost->excitation_energy_ev) +
               ",\"probable_ghost\":" + std::string(ghost->probable_ghost ? "true" : "false") +
               ",\"grid\":{\"nx\":" + std::to_string(ghost->grid.nx) + ",\"ny\":" + std::to_string(ghost->grid.ny) +
               ",\"nz\":" + std::to_string(ghost->grid.nz) + "},\"report\":" + json_quote(ghost->report) + "}";
        }
        if (he) {
          auto vec = [&](const auto& x) { return "[" + num(x[0]) + "," + num(x[1]) + "," + num(x[2]) + "]"; };
          s += ",\"hole_electron\":{\"hole_integral\":" + num(he->hole_integral) + ",\"electron_integral\":" + num(he->electron_integral) +
               ",\"transition_integral\":" + num(he->transition_integral) + ",\"transition_dipole\":" + vec(he->transition_dipole);
          if (he->magnetic_density.size()) s += ",\"transition_magnetic_dipole\":" + vec(he->transition_magnetic_dipole);
          s += ",\"sm_index\":" + num(he->sm_index) + ",\"sr_index\":" + num(he->sr_index) + ",\"hole_centroid_bohr\":" +
               vec(he->hole_centroid_bohr) + ",\"electron_centroid_bohr\":" + vec(he->electron_centroid_bohr) + ",\"distance_bohr\":" +
               num(he->distance_bohr) + ",\"dipole_variation\":" + vec(he->dipole_variation) + ",\"hole_rmsd_bohr\":" + vec(he->hole_rmsd_bohr) +
               ",\"electron_rmsd_bohr\":" + vec(he->electron_rmsd_bohr) + ",\"h_bohr\":" + vec(he->h_bohr) + ",\"h_ct_bohr\":" +
               num(he->h_ct_bohr) + ",\"h_index_bohr\":" + num(he->h_index_bohr) + ",\"t_index_bohr\":" + num(he->t_index_bohr) +
               ",\"hdi\":" + num(he->hdi) + ",\"edi\":" + num(he->edi) + ",\"ghost_index_ev\":" + num(he->ghost_index_ev);
          if (he->coulomb_hartree) s += ",\"coulomb_hartree\":" + num(*he->coulomb_hartree);
          s += "}";
        }
        if (tmat)
          s += ",\"transition_matrix\":{\"atoms\":" + render_util::mat_json(tmat->atoms, strict) + ",\"map\":" +
               render_util::mat_json(tmat->map, strict) + ",\"normalization\":" + num(tmat->normalization) + "}";
        if (ct) {
          auto part = [&](const DensityPart& x) {
            auto vec = [&](const Vec3& y) { return "[" + num(y[0]) + "," + num(y[1]) + "," + num(y[2]) + "]"; };
            return "{\"integral\":" + num(x.integral) + ",\"centroid_bohr\":" + vec(x.centroid_bohr) + ",\"rmsd_bohr\":" + vec(x.rmsd_bohr) + "}";
          };
          s += ",\"ct\":{\"positive\":" + part(ct->positive) + ",\"negative\":" + part(ct->negative) + ",\"distance_bohr\":" +
               num(ct->distance_bohr) + ",\"h_ct_bohr\":" + num(ct->h_ct_bohr) + ",\"h_index_bohr\":" + num(ct->h_index_bohr) +
               ",\"t_index_bohr\":" + num(ct->t_index_bohr) + ",\"delta_sigma_bohr\":" + num(ct->delta_sigma_bohr) + ",\"overlap\":" +
               num(ct->overlap) + "}";
        }
        for (const auto& [name, c] : {std::pair{"he_mo", &he_mo}, std::pair{"he_basis", &he_basis}})
          if (*c)
            s += std::string(",\"") + name + "\":{\"hole\":" + render_util::values_json((*c)->hole, strict) + ",\"electron\":" +
                 render_util::values_json((*c)->electron, strict) + ",\"hole_sum\":" + num((*c)->hole_sum) + ",\"electron_sum\":" +
                 num((*c)->electron_sum) + "}";
        if (he_atoms) {
          s += ",\"he_atoms\":{\"atoms\":" + render_util::mat_json(he_atoms->atoms, strict);
          if (he_atoms->fragments.size()) s += ",\"fragments\":" + render_util::mat_json(he_atoms->fragments, strict);
          s += "}";
        }
        if (polar) {
          s += ",\"density_polarization\":{\"selected_state\":" + std::to_string(polar->selected_state) +
               ",\"total_e2_hartree\":" + num(polar->total_e2_hartree) +
               ",\"total_e2_ev\":" + num(polar->total_e2_ev) +
               ",\"total_e2_kj_mol\":" + num(polar->total_e2_kj_mol) +
               ",\"integral\":" + num(polar->integral) +
               ",\"amount_electrons\":" + num(polar->amount_electrons) +
               ",\"grid\":{\"nx\":" + std::to_string(polar->grid.nx) +
               ",\"ny\":" + std::to_string(polar->grid.ny) +
               ",\"nz\":" + std::to_string(polar->grid.nz) + "},\"charges\":[";
          for (std::size_t i = 0; i < polar->charges.size(); ++i) {
            if (i) s += ",";
            const auto& q = polar->charges[i];
            s += "{\"xyz_bohr\":[" + num(q.xyz_bohr[0]) + "," + num(q.xyz_bohr[1]) + "," +
                 num(q.xyz_bohr[2]) + "],\"value\":" + num(q.value) + "}";
          }
          s += "],\"states\":[";
          for (std::size_t i = 0; i < polar->states.size(); ++i) {
            if (i) s += ",";
            const auto& c = polar->states[i];
            s += "{\"state_index\":" + std::to_string(c.state_index) +
                 ",\"energy_hartree\":" + num(c.energy_hartree) +
                 ",\"integral\":" + num(c.integral) + ",\"c_k\":" + num(c.c_k) +
                 ",\"e2_hartree\":" + num(c.e2_hartree) +
                 ",\"e2_kj_mol\":" + num(c.e2_kj_mol) + "}";
          }
          s += "],\"sorted_states\":[";
          for (std::size_t i = 0; i < polar->sorted_states.size(); ++i) {
            if (i) s += ",";
            s += std::to_string(polar->sorted_states[i]);
          }
          s += "],\"report\":" + json_quote(polar->report) + "}";
        }
        s += "}";
      }
      return s + "}";
    };
    r.value.legacy_json = payload(false) + "\n";
    r.value.result_json = payload(true);
  });
}

Result<Batch5CommandResult> run_spectrum(const std::string& path, const ArgValues& v) {
  Result<Batch5CommandResult> r;
  r.meta = command_util::make_meta("spectrum", path);
  return command_util::guarded(r, [&] {
    const SpectrumType type = spectrum_type_from_string(v.text("--type"));
    const int rotatory_form = v.text("--rotatory-form") == "length" ? 1 : 2;
    SpectrumData data = read_spectrum(path, type, rotatory_form, v.integer("--roa-type"),
                                      v.integer("--incident-frequency"));
    SpectrumOptions options = default_spectrum_options(type);
    if (!v.text("--broadening").empty())
      options.broadening = broadening_function_from_string(v.text("--broadening"));
    if (!v.text("--unit").empty()) options.unit = spectrum_unit_from_string(v.text("--unit"));
    if (type == SpectrumType::UVVis && options.unit == SpectrumUnit::ThousandWavenumber && v.text("--scale").empty())
      options.scale = 1.0 / 4.32e-6;
    if (!v.text("--scale").empty()) options.scale = v.real("--scale");
    const auto set_fwhm = [&](SpectrumData& spectrum) {
      if (v.text("--fwhm").empty()) return;
      const double fwhm = v.real("--fwhm");
      if (fwhm <= 0.0) throw std::invalid_argument("--fwhm must be positive");
      for (auto& line : spectrum.lines) line.fwhm = fwhm;
    };
    set_fwhm(data);
    options.gaussian_weight = v.real("--gaussian-weight");
    options.shift = v.real("--shift");
    options.npoints = v.integer("--points");
    options.uv_direction = v.integer("--uv-direction");
    const auto uv_vector = parse_list(v.text("--uv-vector"));
    if (uv_vector.size() != 3) throw std::invalid_argument("--uv-vector needs x,y,z");
    options.uv_vector = {uv_vector[0], uv_vector[1], uv_vector[2]};
    options.individual_contributions = v.flag("--contributions");
    options.contribution_threshold = v.real("--contribution-threshold");
    options.nmr_element = v.text("--element");
    const std::string shift_mode = v.text("--shift-mode");
    options.nmr_shift_mode = shift_mode == "reference" ? 1 : shift_mode == "scaling" ? 2 : 0;
    options.nmr_reference = v.real("--reference");
    options.nmr_slope = v.real("--slope");
    options.nmr_intercept = v.real("--intercept");
    options.nmr_degeneracy = v.real("--degeneracy");
    options.normalize_mix_weights = !v.flag("--no-normalize-mix");
    if (v.has("--xlow") != v.has("--xhigh"))
      throw std::invalid_argument("--xlow and --xhigh must be provided together");
    if (v.has("--xlow")) {
      options.auto_range = false;
      options.xlow = v.real("--xlow");
      options.xhigh = v.real("--xhigh");
    }
    std::vector<SpectrumData> systems{data};
    std::vector<double> weights{v.real("--weight")};
    for (const auto& item : v.all("--mix")) {
      const auto eq = item.find('=');
      if (eq == std::string::npos) throw std::invalid_argument("--mix needs path=weight");
      const std::string mix_path = item.substr(0, eq);
      const double weight = std::strtod(item.c_str() + eq + 1, nullptr);
      if (mix_path.empty() || !std::isfinite(weight)) throw std::invalid_argument("invalid --mix entry: " + item);
      SpectrumData extra = read_spectrum(mix_path, type, rotatory_form, v.integer("--roa-type"),
                                         v.integer("--incident-frequency"));
      set_fwhm(extra);
      systems.push_back(std::move(extra));
      weights.push_back(weight);
    }
    std::optional<MixedSpectrumResult> mixed;
    SpectrumResult result;
    if (systems.size() > 1) {
      mixed = compute_mixed_spectrum(systems, weights, options);
      result = mixed->total;
      artifact(r, v.text("--curve-all-out"), mixed->curve_all_text);
    } else {
      result = compute_spectrum(data, options);
    }
    r.report = result.report;
    if (mixed) r.report += "Mixed systems: " + std::to_string(systems.size()) + "\n";
    artifact(r, v.text("--curve-out"), result.curve_text);
    artifact(r, v.text("--line-out"), result.line_text);
    artifact(r, v.text("--transition-out"), result.transition_text);
    if (options.individual_contributions) artifact(r, v.text("--contribution-out"), result.contribution_text);

    auto payload = [&](bool strict) {
      auto num = [&](double x) { return strict ? strict_number(x) : legacy_number(x); };
      const char* program = data.program == SpectrumProgram::Gaussian ? "gaussian"
                               : data.program == SpectrumProgram::Orca    ? "orca"
                               : data.program == SpectrumProgram::Bdf     ? "bdf"
                               : data.program == SpectrumProgram::Cp2k    ? "cp2k"
                                                                            : "plain_text";
      const char* type_name = type == SpectrumType::IR      ? "ir"
                              : type == SpectrumType::Raman ? "raman"
                              : type == SpectrumType::UVVis ? "uv-vis"
                              : type == SpectrumType::ECD   ? "ecd"
                              : type == SpectrumType::VCD   ? "vcd"
                                                              : type == SpectrumType::ROA ? "roa" : "nmr";
      const char* broadening = options.broadening == BroadeningFunction::Lorentzian ? "lorentzian"
                             : options.broadening == BroadeningFunction::Gaussian  ? "gaussian"
                                                                                  : "pseudo-voigt";
      const char* unit = options.unit == SpectrumUnit::Wavenumber        ? "cm-1"
                         : options.unit == SpectrumUnit::Ev             ? "ev"
                         : options.unit == SpectrumUnit::Nm             ? "nm"
                          : options.unit == SpectrumUnit::Ppm            ? "ppm"
                                                                         : "1000cm-1";
      std::string s = "{\"type\":" + json_quote(type_name) + ",\"program\":" + json_quote(program) +
                      ",\"nlines\":" + std::to_string(result.data.lines.size()) + ",\"lines\":[";
      for (std::size_t i = 0; i < result.data.lines.size(); ++i) {
        if (i) s += ",";
        const auto& line = result.data.lines[i];
        s += "{\"index\":" + std::to_string(line.index) + ",\"position\":" + num(line.position) +
             ",\"strength\":" + num(line.strength) + ",\"fwhm\":" + num(line.fwhm);
        if (!line.label.empty()) s += ",\"label\":" + json_quote(line.label);
        if (line.atom_index != 0) s += ",\"atom_index\":" + std::to_string(line.atom_index);
        if (line.atom_indices.size() > 1) {
          s += ",\"atom_indices\":[";
          for (std::size_t j = 0; j < line.atom_indices.size(); ++j) {
            if (j) s += ",";
            s += std::to_string(line.atom_indices[j]);
          }
          s += "]";
        }
        if (line.has_transition_dipole && (strict || options.uv_direction != 0)) {
          s += ",\"transition_dipole\":[" + num(line.transition_dipole[0]) + "," +
               num(line.transition_dipole[1]) + "," + num(line.transition_dipole[2]) + "]";
        }
        s += "}";
      }
      s += "],\"options\":{\"broadening\":" + json_quote(broadening) + ",\"gaussian_weight\":" +
           num(options.gaussian_weight) + ",\"scale\":" + num(options.scale) + ",\"shift\":" +
           num(options.shift) + ",\"points\":" + std::to_string(options.npoints) + ",\"unit\":" +
            json_quote(unit);
      if (options.uv_direction != 0) {
        s += ",\"uv_direction\":" + std::to_string(options.uv_direction) + ",\"uv_vector\":[" +
             num(options.uv_vector[0]) + "," + num(options.uv_vector[1]) + "," + num(options.uv_vector[2]) + "]";
      }
      if (options.individual_contributions)
        s += ",\"contribution_threshold\":" + num(options.contribution_threshold);
      if (type == SpectrumType::NMR) {
        s += ",\"element\":" + json_quote(options.nmr_element) + ",\"shift_mode\":" +
             json_quote(shift_mode) + ",\"reference\":" + num(options.nmr_reference) + ",\"slope\":" +
             num(options.nmr_slope) + ",\"intercept\":" + num(options.nmr_intercept) + ",\"degeneracy\":" +
             num(options.nmr_degeneracy);
      }
      s += "},\"x\":" + render_util::values_json(result.x, strict) +
           ",\"y\":" + render_util::values_json(result.y, strict) +
           ",\"line_x\":" + render_util::values_json(result.line_x, strict) +
           ",\"line_y\":" + render_util::values_json(result.line_y, strict) +
            ",\"report\":" + json_quote(r.report);
      if (options.individual_contributions) {
        s += ",\"contributions\":" + render_util::mat_json(result.contributions, strict) +
             ",\"contribution_indices\":[";
        for (std::size_t i = 0; i < result.contribution_indices.size(); ++i) {
          if (i) s += ",";
          s += std::to_string(result.contribution_indices[i]);
        }
        s += "],\"contribution_text\":" + json_quote(result.contribution_text);
      }
      if (mixed) {
        s += ",\"nsystems\":" + std::to_string(systems.size()) + ",\"weights\":[";
        for (std::size_t i = 0; i < weights.size(); ++i) {
          if (i) s += ",";
          s += num(weights[i]);
        }
        s += "],\"legends\":[";
        for (std::size_t i = 0; i < mixed->legends.size(); ++i) {
          if (i) s += ",";
          s += json_quote(mixed->legends[i]);
        }
        s += "],\"curves\":[";
        for (std::size_t i = 0; i < mixed->curves.size(); ++i) {
          if (i) s += ",";
          s += render_util::values_json(mixed->curves[i], strict);
        }
        s += "],\"curve_all_text\":" + json_quote(mixed->curve_all_text);
      }
      s += "}";
      return s;
    };
    r.value.legacy_json = payload(false) + "\n";
    r.value.result_json = payload(true);
  });
}

Result<Batch5CommandResult> run_aigm(const std::string& path, const ArgValues& v) {
  Result<Batch5CommandResult> r;
  r.meta = command_util::make_meta("aigm", path);
  return command_util::guarded(r, [&] {
    AigmOptions o;
    o.type = v.integer("--type");
    o.nthreads = resolve_nthreads(v.integer("--nthreads"));
    if (v.has("--frames")) {
      const auto f = parse_list(v.text("--frames"));
      if (f.size() != 2) throw std::invalid_argument("--frames needs first,last");
      o.first = static_cast<int>(f[0]);
      o.last = static_cast<int>(f[1]);
    }
    if (v.has("--vdwscl")) o.vdw_scale = v.real("--vdwscl");
    const auto frames = read_xyz_frames(path);
    const int nat = static_cast<int>(frames.front().size());
    for (const auto& f : v.all("--frag")) {
      std::vector<int> atoms;
      if (f.find('c') != std::string::npos) {
        for (int i = 1; i <= nat; ++i) {
          bool used = false;
          for (const auto& prev : o.fragments) used = used || std::find(prev.begin(), prev.end(), i) != prev.end();
          if (!used) atoms.push_back(i);
        }
        r.report += strf("%5d atoms have been selected as fragment%3d\n", static_cast<int>(atoms.size()),
                         static_cast<int>(o.fragments.size() + 1));
      } else atoms = fragment_arg(f);
      o.fragments.push_back(atoms);
    }
    const AigmResult value = aigm(frames, anci_grid(frames.front(), v.integer("--grid-quality")), o);
    r.report += value.report;
    const GridSpec& g = value.grid;
    if (g.vectors) r.report += grid_setup_text(g);
    else r.report += strf(" Grid spacing in X,Y,Z is%s%s%s Bohr\n", detail::fmt_F(g.dx, 12, 6).c_str(),
                          detail::fmt_F(g.dy, 12, 6).c_str(), detail::fmt_F(g.dz, 12, 6).c_str());
    if (v.flag("--scatter")) artifact(r, "output.txt", aigm_scatter_text(value));
    if (v.flag("--cubes")) {
      artifact(r, "avgdg_inter.cub", aigm_cube_text(value, "avgdg_inter"));
      artifact(r, "avgsl2r.cub", aigm_cube_text(value, "avgsl2r"));
    }
    if (v.flag("--avgrdg")) artifact(r, "avgRDG.cub", aigm_cube_text(value, "avgRDG"));
    if (v.flag("--tfi")) artifact(r, "thermflu.cub", aigm_tfi_cube_text(frames, value, o.nthreads));
    if (v.flag("--std")) {
      const auto two = aigm_std_cube_texts(frames, value, o.nthreads);
      artifact(r, "stddg_inter.cub", two.first);
      artifact(r, "TFI_amIGM.cub", two.second);
    }
    r.value.legacy_wrapped = true;
    r.value.result_json = "{\"grid\":{\"origin_bohr\":" + render_util::vec3_json(g.org) + ",\"spacing_bohr\":[" +
                          strict_number(g.dx) + "," + strict_number(g.dy) + "," + strict_number(g.dz) +
                          "],\"n\":[" + std::to_string(g.nx) + "," + std::to_string(g.ny) + "," + std::to_string(g.nz) + "]}}";
  });
}

Result<Batch5CommandResult> run_anci(const std::string& path, const ArgValues& v) {
  Result<Batch5CommandResult> r;
  r.meta = command_util::make_meta("anci", path);
  return command_util::guarded(r, [&] {
    const int nthreads = resolve_nthreads(v.integer("--nthreads"));
    int first = 1, last = 0;
    if (v.has("--frames")) {
      const auto f = parse_list(v.text("--frames"));
      if (f.size() != 2) throw std::invalid_argument("--frames needs first,last");
      first = static_cast<int>(f[0]);
      last = static_cast<int>(f[1]);
    }
    const auto frames = read_xyz_frames(path);
    if (last == 0) last = static_cast<int>(frames.size());
    const AnciResult value = anci(frames, anci_grid(frames.front(), v.integer("--grid-quality")), first, last, nthreads);
    const GridSpec& g = value.grid;
    r.report = strf(" Selected%8d frames, frames from%8d to%8d will be processed\n", last - first + 1, first, last);
    if (g.vectors) r.report += grid_setup_text(g);
    else r.report += strf(" Grid spacing in X,Y,Z is%s%s%s Bohr\n", detail::fmt_F(g.dx, 12, 6).c_str(),
                          detail::fmt_F(g.dy, 12, 6).c_str(), detail::fmt_F(g.dz, 12, 6).c_str());
    if (v.flag("--scatter")) artifact(r, "output.txt", anci_scatter_text(value));
    if (v.flag("--cubes")) {
      artifact(r, "avgRDG.cub", anci_cube_text(value, "avgRDG"));
      artifact(r, "avgsl2r.cub", anci_cube_text(value, "avgsl2r"));
    }
    if (v.flag("--tfi")) artifact(r, "thermflu.cub", anci_tfi_cube_text(frames, value, nthreads));
    if (v.flag("--avgdens")) artifact(r, "avgdens.cub", anci_cube_text(value, "avgdens"));
    r.value.legacy_wrapped = true;
    r.value.result_json = "{\"grid\":{\"origin_bohr\":" + render_util::vec3_json(g.org) + ",\"spacing_bohr\":[" +
                          strict_number(g.dx) + "," + strict_number(g.dy) + "," + strict_number(g.dz) +
                          "],\"n\":[" + std::to_string(g.nx) + "," + std::to_string(g.ny) + "," + std::to_string(g.nz) + "]}}";
  });
}

Result<Batch5CommandResult> run_vdwpot(const std::string& path, const ArgValues& v) {
  Result<Batch5CommandResult> r;
  r.meta = command_util::make_meta("vdwpot", path);
  return command_util::guarded(r, [&] {
    const Wavefunction w = read_wavefunction(path);
    const VdwPotentialGrids value = vdw_potential(w, vdw_grid(w, v.integer("--grid-quality")), v.integer("--probe"),
                                                 resolve_nthreads(v.integer("--nthreads")));
    r.report = value.report;
    const GridSpec& g = value.grid;
    if (g.vectors) r.report += grid_setup_text(g);
    else r.report += strf(" Grid spacing in X,Y,Z is%s%s%s Bohr\n", detail::fmt_F(g.dx, 12, 6).c_str(),
                          detail::fmt_F(g.dy, 12, 6).c_str(), detail::fmt_F(g.dz, 12, 6).c_str());
    if (v.flag("--cubes"))
      for (const char* n : {"repul", "disp", "vdW"}) artifact(r, std::string(n) + ".cub", vdw_cube_text(w, value, n));
    r.value.legacy_wrapped = true;
    r.value.result_json = "{\"grid\":{\"origin_bohr\":" + render_util::vec3_json(g.org) + ",\"spacing_bohr\":[" +
                          strict_number(g.dx) + "," + strict_number(g.dy) + "," + strict_number(g.dz) +
                          "],\"n\":[" + std::to_string(g.nx) + "," + std::to_string(g.ny) + "," + std::to_string(g.nz) + "]}}";
  });
}

Result<Batch5CommandResult> run_fuzzy(const std::string& path, const ArgValues& v) {
  Result<Batch5CommandResult> r;
  r.meta = command_util::make_meta("fuzzy", path);
  return command_util::guarded(r, [&] {
    const Wavefunction w = read_wavefunction(path);
    FuzzyOptions o;
    FuncParams par;
    const int task = v.integer("--task");
    const int func = v.has("--func") ? v.integer("--func") : 1;
    const int info = v.has("--info") ? v.integer("--info") : 1;
    const bool to_file = v.flag("--to-file");
    Fragment frag1 = v.has("--frag1") ? fragment_arg(v.text("--frag1")) : Fragment{};
    Fragment frag2 = v.has("--frag2") ? fragment_arg(v.text("--frag2")) : Fragment{};
    Fragment orbs = v.has("--orbitals") ? fragment_arg(v.text("--orbitals")) : Fragment{};
    std::vector<std::vector<int>> rings;
    for (const auto& x : v.all("--ring")) rings.push_back(fragment_arg(x));
    for (const auto& x : v.all("--set")) rings.push_back(fragment_arg(x));
    std::map<int, std::string> free_files;
    if (v.has("--partition")) o.partition = static_cast<Partition>(v.integer("--partition"));
    if (v.has("--pbc-spacing")) o.pbc_spacing = v.real("--pbc-spacing");
    if (v.has("--fom-mayer")) o.fom_mayer_threshold = v.real("--fom-mayer");
    if (v.has("--pbc-partition-spacing")) o.pbc_partition_spacing = v.real("--pbc-partition-spacing");
    if (v.has("--radius")) o.radius_definition = v.integer("--radius");
    if (v.has("--radius-set")) {
      const auto x = parse_list(v.text("--radius-set"));
      if (x.size() != 2) throw std::invalid_argument("--radius-set needs Z,radius");
      o.radius_overrides.push_back({static_cast<int>(x[0]), x[1]});
    }
    if (v.has("--becke-iter")) o.becke_iterations = v.integer("--becke-iter");
    if (v.has("--aom-grid")) o.aom_grid = v.integer("--aom-grid");
    if (v.has("--atoms")) o.atoms = fragment_arg(v.text("--atoms"));
    if (v.has("--flu-ref")) {
      const auto x = parse_list(v.text("--flu-ref"));
      if (x.size() != 3) throw std::invalid_argument("--flu-ref needs Z1,Z2,value");
      o.flu_references.push_back({static_cast<int>(x[0]), static_cast<int>(x[1]), x[2]});
    }
    if (v.has("--orbital")) par.orbital = v.integer("--orbital") - 1;
    set_user_function(par, v);
    for (const auto& x : v.all("--free")) {
      const auto eq = x.find('=');
      if (eq == std::string::npos) throw std::invalid_argument("--free needs Z=path");
      const std::string k = x.substr(0, eq);
      const int z = std::isdigit(static_cast<unsigned char>(k[0])) ? std::stoi(k) : element_index(k);
      free_files[z] = x.substr(eq + 1);
    }
    if (v.has("--atomwfn")) o.atomwfn_dir = v.text("--atomwfn");
    if (v.has("--atmrad")) o.atmrad_dir = v.text("--atmrad");
    if (v.flag("--all-orbitals")) o.all_orbitals = true;
    if (v.flag("--ispecial2")) o.ispecial2 = true;
    if (v.has("--radpot")) o.radpot = v.integer("--radpot");
    if (v.has("--sphpot")) o.sphpot = v.integer("--sphpot");
    if (v.has("--radcut")) o.radcut = v.real("--radcut");
    if (v.flag("--no-auto-grid")) o.auto_grid = false;
    o.nthreads = resolve_nthreads(v.integer("--nthreads"));
    FuzzyResult value;
    switch (task) {
      case 1: value = fuzzy_integrate(w, func, par, o); break;
      case 2: value = fuzzy_multipoles(w, to_file, o); break;
      case 3: value = fuzzy_aom(w, o); break;
      case 33: value = fuzzy_fom(w, frag1, frag2, o); break;
      case 4: value = fuzzy_lidi(w, o); break;
      case 44: value = fuzzy_fragment_lidi(w, frag1, frag2, o); break;
      case 5: value = fuzzy_pdi(w, rings, o); break;
      case 6: value = fuzzy_flu(w, rings, o); break;
      case 7: value = fuzzy_flu_pi(w, orbs, rings, o); break;
      case 8: value = fuzzy_overlap_integrate(w, func, par, o); break;
      case 9: value = fuzzy_clrk(w, o); break;
      case 10: value = fuzzy_plr(w, rings, o); break;
      case 11: value = fuzzy_multicenter_di(w, rings, o); break;
      case 12: value = fuzzy_info_aromaticity(w, info, rings.empty() ? Fragment{} : rings.front(), o); break;
      case 13: value = fuzzy_atomic_volume(w, free_files, o); break;
      case 101: value = fuzzy_hirshfeld_molgrid(w, func, par, o); break;
      case 99: case 102: case 103: case 104: value = fuzzy_information_entropy(w, task, o); break;
      default: throw std::invalid_argument("--task must be 1,2,3,33,4,44,5,6,7,8,9,10,11,12,13,101 or (with --ispecial2) 99,102,103,104");
    }
    r.report = value.report;
    if (!v.flag("--no-files"))
      for (const auto& [name, text] : value.files) artifact(r, name, text);
    auto payload = [&](bool strict) {
      auto num = [&](double x) { return strict ? strict_number(x) : g17(x); };
      std::string s = "{\"task\":" + std::to_string(task) + ",\"scalars\":[";
      for (std::size_t i = 0; i < value.scalars.size(); ++i) s += (i ? "," : "") + num(value.scalars[i]);
      s += "],\"values\":[";
      for (Eigen::Index i = 0; i < value.values.size(); ++i) s += (i ? "," : "") + num(value.values(i));
      s += "],\"files\":[";
      bool first = true;
      for (const auto& [name, text] : value.files) {
        (void)text;
        s += first ? "" : ",";
        s += json_quote(name);
        first = false;
      }
      s += "],\"report\":" + (strict ? json_quote(value.report) : render_util::legacy_quote(value.report)) + "}";
      return s;
    };
    r.value.legacy_json = payload(false) + "\n";
    r.value.result_json = payload(true);
  });
}

Result<Batch5CommandResult> run_export(const std::string& path, const ArgValues& v) {
  Result<Batch5CommandResult> r;
  r.meta = command_util::make_meta("export", path);
  return command_util::guarded(r, [&] {
    const Wavefunction w = read_wavefunction(path);
    const std::string format = v.text("--format"), out = v.text("--out");
    if (format.empty() || out.empty()) throw std::invalid_argument("export needs --format and --out");
    const std::string stem = path_stem(path);
    auto semis = [](const std::string& value) {
      std::vector<std::string> r;
      std::stringstream ss(value);
      for (std::string x; std::getline(ss, x, ';');) r.push_back(x);
      return r;
    };
    auto read_file = [](const std::string& name) {
      std::ifstream in(name);
      if (!in) throw std::invalid_argument("cannot open " + name);
      std::stringstream ss;
      ss << in.rdbuf();
      return ss.str();
    };
    std::string t;
    if (format == "pdb") t = pdb_text(w);
    else if (format == "pqr") t = pqr_text(w);
    else if (format == "pdb-boundary") t = pdb_boundary_text(w);
    else if (format == "xyz") t = xyz_text(w);
    else if (format == "chg") t = chg_text(w);
    else if (format == "cml") t = cml_text(w, v.flag("--bohr"));
    else if (format == "cif") t = cif_text(w);
    else if (format == "gro") t = gro_text(w);
    else if (format == "poscar") t = poscar_text(w, stem);
    else if (format == "wfx") t = wfx_text(w);
    else if (format == "wfn") t = wfn_text(w, true);
    else if (format == "cp2k-overlap") t = cp2k_overlap_text(w);
    else if (format == "molden") t = molden_text(w, v.text("--date"));
    else if (format == "fch") t = fch_text(w);
    else if (format == "mwfn") t = mwfn_text(w, v.has("--mwfn-matrices") ? v.integer("--mwfn-matrices") : 0);
    else if (format == "mkl") t = mkl_text(w, v.flag("--orca"));
    else if (format == "47") {
      std::optional<FockMatrices> f;
      std::string note;
      if (v.text("--fock") == "gen") f = fock_from_orbitals(w, &note);
      else if (!v.text("--fock").empty()) f = load_fock_file(w, v.text("--fock"), &note);
      if (!note.empty()) r.diagnostics.push_back({DiagnosticSeverity::info, "export_note", note});
      t = nbo47_text(w, f);
    } else if (format == "gjf") {
      GjfOptions g;
      g.coord = v.has("--zmat") ? (v.integer("--zmat") == 1 ? 2 : v.integer("--zmat") == 2 ? -2 : 1) : 1;
      g.guess = v.flag("--guess");
      g.out_path = out;
      for (int which = 0; which < 2; ++which) {
        const std::string value = v.text(which == 0 ? "--custom" : "--bq");
        if (value.empty()) continue;
        const auto f = semis(value);
        if (f.size() != 3) throw std::invalid_argument("--custom/--bq need \"charge;multiplicity;atoms\"");
        g.charge = std::stoi(f[0]);
        g.multiplicity = std::stoi(f[1]);
        (which == 0 ? g.atoms : g.real_atoms) = fragment_arg(f[2]);
      }
      g.bq = !v.text("--bq").empty();
      if (!v.text("--template").empty()) g.template_text = read_file(v.text("--template"));
      t = gjf_text(w, g);
    } else if (format == "gamess") t = gamess_text(w, v.flag("--guess"));
    else if (format == "nwchem") t = nwchem_text(w);
    else if (format == "mopac") {
      MopacOptions m;
      for (const auto& kv : semis(v.text("--mopac"))) {
        const auto e = kv.find('=');
        const std::string k = kv.substr(0, e), value = e == std::string::npos ? "" : kv.substr(e + 1);
        if (k == "method") m.method = std::stoi(value);
        else if (k == "task") m.task = std::stoi(value);
        else if (k == "eps") m.eps = std::stod(value);
        else if (k == "mozyme") m.mozyme = true;
        else if (k == "frozen") m.frozen = fragment_arg(value);
        else if (!k.empty()) throw std::invalid_argument("--mopac: unknown key " + k);
      }
      t = mopac_text(w, m);
    } else if (format == "mrcc") t = mrcc_text(w);
    else if (format == "cfour") t = cfour_text(w);
    else if (format == "molpro") t = molpro_text(w);
    else if (format == "molcas") t = molcas_text(w);
    else if (format == "qchem") t = qchem_text(w);
    else if (format == "dalton") {
      if (!v.text("--mol-out").empty()) artifact(r, v.text("--mol-out"), dalton_mol_text(w));
      t = dalton_dal_text(w, v.has("--dalton-guess") ? v.integer("--dalton-guess") : 0);
    } else if (format == "dalton-mol") t = dalton_mol_text(w);
    else if (format == "qe") t = qe_text(w, stem);
    else if (format == "orca" || format == "psi4") {
      std::string tt;
      if (!v.text("--template").empty()) tt = read_file(v.text("--template"));
      auto list3 = [](const std::string& value) {
        const auto x = parse_list(value);
        if (x.size() != 3) throw std::invalid_argument("expected x,y,z: " + value);
        return Vec3{x[0], x[1], x[2]};
      };
      if (format == "orca") {
        OrcaOptions oo;
        oo.template_text = tt;
        oo.nprocs = 1;
        for (const auto& kv : semis(v.text("--orca-input"))) {
          const auto e = kv.find('=');
          const std::string k = kv.substr(0, e), value = e == std::string::npos ? "" : kv.substr(e + 1);
          if (k == "level") oo.level = value;
          else if (k == "task") {
            if (value == "6a") oo.task = 6, oo.fix_h_bonds = true;
            else oo.task = std::stoi(value);
          } else if (k == "frag1") oo.frag1 = fragment_arg(value);
          else if (k == "frag2") oo.frag2 = fragment_arg(value);
          else if (k == "version") oo.version = std::stoi(value);
          else if (k == "nprocs") oo.nprocs = std::stoi(value);
          else if (k == "maxcore") oo.maxcore = std::stoi(value);
          else if (k == "diffuse") oo.diffuse = true;
          else if (k == "smd") oo.solvation = 1, oo.solvent = value.empty() ? "water" : value;
          else if (k == "cpcm") oo.solvation = 2, oo.solvent = value;
          else if (k == "cpcm-custom") {
            const auto x = parse_list(value);
            if (x.size() != 2) throw std::invalid_argument("cpcm-custom=eps,refrac");
            oo.solvation = 2, oo.solvent = "custom", oo.eps = x[0], oo.refrac = x[1];
          } else if (k == "frozen") {
            if (value.find('H') != std::string::npos) oo.opt_h_only = true;
            else oo.frozen = fragment_arg(value);
          } else if (k == "efield") oo.efield = list3(value);
          else if (k == "basis") {
            oo.atom_basis.assign(static_cast<std::size_t>(w.natoms()), "");
            std::stringstream ss(value);
            for (std::string item; std::getline(ss, item, '|');) {
              const auto c = item.find(':');
              const std::string sel = item.substr(0, c), nm = item.substr(c + 1);
              std::vector<int> idx;
              if (!sel.empty() && std::isdigit(static_cast<unsigned char>(sel[0]))) idx = fragment_arg(sel);
              else for (int i = 0; i < w.natoms(); ++i)
                if (w.atoms[static_cast<std::size_t>(i)].Z == element_index(sel)) idx.push_back(i + 1);
              for (int i : idx) oo.atom_basis.at(static_cast<std::size_t>(i - 1)) = nm;
            }
          } else if (!k.empty()) throw std::invalid_argument("--orca-input: unknown key " + k);
        }
        t = orca_text(w, oo);
      } else {
        Psi4Options po;
        po.template_text = tt;
        po.out_path = out;
        if (!tt.empty()) po.kind = -1;
        for (const auto& kv : semis(v.text("--psi4"))) {
          const auto e = kv.find('=');
          const std::string k = kv.substr(0, e), value = e == std::string::npos ? "" : kv.substr(e + 1);
          if (k == "kind") po.kind = std::stoi(value);
          else if (k == "level") po.level = std::stoi(value);
          else if (k == "fch") po.fch = true;
          else if (k == "frag1") po.frag1 = fragment_arg(value);
          else if (k == "frag2") po.frag2 = fragment_arg(value);
          else if (!k.empty()) throw std::invalid_argument("--psi4: unknown key " + k);
        }
        t = psi4_text(w, po);
      }
    } else if (format == "cp2k") {
      Cp2kOptions co;
      std::string note;
      cp2k_apply_all(co, w, v.text("--cp2k"), &note);
      t = cp2k_text(w, co, out, &note);
      if (!note.empty()) r.diagnostics.push_back({DiagnosticSeverity::info, "export_note", note});
    } else if (format == "bndmat-gjf")
      t = bndmat_gjf_text(w, read_bndmat(v.text("--bndmat").empty() ? "bndmat.txt" : v.text("--bndmat"), w.natoms()));
    else throw std::invalid_argument("unknown --format " + format);
    artifact(r, out, t);
    r.report = strf(" Exported %s to %s\n", format.c_str(), out.c_str());
    r.value.result_json = "{\"format\":" + json_quote(format) + ",\"out\":" + json_quote(out) + "}";
  });
}

}  // namespace openmtf

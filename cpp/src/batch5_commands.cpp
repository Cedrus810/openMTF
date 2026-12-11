// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#include "openmtf/batch5_commands.hpp"

#include <algorithm>
#include <cmath>
#include <cstdarg>
#include <cstdio>
#include <fstream>
#include <limits>
#include <sstream>

#include "fortran_fmt.hpp"
#include "render_util.hpp"
#include "command_util.hpp"
#include "openmtf/export.hpp"
#include "openmtf/cp2k_input.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/geometry.hpp"
#include "openmtf/io.hpp"
#include "openmtf/pilot_commands.hpp"
#include "openmtf/threads.hpp"
#include "openmtf/wfn_write.hpp"
#include "openmtf/fuzzy.hpp"
#include "openmtf/fuzzy_bond.hpp"
#include "openmtf/grids.hpp"
#include "openmtf/intgrid.hpp"
#include "openmtf/nbo.hpp"
#include "openmtf/point_report.hpp"
#include "openmtf/qcinput.hpp"
#include "openmtf/scfmon.hpp"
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

FuncParams func_params(const Wavefunction& w, const ArgValues& v) {
  const int func = v.integer("--func");
  if (!is_standard_func(func)) throw std::invalid_argument("--func must be 1..25 or 44");
  FuncParams par;
  par.edr_d = v.real("--edr-d");
  par.ref = parse_reference_point(v.text("--ref"));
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

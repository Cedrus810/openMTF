// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
// P8-M4 batch 3: gridproc, weak, igm, topo, basin and surface as structured commands (see p4_commands.hpp). The
// computations and the screen text are those of the CLI before the migration (apps/openmtf/main.cpp cmd_*), moved
// here unchanged: the text goes to Result::report, files to Result::artifacts in the order the CLI wrote them.
#include "openmtf/p4_commands.hpp"

#include <algorithm>
#include <cstdarg>
#include <cstdio>
#include <fstream>
#include <optional>
#include <sstream>
#include <stdexcept>

#include "command_util.hpp"
#include "fortran_fmt.hpp"
#include "openmtf/basin.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/gridproc.hpp"
#include "openmtf/grids.hpp"
#include "openmtf/io.hpp"
#include "openmtf/surface.hpp"
#include "openmtf/threads.hpp"
#include "openmtf/topology.hpp"
#include "openmtf/weak.hpp"

namespace openmtf {
namespace {

using command_util::guarded;
using command_util::make_meta;
using command_util::media_type;

std::string strf(const char* fmt, ...) {
  char b[512];
  va_list ap;
  va_start(ap, fmt);
  std::vsnprintf(b, sizeof b, fmt, ap);
  va_end(ap);
  return b;
}

std::vector<double> parse_list(std::string s) {  // "1,2,3" or "1 2 3" (A/a ignored), as the CLI parsed them
  for (char& c : s)
    if (c == ',' || c == 'A' || c == 'a') c = ' ';
  std::istringstream ss(s);
  std::vector<double> v;
  double x;
  while (ss >> x) v.push_back(x);
  return v;
}

std::vector<int> fragment_arg(const std::string& s) { return parse_index_set(s); }


/// Files of one run. A file an earlier action wrote is read back from here before the disk is tried, as the CLI
/// read it back from the working directory.
class Files {
 public:
  explicit Files(std::vector<Artifact>& artifacts) : a_(artifacts) {}
  void write(const std::string& name, std::string content) { a_.push_back({name, media_type(name), std::move(content)}); }
  std::string read_text(const std::string& path) const {
    if (const Artifact* x = find(path)) return x->content;
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot read " + path);
    std::stringstream ss;
    ss << in.rdbuf();
    return ss.str();
  }
  Cube read_cube(const std::string& path) const {
    if (const Artifact* x = find(path)) return parse_cube(x->content, path);
    return openmtf::read_cube(path);
  }

 private:
  const Artifact* find(const std::string& name) const {
    for (auto it = a_.rbegin(); it != a_.rend(); ++it)
      if (it->name == name) return &*it;
    return nullptr;
  }
  std::vector<Artifact>& a_;
};


std::map<std::string, std::string> given_parameters(const ArgValues& v) {
  std::map<std::string, std::string> p;
  for (const auto& o : v.spec().options)
    if (!o.python_name.empty() && (v.has(o.name) || !o.default_value.empty())) p[o.python_name] = v.text(o.name);
  return p;
}

GridBox box_of(const GridSpec& g) {
  return {g.org, {Vec3{g.dx, 0, 0}, Vec3{0, g.dy, 0}, Vec3{0, 0, g.dz}}, {g.nx, g.ny, g.nz}};
}

std::string grid_lines(const GridSpec& g) {
  if (g.vectors) return grid_setup_text(g);  // periodic: setgrid_for_PBC (grid vectors along the cell)
  return strf(" Grid spacing in X,Y,Z is%s%s%s Bohr\n", detail::fmt_F(g.dx, 12, 6).c_str(),
              detail::fmt_F(g.dy, 12, 6).c_str(), detail::fmt_F(g.dz, 12, 6).c_str());
}

std::pair<double, double> pair_arg(const std::string& s, const char* what) {
  const auto v = parse_list(s);
  if (v.size() != 2) throw std::invalid_argument(std::string(what) + " needs two numbers");
  return {v[0], v[1]};
}

}  // namespace

// ------------------------------------------------------------------ weak
WeakArgs weak_args(const ArgValues& v) {
  WeakArgs a;
  a.parameters = given_parameters(v);
  a.option = v.integer("--option");
  a.grid_quality = v.integer("--grid-quality");
  a.nthreads = resolve_nthreads(v.integer("--nthreads"));
  a.scatter = v.flag("--scatter");
  a.cubes = v.flag("--cubes");
  a.restore = v.flag("--restore");
  a.screen_covalent = v.flag("--screen-covalent");
  a.set_within = v.text("--set-within");
  a.set_outside = v.text("--set-outside");
  a.f2_range = v.text("--f2-range");
  return a;
}

// Main menu 20 options 1/2/4/5 (funcvsfunc): grid of sign(lambda2)rho and RDG / IRI / DORI, then the post-processing
// steps in this order: --set-within (-2), --set-outside (-3), --restore (-4), --screen-covalent (9), outputs
// (--scatter: output.txt (2), --cubes: func1.cub/func2.cub (3), --f2-range: output.txt (8)).
Result<WeakCommandResult> run_weak(const std::string& path, const WeakArgs& a) {
  Result<WeakCommandResult> result;
  Files files(result.artifacts);
  return guarded(result, [&] {
    const Wavefunction w = read_wavefunction(path);
    result.meta = make_meta("weak", path, a.parameters);
    EvalOptions eo;
    eo.nthreads = a.nthreads;
    WeakScatter sc = weak_scatter(w, a.option, weak_grid(w, a.grid_quality), {}, eo);
    const GridSpec& g = sc.grid;
    result.report += grid_lines(g);
    auto setf = [&](const std::string& spec, bool in) {
      const auto v = parse_list(spec);
      if (v.size() != 3) throw std::invalid_argument("--set-within/--set-outside need low,high,value");
      weak_set_f2(sc, in, v[0], v[1], v[2]);
    };
    if (!a.set_within.empty()) setf(a.set_within, true);
    if (!a.set_outside.empty()) setf(a.set_outside, false);
    if (a.restore) weak_restore_f2(sc);
    if (a.screen_covalent) weak_screen_covalent(sc);
    if (a.scatter) files.write("output.txt", weak_scatter_text(sc));
    if (a.cubes) {
      files.write("func1.cub", weak_cube_text(w, sc, 1));
      files.write("func2.cub", weak_cube_text(w, sc, 2));
    }
    if (!a.f2_range.empty()) {
      const auto v = parse_list(a.f2_range);
      if (v.size() != 2) throw std::invalid_argument("--f2-range needs low,high");
      const GridProcText r = weak_points_in_f2_range(sc, v[0], v[1]);
      files.write("output.txt", r.file);
      result.report += r.report;
    }
    result.value.option = a.option;
    result.value.grid = box_of(g);
  });
}

// ------------------------------------------------------------------ igm
IgmArgs igm_args(const ArgValues& v) {
  IgmArgs a;
  a.parameters = given_parameters(v);
  a.type = v.integer("--type");
  a.sl2r = v.integer("--sl2r");
  a.grid_quality = v.integer("--grid-quality");
  a.vdwscl = v.real("--vdwscl");
  a.nthreads = resolve_nthreads(v.integer("--nthreads"));
  a.fragments = v.all("--frag");
  a.screen_intra = v.text("--screen-intra");
  a.set_dg = v.text("--set-dg");
  a.set_dginter = v.text("--set-dginter");
  a.pairs = v.text("--pairs");
  a.pair_grid = v.integer("--pair-grid");
  a.scatter = v.flag("--scatter");
  a.cubes = v.flag("--cubes");
  a.pdb = v.flag("--pdb");
  return a;
}

// Main menu 20 options 10 / -10 / 11 (IGM, mIGM, IGMH). Fragments: repeated --frag LIST ("a" = whole system for a single
// fragment, "c" = atoms not in the previous fragments, last fragment only). Post-processing in this order:
// --screen-intra (5), --set-dg (7), --set-dginter (8), then --scatter (2: output.txt), --cubes (3), --pairs i,j (6).
Result<IgmCommandResult> run_igm(const std::string& path, const IgmArgs& a) {
  Result<IgmCommandResult> result;
  Files files(result.artifacts);
  return guarded(result, [&] {
    const Wavefunction w = read_wavefunction(path);
    result.meta = make_meta("igm", path, a.parameters);
    IgmOptions o;
    o.type = a.type;
    o.sl2r = a.sl2r;
    o.vdw_scale = a.vdwscl;
    o.nthreads = a.nthreads;
    const auto& frags = a.fragments;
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
        result.report += strf("%5d atoms have been selected as fragment%3d\n", static_cast<int>(atoms.size()),
                              static_cast<int>(f + 1));
      } else {
        for (int x : fragment_arg(frags[f])) atoms.push_back(x);
      }
      o.fragments.push_back(atoms);
    }
    IgmResult r = igm_analysis(w, igm_grid(w, a.grid_quality), o);
    const GridSpec& g = r.grid;
    result.report += grid_lines(g);
    result.report += r.report;
    auto three = [](const std::string& spec, const char* what) {
      const auto v = parse_list(spec);
      if (v.size() != 3) throw std::invalid_argument(std::string(what) + " needs low,high,value");
      return v;
    };
    if (!a.screen_intra.empty()) {
      const auto v = parse_list(a.screen_intra);
      if (v.size() != 2) throw std::invalid_argument("--screen-intra needs low,high");
      igm_screen_intra(r, v[0], v[1]);
    }
    if (!a.set_dg.empty()) {
      const auto v = three(a.set_dg, "--set-dg");
      igm_set_outside(r, false, v[0], v[1], v[2]);
    }
    if (!a.set_dginter.empty()) {
      const auto v = three(a.set_dginter, "--set-dginter");
      igm_set_outside(r, true, v[0], v[1], v[2]);
    }
    if (a.scatter) files.write("output.txt", igm_scatter_text(r));
    if (a.cubes) {
      files.write("sl2r.cub", igm_cube_text(w, r, "sl2r"));
      files.write("dg_inter.cub", igm_cube_text(w, r, "dg_inter"));
      if (a.vdwscl == 0) {
        files.write("dg_intra.cub", igm_cube_text(w, r, "dg_intra"));
        files.write("dg.cub", igm_cube_text(w, r, "dg"));
      }
    }
    if (!a.pairs.empty()) {
      const auto v = parse_list(a.pairs);
      if (v.size() != 2) throw std::invalid_argument("--pairs needs i,j");
      const int fi = static_cast<int>(v[0]), fj = static_cast<int>(v[1]);
      const IgmAtomPairs ap = igm_atom_pairs(w, r, fi, fj, a.pair_grid);
      result.report += ap.warning;
      files.write("atmdg.txt", ap.atmdg_txt);
      files.write("IBSIW.txt", ap.ibsiw_txt);
      if (a.pdb) files.write("atmdg.pdb", ap.atmdg_pdb);
    }
    result.value.type = a.type;
    result.value.grid = box_of(g);
  });
}

// ------------------------------------------------------------------ gridproc
GridprocArgs gridproc_args(const ArgValues& v) {
  GridprocArgs a;
  a.parameters = given_parameters(v);
  a.option = v.integer("--option");
  a.calc = v.has("--calc") ? v.integer("--calc") : -1;
  a.region = v.integer("--region");
  if (v.has("--value")) a.value = v.real("--value");
  if (v.has("--value2")) a.value2 = v.real("--value2");
  a.file2 = v.text("--file2");
  a.var = v.text("--var");
  a.atoms = v.text("--atoms");
  a.frag1 = v.text("--frag1");
  a.frag2 = v.text("--frag2");
  a.points = v.text("--points");
  a.tol = v.real("--tol");
  a.project = !v.flag("--no-project");
  a.range = v.text("--range");
  a.range2 = v.text("--range2");
  a.vrange = v.text("--vrange");
  a.cyl = v.text("--cyl");
  a.sphere = v.text("--sphere");
  a.dir = v.text("--dir");
  a.interps = v.all("--interp");
  a.fractions = v.text("--fractions");
  a.wrap = v.flag("--wrap");
  a.dup = v.text("--dup");
  a.dup_atoms = v.flag("--dup-atoms");
  a.export_path = v.text("--export");
  a.vasp_second = v.flag("--vasp-second");
  a.chg_density = v.flag("--chg-density");
  a.locpot_esp = v.flag("--locpot-esp");
  a.locpot_au = v.flag("--locpot-au");
  return a;
}

// Main menu 13 (procgriddata) on a grid file: one option per run; the files the original writes (output.txt,
// grid.xyz, intcurve.txt, locintcurve.txt, pleavgcurve.txt) are artifacts, --export writes the grid afterwards.
Result<GridprocCommandResult> run_gridproc(const std::string& path, const GridprocArgs& a) {
  Result<GridprocCommandResult> result;
  Files files(result.artifacts);
  return guarded(result, [&] {
    auto ints = [](const std::string& s) { return fragment_arg(s); };
    VaspGridOptions vasp;
    vasp.second = a.vasp_second;
    vasp.chg_density = a.chg_density;
    vasp.locpot_esp = a.locpot_esp;
    vasp.locpot_au = a.locpot_au;
    Cube c = read_grid_file(path, vasp);
    result.meta = make_meta("gridproc", path, a.parameters);
    const int option = a.option;
    const double value = a.value.value_or(0), value2 = a.value2.value_or(0);
    GridProcText r;
    if (option == 0) {
      if (a.export_path.empty()) throw std::invalid_argument("option 0 needs --export PATH");
    } else if (option == 1) {
      r = gridproc_all_points(c);
    } else if (option >= 2 && option <= 4) {
      if (!a.value) throw std::invalid_argument("options 2-4 need --value (Angstrom)");
      r = gridproc_plane(c, option, value);
    } else if (option >= 5 && option <= 7) {
      const auto p = pair_arg(a.range, "--range");
      r = gridproc_plane_average(c, option, p.first, p.second);
    } else if (option == 8) {
      const auto v = ints(a.atoms);
      if (v.size() != 3) throw std::invalid_argument("option 8 needs --atoms i,j,k");
      r = gridproc_plane_atoms(c, {v[0], v[1], v[2]}, a.tol, a.project);
    } else if (option == 9) {
      const auto v = parse_list(a.points);
      if (v.size() != 9) throw std::invalid_argument("option 9 needs --points x1,y1,z1,x2,y2,z2,x3,y3,z3 (Angstrom)");
      r = gridproc_plane_points(c, {Vec3{v[0], v[1], v[2]}, Vec3{v[3], v[4], v[5]}, Vec3{v[6], v[7], v[8]}}, a.tol,
                                a.project);
    } else if (option == 10) {
      const auto p = pair_arg(a.range, "--range");
      r = gridproc_value_range(c, p.first, p.second);
    } else if (option == 11) {
      std::optional<Cube> other;
      if (!a.file2.empty()) other = files.read_cube(a.file2);
      r = gridproc_calculate(c, a.calc, value, other ? &*other : nullptr, a.var.empty() ? 'X' : a.var[0]);
    } else if (option == 12) {
      if (a.file2.empty() || !a.value || !a.value2)
        throw std::invalid_argument("option 12 needs --value V --value2 DEVIATION% --file2 F");
      r = gridproc_map_isosurface(c, value, value2, files.read_cube(a.file2));
    } else if (option == 13) {
      r = gridproc_set_by_atom_distance(c, value, value2, ints(a.atoms));
    } else if (option == 14) {
      r = gridproc_set_outside_overlap(c, value, value2, ints(a.frag1), ints(a.frag2));
    } else if (option == 15) {
      const auto p = pair_arg(a.range, "--range");
      r = gridproc_set_range(c, p.first, p.second, value2);
    } else if (option == 16) {
      const auto p = pair_arg(a.range, "--range"), q = pair_arg(a.range2, "--range2");
      r = gridproc_scale_range(c, p.first, p.second, q.first, q.second);
    } else if (option == 17) {
      GridStatOptions o;
      o.region = a.region;
      if (!a.vrange.empty()) o.value_range = pair_arg(a.vrange, "--vrange");
      if (a.region == 2) {
        const auto v = parse_list(a.cyl);
        if (v.size() != 7) throw std::invalid_argument("--cyl x1,y1,z1,x2,y2,z2,radius (Angstrom)");
        o.cylinder_end1_angstrom = {v[0], v[1], v[2]};
        o.cylinder_end2_angstrom = {v[3], v[4], v[5]};
        o.cylinder_radius_angstrom = v[6];
      } else if (a.region == 3) {
        const auto v = parse_list(a.sphere);
        if (v.size() != 4) throw std::invalid_argument("--sphere x,y,z,radius (Angstrom)");
        o.sphere_center_angstrom = {v[0], v[1], v[2]};
        o.sphere_radius_angstrom = v[3];
      }
      r = gridproc_statistics(c, o);
      if (a.region != 0) files.write("grid.xyz", r.file);
      r.file.clear();
    } else if (option == 18) {
      std::optional<std::pair<double, double>> rg;
      if (!a.range.empty()) rg = pair_arg(a.range, "--range");
      const IntegralCurves ic = gridproc_integral_curves(c, a.dir.empty() ? 'Z' : a.dir[0], rg);
      r.report = ic.report;
      files.write("intcurve.txt", ic.intcurve_txt);
      files.write("locintcurve.txt", ic.locintcurve_txt);
      files.write("pleavgcurve.txt", ic.pleavgcurve_txt);
      for (const std::string& s : a.interps) {  // "curve,position_bohr"
        const auto p = pair_arg(s, "--interp");
        r.report += " The value is " + detail::fmt_1PE(ic.interpolate(static_cast<int>(p.first), p.second), 18, 8, 2) + "\n";
      }
    } else if (option == 19) {
      const auto v = parse_list(a.fractions);
      if (v.size() != 3) throw std::invalid_argument("option 19 needs --fractions a,b,c (0 = no translation)");
      r = gridproc_translate(c, v[0], v[1], v[2], a.wrap);
    } else if (option == 20) {
      const auto v = parse_list(a.dup);
      if (v.size() != 3) throw std::invalid_argument("option 20 needs --dup n1,n2,n3");
      r = gridproc_duplicate(c, static_cast<int>(v[0]), static_cast<int>(v[1]), static_cast<int>(v[2]), a.dup_atoms);
    } else {
      throw std::invalid_argument("--option must be 0-20");
    }
    if (!r.file.empty()) files.write("output.txt", r.file);
    result.report += r.report;
    if (!a.export_path.empty()) {
      const GridProcText e = gridproc_export_cube(c);
      result.report += e.report;
      files.write(a.export_path, e.file);
    }
    result.value.option = option;
    result.value.grid = {c.org, c.axes, {c.nx, c.ny, c.nz}};
  });
}

// ------------------------------------------------------------------ sessions
SessionArgs session_args(const ArgValues& v) {
  SessionArgs a;
  a.nthreads = resolve_nthreads(v.integer("--nthreads"));
  std::string steps;
  for (const auto& e : v.entries()) {
    if (e.option == "--json" || e.option == "--json-envelope" || e.option == "--json-legacy") continue;
    a.steps.push_back(e);
    if (e.option == "--nthreads") continue;
    steps += (steps.empty() ? "" : " ") + e.option;
    for (const auto& t : e.tokens) steps += " " + t;
  }
  a.parameters["steps"] = steps;
  a.parameters["nthreads"] = v.text("--nthreads");
  return a;
}

namespace {

/// Cursor over the steps of a session: the option and its value tokens.
struct Steps {
  const std::vector<ArgValues::Entry>& s;
  std::size_t i = 0;
  bool done() const { return i >= s.size(); }
  const std::string& option() const { return s[i].option; }
  const std::string& value(std::size_t k = 0) const { return s[i].tokens.at(k); }
  bool has_value() const { return !s[i].tokens.empty(); }
};

Vec3 point_arg(const std::string& v) {  // x,y,z[,A]
  std::string s = v;
  bool ang = false;
  for (char& c : s)
    if (c == 'A' || c == 'a') {
      ang = true;
      c = ' ';
    }
  const auto x = parse_list(s);
  if (x.size() != 3) throw std::invalid_argument("point needs x,y,z");
  Vec3 p{x[0], x[1], x[2]};
  if (ang)
    for (auto& c : p) c /= 0.529177210903;
  return p;
}

std::string g17(double x) {
  char b[40];
  std::snprintf(b, sizeof b, "%.17g", x);
  return b;
}

}  // namespace

// Main menu 2 (topology analysis): actions run in the given order on one Topology session; the screen text is the
// report (only on success, as the CLI printed it after the last action), files are written as the actions run.
Result<TopoCommandResult> run_topo(const std::string& path, const SessionArgs& a) {
  Result<TopoCommandResult> result;
  Files files(result.artifacts);
  return guarded(result, [&] {
    Topology t(read_wavefunction(path), a.nthreads);
    result.meta = make_meta("topo", path, a.parameters);
    std::string out = t.entry_report();
    FuncParams par;
    int iri_type = 1;
    for (Steps st{a.steps}; !st.done(); ++st.i) {
      const std::string& o = st.option();
      TopoParams& p = t.params();
      if (o == "--nthreads") continue;
      else if (o == "--orbital") par.orbital = std::stoi(st.value()) - 1;
      else if (o == "--user") par.user.id = std::stoi(st.value());
      else if (o == "--user-par") set_user_parameter(par, st.value());
      else if (o == "--iri-type") iri_type = std::stoi(st.value());
      else if (o == "--func") out += t.select_function(std::stoi(st.value()), par, iri_type);
      else if (o == "--set") {
        const std::string kv = st.value();
        const size_t eq = kv.find('=');
        if (eq == std::string::npos) throw std::invalid_argument("--set needs name=value");
        const std::string k = kv.substr(0, eq), v = kv.substr(eq + 1);
        const auto x = parse_list(v);
        if (k == "maxcyc") p.maxcyc = std::stoi(v);
        else if (k == "stepscale") p.stepscale = std::stod(v);
        else if (k == "gradconv") p.gradconv = std::stod(v);
        else if (k == "dispconv") p.dispconv = std::stod(v);
        else if (k == "minicpdis") p.minicpdis = std::stod(v);
        else if (k == "vdwsumcrit") p.vdwsumcrit = std::stod(v);
        else if (k == "singularcrit") p.singularcrit = std::stod(v);
        else if (k == "trustrad") p.trustrad = std::stod(v);
        else if (k == "method") p.method = std::stoi(v);
        else if (k == "range" && x.size() == 2) { p.value_low = x[0]; p.value_high = x[1]; }
        else if (k == "maxpathpt") p.maxpathpttry = std::stoi(v);
        else if (k == "pathstep") p.pathstepsize = std::stod(v);
        else if (k == "pathfin") p.discritpathfin = std::stod(v);
        else if (k == "nsurfpt") p.nsurfpt = std::stoi(v);
        else if (k == "nsurfpath") p.nsurfpathpercp = std::stoi(v);
        else if (k == "surfstep") p.surfpathstpsiz = std::stod(v);
        else if (k == "sphrad") p.sphrad = std::stod(v);
        else if (k == "numsearchpt") p.numsearchpt = std::stoi(v);
        else if (k == "sphcen" && x.size() == 3) p.sphcen = {x[0], x[1], x[2]};
        else throw std::invalid_argument("unknown parameter " + k);
      } else if (o == "--restore-defaults") t.restore_search_defaults();
      else if (o == "--search-atoms") out += t.set_search_atoms(fragment_arg(st.value()));
      else if (o == "--search-frags") {
        const std::vector<int> f1 = fragment_arg(st.value(0));
        out += t.set_search_fragments(f1, fragment_arg(st.value(1)));
      } else if (o == "--search") {
        const int m = std::stoi(st.value());
        if (m == 2) out += t.search_nuclei();
        else if (m == 3) out += t.search_pairs();
        else if (m == 4) out += t.search_triangles();
        else if (m == 5) out += t.search_pyramids();
        else throw std::invalid_argument("--search takes 2, 3, 4 or 5");
      } else if (o == "--start") out += t.search_from_points({point_arg(st.value())});
      else if (o == "--start-atoms") {
        const std::vector<int> f = fragment_arg(st.value());
        const auto& at = t.wavefunction().atoms;
        Vec3 s = at.at(static_cast<size_t>(f.at(0) - 1)).xyz_bohr;
        if (f.size() == 2) {
          const Vec3& b = at.at(static_cast<size_t>(f[1] - 1)).xyz_bohr;
          s = {(s[0] + b[0]) / 2, (s[1] + b[1]) / 2, (s[2] + b[2]) / 2};
        }
        out += t.search_from_points({s});
      } else if (o == "--start-file") {  // one x y z (Bohr) per line
        std::istringstream in(files.read_text(st.value()));
        std::string line;
        std::vector<Vec3> pts;
        std::vector<std::string> lines;
        while (std::getline(in, line)) {
          if (line.find_first_not_of(" \t\r") == std::string::npos) continue;
          const auto x = parse_list(line);
          if (x.size() < 3) throw std::invalid_argument("bad starting point line: " + line);
          pts.push_back({x[0], x[1], x[2]});
          lines.push_back(" Doing starting point:" + detail::fmt_F(static_cast<double>(pts.size()), 0, 0).substr(0, 0) +
                          std::string(6 - std::min<size_t>(6, std::to_string(pts.size()).size()), ' ') +
                          std::to_string(pts.size()) + "   X,Y,Z:" + detail::fmt_F(x[0], 12, 6) +
                          detail::fmt_F(x[1], 12, 6) + detail::fmt_F(x[2], 12, 6) + " Bohr\n");
        }
        out += t.search_from_points(pts, lines);
      } else if (o == "--sphere") {
        const std::string v = st.value();
        std::vector<int> cen;
        if (v == "all")
          for (int k = 1; k <= t.wavefunction().natoms(); ++k) cen.push_back(k);
        else if (v != "center")
          for (int k : fragment_arg(v)) cen.push_back(k);
        out += t.search_sphere(cen);
      } else if (o == "--paths") {
        const int k = std::stoi(st.value());
        out += t.generate_paths(k == 9 ? 2 : 1);
      } else if (o == "--summary") out += t.summary();
      else if (o == "--cp-summary") out += t.cp_summary(st.value() == "a");
      else if (o == "--cps-full") {  // full-precision CP list (index x y z type), Bohr
        for (size_t k = 0; k < t.cps().size(); ++k)
          out += std::to_string(k + 1) + " " + g17(t.cps()[k].r[0]) + " " + g17(t.cps()[k].r[1]) + " " +
                 g17(t.cps()[k].r[2]) + " " + std::to_string(t.cps()[k].type) + "\n";
      } else if (o == "--cps-txt") {
        files.write("CPs.txt", t.cps_txt());
        out += " Done, CP information has been saved to CPs.txt in current folder\n Note: The last column is CP type, "
               "1=(3,-3) 2=(3,-1) 3=(3,+1) 4=(3,+3)\n";
      } else if (o == "--load-cps") out += t.load_cps_txt(files.read_text(st.value()));
      else if (o == "--add-cp") {
        const auto x = parse_list(st.value());
        if (x.size() != 4) throw std::invalid_argument("--add-cp needs x,y,z,type");
        out += t.add_cp({x[0], x[1], x[2]}, static_cast<int>(x[3]));
      } else if (o == "--delete-cps") {  // mode[:args]: -1 | 1:LIST | 2:lo,hi | 3..6 | 7:factor:LIST
        const std::string v = st.value();
        const size_t c1 = v.find(':');
        const int mode = std::stoi(v.substr(0, c1));
        if (mode == 1) out += t.delete_cps(1, fragment_arg(v.substr(c1 + 1)));
        else if (mode == 2) {
          const auto x = parse_list(v.substr(c1 + 1));
          out += t.delete_cps(2, {}, x.at(0), x.at(1));
        } else if (mode == 7) {
          const size_t c2 = v.find(':', c1 + 1);
          out += t.delete_cps(7, fragment_arg(v.substr(c2 + 1)), 0, 0, std::stod(v.substr(c1 + 1, c2 - c1 - 1)));
        } else out += t.delete_cps(mode);
      } else if (o == "--cpprop") {
        const int k = std::stoi(st.value());
        std::string ft;
        out += t.cp_properties(k, &ft);
        if (k == 0 || k == -1) files.write("CPprop.txt", ft);
      } else if (o == "--paths-summary") out += t.path_summary();
      else if (o == "--path-detail") out += t.path_detail(std::stoi(st.value()));
      else if (o == "--delete-paths") {
        const std::string v = st.value();
        out += t.delete_paths(v == "0" ? std::vector<int>{0} : fragment_arg(v));
      } else if (o == "--paths-txt") {
        files.write("paths.txt", t.paths_txt());
        out += " Done, path information has been saved to paths.txt in current folder\n Units are in Bohr. The first "
               "line corresponds to the number of paths\n";
      } else if (o == "--load-paths") out += t.load_paths_txt(files.read_text(st.value()));
      else if (o == "--retain") {
        const std::vector<int> f1 = fragment_arg(st.value(0));
        const std::vector<int> f2 = fragment_arg(st.value(1));
        out += t.retain_paths(f1, f2, st.value(2) == "y");
      } else if (o == "--bpcp") {
        std::string ft;
        out += t.bpcp_txt(&ft);
        files.write("bpcp.txt", ft);
      } else if (o == "--surfaces") out += t.surfaces(std::stoi(st.value()));
      else if (o == "--surpath") {
        std::string ft;
        out += t.surpath_txt(std::stoi(st.value()), &ft);
        if (!ft.empty()) files.write("surpath.txt", ft);
      } else if (o == "--shannon") out += t.shannon_aromaticity(fragment_arg(st.value()));
      else if (o == "--curvature") {  // (N | x,y,z[,A]) (dir:x,y,z | plane:LIST)
        const std::string at = st.value(0), d = st.value(1);
        int icp = 0;
        Vec3 pt{0, 0, 0};
        if (at.find(',') == std::string::npos) icp = std::stoi(at);
        else pt = point_arg(at);
        if (d.rfind("plane:", 0) == 0) out += t.curvature(icp, pt, {0, 0, 0}, fragment_arg(d.substr(6)));
        else if (d.rfind("dir:", 0) == 0) {
          const auto x = parse_list(d.substr(4));
          out += t.curvature(icp, pt, {x.at(0), x.at(1), x.at(2)});
        } else throw std::invalid_argument("--curvature direction must be dir:x,y,z or plane:LIST");
      } else if (o == "--measure") out += t.measure(st.value());
      else throw std::invalid_argument("unknown option " + o);
    }
    result.report = out;
    for (const auto& cp : t.cps()) result.value.cps.push_back({cp.type, cp.r});
    result.value.num_paths = static_cast<int>(t.paths().size());
  });
}

// Main menu 17 (basin analysis): actions run in the given order on one Basins session; the files the original writes
// (basinana.txt/.cub, LIDI.txt, BOM.txt, AOM.txt, multipole.txt, atom_moment.txt, attractors.*, basin*.cub,
// orbcomp.txt, <name>.chg) are artifacts. The input may be a cube file (grid data, atoms only).
Result<BasinCommandResult> run_basin(const std::string& path, const SessionArgs& a) {
  Result<BasinCommandResult> result;
  Files files(result.artifacts);
  return guarded(result, [&] {
    const int nthreads = a.nthreads;
    const bool cube_input =
        path.size() > 4 && (path.substr(path.size() - 4) == ".cub" || path.substr(path.size() - 5) == ".cube");
    Wavefunction wfn;
    Cube cube_in;
    if (cube_input) {  // grid data as the main input: atoms only (Multiwfn readcube)
      cube_in = read_cube(path);
      wfn.atoms = cube_in.atoms;
      for (auto& at : wfn.atoms) at.symbol = std::string(element_symbol(at.Z));
    } else {
      wfn = read_wavefunction(path);
    }
    result.meta = make_meta("basin", path, a.parameters);
    Basins b(wfn, nthreads);
    if (cube_input) b.set_grid(cube_in);
    std::string out;
    BasinGridSetup g;
    FuncParams par;
    auto vec3 = [](const std::string& v) {
      const auto x = parse_list(v);
      if (x.size() != 3) throw std::invalid_argument("need x,y,z");
      return Vec3{x[0], x[1], x[2]};
    };
    std::string stem = path;  // path2filename: name without folder and extension
    if (const size_t sl = stem.find_last_of("/\\"); sl != std::string::npos) stem = stem.substr(sl + 1);
    if (const size_t dot = stem.find('.'); dot != std::string::npos) stem = stem.substr(0, dot);
    for (Steps st{a.steps}; !st.done(); ++st.i) {
      const std::string& o = st.option();
      if (o == "--nthreads") continue;
      else if (o == "--method") b.method = std::stoi(st.value());
      else if (o == "--minima") b.locate_minima = !b.locate_minima;
      else if (o == "--clus-value") b.valcritclus = std::stod(st.value()) / 100.0;
      else if (o == "--clus-dist") b.mergeattdist = std::stoi(st.value());
      else if (o == "--lowval") b.low_value_action = std::stoi(st.value());
      else if (o == "--orbital") par.orbital = std::stoi(st.value()) - 1;
      else if (o == "--user") par.user.id = std::stoi(st.value());
      else if (o == "--user-par") set_user_parameter(par, st.value());
      else if (o == "--grid-mode") g.mode = std::stoi(st.value());
      else if (o == "--grid-ext") {
        const std::string v = st.value();
        g.extension = std::stoi(v.substr(0, 1));
        const std::string x = v.size() > 2 ? v.substr(2) : "";
        if (g.extension == 1) g.ext_distance = std::stod(x);
        else if (g.extension == 2) g.ext_scale = std::stod(x);
        else if (!x.empty()) {
          static const double iso[10] = {1e-4, 1e-5, 5e-6, 3e-6, 1e-6, 5e-7, 1e-7, 5e-8, 1e-8, 0};
          const int k = std::stoi(x);  // menu choice 1-9
          g.rho_iso = (k >= 1 && k <= 9) ? iso[k - 1] : std::stod(x);
        }
      } else if (o == "--spacing") g.spacing = std::stod(st.value());
      else if (o == "--counts") {
        const auto x = parse_list(st.value());
        g.n = {static_cast<int>(x.at(0)), static_cast<int>(x.at(1)), static_cast<int>(x.at(2))};
      } else if (o == "--origin") g.origin = vec3(st.value());
      else if (o == "--step") g.step = vec3(st.value());
      else if (o == "--lengths") g.lengths = vec3(st.value());
      else if (o == "--center") {  // x,y,z in Angstrom, or aI, or aI,aJ (midpoint)
        const std::string v = st.value();
        if (v[0] == 'a') {
          const size_t c = v.find(',');
          const Vec3 p =
              wfn.atoms.at(static_cast<size_t>(std::stoi(v.substr(1, c == std::string::npos ? std::string::npos : c - 1)) - 1))
                  .xyz_bohr;
          if (c == std::string::npos) g.center = p;
          else {
            const Vec3 q = wfn.atoms.at(static_cast<size_t>(std::stoi(v.substr(c + 2)) - 1)).xyz_bohr;
            g.center = {(p[0] + q[0]) / 2.0, (p[1] + q[1]) / 2.0, (p[2] + q[2]) / 2.0};
          }
        } else {
          const Vec3 p = vec3(v);
          g.center = {p[0] / 0.529177210903, p[1] / 0.529177210903, p[2] / 0.529177210903};
        }
      } else if (o == "--gen") out += b.generate(std::stoi(st.value()), g, par);
      else if (o == "--regen") out += b.regenerate();
      else if (o == "--load") {
        const Cube c = files.read_cube("basinana.cub");  // the CLI read the cube first
        out += b.load_basinana(files.read_text("basinana.txt"), c);
      } else if (o == "--cluster") out += b.cluster(fragment_arg(st.value()));
      else if (o == "--info") out += b.attractor_info(true);
      else if (o == "--info-nosort") out += b.attractor_info(false);
      else if (o == "--measure") out += b.measure(st.value());
      else if (o == "--attfile") {
        const int k = std::stoi(st.value());
        static const char* names[5] = {"", "attractors.pdb", "attractors.pqr", "attractors.txt", "attractors.gjf"};
        files.write(names[k], b.attractors_file(k));
      } else if (o == "--cubes") {
        const std::string v = st.value();
        std::vector<std::pair<std::string, std::string>> cubes;
        if (v == "a") out += b.basin_cubes("a", cubes);
        else if (v.rfind("b:", 0) == 0) {
          const size_t c2 = v.find(':', 2);
          out += b.basin_cubes("b:" + v.substr(2, c2 - 2), cubes, 1, fragment_arg(v.substr(c2 + 1)));
        } else if (v.rfind("c:", 0) == 0) {
          const size_t c2 = v.find(':', 2);
          out += b.basin_cubes("c", cubes, 1, fragment_arg(v.substr(2, c2 - 2)), std::stod(v.substr(c2 + 1)));
        } else {
          const size_t c = v.find(':');
          out += b.basin_cubes(v.substr(0, c), cubes, c == std::string::npos ? 1 : std::stoi(v.substr(c + 1)));
        }
        for (auto& [n, t] : cubes) files.write(n, std::move(t));
      } else if (o == "--export") {
        std::string txt, cub;
        out += b.export_basinana(&txt, &cub);
        files.write("basinana.cub", std::move(cub));
        files.write("basinana.txt", std::move(txt));
      } else if (o == "--integrate") {
        const std::string v = st.value();
        if (v.rfind("-1:", 0) == 0) {
          const Cube c = files.read_cube(v.substr(3));
          out += b.integrate(-1, par, &c.values);
        } else {
          out += b.integrate(std::stoi(v), par);
        }
      } else if (o == "--multipoles") {  // one menu entry: N[,N...] (-1 all on screen, -2 all into multipole.txt)
        bool first = true;
        for (double kd : parse_list(st.value())) {
          const int k = static_cast<int>(kd);
          std::string f;
          out += b.multipoles(k, &f, first);
          first = false;
          if (k == -2) files.write("multipole.txt", f);
        }
      } else if (o == "--lidi") {
        const std::string v = st.value();
        std::string f;
        const bool y = v.find(":y") != std::string::npos;
        out += b.lidi(std::stoi(v.substr(0, 1)), y ? &f : nullptr);
        if (y) files.write("LIDI.txt", f);
      } else if (o == "--bom" || o == "--aom") {
        std::string f;
        out += o == "--bom" ? b.bom_txt(std::stoi(st.value()), &f) : b.aom_txt(std::stoi(st.value()), &f);
        files.write(o == "--bom" ? "BOM.txt" : "AOM.txt", f);
      } else if (o == "--mixed") {
        const std::string v = st.value();
        const size_t c = v.find(':');
        out += b.integrate_mixed(std::stoi(v.substr(0, c)), std::stoi(v.substr(c + 1)), par);
      } else if (o == "--mixed-multipoles") {
        const bool y = st.has_value();  // the only accepted value is "y"
        std::string m, am;
        out += b.multipoles_mixed(y ? &m : nullptr, y ? &am : nullptr);
        if (y) {
          files.write("multipole.txt", m);
          files.write("atom_moment.txt", am);
        }
      } else if (o == "--extbasin") {
        std::vector<std::pair<int, int>> q;
        const std::string v = st.value();
        std::stringstream ss(v == "none" ? "" : v);
        std::string t;
        while (std::getline(ss, t, ',')) {
          const size_t c = t.find(':');
          q.emplace_back(std::stoi(t.substr(0, c)), std::stoi(t.substr(c + 1)));
        }
        out += b.external_basin(files.read_cube("basin.cub"), q);
      } else if (o == "--help-helv") {
        const std::string v = st.value();
        const size_t c1 = v.find(':');
        double elf = 0.5, rho = 0.001;
        if (c1 != std::string::npos) {
          const size_t c2 = v.find(':', c1 + 1);
          elf = std::stod(v.substr(c1 + 1, c2 - c1 - 1));
          rho = std::stod(v.substr(c2 + 1));
        }
        out += b.help_helv(fragment_arg(v.substr(0, c1)), elf, rho);
      } else if (o == "--orbcomp") {
        std::vector<std::string> q;
        std::stringstream ss(st.value());
        std::string t;
        while (std::getline(ss, t, ';')) q.push_back(t);
        std::string f;
        out += b.orbital_composition(q, &f);
        if (!f.empty()) files.write("orbcomp.txt", f);
      } else if (o == "--elf-labels") out += b.elf_labels();
      else if (o == "--centers-from") b.set_multipole_centers_from(files.read_text(st.value()));
      else if (o == "--aim-charges") {
        std::string chg;
        out += aim_charges(wfn, std::stoi(st.value()), nullptr, &chg, nthreads);
        if (st.i + 1 < st.s.size() && st.s[st.i + 1].option == "--chg") {  // --chg right after: write <name>.chg
          ++st.i;
          files.write(stem + ".chg", chg);
          out += " Result have been saved to " + stem + ".chg in current folder\n"
                 " Columns 1 to 5 are name,X,Y,Z,charge respectively, coordinates are in Angstrom\n";
        }
      } else if (o == "--aim-di") out += aim_di(wfn, std::stoi(st.value()), 0.05, nullptr, nthreads);
      else throw std::invalid_argument("unknown option " + o);
    }
    result.report = out;
    result.value.function = b.function();
    result.value.attractors = b.attractor_positions();
    result.value.attractor_values = b.attractor_values();
    result.value.grid = {b.grid_origin(), b.grid_vectors(), b.grid_size()};
  });
}

namespace {
std::string trim_copy(const std::string& s) {
  const size_t a = s.find_first_not_of(" \t");
  if (a == std::string::npos) return "";
  return s.substr(a, s.find_last_not_of(" \t") - a + 1);
}

std::vector<std::string> split(const std::string& v, char c) {
  std::vector<std::string> r;
  std::string t;
  std::stringstream ss(v);
  while (std::getline(ss, t, c)) r.push_back(t);
  if (!v.empty() && v.back() == c) r.push_back("");
  return r;
}
}  // namespace

// Main menu 12 (quantitative molecular surface analysis): actions run in the given order on one Surface session.
Result<SurfaceCommandResult> run_surface(const std::string& path, const SessionArgs& a) {
  Result<SurfaceCommandResult> result;
  Files files(result.artifacts);
  return guarded(result, [&] {
    const Wavefunction wfn = read_wavefunction(path);
    result.meta = make_meta("surface", path, a.parameters);
    Surface sf(wfn, a.nthreads);
    std::string out;
    FuncParams par;
    for (Steps st{a.steps}; !st.done(); ++st.i) {
      const std::string& o = st.option();
      const std::string opt = st.has_value() ? st.value() : "";  // optional values: "" when omitted
      std::string f;
      if (o == "--nthreads") continue;
      else if (o == "--orbital") par.orbital = std::stoi(st.value()) - 1;
      else if (o == "--user") par.user.id = std::stoi(st.value());
      else if (o == "--user-par") set_user_parameter(par, st.value());
      else if (o == "--surface") {
        const auto t = split(st.value(), ':');
        const int type = std::stoi(t.at(0));
        if (type == 1) out += sf.set_surface(1, std::stod(t.at(1)));
        else if (type == 2) out += sf.set_surface(2, std::stod(t.at(2)), std::stoi(t.at(1)), par);
        else if (type == 5 || type == 6) out += sf.set_surface(type, 0.5, 1, {}, fragment_arg(t.at(1)));
        else if (type == 10) {
          const Cube c = files.read_cube(t.at(1));
          out += sf.set_surface(10, std::stod(t.at(2)), 1, {}, {}, &c);
        } else throw std::invalid_argument("--surface type must be 1, 2, 5, 6 or 10");
      } else if (o == "--mapped") {
        const std::string v = st.value();
        const size_t c = v.find(':');
        const int m = std::stoi(v.substr(0, c));
        const std::string arg = c == std::string::npos ? "" : v.substr(c + 1);
        if (m == 3) {
          std::vector<std::pair<std::string, double>> q;
          std::istringstream in(files.read_text(arg));
          std::string line;
          while (static_cast<int>(q.size()) < wfn.natoms() && std::getline(in, line)) {
            std::istringstream ls(line);
            std::string nm;
            double x, y, z, ch;
            if (ls >> nm >> x >> y >> z >> ch) q.emplace_back(nm, ch);
          }
          out += sf.set_mapped(3, q);
        } else if (m == 5) out += sf.set_mapped(5, {}, std::stod(arg));
        else if (m == 6) {
          const auto x = parse_list(arg);
          if (x.size() == 3) out += sf.set_mapped(6, {}, 0.85, static_cast<int>(x[0]), x[1], x[2]);
          else out += sf.set_mapped(6);
        } else out += sf.set_mapped(m, {}, 0.85, 20, 2.5, 1.5, par);
      } else if (o == "--spacing") sf.set_spacing(std::stod(st.value()));
      else if (o == "--vdw-scale") sf.set_vdw_scale(std::stod(st.value()));
      else if (o == "--toggle-elim") sf.toggle_elimination(opt.empty() ? 0 : std::stod(opt));
      else if (o == "--nbisec") sf.set_bisections(std::stoi(st.value()));
      else if (o == "--analyze") out += sf.analyze(true);
      else if (o == "--analyze-nomap") out += sf.analyze(false);
      else if (o == "--surf-cube") { out += sf.surf_cube(&f); files.write("surf.cub", f); }
      else if (o == "--extrema-txt") { out += sf.extrema_txt(&f); files.write("surfanalysis.txt", f); }
      else if (o == "--extrema-pdb") { out += sf.extrema_pdb(&f); files.write("surfanalysis.pdb", f); }
      else if (o == "--discard-min") out += sf.discard_minima(st.value());
      else if (o == "--discard-max") out += sf.discard_maxima(st.value());
      else if (o == "--vtx-pdb" || o == "--vtx-pdb-conect") {
        out += sf.vtx_pdb(o == "--vtx-pdb-conect", opt.empty() ? 1.0 : std::stod(opt), &f);
        files.write("vtx.pdb", f);
      } else if (o == "--vtx-txt") { out += sf.vtx_txt(&f); files.write("vtx.txt", f); }
      else if (o == "--vtx-pqr") {
        std::string e;
        out += sf.vtx_pqr(&f, &e);
        files.write("extrema.pqr", e);
        files.write("vtx.pqr", f);
      } else if (o == "--area-range") {  // FRAG;lo,hi;n[;unit]  (FRAG empty or "all" = whole surface)
        const auto t = split(st.value(), ';');
        const std::string fr = trim_copy(t.at(0));
        const auto r = parse_list(t.at(1));
        out += sf.area_in_range(fr.empty() || fr == "all" ? std::vector<int>{} : fragment_arg(fr), r.at(0), r.at(1),
                                std::stoi(t.at(2)), t.size() > 3 ? std::stoi(t[3]) : 1);
      } else if (o == "--dist") out += sf.distances(st.value());
      else if (o == "--atom-props") {
        const bool y = opt == "y";
        out += sf.local_properties({}, true, y ? &f : nullptr);
        if (y) files.write("locsurf.pqr", f);
      } else if (o == "--frag-props") {
        const std::string v = st.value();
        const size_t c = v.find(":y");
        out += sf.local_properties(fragment_arg(v.substr(0, c)), false, c != std::string::npos ? &f : nullptr);
        if (c != std::string::npos) files.write("locsurf.pqr", f);
      } else if (o == "--mapfunc-cube") { out += sf.mapfunc_cube(&f); files.write("mapfunc.cub", f); }
      else if (o == "--extreme-area") {
        const auto x = parse_list(st.value());
        out += sf.extreme_area(static_cast<int>(x.at(0)), static_cast<int>(x.at(1)), x.at(2), &f);
        files.write("selsurf.pqr", f);
      } else if (o == "--surf-basins") { out += sf.surface_basins(&f); files.write("surfbasin.pdb", f); }
      else if (o == "--tri-pdb") { out += sf.tri_pdb(&f); files.write("tri.pdb", f); }
      else if (o == "--discard-ext" || o == "--merge-ext") {
        const std::string v = st.value();
        const size_t c = v.find(':');
        const int t = std::stoi(v.substr(0, c));
        out += o == "--discard-ext" ? sf.discard_extrema(t, fragment_arg(v.substr(c + 1)))
                                    : sf.merge_extrema(t, fragment_arg(v.substr(c + 1)));
      } else if (o == "--contact-in" || o == "--contact-out") {
        const std::string v = st.value();
        const size_t c = v.find(':');
        const std::string l = v.substr(0, c);
        out += sf.set_contact_atoms(o == "--contact-in", l.empty() ? std::vector<int>{} : fragment_arg(l),
                                    c == std::string::npos ? "" : v.substr(c + 1));
      } else if (o == "--contacts") {
        const bool fl = opt == "files";
        std::vector<std::pair<std::string, std::string>> cf;
        out += sf.contact_analysis(fl ? &cf : nullptr);
        for (auto& [n, t] : cf) files.write(n, std::move(t));
      } else if (o == "--element-contacts") out += sf.element_contacts();
      else throw std::invalid_argument("unknown option " + o);
    }
    result.report = out;
    int ntri = 0;
    for (char e : sf.eliminated_triangles()) ntri += e ? 0 : 1;
    result.value.num_vertices = sf.num_vertices();
    result.value.num_triangles = ntri;
    result.value.area = sf.area();
    result.value.volume = sf.volume();
  });
}

}  // namespace openmtf

// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
// pybind11 module openmtf._core. Orbital indices are 1-based (same as the CLI and Multiwfn).
#include "openmtf/threads.hpp"
#include <algorithm>
#include <cstdlib>
#include <pybind11/eigen.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "openmtf/command_spec.hpp"
#include "openmtf/density.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/excitation.hpp"
#include "openmtf/excitation_analysis.hpp"
#include "openmtf/errors.hpp"
#include "openmtf/grids.hpp"
#include "openmtf/gridproc.hpp"
#include "openmtf/weak.hpp"
#include "openmtf/intgrid.hpp"
#include "openmtf/integrals.hpp"
#include "openmtf/io.hpp"
#include "openmtf/matrix_analysis.hpp"
#include "openmtf/nbo.hpp"
#include "openmtf/cmbis.hpp"
#include "openmtf/fuzzy.hpp"
#include "openmtf/fuzzy_bond.hpp"
#include "openmtf/esp_fit.hpp"
#include "openmtf/pilot_commands.hpp"
#include "openmtf/population_commands.hpp"
#include "openmtf/point_report.hpp"
#include "openmtf/render.hpp"
#include "openmtf/realspace.hpp"
#include "openmtf/topology.hpp"
#include "openmtf/basin.hpp"
#include "openmtf/surface.hpp"
#include "openmtf/session_commands.hpp"
#include "openmtf/batch5_commands.hpp"
#include "openmtf/geometry.hpp"
#include "openmtf/export.hpp"
#include "openmtf/qcinput.hpp"
#include "openmtf/scfmon.hpp"
#include "openmtf/spectrum.hpp"
#include "openmtf/cp2k_input.hpp"
#include "openmtf/modwfn.hpp"
#include "openmtf/otherfunc.hpp"
#include "openmtf/orbtools.hpp"

namespace py = pybind11;
using namespace openmtf;

namespace {

std::vector<Vec3> to_points(const py::array_t<double, py::array::c_style | py::array::forcecast>& a,
                            const std::string& unit) {
  if (!(a.ndim() == 2 && a.shape(1) == 3) && !(a.ndim() == 1 && a.shape(0) == 3))
    throw std::invalid_argument("points must have shape (n, 3) or (3,)");
  double f;
  if (unit == "bohr") f = 1.0;
  else if (unit == "angstrom") f = 1.0 / kBohrToAngstrom;
  else throw std::invalid_argument("unit must be 'bohr' or 'angstrom'");
  const auto n = a.ndim() == 1 ? 1 : a.shape(0);
  std::vector<Vec3> p(static_cast<size_t>(n));
  const double* d = a.data();
  for (py::ssize_t i = 0; i < n; ++i) p[static_cast<size_t>(i)] = {d[3 * i] * f, d[3 * i + 1] * f, d[3 * i + 2] * f};
  return p;
}

double unit_factor(const std::string& unit) {
  if (unit == "bohr") return 1.0;
  if (unit == "angstrom") return 1.0 / kBohrToAngstrom;
  throw std::invalid_argument("unit must be 'bohr' or 'angstrom'");
}

/// user_par: "NAME=VALUE", a list of them, or a dict; a sequence as value is joined by commas.
void set_user_parameters(FuncParams& p, const py::handle& value) {
  if (value.is_none()) return;
  if (py::isinstance<py::str>(value)) return set_user_parameter(p, py::str(value));
  if (!py::isinstance<py::dict>(value)) {
    for (const auto& x : value) set_user_parameter(p, py::str(x));
    return;
  }
  for (const auto& x : value.cast<py::dict>()) {
    std::string text;
    if (py::isinstance<py::list>(x.second) || py::isinstance<py::tuple>(x.second)) {
      for (const auto& y : x.second) text += (text.empty() ? "" : ",") + std::string(py::str(y));
    } else {
      text = py::str(x.second);
    }
    set_user_parameter(p, std::string(py::str(x.first)) + "=" + text);
  }
}

FuncParams user_func_params(int orbital, int user, const py::object& user_par) {
  FuncParams p;
  p.orbital = orbital - 1;
  p.user.id = user;
  set_user_parameters(p, user_par);
  return p;
}

FuncParams func_params(py::kwargs kw) {
  FuncParams p;
  for (const auto& item : kw) {
    const std::string key = py::str(item.first);
    const py::object value = py::reinterpret_borrow<py::object>(item.second);
    if (key == "orbital") {
      const int orbital = value.cast<int>();
      if (orbital < 1) throw std::invalid_argument("orbital must be 1-based");
      p.orbital = orbital - 1;
    } else if (key == "esp_code") {
      const std::string code = py::str(value);
      if (code == "libreta") p.esp_code = EspCode::Libreta;
      else if (code == "old") p.esp_code = EspCode::Old;
      else throw std::invalid_argument("esp_code must be 'libreta' or 'old'");
    } else if (key == "laplfac") p.laplfac = value.cast<double>();
    else if (key == "spin_polarization") p.spin_polarization = value.cast<bool>();
    else if (key == "rdg_maxrho") p.rdg_maxrho = value.cast<double>();
    else if (key == "elflol_type") p.elflol_type = value.cast<int>();
    else if (key == "elf_addminimal") p.elf_addminimal = value.cast<bool>();
    else if (key == "iri_rhocut") p.iri_rhocut = value.cast<double>();
    else if (key == "iri_exponent") p.iri_exponent = value.cast<double>();
    else if (key == "ref") {
      const auto r = value.cast<std::array<double, 3>>();
      p.ref = {r[0], r[1], r[2]};
    } else if (key == "pairfunctype") p.pairfunctype = value.cast<int>();
    else if (key == "paircorrtype") p.paircorrtype = value.cast<int>();
    else if (key == "srcfuncmode") p.srcfuncmode = value.cast<int>();
    else if (key == "edr_d") p.edr_d = value.cast<double>();
    else if (key == "edr_n") p.edr_n = value.cast<int>();
    else if (key == "edr_start") p.edr_start = value.cast<double>();
    else if (key == "edr_inc") p.edr_inc = value.cast<double>();
    else if (key == "vdw_probe") p.vdw_probe = value.cast<int>();
    else if (key == "user") p.user.id = value.cast<int>();
    else if (key == "user_par") set_user_parameters(p, value);
    else throw std::invalid_argument("unknown function parameter: " + key);
  }
  return p;
}

EvalOptions eval_options(int nthreads) {
  EvalOptions o;
  o.nthreads = resolve_nthreads(nthreads);
  return o;
}

Eigen::MatrixXd points_matrix(const std::vector<Vec3>& points) {
  Eigen::MatrixXd m(static_cast<Eigen::Index>(points.size()), 3);
  for (size_t i = 0; i < points.size(); ++i)
    for (int c = 0; c < 3; ++c) m(static_cast<Eigen::Index>(i), c) = points[i][static_cast<size_t>(c)];
  return m;
}

py::array_t<double> grid_array(const Eigen::VectorXd& values, int nx, int ny, int nz) {
  py::array_t<double> a({nx, ny, nz});
  auto out = a.mutable_unchecked<3>();
  for (int i = 0; i < nx; ++i)
    for (int j = 0; j < ny; ++j)
      for (int k = 0; k < nz; ++k)
        out(i, j, k) = values(static_cast<Eigen::Index>(i + nx * (j + ny * k)));
  return a;
}

py::dict cube_dict(const Cube& c) {
  py::dict d;
    d["title1"] = c.title1; d["title2"] = c.title2;
    d["nx"] = c.nx; d["ny"] = c.ny; d["nz"] = c.nz;
    d["origin"] = Eigen::Vector3d(c.org[0], c.org[1], c.org[2]);
    Eigen::MatrixXd axes(3, 3);
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) axes(i, j) = c.axes[static_cast<size_t>(i)][static_cast<size_t>(j)];
    d["axes"] = axes;
    py::list atoms;
    for (const auto& a : c.atoms) {
      py::dict x;
      x["Z"] = a.Z;
      x["charge"] = a.nuclear_charge;
      x["xyz_bohr"] = Eigen::Vector3d(a.xyz_bohr[0], a.xyz_bohr[1], a.xyz_bohr[2]);
      atoms.append(x);
    }
    d["atoms"] = atoms;
    d["values"] = grid_array(c.values, c.nx, c.ny, c.nz);
  return d;
}

py::dict gridspec_dict(const GridSpec& g) {
  py::dict d;
  d["origin"] = Eigen::Vector3d(g.org[0], g.org[1], g.org[2]);
  d["spacing"] = Eigen::Vector3d(g.dx, g.dy, g.dz);
  d["n"] = std::vector<int>{g.nx, g.ny, g.nz};
  return d;
}

Cube dict_cube(const py::dict& d) {  // inverse of cube_dict
  Cube c;
  if (d.contains("title1")) c.title1 = d["title1"].cast<std::string>();
  if (d.contains("title2")) c.title2 = d["title2"].cast<std::string>();
  const auto org = d["origin"].cast<Eigen::Vector3d>();
  c.org = {org[0], org[1], org[2]};
  const auto axes = d["axes"].cast<Eigen::MatrixXd>();
  if (axes.rows() != 3 || axes.cols() != 3) throw std::invalid_argument("cube axes must be 3x3");
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) c.axes[static_cast<size_t>(i)][static_cast<size_t>(j)] = axes(i, j);
  for (const auto& h : d["atoms"].cast<py::list>()) {
    const py::dict x = h.cast<py::dict>();
    Atom a;
    a.Z = x["Z"].cast<int>();
    a.nuclear_charge = x["charge"].cast<double>();
    const auto r = x["xyz_bohr"].cast<Eigen::Vector3d>();
    a.xyz_bohr = {r[0], r[1], r[2]};
    c.atoms.push_back(a);
  }
  const auto v = d["values"].cast<py::array_t<double, py::array::c_style | py::array::forcecast>>();
  if (v.ndim() != 3) throw std::invalid_argument("cube values must be a (nx, ny, nz) array");
  c.nx = static_cast<int>(v.shape(0));
  c.ny = static_cast<int>(v.shape(1));
  c.nz = static_cast<int>(v.shape(2));
  c.values.resize(static_cast<Eigen::Index>(c.nx) * c.ny * c.nz);
  const auto in = v.unchecked<3>();
  for (int i = 0; i < c.nx; ++i)
    for (int j = 0; j < c.ny; ++j)
      for (int k = 0; k < c.nz; ++k) c.values(static_cast<Eigen::Index>(i + c.nx * (j + c.ny * k))) = in(i, j, k);
  return c;
}

py::dict report_dict(const PointReport& r, const PointReportOptions& opt, bool as_text) {
  py::dict d;
  d["has_wavefunction"] = r.has_wavefunction;
#define OPENMTF_SCALAR(name) d[#name] = r.name
  OPENMTF_SCALAR(rho); OPENMTF_SCALAR(rho_alpha); OPENMTF_SCALAR(rho_beta); OPENMTF_SCALAR(spin);
  OPENMTF_SCALAR(kinetic_g); OPENMTF_SCALAR(kinetic_k); OPENMTF_SCALAR(potential_energy);
  OPENMTF_SCALAR(energy_density); OPENMTF_SCALAR(laplacian); OPENMTF_SCALAR(elf); OPENMTF_SCALAR(lol);
  OPENMTF_SCALAR(info_entropy); OPENMTF_SCALAR(iri); OPENMTF_SCALAR(rdg); OPENMTF_SCALAR(rdg_promol);
  OPENMTF_SCALAR(sign_l2_rho); OPENMTF_SCALAR(sign_l2_rho_promol); OPENMTF_SCALAR(pair); OPENMTF_SCALAR(source);
  OPENMTF_SCALAR(orbital_value); OPENMTF_SCALAR(alie); OPENMTF_SCALAR(vdw); OPENMTF_SCALAR(delta_g_promol);
  OPENMTF_SCALAR(delta_g_hirshfeld); OPENMTF_SCALAR(user_function); OPENMTF_SCALAR(esp_nuclear);
  OPENMTF_SCALAR(esp_electrons); OPENMTF_SCALAR(esp_total); OPENMTF_SCALAR(esp_total_skip);
#undef OPENMTF_SCALAR
  d["has_esp_skip"] = r.has_esp_skip;
  d["kinetic_g_xyz"] = Eigen::Vector3d(r.kinetic_g_xyz[0], r.kinetic_g_xyz[1], r.kinetic_g_xyz[2]);
  py::dict selected;
  selected["value"] = r.selected.value;
  selected["grad"] = r.selected.grad;
  selected["hess"] = r.selected.hess;
  d["selected"] = selected;
  d["hessian_eigenvalues"] = r.hessian_eigenvalues;
  d["hessian_eigenvectors"] = r.hessian_eigenvectors;
  d["hessian_determinant"] = r.hessian_determinant;
  d["ellipticity"] = r.ellipticity;
  d["eta"] = r.eta;
  d["stiffness"] = r.stiffness;
  d["stress"] = r.stress;
  d["stress_eigenvalues"] = r.stress_eigenvalues;
  d["stress_eigenvectors"] = r.stress_eigenvectors;
  d["stress_stiffness"] = r.stress_stiffness;
  d["stress_polarizability"] = r.stress_polarizability;
  py::list orbitals;
  for (const auto& o : r.alie_orbitals) {
    py::dict x;
    x["orbital"] = o.orbital;
    x["energy"] = o.energy;
    x["occupation"] = o.occupation;
    x["contribution"] = o.contribution;
    x["spin"] = o.spin;
    orbitals.append(x);
  }
  d["alie_orbitals"] = orbitals;
  if (as_text) d["text"] = format_point_report(r, opt);
  return d;
}


// P8-M2 openmtf.run(): keyword names, defaults and choices come from the command registry, the computation and
// the envelope from the same run_*() and render_json() the CLI uses, so CLI and Python return the same result.
class RunArgs {
 public:
  RunArgs(const CommandSpec& spec, const py::kwargs& kw) : spec_(spec), kw_(kw) {
    for (const auto& item : kw) {
      const std::string key = py::str(item.first);
      bool known = false;
      for (const auto& o : spec.options) known = known || o.python_name == key;
      if (!known) throw py::type_error("run('" + spec.name + "') got an unexpected keyword argument '" + key + "'");
    }
  }
  bool has(const char* name) const { return kw_.contains(name) && !kw_[name].is_none(); }
  py::object get(const char* name) const { return kw_[name]; }
  const OptionSpec& option(const char* name) const {
    for (const auto& o : spec_.options)
      if (o.python_name == name) return o;
    throw std::logic_error(std::string("registry has no Python name ") + name);
  }
  std::string default_text(const char* name) const {
    const OptionSpec& o = option(name);
    if (o.required && !has(name)) throw py::type_error("run('" + spec_.name + "') requires the keyword argument '" +
                                                       name + "'");
    return o.default_value;
  }
  int integer(const char* name) const {
    const OptionSpec& o = option(name);
    const int v = has(name) ? get(name).cast<int>() : std::stoi(default_text(name));
    if (!o.choices.empty() &&
        std::find(o.choices.begin(), o.choices.end(), std::to_string(v)) == o.choices.end())
      throw std::invalid_argument(std::string(name) + " must be one of the registry choices");
    return v;
  }
  double real(const char* name) const { return has(name) ? get(name).cast<double>() : std::stod(default_text(name)); }
  std::string text(const char* name) const {
    const OptionSpec& o = option(name);
    const std::string v = has(name) ? std::string(py::str(get(name))) : default_text(name);
    if (!o.choices.empty() && std::find(o.choices.begin(), o.choices.end(), v) == o.choices.end())
      throw std::invalid_argument(std::string(name) + " must be one of the registry choices");
    return v;
  }
  bool boolean(const char* name) const { return has(name) && get(name).cast<bool>(); }
  std::vector<int> int_list(const char* name) const {
    return has(name) ? get(name).cast<std::vector<int>>() : std::vector<int>{};
  }
  std::vector<Vec3> points() const {
    if (!has("points")) throw py::type_error("run('" + spec_.name + "') requires the keyword argument 'points'");
    return to_points(get("points").cast<py::array_t<double, py::array::c_style | py::array::forcecast>>(), "bohr");
  }
  Vec3 ref() const {
    if (!has("ref")) return parse_reference_point(default_text("ref"));
    if (py::isinstance<py::str>(get("ref"))) return parse_reference_point(py::str(get("ref")));
    const auto r = get("ref").cast<std::array<double, 3>>();
    return {r[0], r[1], r[2]};
  }

 private:
  const CommandSpec& spec_;
  const py::kwargs& kw_;
};

py::object envelope_dict(const std::string& json, const std::vector<Artifact>& artifacts) {
  py::object d = py::module_::import("json").attr("loads")(json);
  py::list list = d["artifacts"];
  for (std::size_t i = 0; i < artifacts.size() && i < static_cast<std::size_t>(py::len(list)); ++i)
    list[i]["content"] = artifacts[i].content;
  return d;
}

template <class T>
py::object envelope_of(const Result<T>& r) {
  return envelope_dict(render_json(r, JsonMode::envelope), r.artifacts);
}

/// Keyword arguments of openmtf.run() as command-line tokens, so that they pass the same registry checks as the CLI
/// (collect_arguments) and the same conversion to the command's argument struct (P8-M4). Unknown keywords and missing
/// required keywords raise TypeError; malformed values raise ValueError (the CLI's usage errors).
namespace {
/// A value as one command-line token: lists and tuples joined by commas (LIST, i,j, x,y,z).
std::string token_of(const py::handle& value) {
  if (py::isinstance<py::list>(value) || py::isinstance<py::tuple>(value)) {
    std::string text;
    for (const auto& x : value) text += (text.empty() ? "" : ",") + std::string(py::str(x));
    return text;
  }
  if (py::isinstance<py::bool_>(value)) return value.cast<bool>() ? "1" : "0";
  return py::str(value);
}

/// One option occurrence: flag (True/False), optional value (True = without value), arity > 1 (a sequence of that
/// many values), otherwise one value.
void append_option(std::vector<std::string>& tokens, const OptionSpec& o, const py::handle& value) {
  if (value.is_none()) return;
  if (o.kind == OptionKind::flag) {
    if (value.cast<bool>()) tokens.push_back(o.name);
    return;
  }
  if (o.optional_value && py::isinstance<py::bool_>(value)) {
    if (value.cast<bool>()) tokens.push_back(o.name);
    return;
  }
  tokens.push_back(o.name);
  if (o.arity > 1 && (py::isinstance<py::list>(value) || py::isinstance<py::tuple>(value)) &&
      static_cast<int>(py::len(value)) == o.arity) {
    for (const auto& x : value) tokens.push_back(token_of(x));
    return;
  }
  tokens.push_back(token_of(value));
}

const OptionSpec* python_option(const CommandSpec& spec, const std::string& key) {
  for (const auto& x : spec.options)
    if (!x.python_name.empty() && x.python_name == key) return &x;
  return nullptr;
}
}  // namespace

/// Keyword arguments of openmtf.run() as command-line tokens, so that they pass the same registry checks as the CLI
/// (collect_arguments) and the same conversion to the command's argument struct (P8-M4). Unknown keywords and missing
/// required keywords raise TypeError; malformed values raise ValueError (the CLI's usage errors).
/// A repeatable option takes a list of occurrences (frag=["1-3", "c"]). Commands whose options are ordered actions
/// (topo, basin, surface) take them in keyword order, and `steps=[(keyword, value), ...]` for repeated actions.
ArgValues run_arguments(const CommandSpec& spec, const py::kwargs& kw) {
  std::vector<std::string> tokens{"openmtf", spec.name, "<input>"};
  for (const auto& item : kw) {
    const std::string key = py::str(item.first);
    if (key == "steps" && spec.ordered) {
      for (const auto& step : item.second) {
        const auto pair = step.cast<py::tuple>();
        if (py::len(pair) != 2) throw py::type_error("run('" + spec.name + "'): steps are (keyword, value) pairs");
        const std::string k = py::str(pair[0]);
        const OptionSpec* o = python_option(spec, k);
        if (!o) throw py::type_error("run('" + spec.name + "') got an unexpected step '" + k + "'");
        append_option(tokens, *o, pair[1]);
      }
      continue;
    }
    const OptionSpec* o = python_option(spec, key);
    if (!o) throw py::type_error("run('" + spec.name + "') got an unexpected keyword argument '" + key + "'");
    const py::handle value = item.second;
    if (o->repeatable && !spec.ordered && (py::isinstance<py::list>(value) || py::isinstance<py::tuple>(value))) {
      for (const auto& x : value) append_option(tokens, *o, x);
      continue;
    }
    append_option(tokens, *o, value);
  }
  for (const auto& o : spec.options)
    if (o.required && std::find(tokens.begin(), tokens.end(), o.name) == tokens.end())
      throw py::type_error("run('" + spec.name + "') requires the keyword argument '" + o.python_name + "'");
  std::vector<const char*> argv;
  for (const auto& t : tokens) argv.push_back(t.c_str());
  return collect_arguments(spec, static_cast<int>(argv.size()), argv.data(), 3);
}

/// P8-M4 batch 3: gridproc, weak, igm, topo, basin, surface. A failure raises ValueError (invalid input) or
/// RuntimeError; what was produced before it is not returned.
py::object run_p4(const std::string& command, const std::string& path, const ArgValues& v) {
  auto run = [&](auto&& fn) -> py::object {
    try {
      decltype(fn()) r;
      {
        py::gil_scoped_release nogil;
        r = fn();
      }
      return envelope_of(r);
    } catch (const CommandFailure& f) {
      if (f.invalid_argument) throw py::value_error(f.what());
      throw std::runtime_error(f.what());
    }
  };
  if (command == "weak") {
    const WeakArgs a = weak_args(v);
    return run([&] { return run_weak(path, a); });
  }
  if (command == "igm") {
    const IgmArgs a = igm_args(v);
    return run([&] { return run_igm(path, a); });
  }
  if (command == "gridproc") {
    const GridprocArgs a = gridproc_args(v);
    return run([&] { return run_gridproc(path, a); });
  }
  const SessionArgs a = session_args(v);
  if (command == "topo") return run([&] { return run_topo(path, a); });
  if (command == "basin") return run([&] { return run_basin(path, a); });
  return run([&] { return run_surface(path, a); });
}

py::object run_b4(const std::string& command, const std::string& path, const ArgValues& v) {
  auto run = [&](auto&& fn) -> py::object {
    try {
      decltype(fn()) r;
      {
        py::gil_scoped_release nogil;
        r = fn();
      }
      return envelope_of(r);
    } catch (const CommandFailure& f) {
      if (f.invalid_argument) throw py::value_error(f.what());
      throw std::runtime_error(f.what());
    }
  };
  if (command == "geom") return run([&] { return run_geom(path, session_args(v)); });
  if (command == "modwfn") return run([&] { return run_modwfn(path, session_args(v)); });
  return run([&] { return run_action_session(command, path, action_session_args(v)); });
}

py::object run_b5(const std::string& command, const std::string& path, const ArgValues& v) {
  auto run = [&](auto&& fn) -> py::object {
    try {
      decltype(fn()) r;
      {
        py::gil_scoped_release nogil;
        r = fn();
      }
      return envelope_of(r);
    } catch (const CommandFailure& f) {
      if (f.invalid_argument) throw py::value_error(f.what());
      throw std::runtime_error(f.what());
    }
  };
  if (command == "point-report") return run([&] { return run_point_report(path, v); });
  if (command == "intgrid") return run([&] { return run_intgrid(path, v); });
  if (command == "line") return run([&] { return run_line(path, v); });
  if (command == "plane") return run([&] { return run_plane(path, v); });
  if (command == "grid") return run([&] { return run_grid(path, v); });
  if (command == "aom") return run([&] { return run_aom(path, v); });
  if (command == "nbo") return run([&] { return run_nbo(path, v); });
  if (command == "excitation") return run([&] { return run_excitation(path, v); });
  if (command == "spectrum") return run([&] { return run_spectrum(path, v); });
  if (command == "dos") return run([&] { return run_dos(path, v); });
  if (command == "polar") return run([&] { return run_polar(path, v); });
  if (command == "aigm") return run([&] { return run_aigm(path, v); });
  if (command == "anci") return run([&] { return run_anci(path, v); });
  if (command == "vdwpot") return run([&] { return run_vdwpot(path, v); });
  if (command == "fuzzy") return run([&] { return run_fuzzy(path, v); });
  if (command == "export") return run([&] { return run_export(path, v); });
  return run([&] { return run_scfmon(path, v); });
}

py::object run_population(const std::string& command, const std::string& path, const ArgValues& v) {
  if (command == "chgint") {
    const ChgintArgs a = chgint_args(v);
    Result<ChargeInteraction> r;
    {
      py::gil_scoped_release nogil;
      r = run_chgint(path, a);
    }
    return envelope_of(r);
  }
  const Wavefunction w = read_wavefunction(path);
  if (command == "charge") {
    const ChargeArgs a = charge_args(v);
    Result<ChargeCommandResult> r;
    {
      py::gil_scoped_release nogil;
      r = run_charge(w, a);
    }
    return envelope_of(r);
  }
  if (command == "orbcomp") {
    const OrbcompArgs a = orbcomp_args(v);
    Result<OrbcompCommandResult> r;
    {
      py::gil_scoped_release nogil;
      r = run_orbcomp(w, a);
    }
    return envelope_of(r);
  }
  const BondorderArgs a = bondorder_args(v);
  Result<BondorderCommandResult> r;
  {
    py::gil_scoped_release nogil;
    r = run_bondorder(w, a);
  }
  return envelope_of(r);
}

py::object run_command(const std::string& command, const std::string& path, const py::kwargs& kw) {
  const CommandSpec* spec = find_command_spec(command);
  if (!spec) throw py::value_error("unknown command '" + command + "'; openmtf.command_specs() lists them");
  if (spec->status != CommandStatus::stable) {
    std::string alt;
    for (const auto& a : spec->python_api) alt += (alt.empty() ? "" : ", ") + a;
    throw Unsupported("openmtf.run('" + command + "') is not available yet (legacy command" +
                      (alt.empty() ? std::string(")") : "; use " + alt + ")"));
  }
  if (command == "charge" || command == "orbcomp" || command == "bondorder" || command == "chgint")
    return run_population(command, path, run_arguments(*spec, kw));
  if (command == "weak" || command == "igm" || command == "gridproc" || command == "topo" || command == "basin" ||
      command == "surface")
    return run_p4(command, path, run_arguments(*spec, kw));
  if (command == "geom" || command == "modwfn" || command == "adndp" || command == "cda" || command == "cdft" ||
      command == "etsnocv" || command == "other")
    return run_b4(command, path, run_arguments(*spec, kw));
  if (command == "point-report" || command == "intgrid" || command == "line" || command == "plane" ||
      command == "grid" || command == "aom" || command == "nbo" || command == "excitation" || command == "spectrum" || command == "dos" || command == "polar" || command == "aigm" ||
      command == "anci" || command == "vdwpot" || command == "fuzzy" || command == "export" || command == "scfmon")
    return run_b5(command, path, run_arguments(*spec, kw));
  const RunArgs a(*spec, kw);
  const Wavefunction w = read_wavefunction(path);
  if (command == "info") return envelope_of(run_info(w, a.boolean("with_coef")));
  if (command == "orthonorm") return envelope_of(run_orthonorm(w));
  const int nthreads = resolve_nthreads(a.integer("nthreads"));
  if (command == "point") {
    auto pts = a.points();
    const double unit = unit_factor(a.text("unit"));
    const int deriv = a.integer("deriv");
    const auto orbitals = a.int_list("orbitals");
    check_orbital_list(w, orbitals);
    Result<PointResult> r;
    {
      py::gil_scoped_release nogil;
      r = run_point(w, std::move(pts), unit, deriv, orbitals, nthreads);
    }
    return envelope_of(r);
  }
  FuncParams par;
  par.edr_d = a.real("edr_d");
  par.ref = a.ref();
  par.user.id = a.integer("user");
  if (a.has("user_par")) set_user_parameters(par, a.get("user_par"));
  const int func = a.integer("func");
  const int orbital1 = a.has("orbital") ? a.get("orbital").cast<int>() : 0;
  if (command == "func") {
    auto pts = a.points();
    const double unit = unit_factor(a.text("unit"));
    par.esp_code = a.text("esp_code") == "old" ? EspCode::Old : EspCode::Libreta;
    par = checked_func_params(w, func, orbital1, par);
    Result<FuncResult> r;
    {
      py::gil_scoped_release nogil;
      r = run_func(w, std::move(pts), unit, func, par, nthreads);
    }
    return envelope_of(r);
  }
  if (command == "integrate") {
    par = checked_func_params(w, func, orbital1, par);
    const int radpot = a.integer("radpot"), sphpot = a.integer("sphpot");
    const double radcut = a.real("radcut");
    Result<IntegrateCommandResult> r;
    {
      py::gil_scoped_release nogil;
      r = run_integrate(w, func, par, radpot, sphpot, radcut, nthreads);
    }
    return envelope_of(r);
  }
  throw std::logic_error("stable command without a Python runner: " + command);
}
}  // namespace

PYBIND11_MODULE(_core, m) {
  m.doc() = "openMTF core (C++20 rewrite of Multiwfn; cite T. Lu, F. Chen, J. Comput. Chem. 33, 580 (2012); "
            "T. Lu, J. Chem. Phys. 161, 082503 (2024))";
  py::register_exception<ParseError>(m, "ParseError", PyExc_ValueError);
  py::register_exception<Unsupported>(m, "Unsupported", PyExc_NotImplementedError);

  py::class_<Wavefunction>(m, "Wavefunction")
      .def_readonly("path", &Wavefunction::source_path)
      .def_readonly("format", &Wavefunction::format)
      .def_readonly("title", &Wavefunction::title)
      .def_property_readonly("kind", [](const Wavefunction& w) { return static_cast<int>(w.kind); },
                             "Multiwfn wfntype 0..4")
      .def_property_readonly("kind_name", [](const Wavefunction& w) { return std::string(to_string(w.kind)); })
      .def_property_readonly("natoms", &Wavefunction::natoms)
      .def_property_readonly("nprims", &Wavefunction::nprims)
      .def_property_readonly("nmo", &Wavefunction::nmo)
      .def_property_readonly("nbasis", [](const Wavefunction& w) { return w.basis ? w.basis->nbasis() : 0; })
      .def_property_readonly("Z", [](const Wavefunction& w) {
        std::vector<int> z;
        for (const auto& a : w.atoms) z.push_back(a.Z);
        return z;
      })
      .def_property_readonly("nuclear_charges", [](const Wavefunction& w) {
        std::vector<double> q;
        for (const auto& a : w.atoms) q.push_back(a.nuclear_charge);
        return q;
      })
      .def_property_readonly("atomic_numbers", [](const Wavefunction& w) {
        std::vector<int> z;
        for (const auto& a : w.atoms) z.push_back(a.Z);
        return z;
      })
      .def_property_readonly("cell", [](const Wavefunction& w) {
        py::dict d;
        d["dims"] = w.cell.dims;
        Eigen::Matrix3d v;
        for (int i = 0; i < 3; ++i)
          for (int c = 0; c < 3; ++c) v(i, c) = w.cell.v[static_cast<size_t>(i)][static_cast<size_t>(c)];
        d["vectors_bohr"] = v;
        return d;
      }, "periodic cell: dims (0 isolated, 1-3) and cell vectors as rows (Bohr)")
      .def("copy", [](const Wavefunction& w) { return Wavefunction(w); })
      // ---- main menu 26 (geometry) and structure export; operations change this object and return the screen text
      .def("xyz_text", &xyz_text)
      .def("pdb_text", &pdb_text)
      .def("cif_text", &cif_text)
      .def("cp2k_overlap_text", &cp2k_overlap_text, "CP2Kmate 6: CP2K_overlap.txt")
      // ---- 100 -> 2 file writers: the text of the file the original writes
      .def("pqr_text", &pqr_text)
      .def("pdb_boundary_text", &pdb_boundary_text, "100 -> 2 -> 1a (pdb with boundary images)")
      .def("chg_text", &chg_text)
      .def("cml_text", &cml_text, py::arg("bohr") = false)
      .def("gro_text", &gro_text)
      .def("poscar_text", &poscar_text, py::arg("title"))
      .def("wfx_text", &wfx_text)
      .def("molden_text", &molden_text, py::arg("date_time") = "")
      .def("mkl_text", &mkl_text, py::arg("for_orca") = false)
      .def("nbo47_text", [](const Wavefunction& w, const std::string& fock) {
        std::optional<FockMatrices> f;
        if (fock == "gen") f = fock_from_orbitals(w);
        else if (!fock.empty()) f = load_fock_file(w, fock);
        return nbo47_text(w, f);
      }, py::arg("fock") = "", "100 -> 2 -> 8; fock: '' (no $FOCK), 'gen' (from the orbitals) or a Fock file")
      // ---- fixed-template input files of quantum chemistry programs (100 -> 2 -> 10 ... 26, 1000 -> 13)
      .def("gjf_text", [](const Wavefunction& w, int coord, bool guess, std::optional<int> charge, std::optional<int> multiplicity,
                          const std::vector<int>& atoms, const std::vector<int>& real_atoms, bool bq, const std::string& template_text,
                          const std::string& out_path) {
        GjfOptions g;
        g.coord = coord;
        g.guess = guess;
        g.charge = charge;
        g.multiplicity = multiplicity;
        g.atoms = atoms;
        g.real_atoms = real_atoms;
        g.bq = bq;
        g.template_text = template_text;
        g.out_path = out_path;
        return gjf_text(w, g);
      }, py::arg("coord") = 1, py::arg("guess") = false, py::arg("charge") = std::nullopt, py::arg("multiplicity") = std::nullopt,
         py::arg("atoms") = std::vector<int>{}, py::arg("real_atoms") = std::vector<int>{}, py::arg("bq") = false,
         py::arg("template_text") = "", py::arg("out_path") = "new.gjf",
         "100 -> 2 -> 10; coord 1 Cartesian, 2 Z-matrix with names, -2 Z-matrix with values")
      .def("gamess_text", &gamess_text, py::arg("guess") = false)
      .def("nwchem_text", &nwchem_text)
      .def("mopac_text", [](const Wavefunction& w, int method, int task, std::optional<double> eps, bool mozyme, const std::vector<int>& frozen) {
        MopacOptions m;
        m.method = method;
        m.task = task;
        m.eps = eps;
        m.mozyme = mozyme;
        m.frozen = frozen;
        return mopac_text(w, m);
      }, py::arg("method") = 1, py::arg("task") = 2, py::arg("eps") = std::nullopt, py::arg("mozyme") = false, py::arg("frozen") = std::vector<int>{})
      .def("mrcc_text", &mrcc_text)
      .def("cfour_text", &cfour_text)
      .def("molpro_text", &molpro_text)
      .def("molcas_text", &molcas_text)
      .def("qchem_text", &qchem_text)
      .def("dalton_dal_text", &dalton_dal_text, py::arg("guess_format") = 0)
      .def("dalton_mol_text", &dalton_mol_text)
      .def("qe_text", &qe_text, py::arg("prefix"))
      .def("cp2k_text", [](const Wavefunction& w, const std::string& keys, const std::string& out_path) {
        Cp2kOptions o;
        cp2k_apply_all(o, w, keys);
        return cp2k_text(w, o, out_path);
      }, py::arg("keys") = "", py::arg("out_path") = "new.inp",
         "100 -> 2 -> 25 (CP2K input): keys \"key=value;...\" are menu actions in order (cp2k_input.hpp)")
      .def("bndmat_gjf_text", [](const Wavefunction& w, const std::string& path) { return bndmat_gjf_text(w, read_bndmat(path, w.natoms())); },
           py::arg("bndmat_path") = "bndmat.txt", "1000 -> 13")
      .def("geometry_properties", &geometry_properties, py::arg("atoms") = std::vector<int>{}, "26 -> 1")
      .def("planarity", [](const Wavefunction& w, const std::vector<int>& atoms, bool heavy) {
        std::string f;
        std::string t = planarity(w, atoms, heavy, &f);
        return py::make_tuple(t, f);
      }, py::arg("atoms") = std::vector<int>{}, py::arg("heavy_only") = false, "26 -> 3: (screen text, pqr text)")
      .def("molecular_size", [](const Wavefunction& w) {
        std::string f;
        std::string t = molecular_size(w, &f);
        return py::make_tuple(t, f);
      }, "26 -> 8: (screen text, new.pdb text)")
      .def("ring_size", &ring_size, py::arg("ring"), "26 -> 16")
      .def("fragment_distance", &fragment_distance, py::arg("fragment1"), py::arg("fragment2"), "26 -> 17")
      .def("connectivity", [](const Wavefunction& w, double thres) {
        std::string f;
        std::string t = connectivity(w, thres, &f);
        return py::make_tuple(t, f);
      }, py::arg("print_threshold") = 0.1, "26 -> 4: (screen text, connmat.txt)")
      .def("average_bond_length", &average_bond_length, py::arg("element1"), py::arg("element2"), py::arg("cutoff_angstrom"),
           py::arg("coordination") = false, "26 -> 5")
      .def("bla_boa", [](const Wavefunction& w, const std::vector<int>& chain, int b, int e, bool angles) {
        std::string f;
        std::string t = bla_boa(w, chain, b, e, angles, &f);
        return py::make_tuple(t, f);
      }, py::arg("chain"), py::arg("begin"), py::arg("end"), py::arg("angles") = false, "26 -> 6: (screen text, bondalter.txt)")
      .def("geom_translate", &geom_translate, py::arg("atoms"), py::arg("shift_angstrom"))
      .def("geom_center_at_origin", &geom_center_at_origin, py::arg("center_type"), py::arg("atoms") = std::vector<int>{})
      .def("geom_rotate", &geom_rotate, py::arg("atoms"), py::arg("how"), py::arg("degrees"),
           py::arg("bond_atoms") = std::array<int, 2>{0, 0}, py::arg("axis") = Vec3{0, 0, 0})
      .def("geom_apply_matrix", &geom_apply_matrix, py::arg("atoms"), py::arg("matrix"), py::arg("apply") = 1)
      .def("geom_align", &geom_align, py::arg("what"), py::arg("atoms") = std::vector<int>{}, py::arg("vector") = Vec3{0, 0, 0},
           py::arg("target_axis") = 3, py::arg("target") = Vec3{0, 0, 0})
      .def("geom_mirror", &geom_mirror, py::arg("atoms"), py::arg("plane"))
      .def("geom_invert", &geom_invert, py::arg("atoms") = std::vector<int>{})
      .def("geom_plane_parallel", &geom_plane_parallel, py::arg("atoms"), py::arg("plane"))
      .def("geom_scale", &geom_scale, py::arg("atoms"), py::arg("coord"), py::arg("factor"), py::arg("scale_cell") = false)
      .def("geom_reorder", &geom_reorder, py::arg("mode"), py::arg("list") = std::vector<int>{},
           py::arg("pairs") = std::vector<std::array<int, 2>>{})
      .def("geom_add_atom", &geom_add_atom, py::arg("element"), py::arg("xyz_angstrom"))
      .def("geom_remove_atoms", &geom_remove_atoms, py::arg("atoms"))
      .def("geom_crop_atoms", &geom_crop_atoms, py::arg("atoms"))
      .def_property_readonly("coords_bohr", [](const Wavefunction& w) {
        Eigen::MatrixXd x(w.natoms(), 3);
        for (int i = 0; i < w.natoms(); ++i)
          for (int c = 0; c < 3; ++c) x(i, c) = w.atoms[static_cast<size_t>(i)].xyz_bohr[static_cast<size_t>(c)];
        return x;
      })
      .def_readonly("occ", &Wavefunction::occ)
      .def_readonly("energy", &Wavefunction::energy)
      .def_property_readonly("spin", [](const Wavefunction& w) {
        std::vector<int> s;
        for (auto x : w.spin) s.push_back(static_cast<int>(x));
        return s;
      }, "0 alpha+beta, 1 alpha, 2 beta (Multiwfn MOtype)")
      .def_readonly("total_energy", &Wavefunction::total_energy)
      .def_readonly("virial_ratio", &Wavefunction::virial_ratio)
      .def_property_readonly("n_alpha", &Wavefunction::n_alpha)
      .def_property_readonly("n_beta", &Wavefunction::n_beta)
      .def_property_readonly("needs_edf", &Wavefunction::needs_edf, "ECP atoms present (some Z != nint(charge))")
      .def_property_readonly("n_edf_prims", [](const Wavefunction& w) { return w.edf.size(); },
                             "number of EDF core-density primitives (added to rho and its derivatives)")
      .def_readonly("edf_source", &Wavefunction::edf_source, "'' (none), 'wfx' or 'library'")
      .def_readonly("warnings", &Wavefunction::warnings)
      .def(
          "density",
          [](const Wavefunction& w, const py::array_t<double, py::array::c_style | py::array::forcecast>& pts, int deriv,
             const std::string& unit, int nthreads) {
            auto p = to_points(pts, unit);
            EvalOptions o;
            o.nthreads = resolve_nthreads(nthreads);
            DensityResult R;
            {
              py::gil_scoped_release nogil;
              R = density(w, p, deriv, o);
            }
            py::dict d;
            d["rho"] = R.rho;
            d["rho_alpha"] = R.rho_alpha;
            d["rho_beta"] = R.rho_beta;
            if (deriv >= 1) d["grad"] = R.grad;
            if (deriv >= 2) {
              py::array_t<double> h({static_cast<py::ssize_t>(p.size()), py::ssize_t{3}, py::ssize_t{3}});
              auto H = h.mutable_unchecked<3>();
              for (size_t i = 0; i < p.size(); ++i)
                for (int a = 0; a < 3; ++a)
                  for (int b = 0; b < 3; ++b) H(static_cast<py::ssize_t>(i), a, b) = R.hess[i](a, b);
              d["hess"] = h;
            }
            return d;
          },
          py::arg("points"), py::arg("deriv") = 2, py::arg("unit") = "bohr", py::arg("nthreads") = 1,
          "Electron density (rho, rho_alpha, rho_beta[, grad (n,3)][, hess (n,3,3)]) at points (n,3)")
      .def(
          "orbitals",
          [](const Wavefunction& w, const py::array_t<double, py::array::c_style | py::array::forcecast>& pts,
             const std::vector<int>& idx1, const std::string& unit, int nthreads) {
            auto p = to_points(pts, unit);
            std::vector<int> idx0;
            for (int k : idx1) {
              if (k < 1 || k > w.nmo()) throw std::out_of_range("orbital index out of range 1.." + std::to_string(w.nmo()));
              idx0.push_back(k - 1);
            }
            EvalOptions o;
            o.nthreads = resolve_nthreads(nthreads);
            py::gil_scoped_release nogil;
            return orbital_values(w, p, idx0, o);
          },
          py::arg("points"), py::arg("orbitals"), py::arg("unit") = "bohr", py::arg("nthreads") = 1,
          "Orbital values (n_points, len(orbitals)); orbital indices are 1-based")
      .def(
          "func",
          [](const Wavefunction& w, int func,
             const py::array_t<double, py::array::c_style | py::array::forcecast>& pts, const std::string& unit,
             int nthreads, py::kwargs params) {
            if (!is_real_space_func(func)) throw std::invalid_argument("func must be 1..25, 44 or 100");
            const auto p = to_points(pts, unit);
            const FuncParams par = func_params(params);
            const EvalOptions opt = eval_options(resolve_nthreads(nthreads));
            py::gil_scoped_release nogil;
            return evaluate(w, static_cast<Func>(func), p, par, opt);
          },
          py::arg("func"), py::arg("points"), py::arg("unit") = "bohr", py::arg("nthreads") = 1,
          "Evaluate real-space function 1..25, 44 or 100 (user=N, user_par=['NAME=VALUE', ...]) at points (n,3); returns shape (n,)")
      .def(
          "point_report",
          [](const Wavefunction& w, const std::array<double, 3>& xyz, int func, int orbital, int skip_nucleus,
             bool alie_decompose, bool as_text, const std::string& unit, int nthreads, py::kwargs params) {
            if (!is_real_space_func(func)) throw std::invalid_argument("func must be 1..25, 44 or 100");
            if (orbital < 0 || orbital > w.nmo()) throw std::out_of_range("orbital out of range");
            if (skip_nucleus < 0 || skip_nucleus > w.natoms()) throw std::out_of_range("skip_nucleus out of range");
            const double f = unit_factor(unit);
            const Vec3 r{xyz[0] * f, xyz[1] * f, xyz[2] * f};
            PointReportOptions opt;
            opt.iprintfunc = func;
            opt.orbital = orbital;
            opt.skip_nucleus = skip_nucleus == 0 ? -1 : skip_nucleus;
            opt.alie_decompose = alie_decompose;
            opt.par = func_params(params);
            if (orbital > 0) opt.par.orbital = orbital - 1;
            (void)eval_options(resolve_nthreads(nthreads));
            PointReport report;
            {
              py::gil_scoped_release nogil;
              report = point_report(w, r, opt);
            }
            return report_dict(report, opt, as_text);
          },
          py::arg("xyz"), py::arg("func") = 1, py::arg("orbital") = 0, py::arg("skip_nucleus") = 0,
          py::arg("alie_decompose") = false, py::arg("as_text") = false, py::arg("unit") = "bohr",
          py::arg("nthreads") = 1, "All properties from Multiwfn main function 1 as a dictionary")
      .def(
          "line",
          [](const Wavefunction& w, int func, py::object atoms, py::object points, int npts, double aug,
             const std::string& unit, const std::string& out, int nthreads, py::kwargs params) {
            if (!is_real_space_func(func)) throw std::invalid_argument("func must be 1..25, 44 or 100");
            const int n = npts > 0 ? npts : (func == 12 ? 500 : 3000);
            LineSpec s;
            if (!atoms.is_none()) {
              const auto a = atoms.cast<std::vector<int>>();
              if (a.size() != 2 || a[0] == a[1] || a[0] < 1 || a[1] < 1 || a[0] > w.natoms() || a[1] > w.natoms())
                throw std::invalid_argument("line atoms must be two different 1-based indices");
              s = line_from_atoms(w, a[0] - 1, a[1] - 1, n, aug);
            } else if (!points.is_none()) {
              const auto p = to_points(points.cast<py::array_t<double, py::array::c_style | py::array::forcecast>>(), unit);
              if (p.size() != 2) throw std::invalid_argument("line points must have shape (2,3)");
              s = line_from_points(p[0], p[1], n);
            } else throw std::invalid_argument("line requires atoms or points");
            const auto pts = line_points(s);
            const FuncParams par = func_params(params);
            const EvalOptions opt = eval_options(resolve_nthreads(nthreads));
            Eigen::VectorXd values;
            {
              py::gil_scoped_release nogil;
              values = evaluate(w, static_cast<Func>(func), pts, par, opt);
            }
            if (!out.empty()) write_line_txt(out, s, values);
            const LineStats st = line_stats(s, values);
            py::dict d;
            d["npts"] = n;
            d["org"] = Eigen::Vector3d(s.org[0], s.org[1], s.org[2]);
            d["end"] = Eigen::Vector3d(s.end[0], s.end[1], s.end[2]);
            d["trans"] = Eigen::Vector3d(s.trans[0], s.trans[1], s.trans[2]);
            d["transr"] = s.transr;
            d["points"] = points_matrix(pts);
            d["values"] = values;
            d["min"] = st.min; d["max"] = st.max; d["sum"] = st.sum; d["integral"] = st.integral;
            return d;
          },
          py::arg("func"), py::arg("atoms") = py::none(), py::arg("points") = py::none(), py::arg("npts") = 0,
          py::arg("aug") = 1.5, py::arg("unit") = "bohr", py::arg("out") = "", py::arg("nthreads") = 1,
          "Evaluate a line from two atoms or two points")
      .def(
          "plane",
          [](const Wavefunction& w, int func, py::object atoms, py::object points, const std::string& axis,
             double at, std::array<int, 2> n, double aug, const std::string& unit, const std::string& out,
             int nthreads, py::kwargs params) {
            if (!is_real_space_func(func)) throw std::invalid_argument("func must be 1..25, 44 or 100");
            if (n[0] < 1 || n[1] < 1) throw std::invalid_argument("plane dimensions must be positive");
            PlaneSpec s;
            if (!axis.empty()) {
              const int type = axis == "xy" ? 1 : axis == "xz" ? 2 : axis == "yz" ? 3 : 0;
              if (!type) throw std::invalid_argument("axis must be 'xy', 'xz' or 'yz'");
              s = plane_axis(w, type, at * unit_factor(unit), n[0], n[1], aug);
            } else if (!atoms.is_none()) {
              const auto a = atoms.cast<std::vector<int>>();
              if (a.size() != 3 || a[0] == a[1] || a[0] == a[2] || a[1] == a[2] ||
                  std::min({a[0], a[1], a[2]}) < 1 || std::max({a[0], a[1], a[2]}) > w.natoms())
                throw std::invalid_argument("plane atoms must be three different 1-based indices");
              auto A = [&](int k) { return w.atoms[static_cast<size_t>(k - 1)].xyz_bohr; };
              s = plane_three_points(A(a[0]), A(a[1]), A(a[2]), n[0], n[1], aug, 0, 0, 0, 4);
            } else if (!points.is_none()) {
              const auto p = to_points(points.cast<py::array_t<double, py::array::c_style | py::array::forcecast>>(), unit);
              if (p.size() != 3) throw std::invalid_argument("plane points must have shape (3,3)");
              s = plane_three_points(p[0], p[1], p[2], n[0], n[1], aug, 0, 0, 0, 5);
            } else throw std::invalid_argument("plane requires atoms, points or axis");
            const auto pts = plane_points(s);
            const FuncParams par = func_params(params);
            const EvalOptions opt = eval_options(resolve_nthreads(nthreads));
            Eigen::VectorXd values;
            {
              py::gil_scoped_release nogil;
              values = func == 12 ? evaluate_plane_esp(w, s, par.esp_code, opt)
                                  : evaluate(w, static_cast<Func>(func), pts, par, opt);
            }
            if (!out.empty()) write_plane_txt(out, s, values);
            py::dict d;
            d["type"] = s.type; d["n1"] = s.n1; d["n2"] = s.n2; d["d1"] = s.d1; d["d2"] = s.d2;
            d["org"] = Eigen::Vector3d(s.org[0], s.org[1], s.org[2]);
            d["v1"] = Eigen::Vector3d(s.v1[0], s.v1[1], s.v1[2]);
            d["v2"] = Eigen::Vector3d(s.v2[0], s.v2[1], s.v2[2]);
            d["points"] = points_matrix(pts);
            d["values"] = values;
            d["min"] = values.minCoeff(); d["max"] = values.maxCoeff();
            return d;
          },
          py::arg("func"), py::arg("atoms") = py::none(), py::arg("points") = py::none(), py::arg("axis") = "",
          py::arg("at") = 0.0, py::arg("n") = std::array<int, 2>{100, 100}, py::arg("aug") = 4.5,
          py::arg("unit") = "bohr", py::arg("out") = "", py::arg("nthreads") = 1,
          "Evaluate a plane from three atoms/points or an axis-aligned plane")
      .def(
          "grid",
          [](const Wavefunction& w, int func, const py::dict& spec, const std::string& cube, int nthreads,
             py::kwargs params) {
            if (!is_real_space_func(func)) throw std::invalid_argument("func must be 1..25, 44 or 100");
            GridSpec g;
            const bool pbc = w.cell.dims > 0;
            auto scalar = [&](const char* k) { return spec.contains(k) ? spec[k].cast<double>() : 0.0; };
            if (spec.contains("quality")) {
              const std::string q = spec["quality"].cast<std::string>();
              const int quality = q == "low" ? 1 : q == "medium" ? 2 : q == "high" ? 3 : 0;
              if (!quality) throw std::invalid_argument("quality must be 'low', 'medium' or 'high'");
              g = pbc ? grid_pbc(w, quality) : grid_quality(w, quality, spec.contains("aug") ? spec["aug"].cast<double>() : 6.0);
            } else if (pbc && spec.contains("lengths")) {  // periodic setgrid option 9
              const auto org = spec.contains("origin") ? spec["origin"].cast<std::array<double, 3>>() : std::array<double, 3>{0, 0, 0};
              const auto len = spec["lengths"].cast<std::array<double, 3>>();
              g = grid_pbc(w, 9, scalar("spacing"), {org[0], org[1], org[2]}, {len[0], len[1], len[2]});
            } else if (pbc && !spec.contains("origin") && spec.contains("spacing")) {  // periodic setgrid option 4
              g = grid_pbc(w, 4, scalar("spacing"));
            } else {
              if (!spec.contains("origin")) throw std::invalid_argument("grid spec requires origin or quality");
              const auto org = spec["origin"].cast<std::array<double, 3>>();
              std::array<double, 3> d{};
              if (spec.contains("spacing")) {
                const py::object sp = spec["spacing"];
                if (py::isinstance<py::float_>(sp) || py::isinstance<py::int_>(sp)) d = {sp.cast<double>(), sp.cast<double>(), sp.cast<double>()};
                else {
                  const auto v = sp.cast<std::vector<double>>();
                  if (v.size() == 1) d = {v[0], v[0], v[0]};
                  else if (v.size() == 3) d = {v[0], v[1], v[2]};
                  else throw std::invalid_argument("spacing must be a scalar or three values");
                }
              } else {
                if (!spec.contains("dx") || !spec.contains("dy") || !spec.contains("dz"))
                  throw std::invalid_argument("grid spec requires spacing or dx/dy/dz");
                d = {spec["dx"].cast<double>(), spec["dy"].cast<double>(), spec["dz"].cast<double>()};
              }
              std::array<int, 3> n{};
              if (spec.contains("n")) {
                const auto v = spec["n"].cast<std::vector<int>>();
                if (v.size() != 3) throw std::invalid_argument("n must contain three values");
                n = {v[0], v[1], v[2]};
              } else {
                if (!spec.contains("nx") || !spec.contains("ny") || !spec.contains("nz"))
                  throw std::invalid_argument("grid spec requires n or nx/ny/nz");
                n = {spec["nx"].cast<int>(), spec["ny"].cast<int>(), spec["nz"].cast<int>()};
              }
              g = grid_box({org[0], org[1], org[2]}, d[0], d[1], d[2], n[0], n[1], n[2]);
            }
            const FuncParams par = func_params(params);
            const EvalOptions opt = eval_options(resolve_nthreads(nthreads));
            Eigen::VectorXd values;
            {
              py::gil_scoped_release nogil;
              values = evaluate_grid(w, static_cast<Func>(func), g, par, opt);
            }
            if (!cube.empty()) write_cube(cube, w, g, values);
            const GridStats st = grid_stats(g, values);
            py::dict d;
            d["nx"] = g.nx; d["ny"] = g.ny; d["nz"] = g.nz;
            d["origin"] = Eigen::Vector3d(g.org[0], g.org[1], g.org[2]);
            d["spacing"] = Eigen::Vector3d(g.dx, g.dy, g.dz);
            {
              const auto ax = g.axes();
              Eigen::Matrix3d m;
              for (int r = 0; r < 3; ++r)
                for (int c = 0; c < 3; ++c) m(r, c) = ax[static_cast<size_t>(r)][static_cast<size_t>(c)];
              d["vectors"] = m;  // grid vectors (rows); point (i,j,k) = origin + i v1 + j v2 + k v3
            }
            d["values"] = grid_array(values, g.nx, g.ny, g.nz);
            d["min"] = st.min; d["max"] = st.max;
            d["min_at"] = Eigen::Vector3d(st.min_at[0], st.min_at[1], st.min_at[2]);
            d["max_at"] = Eigen::Vector3d(st.max_at[0], st.max_at[1], st.max_at[2]);
            d["sum"] = st.sum; d["sum_pos"] = st.sum_pos; d["sum_neg"] = st.sum_neg;
            return d;
          },
          py::arg("func"), py::arg("spec"), py::arg("cube") = "", py::arg("nthreads") = 1,
          "Evaluate a grid; spec has quality+aug or origin+spacing+n. Periodic systems: quality (covering the cell), "
          "spacing alone (setgrid option 4) or origin+lengths[+spacing] (option 9) give grids along the cell vectors")
      .def(
          "integrate",
          [](const Wavefunction& w, int func, int radpot, int sphpot, double radcut, int nthreads, py::kwargs params) {
            if (!is_real_space_func(func)) throw std::invalid_argument("func must be 1..25, 44 or 100");
            const FuncParams par = func_params(params);
            const EvalOptions opt = eval_options(resolve_nthreads(nthreads));
            const MolecularGrid g = becke_grid(w, radpot, sphpot, radcut, resolve_nthreads(nthreads));
            IntegralResult r;
            {
              py::gil_scoped_release nogil;
              r = integrate(w, static_cast<Func>(func), g, par, opt);
            }
            py::dict d;
            d["total"] = r.total;
            d["per_atom"] = r.per_atom;
            d["accumulated"] = r.accumulated;
            d["elf_sqr"] = r.elf_sqr;
            d["elf_sqr_r2"] = r.elf_sqr_r2;
            d["npoints"] = g.pts.size();
            d["iradcut"] = g.iradcut;
            return d;
          },
          py::arg("func"), py::arg("radpot") = 75, py::arg("sphpot") = 434, py::arg("radcut") = 10.0,
          py::arg("nthreads") = 1, "Whole-space Becke integration of a standard real-space function")
      .def("overlap", [](const Wavefunction& w) {
        if (!w.basis) throw std::invalid_argument("this format has no basis-function layer");
        return overlap(*w.basis, w.atoms);
      }, "Overlap matrix of basis functions (libcint)")
      .def(
          "dipole",
          [](const Wavefunction& w, const std::array<double, 3>& origin) {
            if (!w.basis) throw std::invalid_argument("this format has no basis-function layer");
            return dipole(*w.basis, w.atoms, origin);
          },
          py::arg("origin") = std::array<double, 3>{0, 0, 0}, "Dipole integrals (x, y, z), each nbasis x nbasis")
      .def_property_readonly("basis_coef", [](const Wavefunction& w) { return w.basis_coef; },
                             "MO coefficients in the basis-function layer (nmo x nbasis)")
      .def(
          "charges",
          [](const Wavefunction& w, int method, const std::optional<Fragment>& fragment,
             const std::string& atmrad_dir, const std::optional<double>& net_charge, int eem_set, int qeq_variant,
             bool eqeq, int nthreads) {
            ChargeOptions opt;
            opt.nthreads = resolve_nthreads(nthreads);
            opt.fragment = fragment;
            opt.atmrad_dir = atmrad_dir;
            opt.net_charge = net_charge;
            opt.eem_parameter_set = eem_set;
            opt.qeq_variant = qeq_variant;
            opt.eqeq = eqeq;
            const ChargeResult r = compute_charges(w, static_cast<ChargeMethod>(method), opt);
            py::dict d;
            d["method"] = method;
            if (r.iterations) d["iterations"] = r.iterations;
            d["population"] = r.population;
            d["alpha_population"] = r.alpha_population;
            d["beta_population"] = r.beta_population;
            d["spin_population"] = r.spin_population;
            d["charge"] = r.charge;
            if (r.normalized_charge.size()) d["normalized_charge"] = r.normalized_charge;
            d["basis_population"] = r.basis_population;
            d["basis_alpha_population"] = r.basis_alpha_population;
            d["basis_beta_population"] = r.basis_beta_population;
            d["basis_spin_population"] = r.basis_spin_population;
            d["shell_population"] = r.shell_population;
            d["shell_alpha_population"] = r.shell_alpha_population;
            d["shell_beta_population"] = r.shell_beta_population;
            d["shell_spin_population"] = r.shell_spin_population;
            d["gross_atom"] = r.gross_atom;
            if (r.fragment_charge) d["fragment_charge"] = *r.fragment_charge;
            if (r.fragment_population) d["fragment_population"] = *r.fragment_population;
            if (r.fragment_spin_population) d["fragment_spin_population"] = *r.fragment_spin_population;
            if (r.uncorrected_charge.size()) d["uncorrected_charge"] = r.uncorrected_charge;
            d["chg_file"] = chg_file_text(w, chg_charges(r));
            if (method == 17 || method == 24) d["chi_eq"] = r.chi_eq;
            if (!r.clamped.empty()) d["clamped"] = r.clamped;
            if (!r.report.empty()) d["report"] = r.report;
            return d;
          },
          py::arg("method"), py::arg("fragment") = py::none(), py::arg("atmrad_dir") = "",
          py::arg("net_charge") = py::none(), py::arg("eem_set") = 2, py::arg("qeq_variant") = 1, py::arg("eqeq") = false,
          py::arg("nthreads") = 1,
          "Population analysis; method 5/6/7/8/9 = Mulliken/Lowdin/SCPA/Stout-Politzer/Bickelhaupt")
      .def(
          "cmbis",
          [](const Wavefunction& w, int grid, int constraint, bool dblint, const std::string& plot_input, int variant,
             int nthreads, double pbc_spacing) {
            CmbisOptions co;
            co.nthreads = resolve_nthreads(nthreads);
            co.pbc_spacing = pbc_spacing;
            co.grid_quality = grid;
            co.constraint = constraint;
            co.double_integration = dblint;
            co.plot_input = plot_input;
            if (variant != 21 && variant != 22 && variant != 23) throw std::invalid_argument("variant must be 21, 22 or 23");
            const CmbisResult r = variant == 21 ? cmbis(w, co) : (variant == 22 ? embis(w, co) : aembis(w, co));
            auto mpl = [](const MbisMultipoles& m) {
              py::dict d;
              d["achg"] = m.achg; d["adip"] = m.adip; d["aquad"] = m.aquad; d["aquadt"] = m.aquadt;
              d["aoct"] = m.aoct; d["aoctt"] = m.aoctt; d["ahex"] = m.ahex; d["ahext"] = m.ahext;
              d["mchg"] = m.mchg; d["mdip"] = m.mdip; d["mquad"] = m.mquad; d["mquadt"] = m.mquadt;
              d["moct"] = m.moct; d["moctt"] = m.moctt; d["mhex"] = m.mhex; d["mhext"] = m.mhext;
              return d;
            };
            py::dict d;
            d["charge"] = r.charge;
            d["cycles"] = r.cycles;
            d["converged"] = r.converged;
            d["atomic_volume"] = r.atomic_volume;
            d["bond_order"] = r.bond_order;
            d["dsinfo"] = r.dsinfo;
            d["multipoles"] = mpl(r.mpl);
            d["shell_pop"] = r.shell_pop;
            d["shell_sigma"] = r.shell_sigma;
            d["shell_alpha"] = r.shell_alpha;
            d["shell_beta"] = r.shell_beta;
            d["shell_beta_rot"] = r.shell_beta_rot;
            if (r.has_dblint) {
              py::dict b;
              b["nelec"] = r.dbl_nelec; b["vnn"] = r.dbl_vnn; b["vne"] = r.dbl_vne; b["jee"] = r.dbl_jee;
              b["vaa_total"] = r.dbl_vaa_total; b["vaa"] = r.dbl_vaa;
              d["dblint"] = b;
            }
            if (r.has_constrained) {
              py::dict c;
              c["multipoles"] = mpl(r.constrained_mpl);
              c["dsinfo"] = r.constrained_dsinfo;
              c["kappa"] = r.kappa;
              c["shell_pop"] = r.constrained_shell_pop;
              c["shell_sigma"] = r.constrained_shell_sigma;
              d["constrained"] = c;
            }
            if (!r.plot_output.empty()) d["plot"] = r.plot_output;
            d["mpl_file"] = r.mpl_file;
            if (r.has_constrained) d["constrained_mpl_file"] = r.constrained_mpl_file;
            d["report"] = r.report;
            return d;
          },
          py::arg("grid") = 0, py::arg("constraint") = 0, py::arg("dblint") = false, py::arg("plot_input") = "",
          py::arg("variant") = 21, py::arg("nthreads") = 1, py::arg("pbc_spacing") = 0.2,
          "frj MBIS family: variant 21 = cMBIS (multipoles, optional double integration and multipole constraints), "
          "22 = EMBIS (constraints allowed), 23 = AEMBIS (no constraint/dblint/plot)")
      .def(
          "orbcomp",
          [](const Wavefunction& w, int method, const std::vector<int>& orbitals,
             const std::optional<Fragment>& fragment1, const std::optional<Fragment>& fragment2,
             const std::string& atmrad_dir, int nthreads) {
            OrbCompOptions opt;
            opt.nthreads = resolve_nthreads(nthreads);
            opt.method = static_cast<OrbCompMethod>(method);
            opt.atmrad_dir = atmrad_dir;
            opt.fragment1 = fragment1;
            opt.fragment2 = fragment2;
            std::vector<int> idx;
            for (int k : orbitals) {
              if (k < 1 || k > w.nmo()) throw std::out_of_range("orbital index out of range");
              idx.push_back(k - 1);
            }
            const OrbCompResult r = orbital_composition(w, idx, opt);
            py::list out;
            for (const auto& x : r.orbitals) {
              py::dict d;
              d["orbital"] = x.orbital + 1;
              d["basis_local"] = x.basis_local;
              d["basis_cross"] = x.basis_cross;
              d["basis_total"] = x.basis_total;
              d["shell_total"] = x.shell_total;
              d["atom_total"] = x.atom_total;
              d["fragment1"] = 100.0 * (x.fragment1 + x.fragment_internal_cross + x.fragment_external_cross);
              d["fragment12_total"] = 100.0 * x.fragment12_total;
              d["delocalization_index"] = x.delocalization_index;
              d["sum_before_normalization"] = x.sum_before_normalization;
              out.append(d);
            }
            return out;
          },
          py::arg("method"), py::arg("orbitals") = std::vector<int>{},
          py::arg("fragment1") = py::none(), py::arg("fragment2") = py::none(), py::arg("atmrad_dir") = "",
          py::arg("nthreads") = 1,
          "Orbital composition; methods 1/2/3 and fragment modes 4/5/6; orbital indices are 1-based")
      .def(
          "bond_order",
          [](const Wavefunction& w, int method, const std::optional<Fragment>& fragment1,
             const std::optional<Fragment>& fragment2, int nthreads, double pbc_spacing) {
            if (method == 7 || method == 8) {
              FuzzyBondOptions fo;
              fo.nthreads = resolve_nthreads(nthreads);
              fo.pbc_spacing = pbc_spacing;
              fo.fragment1 = fragment1;
              fo.fragment2 = fragment2;
              const FuzzyBondResult r = method == 7 ? fuzzy_bond_order(w, fo) : laplacian_bond_order(w, fo);
              py::dict d;
              d["method"] = method;
              d["total"] = r.total;
              if (r.spin_resolved) {
                d["alpha"] = r.alpha;
                d["beta"] = r.beta;
              }
              if (method == 7) {
                d["li"] = r.li;
                d["aom_error"] = r.aom_error;
              }
              if (r.fragment_total) d["fragment_total"] = *r.fragment_total;
              d["matrix_file"] = r.matrix_file;
              d["report"] = r.report;
              return d;
            }
            BondOrderOptions opt;
            opt.fragment1 = fragment1;
            opt.fragment2 = fragment2;
            const BondOrderResult r = bond_order_matrix(w, static_cast<BondOrderMethod>(method), opt);
            py::dict d;
            d["method"] = method;
            d["total"] = r.total;
            d["alpha"] = r.alpha;
            d["beta"] = r.beta;
            d["valence"] = r.valence;
            d["free_valence"] = r.free_valence;
            if (r.fragment_total) d["fragment_total"] = *r.fragment_total;
            return d;
          },
          py::arg("method"), py::arg("fragment1") = py::none(), py::arg("fragment2") = py::none(),
          py::arg("nthreads") = 1, py::arg("pbc_spacing") = 0.0,
          "Two-center bond order matrix; method 1/3/4/7/8 = Mayer/Wiberg/Mulliken/fuzzy (FBO)/Laplacian (LBO); "
          "pbc_spacing: uniform-grid spacing (Bohr) of the periodic FBO, 0 = 0.35")
      .def(
          "aom",
          [](const Wavefunction& w, int nthreads, double pbc_spacing) {
            FuzzyBondOptions fo;
            fo.nthreads = resolve_nthreads(nthreads);
            fo.pbc_spacing = pbc_spacing;
            const AomResult r = atomic_overlap_matrices(w, fo);
            py::dict d;
            d["aom"] = r.aom;
            if (r.spin_resolved) d["aom_beta"] = r.aom_beta;
            d["sum"] = r.sum;
            d["error"] = r.error;
            d["file_text"] = r.file_text;
            return d;
          },
          py::arg("nthreads") = 1, py::arg("pbc_spacing") = 0.0,
          "Atomic overlap matrices in Becke fuzzy atomic spaces (fuzzy menu 15 -> 3) and the AOM.txt text; periodic systems: "
          "Hirshfeld partition on a uniform grid of pbc_spacing Bohr (0 = 0.2)")
      .def(
          "fuzzy",
          [](const Wavefunction& w, int task, int partition, int radius, const std::vector<std::pair<int, double>>& radius_set,
             int becke_iter, int aom_grid, const std::vector<int>& atoms,
             const std::vector<std::tuple<int, int, double>>& flu_ref, int func, int orbital, const std::vector<int>& frag1,
             const std::vector<int>& frag2, const std::vector<std::vector<int>>& rings, const std::vector<int>& orbitals,
             int info, const std::map<int, std::string>& free, bool to_file, const std::string& atomwfn,
             const std::string& atmrad, bool all_orbitals, int radpot, int sphpot, double radcut, bool auto_grid,
             int nthreads, bool ispecial2, double pbc_spacing, std::optional<double> fom_mayer, double pbc_partition_spacing,
             int user, const py::object& user_par) {
            FuzzyOptions o;
            o.pbc_partition_spacing = pbc_partition_spacing;
            o.pbc_spacing = pbc_spacing;
            o.fom_mayer_threshold = fom_mayer;
            o.partition = static_cast<Partition>(partition);
            o.radius_definition = radius;
            o.radius_overrides = radius_set;
            o.becke_iterations = becke_iter;
            o.aom_grid = aom_grid;
            o.atoms = atoms;
            o.flu_references = flu_ref;
            o.atomwfn_dir = atomwfn;
            o.atmrad_dir = atmrad;
            o.all_orbitals = all_orbitals;
            o.radpot = radpot;
            o.sphpot = sphpot;
            o.radcut = radcut;
            o.auto_grid = auto_grid;
            o.nthreads = resolve_nthreads(nthreads);
            o.ispecial2 = ispecial2;
            const FuncParams par = user_func_params(orbital, user, user_par);
            FuzzyResult r;
            switch (task) {
              case 1: r = fuzzy_integrate(w, func, par, o); break;
              case 2: r = fuzzy_multipoles(w, to_file, o); break;
              case 3: r = fuzzy_aom(w, o); break;
              case 33: r = fuzzy_fom(w, frag1, frag2, o); break;
              case 4: r = fuzzy_lidi(w, o); break;
              case 44: r = fuzzy_fragment_lidi(w, frag1, frag2, o); break;
              case 5: r = fuzzy_pdi(w, rings, o); break;
              case 6: r = fuzzy_flu(w, rings, o); break;
              case 7: r = fuzzy_flu_pi(w, orbitals, rings, o); break;
              case 8: r = fuzzy_overlap_integrate(w, func, par, o); break;
              case 9: r = fuzzy_clrk(w, o); break;
              case 10: r = fuzzy_plr(w, rings, o); break;
              case 11: r = fuzzy_multicenter_di(w, rings, o); break;
              case 12:
                if (rings.empty()) throw std::invalid_argument("task 12 needs rings=[[ring atoms]]");
                r = fuzzy_info_aromaticity(w, info, rings.front(), o);
                break;
              case 13: r = fuzzy_atomic_volume(w, free, o); break;
              case 101: r = fuzzy_hirshfeld_molgrid(w, func, par, o); break;
              case 99: case 102: case 103: case 104: r = fuzzy_information_entropy(w, task, o); break;
              default: throw std::invalid_argument("task must be 1,2,3,33,4,44,5,6,7,8,9,10,11,12,13,101,99,102,103 or 104");
            }
            py::dict d;
            d["report"] = r.report;
            d["files"] = r.files;
            d["values"] = r.values;
            d["matrix"] = r.matrix;
            d["matrix_alpha"] = r.matrix_alpha;
            d["matrix_beta"] = r.matrix_beta;
            d["li"] = r.li;
            d["li_alpha"] = r.li_alpha;
            d["li_beta"] = r.li_beta;
            d["scalars"] = r.scalars;
            return d;
          },
          py::arg("task"), py::arg("partition") = 1, py::arg("radius") = -1,
          py::arg("radius_set") = std::vector<std::pair<int, double>>{}, py::arg("becke_iter") = 3, py::arg("aom_grid") = 1,
          py::arg("atoms") = std::vector<int>{}, py::arg("flu_ref") = std::vector<std::tuple<int, int, double>>{},
          py::arg("func") = 1, py::arg("orbital") = 1, py::arg("frag1") = std::vector<int>{},
          py::arg("frag2") = std::vector<int>{}, py::arg("rings") = std::vector<std::vector<int>>{},
          py::arg("orbitals") = std::vector<int>{}, py::arg("info") = 1, py::arg("free") = std::map<int, std::string>{},
          py::arg("to_file") = false, py::arg("atomwfn") = "atomwfn", py::arg("atmrad") = "", py::arg("all_orbitals") = false,
          py::arg("radpot") = 75, py::arg("sphpot") = 434, py::arg("radcut") = 10.0, py::arg("auto_grid") = true,
          py::arg("nthreads") = 1, py::arg("ispecial2") = false, py::arg("pbc_spacing") = 0.2,
          py::arg("fom_mayer") = py::none(), py::arg("pbc_partition_spacing") = 0.2,
          py::arg("user") = 0, py::arg("user_par") = py::none(),
          "Fuzzy atomic space analysis (main menu 15): task 1,2,3,33,4,44,5,6,7,8,9,10,11,12,13,101 and (ispecial2=True) 99,102,103,104. Atom and orbital indices are "
          "1-based; returns report, files (name -> text), values, matrix(_alpha/_beta), li(_alpha/_beta), scalars")
      .def(
          "bod_nado",
          [](const Wavefunction& w, int mode, const std::string& file, int center1, int center2, const Fragment& f1,
             const Fragment& f2, int energy_mode, const std::string& fock_file, const std::string& output_file) {
            BodOptions o;
            o.mode = mode;
            o.file = file;
            o.center1 = center1;
            o.center2 = center2;
            o.fragment1 = f1;
            o.fragment2 = f2;
            o.energy_mode = energy_mode;
            o.fock_file = fock_file;
            o.output_file = output_file;
            const BodResult r = bod_nado(w, o);
            py::dict d;
            d["eigenvalues"] = r.eigenvalues;
            d["nado_coef"] = r.nado_coef;
            d["energy"] = r.energy;
            if (r.eigenvalues_beta.size()) {
              d["eigenvalues_beta"] = r.eigenvalues_beta;
              d["nado_coef_beta"] = r.nado_coef_beta;
              d["energy_beta"] = r.energy_beta;
            }
            d["mwfn_file"] = r.mwfn_file;
            d["report"] = r.report;
            return d;
          },
          py::arg("mode") = 1, py::arg("file") = "", py::arg("center1") = 0, py::arg("center2") = 0,
          py::arg("fragment1") = Fragment{}, py::arg("fragment2") = Fragment{}, py::arg("energy_mode") = 0,
          py::arg("fock_file") = "", py::arg("output_file") = "NAdOs.mwfn",
          "Bond order density / natural adaptive orbitals (bond order menu 20) from AOM/BOM/FOM files")
      .def(
          "loba",
          [](const Wavefunction& w, double threshold, bool mloba, const std::optional<Fragment>& fragment,
             int nthreads) {
            LobaOptions o;
            o.nthreads = resolve_nthreads(nthreads);
            o.threshold_percent = threshold;
            o.mloba = mloba;
            o.fragment = fragment;
            const LobaResult r = loba(w, o);
            py::dict d;
            d["oxidation_state"] = r.oxidation_state;
            d["sum"] = r.sum;
            d["atom_composition"] = r.atom_composition;
            if (r.fragment_oxidation_state) d["fragment"] = *r.fragment_oxidation_state;
            d["report"] = r.report;
            return d;
          },
          py::arg("threshold") = 50.0, py::arg("mloba") = false, py::arg("fragment") = py::none(),
          py::arg("nthreads") = 1,
          "LOBA / mLOBA oxidation states (orbital composition menu 8 -> 100)")
      .def(
          "esp_fit",
          [](const Wavefunction& w, int method, const std::vector<int>& atoms, int esp_type, int radii, double mk_density,
             const std::vector<double>& mk_layers, double chelpg_spacing, double chelpg_extension,
             int nthreads) {
            EspFitOptions o;
            o.nthreads = resolve_nthreads(nthreads);
            o.atoms = atoms;
            o.esp_type = esp_type;
            o.radii = radii;
            o.mk_density = mk_density;
            o.mk_layers = mk_layers;
            o.chelpg_spacing = chelpg_spacing;
            o.chelpg_extension = chelpg_extension;
            const EspFitResult r = esp_fit_charges(w, method, o);
            py::dict d;
            d["charge"] = r.charge;
            d["points"] = r.points;
            d["esp"] = r.esp;
            d["rmse"] = r.rmse;
            d["rrmse"] = r.rrmse;
            d["report"] = r.report;
            d["chg_file"] = chg_file_text(w, r.charge);
            return d;
          },
          py::arg("method"), py::arg("atoms") = std::vector<int>{}, py::arg("esp_type") = 1, py::arg("radii") = 1,
          py::arg("mk_density") = 0.0, py::arg("mk_layers") = std::vector<double>{}, py::arg("chelpg_spacing") = 0.0,
          py::arg("chelpg_extension") = 0.0, py::arg("nthreads") = 1, "ESP fitting charges: method 12 = CHELPG, 13 = MK")
      .def(
          "resp",
          [](const Wavefunction& w, bool two_stage, int grid_type, int equivalence,
             const std::vector<std::vector<int>>& equivalence_groups,
             const std::vector<std::pair<std::vector<int>, double>>& charge_constraints, int esp_type,
             int nthreads) {
            RespOptions o;
            o.points.nthreads = resolve_nthreads(nthreads);
            o.two_stage = two_stage;
            o.grid_type = grid_type;
            o.equivalence = equivalence_groups.empty() ? equivalence : 1;
            o.equivalence_groups = equivalence_groups;
            o.charge_constraints = charge_constraints;
            o.points.esp_type = esp_type;
            const RespResult r = resp_charges(w, o);
            py::dict d;
            d["charge"] = r.charge;
            if (two_stage) d["stage1_charge"] = r.stage1_charge;
            d["npoints"] = r.points.size();
            d["rmse"] = r.rmse;
            d["rrmse"] = r.rrmse;
            d["report"] = r.report;
            d["chg_file"] = chg_file_text(w, r.charge);
            return d;
          },
          py::arg("two_stage") = true, py::arg("grid_type") = 1, py::arg("equivalence") = 2,
          py::arg("equivalence_groups") = std::vector<std::vector<int>>{},
          py::arg("charge_constraints") = std::vector<std::pair<std::vector<int>, double>>{}, py::arg("esp_type") = 1,
          py::arg("nthreads") = 1,
          "RESP charges (menu 7 -> 18); atoms are 1-based")
      .def(
          "ibsi",
          [](const Wavefunction& w, int grid, int igm_type, const std::vector<int>& atoms, double dist_threshold,
             const std::optional<Fragment>& fragment1, const std::optional<Fragment>& fragment2,
             int nthreads) {
            IbsiOptions o;
            o.nthreads = resolve_nthreads(nthreads);
            o.grid = grid;
            o.igm_type = igm_type;
            o.atoms = atoms;
            o.dist_threshold = dist_threshold;
            o.fragment1 = fragment1;
            o.fragment2 = fragment2;
            const IbsiResult r = ibsi(w, o);
            py::dict d;
            d["dg_pair"] = r.dg_pair;
            d["ibsi"] = r.ibsi;
            if (r.fragment_ibsi) d["fragment_ibsi"] = *r.fragment_ibsi;
            d["report"] = r.report;
            return d;
          },
          py::arg("grid") = 2, py::arg("igm_type") = 0, py::arg("atoms") = std::vector<int>{},
          py::arg("dist_threshold") = 3.5, py::arg("fragment1") = py::none(), py::arg("fragment2") = py::none(),
          py::arg("nthreads") = 1,
          "Intrinsic bond strength index (bond order menu 10); grid 1-5 as calcatmpairdg, igm_type 0=IGMH default")
      .def(
          "weak",
          [](const Wavefunction& w, int option, int grid_quality, int nthreads) {
            EvalOptions eo;
            eo.nthreads = resolve_nthreads(nthreads);
            const WeakScatter r = weak_scatter(w, option, weak_grid(w, grid_quality), {}, eo);
            const GridSpec& g = r.grid;
            py::dict d;
            d["grid"] = gridspec_dict(g);
            d["f1"] = grid_array(r.f1, g.nx, g.ny, g.nz);
            d["f2"] = grid_array(r.f2, g.nx, g.ny, g.nz);
            d["f1name"] = r.f1name;
            d["f2name"] = r.f2name;
            return d;
          },
          py::arg("option"), py::arg("grid_quality") = 1, py::arg("nthreads") = 1,
          "Main menu 20 option 1 (NCI), 2 (promolecular NCI), 4 (IRI), 5 (DORI): sign(lambda2)rho (f1) and the second "
          "function (f2) on the setgrid grid (aug3D 1.5)")
      .def(
          "igm",
          [](const Wavefunction& w, int type, const std::vector<std::vector<int>>& fragments, int sl2r, int grid_quality,
             double vdw_scale, std::optional<std::pair<int, int>> pairs, int pair_grid, int nthreads) {
            IgmOptions o;
            o.type = type;
            o.fragments = fragments;
            o.sl2r = sl2r;
            o.vdw_scale = vdw_scale;
            o.nthreads = resolve_nthreads(nthreads);
            const IgmResult r = igm_analysis(w, igm_grid(w, grid_quality), o);
            const GridSpec& g = r.grid;
            py::dict d;
            d["grid"] = gridspec_dict(g);
            d["sl2r"] = grid_array(r.sl2r, g.nx, g.ny, g.nz);
            d["dg"] = grid_array(r.dg, g.nx, g.ny, g.nz);
            d["dg_inter"] = grid_array(r.dg_inter, g.nx, g.ny, g.nz);
            d["dg_intra"] = grid_array(r.dg_intra, g.nx, g.ny, g.nz);
            d["dg_int"] = r.dg_int;
            d["dg_inter_int"] = r.dg_inter_int;
            d["dg_intra_int"] = r.dg_intra_int;
            d["report"] = r.report;
            if (pairs) {
              const IgmAtomPairs ap = igm_atom_pairs(w, r, pairs->first, pairs->second, pair_grid);
              d["pair_dg"] = ap.pair_dg;
              d["atmdg_txt"] = ap.atmdg_txt;
              d["ibsiw_txt"] = ap.ibsiw_txt;
              d["atmdg_pdb"] = ap.atmdg_pdb;
            }
            return d;
          },
          py::arg("type"), py::arg("fragments"), py::arg("sl2r") = 0, py::arg("grid_quality") = 1,
          py::arg("vdw_scale") = 0.0, py::arg("pairs") = py::none(), py::arg("pair_grid") = 2, py::arg("nthreads") = 1,
          "Main menu 20 option 10 (type 1, IGM), -10 (type -1, mIGM), 11 (type 2, IGMH); fragments are 1-based atom "
          "lists; pairs=(i, j) adds post-processing 6 for fragments i and j")
      .def(
          "vdw_potential",
          [](const Wavefunction& w, int probe, int grid_quality, int nthreads) {
            const VdwPotentialGrids v = vdw_potential(w, vdw_grid(w, grid_quality), probe, resolve_nthreads(nthreads));
            const GridSpec& g = v.grid;
            py::dict d;
            d["grid"] = gridspec_dict(g);
            d["repulsion"] = grid_array(v.repulsion, g.nx, g.ny, g.nz);
            d["dispersion"] = grid_array(v.dispersion, g.nx, g.ny, g.nz);
            d["vdw"] = grid_array(v.vdw, g.nx, g.ny, g.nz);
            d["report"] = v.report;
            return d;
          },
          py::arg("probe") = 6, py::arg("grid_quality") = 1, py::arg("nthreads") = 1,
          "Main menu 20 option 6: UFF van der Waals potential of a probe atom (kcal/mol), grid with aug3D 8")
      .def(
          "multicenter_bond_order",
          [](const Wavefunction& w, const Fragment& atoms, int type) {
            McboOptions opt;
            opt.type = type;
            const McboResult r = multicenter_bond_order(w, atoms, opt);
            py::dict d;
            d["mixed"] = r.mixed;
            d["alpha"] = r.alpha;
            d["beta"] = r.beta;
            d["total"] = r.total;
            d["normalized_mixed"] = r.normalized_mixed;
            d["normalized_total"] = r.normalized_total;
            return d;
          },
          py::arg("atoms"), py::arg("type") = 0,
          "Multicenter bond order; atom indices are 1-based; type 0/1/2 follows iMCBOtype")
      .def(
          "av1245",
          [](const Wavefunction& w, const Fragment& atoms) {
            const Av1245Result r = av1245(w, atoms);
            py::dict d;
            d["four_center"] = r.four_center;
            d["av1245"] = r.av1245;
            d["avmin"] = r.avmin;
            d["avmin_atoms"] = r.avmin_atoms;
            return d;
          },
          py::arg("atoms"), "AV1245 and AVmin for a connectivity-ordered atom sequence");

  py::class_<NaoInfo>(m, "NaoInfo")
      .def_readonly("natoms", &NaoInfo::natoms)
      .def_readonly("nnao", &NaoInfo::nnao)
      .def_readonly("nmo", &NaoInfo::nmo)
      .def_readonly("open_shell", &NaoInfo::open_shell)
      .def_readonly("center", &NaoInfo::center)
      .def_readonly("symbol", &NaoInfo::symbol)
      .def_readonly("type", &NaoInfo::type)
      .def_readonly("set", &NaoInfo::set)
      .def_readonly("shell", &NaoInfo::shell)
      .def_readonly("occupancy", &NaoInfo::occupancy)
      .def_readonly("energy", &NaoInfo::energy)
      .def_readonly("dmnao", &NaoInfo::dmnao)
      .def_readonly("dmnao_alpha", &NaoInfo::dmnao_alpha)
      .def_readonly("dmnao_beta", &NaoInfo::dmnao_beta)
      .def_readonly("naomo", &NaoInfo::naomo)
      .def_readonly("naomo_beta", &NaoInfo::naomo_beta)
      .def_readonly("aonao", &NaoInfo::aonao)
      .def("orbital_composition", [](const NaoInfo& info, int orbital, int spin) {
        // Python API: 1-based orbital index, as in Multiwfn input and the other Python methods
        if (orbital < 1 || orbital > info.nmo) throw std::invalid_argument("NAO orbital index out of range (1-based)");
        const auto r = nao_orbital_composition(info, orbital - 1, spin);
        py::dict d;
        d["orbital"] = r.orbital + 1;
        d["spin"] = r.spin;
        d["nao_percent"] = r.nao_percent;
        d["atom_percent"] = r.atom_percent;
        d["shell_percent"] = r.shell_percent;
        return d;
      }, py::arg("orbital"), py::arg("spin") = 0)
      .def("multicenter_bond_order", [](const NaoInfo& info, const std::vector<int>& atoms, int type) {
        const auto r = nao_multicenter_bond_order(info, atoms, type);
        py::dict d;
        d["mixed"] = r.mixed; d["alpha"] = r.alpha; d["beta"] = r.beta; d["total"] = r.total;
        d["normalized_mixed"] = r.normalized_mixed; d["normalized_total"] = r.normalized_total;
        return d;
      }, py::arg("atoms"), py::arg("type") = 0)
      .def("decompose_wiberg", [](const NaoInfo& info, int atom1, int atom2) {
        const auto r = decompose_wiberg_nao(info, atom1, atom2);
        py::dict d;
        d["alpha"] = r.alpha; d["beta"] = r.beta; d["total"] = r.total;
        auto pairs = [](const std::vector<NaoWibergContribution>& src) {
          py::list out;
          for (const auto& c : src) {
            py::dict x;
            x["nao1"] = c.nao1 + 1; x["nao2"] = c.nao2 + 1;
            x["atom1"] = c.atom1 + 1; x["atom2"] = c.atom2 + 1;
            x["shell1"] = c.shell1 + 1; x["shell2"] = c.shell2 + 1;
            x["alpha"] = c.alpha; x["beta"] = c.beta; x["total"] = c.total;
            out.append(x);
          }
          return out;
        };
        d["pairs"] = pairs(r.pairs); d["shell_pairs"] = pairs(r.shell_pairs);
        return d;
      }, py::arg("atom1"), py::arg("atom2"));

  m.def(
      "chg_interaction",
      [](const std::string& path, const Fragment& f1, const Fragment& f2) {
        const ChargeInteraction r = fragment_charge_interaction(read_chg_file(path), f1, f2);
        py::dict d;
        d["hartree"] = r.hartree;
        d["kj_mol"] = r.kj_mol;
        d["kcal_mol"] = r.kcal_mol;
        return d;
      },
      py::arg("chg_file"), py::arg("fragment1"), py::arg("fragment2"),
      "Electrostatic interaction energy between two fragments of a .chg file (population menu 7 -> -2)");
  m.def(
      "anci",
      [](const std::string& path, std::optional<std::pair<int, int>> frames, int grid_quality, bool tfi, int nthreads) {
        const auto fr = read_xyz_frames(path);
        const int first = frames ? frames->first : 1, last = frames ? frames->second : static_cast<int>(fr.size());
        const AnciResult r = anci(fr, anci_grid(fr.front(), grid_quality), first, last, resolve_nthreads(nthreads));
        const GridSpec& g = r.grid;
        py::dict d;
        d["grid"] = gridspec_dict(g);
        d["avgdens"] = grid_array(r.avgdens, g.nx, g.ny, g.nz);
        d["avgrdg"] = grid_array(r.avgrdg, g.nx, g.ny, g.nz);
        d["avgsl2r"] = grid_array(r.avgsl2r, g.nx, g.ny, g.nz);
        if (tfi) d["thermflu_cub"] = anci_tfi_cube_text(fr, r, resolve_nthreads(nthreads));
        return d;
      },
      py::arg("path"), py::arg("frames") = py::none(), py::arg("grid_quality") = 1, py::arg("tfi") = false,
      py::arg("nthreads") = 1, "Main menu 20 option 3 (aNCI) on a multi-frame .xyz trajectory");
  m.def(
      "aigm",
      [](const std::string& path, int type, const std::vector<std::vector<int>>& fragments,
         std::optional<std::pair<int, int>> frames, int grid_quality, double vdw_scale, int nthreads) {
        const auto fr = read_xyz_frames(path);
        AigmOptions o;
        o.type = type;
        o.fragments = fragments;
        if (frames) o.first = frames->first, o.last = frames->second;
        o.vdw_scale = vdw_scale;
        o.nthreads = resolve_nthreads(nthreads);
        const AigmResult r = aigm(fr, anci_grid(fr.front(), grid_quality), o);
        const GridSpec& g = r.grid;
        py::dict d;
        d["grid"] = gridspec_dict(g);
        d["avgdens"] = grid_array(r.avgdens, g.nx, g.ny, g.nz);
        d["avgrdg"] = grid_array(r.avgrdg, g.nx, g.ny, g.nz);
        d["avgsl2r"] = grid_array(r.avgsl2r, g.nx, g.ny, g.nz);
        d["dg_inter"] = grid_array(r.dg_inter, g.nx, g.ny, g.nz);
        d["report"] = r.report;
        return d;
      },
      py::arg("path"), py::arg("type"), py::arg("fragments"), py::arg("frames") = py::none(), py::arg("grid_quality") = 1,
      py::arg("vdw_scale") = 2.0, py::arg("nthreads") = 1,
      "Main menu 20 option 12 (type 1, aIGM) / -12 (type -1, amIGM) on a multi-frame .xyz trajectory");
  m.def("read_nbo_output", [](const std::string& path) { return read_nbo_output(path); }, py::arg("path"));
  m.def("read_excitations", [](const std::string& path) {
    const ExcitationData d = read_excitations(path);
    py::dict out;
    out["program"] = excitation_program_name(d.program);
    out["source_path"] = d.source_path;
    py::list states;
    for (const auto& s : d.states) {
      py::dict st;
      st["index"] = s.index;
      st["multiplicity"] = s.multiplicity;
      st["energy_ev"] = s.energy_ev;
      st["energy_hartree"] = s.energy_hartree;
      st["wavelength_nm"] = s.wavelength_nm;
      st["oscillator_strength"] = s.oscillator_strength;
      st["label"] = s.label;
      st["electric_dipole"] = s.electric_dipole;
      py::list transitions;
      for (const auto& t : s.transitions) {
        py::dict tr;
        tr["left"] = t.left;
        tr["right"] = t.right;
        tr["coefficient"] = t.coefficient;
        tr["direction"] = t.direction == ExcitationDirection::Forward ? "forward" : "backward";
        tr["left_spin"] = static_cast<int>(t.left_spin);
        tr["right_spin"] = static_cast<int>(t.right_spin);
        transitions.append(tr);
      }
      st["transitions"] = transitions;
      states.append(st);
    }
    out["states"] = states;
    return out;
  }, py::arg("path"), "Read Gaussian, ORCA, GAMESS-US, Firefly, BDF or plain-text excited-state information");
  m.def("analyze_excitation", [](const Wavefunction& w, const std::string& path, int state_index, int tdm_type,
                                 bool with_nto, bool with_delta_r, bool with_dipole, bool with_ifct, bool with_cts,
                                 const std::vector<std::vector<int>>& fragments, bool with_transcharge,
                                 bool with_major_transitions, double major_threshold, bool with_lambda,
                                 double lambda_threshold, bool with_ghost_hunter, int ghost_grid_quality,
                                 double ghost_aug3d, double ghost_cross_threshold, int ghost_nthreads,
                                 bool ghost_cubes, bool with_density_polarization,
                                 const std::vector<std::array<double, 4>>& point_charges,
                                 double polar_spacing, double polar_aug3d, int polar_state,
                                  int polar_nthreads, bool polar_cubes, bool with_tdm) {
    const ExcitationData d = read_excitations(path);
    py::dict out;
    out["state_index"] = state_index;
    if (with_tdm) {
      const auto tdm = transition_density_matrices(w, d, state_index,
                                                   static_cast<TransitionDensityType>(tdm_type));
      out["tdm_alpha"] = tdm.alpha;
      if (tdm.beta.size()) out["tdm_beta"] = tdm.beta;
    }
    if (with_nto) {
      const auto nto = natural_transition_orbitals(w, d, state_index);
      out["nto_occupied_alpha"] = nto.occupied_eigenvalues_alpha;
      out["nto_pairs_alpha"] = nto.pair_eigenvalues_alpha;
      out["nto_occupied_vectors_alpha"] = nto.occupied_vectors_alpha;
      out["nto_virtual_vectors_alpha"] = nto.virtual_vectors_alpha;
      if (nto.pair_eigenvalues_beta.size()) {
        out["nto_occupied_beta"] = nto.occupied_eigenvalues_beta;
        out["nto_pairs_beta"] = nto.pair_eigenvalues_beta;
        out["nto_occupied_vectors_beta"] = nto.occupied_vectors_beta;
        out["nto_virtual_vectors_beta"] = nto.virtual_vectors_beta;
      }
      out["nto_basis_coef"] = nto.orbitals.basis_coef;
      out["nto_report"] = nto.report;
    }
    if (with_delta_r) {
      const auto dr = delta_r_index(w, d, state_index);
      py::dict x;
      x["value_bohr"] = dr.value_bohr;
      x["value_angstrom"] = dr.value_angstrom;
      x["coefficient_sum_squares"] = dr.coefficient_sum_squares;
      py::list contributions;
      for (const auto& c : dr.contributions) {
        py::dict q;
        q["pair"] = c.pair;
        q["left"] = c.left;
        q["right"] = c.right;
        q["left_spin"] = static_cast<int>(c.left_spin);
        q["right_spin"] = static_cast<int>(c.right_spin);
        q["coefficient"] = c.coefficient;
        q["distance_bohr"] = c.distance_bohr;
        q["value_bohr"] = c.value_bohr;
        q["value_angstrom"] = c.value_angstrom;
        contributions.append(q);
      }
      x["contributions"] = contributions;
      x["report"] = dr.report;
      out["delta_r"] = x;
    }
    if (with_dipole) {
      const auto dip = decompose_electric_transition_dipole(w, d, state_index);
      py::dict x;
      x["total"] = dip.total;
      x["norm"] = dip.norm;
      x["oscillator_strength"] = dip.oscillator_strength;
      x["basis_contribution"] = dip.basis_contribution;
      x["atom_contribution"] = dip.atom_contribution;
      py::list matrices;
      for (const auto& m : dip.atom_matrices) matrices.append(m);
      x["atom_matrices"] = matrices;
      x["atom_total_matrix"] = dip.atom_total_matrix;
      py::list pairs;
      for (const auto& p : dip.orbital_pairs) {
        py::dict q;
        q["pair"] = p.pair;
        q["left"] = p.left;
        q["right"] = p.right;
        q["left_spin"] = static_cast<int>(p.left_spin);
        q["right_spin"] = static_cast<int>(p.right_spin);
        q["coefficient"] = p.coefficient;
        q["dipole"] = p.dipole;
        q["norm"] = p.norm;
        pairs.append(q);
      }
      x["orbital_pairs"] = pairs;
      x["report"] = dip.report;
      out["dipole"] = x;
    }
    auto ifct_dict = [](const IfctResult& r) {
      py::dict x;
      py::list frags;
      for (const auto& f : r.fragments) {
        py::list q;
        for (int a : f) q.append(a);
        frags.append(q);
      }
      x["fragments"] = frags;
      x["fragment_hole"] = r.fragment_hole;
      x["fragment_electron"] = r.fragment_electron;
      x["ct_matrix"] = r.ct_matrix;
      x["population_variation"] = r.population_variation;
      x["intrinsic_ct"] = r.intrinsic_ct;
      x["intrinsic_le"] = r.intrinsic_le;
      if (r.apparent_ct) x["apparent_ct"] = *r.apparent_ct;
      if (r.apparent_le) x["apparent_le"] = *r.apparent_le;
      x["atom_ct_matrix"] = r.atom_ct_matrix;
      x["report"] = r.report;
      return x;
    };
    if (with_ifct) {
      if (fragments.empty()) throw std::invalid_argument("IFCT requires at least one fragment");
      out["ifct"] = ifct_dict(interfragment_charge_transfer(w, d, state_index, fragments));
    }
    if (with_cts) {
      if (fragments.size() < 2) throw std::invalid_argument("CTS requires at least two fragments");
      const auto cts = charge_transfer_spectrum(w, d, fragments);
      py::dict x;
      py::list states;
      for (const auto& st : cts.states) states.append(ifct_dict(st));
      x["states"] = states;
      x["ifct_data"] = cts.ifct_data;
      x["ifct_major"] = cts.ifct_major;
      py::dict files;
      for (const auto& [name, text] : cts.files) files[py::str(name)] = text;
      x["files"] = files;
      x["report"] = cts.report;
      out["cts"] = x;
    }
    if (with_transcharge) {
      const auto charges = mulliken_transition_charges(w, d, state_index);
      py::dict x;
      x["open_shell"] = charges.open_shell;
      x["alpha"] = charges.alpha;
      if (charges.open_shell) x["beta"] = charges.beta;
      x["alpha_file"] = charges.alpha_file;
      if (charges.open_shell) x["beta_file"] = charges.beta_file;
      x["report"] = charges.report;
      out["transcharge"] = x;
    }
    if (with_major_transitions) {
      const auto major = major_mo_transitions(w, d, major_threshold);
      py::dict x;
      x["threshold_percent"] = major.threshold_percent;
      py::list states;
      for (const auto& state : major.states) {
        py::list entries;
        for (const auto& m : state) {
          py::dict q;
          q["pair"] = m.pair;
          q["left"] = m.left;
          q["right"] = m.right;
           q["left_spin"] = static_cast<int>(m.left_spin);
           q["right_spin"] = static_cast<int>(m.right_spin);
          q["coefficient"] = m.coefficient;
          q["contribution_percent"] = m.contribution_percent;
          q["direction"] = m.direction == ExcitationDirection::Forward ? "forward" : "backward";
          entries.append(q);
        }
        states.append(entries);
      }
      x["states"] = states;
      x["report"] = major.report;
      x["file_text"] = major.file_text;
      out["major_transitions"] = x;
    }
    if (with_lambda) {
      const auto lam = lambda_index(w, d, state_index, lambda_threshold);
      py::dict x;
      x["value"] = lam.value;
      x["coefficient_sum_squares"] = lam.coefficient_sum_squares;
      x["threshold"] = lam.threshold;
      py::list contributions;
      for (const auto& c : lam.contributions) {
        py::dict q;
        q["pair"] = c.pair;
        q["left"] = c.left;
        q["right"] = c.right;
        q["left_spin"] = static_cast<int>(c.left_spin);
        q["right_spin"] = static_cast<int>(c.right_spin);
        q["coefficient"] = c.coefficient;
        q["overlap"] = c.overlap;
        q["contribution"] = c.contribution;
        contributions.append(q);
      }
      x["contributions"] = contributions;
      x["report"] = lam.report;
      x["file_text"] = lam.file_text;
      out["lambda"] = x;
    }
    if (with_ghost_hunter) {
      const auto ghost = ghost_hunter_index(w, d, state_index, ghost_grid_quality, ghost_aug3d,
                                            ghost_cross_threshold, ghost_nthreads, ghost_cubes);
      py::dict x;
      x["hole_integral"] = ghost.hole_integral;
      x["electron_integral"] = ghost.electron_integral;
      x["transition_integral"] = ghost.transition_integral;
      x["transition_dipole"] = ghost.transition_dipole;
      x["sm_index"] = ghost.sm_index;
      x["sr_index"] = ghost.sr_index;
      x["hole_centroid_bohr"] = ghost.hole_centroid_bohr;
      x["electron_centroid_bohr"] = ghost.electron_centroid_bohr;
      x["distance_bohr"] = ghost.distance_bohr;
      x["distance_angstrom"] = ghost.distance_angstrom;
      x["dipole_variation"] = ghost.dipole_variation;
      x["dipole_variation_norm"] = ghost.dipole_variation_norm;
      x["hole_rmsd_bohr"] = ghost.hole_rmsd_bohr;
      x["electron_rmsd_bohr"] = ghost.electron_rmsd_bohr;
      x["hole_rmsd_norm"] = ghost.hole_rmsd_norm;
      x["electron_rmsd_norm"] = ghost.electron_rmsd_norm;
      x["delta_sigma_bohr"] = ghost.delta_sigma_bohr;
      x["delta_sigma_norm"] = ghost.delta_sigma_norm;
      x["h_bohr"] = ghost.h_bohr;
      x["h_ct_bohr"] = ghost.h_ct_bohr;
      x["h_index_bohr"] = ghost.h_index_bohr;
      x["t_index_bohr"] = ghost.t_index_bohr;
      x["hdi"] = ghost.hdi;
      x["edi"] = ghost.edi;
      x["ghost_index_ev"] = ghost.ghost_index_ev;
      x["ghost_first_ev"] = ghost.ghost_first_ev;
      x["ghost_second_ev"] = ghost.ghost_second_ev;
      x["excitation_energy_ev"] = ghost.excitation_energy_ev;
      x["probable_ghost"] = ghost.probable_ghost;
      x["hole"] = ghost.hole;
      x["electron"] = ghost.electron;
      x["transition_density"] = ghost.transition_density;
      x["sm"] = ghost.sm;
      x["sr"] = ghost.sr;
      py::dict grid;
      grid["nx"] = ghost.grid.nx;
      grid["ny"] = ghost.grid.ny;
      grid["nz"] = ghost.grid.nz;
      grid["org_bohr"] = ghost.grid.org;
      grid["dx"] = ghost.grid.dx;
      grid["dy"] = ghost.grid.dy;
      grid["dz"] = ghost.grid.dz;
      x["grid"] = grid;
      if (ghost_cubes) {
        py::dict cubes;
        for (const auto& [name, text] : ghost.cubes) cubes[py::str(name)] = text;
        x["cubes"] = cubes;
      }
      x["report"] = ghost.report;
      out["ghost_hunter"] = x;
    }
    if (with_density_polarization) {
      if (point_charges.empty()) throw std::invalid_argument("density polarization requires at least one point charge");
      std::vector<PointCharge> charges;
      charges.reserve(point_charges.size());
      for (const auto& q : point_charges) {
        if (!std::isfinite(q[0]) || !std::isfinite(q[1]) || !std::isfinite(q[2]) || !std::isfinite(q[3]))
          throw std::invalid_argument("point charge values must be finite");
        charges.push_back(PointCharge{Vec3{q[0] / kBohrToAngstrom, q[1] / kBohrToAngstrom,
                                           q[2] / kBohrToAngstrom}, q[3]});
      }
      const GridSpec grid = grid_fixed_spacing(w, 5, {polar_spacing}, polar_aug3d);
      const auto polar = density_polarization(w, d, charges, grid, polar_state, polar_nthreads, polar_cubes);
      py::dict x;
      x["selected_state"] = polar.selected_state;
      x["total_e2_hartree"] = polar.total_e2_hartree;
      x["total_e2_ev"] = polar.total_e2_ev;
      x["total_e2_kj_mol"] = polar.total_e2_kj_mol;
      x["integral"] = polar.integral;
      x["amount_electrons"] = polar.amount_electrons;
      x["external_potential"] = polar.external_potential;
      x["density_polarization"] = polar.density_polarization;
      x["selected_transition_density"] = polar.selected_transition_density;
      py::dict grid_dict;
      grid_dict["nx"] = polar.grid.nx;
      grid_dict["ny"] = polar.grid.ny;
      grid_dict["nz"] = polar.grid.nz;
      grid_dict["org_bohr"] = polar.grid.org;
      grid_dict["dx"] = polar.grid.dx;
      grid_dict["dy"] = polar.grid.dy;
      grid_dict["dz"] = polar.grid.dz;
      x["grid"] = grid_dict;
      py::list charge_list;
      for (const auto& q : polar.charges) {
        py::dict charge;
        charge["xyz_bohr"] = q.xyz_bohr;
        charge["value"] = q.value;
        charge_list.append(charge);
      }
      x["charges"] = charge_list;
      py::list states;
      for (const auto& c : polar.states) {
        py::dict state;
        state["state_index"] = c.state_index;
        state["energy_hartree"] = c.energy_hartree;
        state["integral"] = c.integral;
        state["c_k"] = c.c_k;
        state["e2_hartree"] = c.e2_hartree;
        state["e2_kj_mol"] = c.e2_kj_mol;
        states.append(state);
      }
      x["states"] = states;
      x["sorted_states"] = polar.sorted_states;
      if (polar_cubes) {
        py::dict cubes;
        for (const auto& [name, text] : polar.cubes) cubes[py::str(name)] = text;
        x["cubes"] = cubes;
      }
      x["report"] = polar.report;
      out["density_polarization"] = x;
    }
    return out;
  }, py::arg("wfn"), py::arg("excitation_path"), py::arg("state_index") = 1, py::arg("tdm_type") = 1,
     py::arg("with_nto") = true, py::arg("with_delta_r") = false, py::arg("with_dipole") = false,
     py::arg("with_ifct") = false, py::arg("with_cts") = false,
     py::arg("fragments") = std::vector<std::vector<int>>{}, py::arg("with_transcharge") = false,
     py::arg("with_major_transitions") = false, py::arg("major_threshold") = 5.0,
     py::arg("with_lambda") = false, py::arg("lambda_threshold") = 0.0,
     py::arg("with_ghost_hunter") = false, py::arg("ghost_grid_quality") = 1,
     py::arg("ghost_aug3d") = 6.0, py::arg("ghost_cross_threshold") = 0.01,
     py::arg("ghost_nthreads") = 1, py::arg("ghost_cubes") = false,
      py::arg("with_density_polarization") = false,
      py::arg("point_charges") = std::vector<std::array<double, 4>>{},
      py::arg("polar_spacing") = 0.2, py::arg("polar_aug3d") = 6.0,
      py::arg("polar_state") = 1, py::arg("polar_nthreads") = 1,
       py::arg("polar_cubes") = false, py::arg("with_tdm") = true,
      "Transition density, NTO, Delta_r, dipole decomposition, IFCT, CTS, transition charges, major MO transitions, "
      "lambda, ghost-hunter and density polarization");

  m.def("read_spectrum", [](const std::string& path, const std::string& spectrum_type,
                            const std::string& rotatory_form, int roa_type, int incident_frequency) {
    const auto data = read_spectrum(path, spectrum_type_from_string(spectrum_type),
                                    rotatory_form == "length" ? 1 : 2, roa_type, incident_frequency);
    py::dict out;
    out["type"] = spectrum_type;
    out["program"] = data.program == SpectrumProgram::Gaussian ? "gaussian"
                      : data.program == SpectrumProgram::Orca    ? "orca"
                      : data.program == SpectrumProgram::Bdf     ? "bdf"
                      : data.program == SpectrumProgram::Cp2k    ? "cp2k"
                                                                   : "plain_text";
    out["source_path"] = data.source_path;
    py::list lines;
    for (const auto& line : data.lines) {
      py::dict item;
      item["index"] = line.index;
      item["position"] = line.position;
      item["strength"] = line.strength;
      item["fwhm"] = line.fwhm;
      if (!line.label.empty()) item["label"] = line.label;
      if (line.atom_index != 0) item["atom_index"] = line.atom_index;
      if (line.atom_indices.size() > 1) {
        py::list atoms;
        for (int atom : line.atom_indices) atoms.append(atom);
        item["atom_indices"] = atoms;
      }
      if (line.has_transition_dipole)
        item["transition_dipole"] = py::make_tuple(line.transition_dipole[0], line.transition_dipole[1],
                                                   line.transition_dipole[2]);
      lines.append(item);
    }
    out["lines"] = lines;
    return out;
  }, py::arg("path"), py::arg("spectrum_type"), py::arg("rotatory_form") = "velocity",
     py::arg("roa_type") = 2, py::arg("incident_frequency") = 1,
     "Read Gaussian, ORCA or plain-text spectral lines");

  m.def("analyze_spectrum", [](const std::string& path, const std::string& spectrum_type,
                               const std::string& broadening, py::object fwhm, double gaussian_weight,
                               py::object scale, double shift, int points, py::object xlow, py::object xhigh,
                               const std::string& unit, const std::string& rotatory_form, int roa_type,
                                int incident_frequency, int uv_direction, py::object uv_vector,
                                bool contributions, double contribution_threshold, const std::string& element,
                                const std::string& shift_mode,
                                double reference, double slope, double intercept, double degeneracy,
                                py::object mix, double weight, bool no_normalize_mix) {
    const SpectrumType type = spectrum_type_from_string(spectrum_type);
    auto data = read_spectrum(path, type, rotatory_form == "length" ? 1 : 2, roa_type, incident_frequency);
    auto options = default_spectrum_options(type);
    if (!broadening.empty()) options.broadening = broadening_function_from_string(broadening);
    if (!unit.empty()) options.unit = spectrum_unit_from_string(unit);
    if (type == SpectrumType::UVVis && options.unit == SpectrumUnit::ThousandWavenumber && scale.is_none())
      options.scale = 1.0 / 4.32e-6;
    if (!fwhm.is_none()) {
      const double value = fwhm.cast<double>();
      if (value <= 0.0) throw std::invalid_argument("fwhm must be positive");
      for (auto& line : data.lines) line.fwhm = value;
    }
    const auto set_fwhm = [&](SpectrumData& spectrum) {
      if (fwhm.is_none()) return;
      for (auto& line : spectrum.lines) line.fwhm = fwhm.cast<double>();
    };
    if (!scale.is_none()) options.scale = scale.cast<double>();
    options.uv_direction = uv_direction;
    if (!uv_vector.is_none()) {
      const auto values = uv_vector.cast<std::vector<double>>();
      if (values.size() != 3) throw std::invalid_argument("uv_vector must contain three values");
      options.uv_vector = {values[0], values[1], values[2]};
    }
    options.individual_contributions = contributions;
    options.contribution_threshold = contribution_threshold;
    options.nmr_element = element;
    options.nmr_shift_mode = shift_mode == "reference" ? 1 : shift_mode == "scaling" ? 2 : 0;
    options.nmr_reference = reference;
    options.nmr_slope = slope;
    options.nmr_intercept = intercept;
    options.nmr_degeneracy = degeneracy;
    options.normalize_mix_weights = !no_normalize_mix;
    options.gaussian_weight = gaussian_weight;
    options.shift = shift;
    options.npoints = points;
    if (xlow.is_none() != xhigh.is_none()) throw std::invalid_argument("xlow and xhigh must be provided together");
    if (!xlow.is_none()) {
      options.auto_range = false;
      options.xlow = xlow.cast<double>();
      options.xhigh = xhigh.cast<double>();
    }
    std::vector<SpectrumData> systems{data};
    std::vector<double> weights{weight};
    if (!mix.is_none()) {
      for (const auto& entry : mix.cast<py::list>()) {
        const std::string text = entry.cast<std::string>();
        const auto eq = text.find('=');
        if (eq == std::string::npos) throw std::invalid_argument("mix entries must be path=weight");
        const double mix_weight = std::strtod(text.c_str() + eq + 1, nullptr);
        if (!std::isfinite(mix_weight)) throw std::invalid_argument("invalid mixture weight");
        systems.push_back(read_spectrum(text.substr(0, eq), type, rotatory_form == "length" ? 1 : 2,
                                        roa_type, incident_frequency));
        set_fwhm(systems.back());
        weights.push_back(mix_weight);
      }
    }
    std::optional<MixedSpectrumResult> mixed;
    SpectrumResult result;
    if (systems.size() > 1) {
      mixed = compute_mixed_spectrum(systems, weights, options);
      result = mixed->total;
    } else {
      result = compute_spectrum(data, options);
    }
    py::dict out;
    out["type"] = spectrum_type;
    out["program"] = data.program == SpectrumProgram::Gaussian ? "gaussian"
                      : data.program == SpectrumProgram::Orca    ? "orca"
                      : data.program == SpectrumProgram::Bdf     ? "bdf"
                      : data.program == SpectrumProgram::Cp2k    ? "cp2k"
                                                                   : "plain_text";
    py::list lines;
    for (const auto& line : result.data.lines) {
      py::dict item;
      item["index"] = line.index;
      item["position"] = line.position;
      item["strength"] = line.strength;
      item["fwhm"] = line.fwhm;
      if (!line.label.empty()) item["label"] = line.label;
      if (line.atom_index != 0) item["atom_index"] = line.atom_index;
      if (line.atom_indices.size() > 1) {
        py::list atoms;
        for (int atom : line.atom_indices) atoms.append(atom);
        item["atom_indices"] = atoms;
      }
      if (line.has_transition_dipole)
        item["transition_dipole"] = py::make_tuple(line.transition_dipole[0], line.transition_dipole[1],
                                                   line.transition_dipole[2]);
      lines.append(item);
    }
    out["lines"] = lines;
    py::dict opts;
    opts["broadening"] = options.broadening == BroadeningFunction::Lorentzian ? "lorentzian"
                         : options.broadening == BroadeningFunction::Gaussian  ? "gaussian"
                                                                              : "pseudo-voigt";
    opts["gaussian_weight"] = options.gaussian_weight;
    opts["scale"] = options.scale;
    opts["shift"] = options.shift;
    opts["points"] = options.npoints;
    opts["uv_direction"] = options.uv_direction;
    opts["uv_vector"] = py::make_tuple(options.uv_vector[0], options.uv_vector[1], options.uv_vector[2]);
    if (type != SpectrumType::NMR) opts["contribution_threshold"] = options.contribution_threshold;
    if (type == SpectrumType::NMR) {
      opts["element"] = options.nmr_element;
      opts["shift_mode"] = shift_mode;
      opts["reference"] = options.nmr_reference;
      opts["slope"] = options.nmr_slope;
      opts["intercept"] = options.nmr_intercept;
      opts["degeneracy"] = options.nmr_degeneracy;
    }
    opts["unit"] = unit.empty() ? (options.unit == SpectrumUnit::Wavenumber ? "cm-1"
                                  : options.unit == SpectrumUnit::Ev             ? "ev"
                                  : options.unit == SpectrumUnit::Nm             ? "nm"
                                  : options.unit == SpectrumUnit::Ppm            ? "ppm"
                                                                                 : "1000cm-1")
                                : unit;
    out["options"] = opts;
    out["x"] = result.x;
    out["y"] = result.y;
    out["line_x"] = result.line_x;
    out["line_y"] = result.line_y;
    out["report"] = result.report;
    out["curve_text"] = result.curve_text;
    out["line_text"] = result.line_text;
    out["transition_text"] = result.transition_text;
    if (options.individual_contributions) {
      out["contributions"] = result.contributions;
      out["contribution_indices"] = result.contribution_indices;
      out["contribution_text"] = result.contribution_text;
    }
    if (mixed) {
      out["nsystems"] = systems.size();
      out["weights"] = weights;
      out["legends"] = mixed->legends;
      out["curves"] = mixed->curves;
      out["curve_all_text"] = mixed->curve_all_text;
    }
    return out;
  }, py::arg("path"), py::arg("spectrum_type"), py::arg("broadening") = "",
     py::arg("fwhm") = py::none(), py::arg("gaussian_weight") = 0.5, py::arg("scale") = py::none(),
     py::arg("shift") = 0.0, py::arg("points") = 3000, py::arg("xlow") = py::none(),
     py::arg("xhigh") = py::none(), py::arg("unit") = "", py::arg("rotatory_form") = "velocity",
      py::arg("roa_type") = 2, py::arg("incident_frequency") = 1, py::arg("uv_direction") = 0,
       py::arg("uv_vector") = py::none(), py::arg("contributions") = false,
       py::arg("contribution_threshold") = 0.0, py::arg("element") = "",
      py::arg("shift_mode") = "shielding", py::arg("reference") = 0.0, py::arg("slope") = 1.0,
      py::arg("intercept") = 0.0, py::arg("degeneracy") = 0.05, py::arg("mix") = py::none(),
      py::arg("weight") = 1.0, py::arg("no_normalize_mix") = false,
      "Read, broaden and export a spectrum, including NMR, directional UV-Vis and mixtures");

  m.def("read_cube", [](const std::string& path, int mo_select) { return cube_dict(read_cube(path, mo_select)); },
        py::arg("path"), py::arg("mo_select") = 1, "Read a Gaussian/CP2K cube file");
  m.def("read_grid_file", [](const std::string& path, bool second, bool chg_density, bool locpot_esp, bool locpot_au) {
        VaspGridOptions o;
        o.second = second, o.chg_density = chg_density, o.locpot_esp = locpot_esp, o.locpot_au = locpot_au;
        return cube_dict(read_grid_file(path, o));
      }, py::arg("path"), py::arg("vasp_second") = false, py::arg("chg_density") = false, py::arg("locpot_esp") = false,
      py::arg("locpot_au") = false, "grid file (.cub/.vti/.dx/.grd/CHGCAR/CHG/ELFCAR/LOCPOT) as a read_cube dict");
  m.def("scf_monitor_text", &scf_monitor_text, py::arg("gaussian_output"), py::arg("last") = 0, "100 -> 6 SCF convergence table");


  m.def(
      "gridproc",
      [](const py::dict& cube, int option, std::optional<double> value, std::optional<double> value2,
         std::optional<std::pair<double, double>> range, std::optional<std::pair<double, double>> range2,
         std::optional<py::dict> other, int calc, const std::string& var, std::vector<int> atoms, std::vector<int> frag1,
         std::vector<int> frag2, std::vector<double> points, double tol, bool project, int region,
         std::optional<std::pair<double, double>> vrange, std::vector<double> cylinder, std::vector<double> sphere,
         const std::string& direction, std::vector<double> fractions, bool wrap, std::vector<int> duplicate,
         bool duplicate_atoms) {
        Cube c = dict_cube(cube);
        GridProcText r;
        py::dict d;
        auto need = [](bool ok, const char* m) {
          if (!ok) throw std::invalid_argument(m);
        };
        if (option == 0) {
          r = gridproc_export_cube(c);
        } else if (option == 1) {
          r = gridproc_all_points(c);
        } else if (option >= 2 && option <= 4) {
          need(value.has_value(), "options 2-4 need value (Angstrom)");
          r = gridproc_plane(c, option, *value);
        } else if (option >= 5 && option <= 7) {
          need(range.has_value(), "options 5-7 need range (Angstrom)");
          r = gridproc_plane_average(c, option, range->first, range->second);
        } else if (option == 8) {
          need(atoms.size() == 3, "option 8 needs atoms=[i, j, k]");
          r = gridproc_plane_atoms(c, {atoms[0], atoms[1], atoms[2]}, tol, project);
        } else if (option == 9) {
          need(points.size() == 9, "option 9 needs points=[x1,y1,z1,x2,y2,z2,x3,y3,z3] (Angstrom)");
          r = gridproc_plane_points(c, {Vec3{points[0], points[1], points[2]}, Vec3{points[3], points[4], points[5]},
                                        Vec3{points[6], points[7], points[8]}}, tol, project);
        } else if (option == 10) {
          need(range.has_value(), "option 10 needs range");
          r = gridproc_value_range(c, range->first, range->second);
        } else if (option == 11) {
          std::optional<Cube> o;
          if (other) o = dict_cube(*other);
          r = gridproc_calculate(c, calc, value.value_or(0.0), o ? &*o : nullptr, var.empty() ? 'X' : var[0]);
        } else if (option == 12) {
          need(value && value2 && other, "option 12 needs value, value2 (deviation %) and other");
          r = gridproc_map_isosurface(c, *value, *value2, dict_cube(*other));
        } else if (option == 13) {
          need(value && value2, "option 13 needs value (vdW scale) and value2 (set value)");
          r = gridproc_set_by_atom_distance(c, *value, *value2, atoms);
        } else if (option == 14) {
          need(value && value2, "option 14 needs value (vdW scale) and value2 (set value)");
          r = gridproc_set_outside_overlap(c, *value, *value2, frag1, frag2);
        } else if (option == 15) {
          need(range && value2, "option 15 needs range and value2 (set value)");
          r = gridproc_set_range(c, range->first, range->second, *value2);
        } else if (option == 16) {
          need(range && range2, "option 16 needs range (0,0 = data min/max) and range2");
          r = gridproc_scale_range(c, range->first, range->second, range2->first, range2->second);
        } else if (option == 17) {
          GridStatOptions o;
          o.region = region;
          o.value_range = vrange;
          if (region == 2) {
            need(cylinder.size() == 7, "region 2 needs cylinder=[x1,y1,z1,x2,y2,z2,radius] (Angstrom)");
            o.cylinder_end1_angstrom = {cylinder[0], cylinder[1], cylinder[2]};
            o.cylinder_end2_angstrom = {cylinder[3], cylinder[4], cylinder[5]};
            o.cylinder_radius_angstrom = cylinder[6];
          } else if (region == 3) {
            need(sphere.size() == 4, "region 3 needs sphere=[x,y,z,radius] (Angstrom)");
            o.sphere_center_angstrom = {sphere[0], sphere[1], sphere[2]};
            o.sphere_radius_angstrom = sphere[3];
          }
          r = gridproc_statistics(c, o);
        } else if (option == 18) {
          const IntegralCurves ic = gridproc_integral_curves(c, direction.empty() ? 'Z' : direction[0], range);
          d["position"] = ic.position;
          d["integral"] = ic.integral;
          d["local_integral"] = ic.local_integral;
          d["plane_average"] = ic.plane_average;
          d["intcurve_txt"] = ic.intcurve_txt;
          d["locintcurve_txt"] = ic.locintcurve_txt;
          d["pleavgcurve_txt"] = ic.pleavgcurve_txt;
          r.report = ic.report;
        } else if (option == 19) {
          need(fractions.size() == 3, "option 19 needs fractions=[a, b, c]");
          r = gridproc_translate(c, fractions[0], fractions[1], fractions[2], wrap);
        } else if (option == 20) {
          need(duplicate.size() == 3, "option 20 needs duplicate=[n1, n2, n3]");
          r = gridproc_duplicate(c, duplicate[0], duplicate[1], duplicate[2], duplicate_atoms);
        } else {
          throw std::invalid_argument("option must be 0-20");
        }
        d["cube"] = cube_dict(c);
        d["report"] = r.report;
        d["file"] = r.file;
        return d;
      },
      py::arg("cube"), py::arg("option"), py::arg("value") = py::none(), py::arg("value2") = py::none(),
      py::arg("range") = py::none(), py::arg("range2") = py::none(), py::arg("other") = py::none(),
      py::arg("calc") = 0, py::arg("var") = "X", py::arg("atoms") = std::vector<int>{},
      py::arg("frag1") = std::vector<int>{}, py::arg("frag2") = std::vector<int>{},
      py::arg("points") = std::vector<double>{}, py::arg("tol") = 0.0, py::arg("project") = true,
      py::arg("region") = 0, py::arg("vrange") = py::none(), py::arg("cylinder") = std::vector<double>{},
      py::arg("sphere") = std::vector<double>{}, py::arg("direction") = "Z", py::arg("fractions") = std::vector<double>{},
      py::arg("wrap") = false, py::arg("duplicate") = std::vector<int>{}, py::arg("duplicate_atoms") = false,
      "Main menu 13 (process grid data) on a cube dict from read_cube; returns the new cube, report text and the file "
      "text the original writes (option 0: the cube file; 1-10/12: output.txt; 17: grid.xyz; 18: curve texts)");

  m.def("becke_grid", [](const Wavefunction& w, int radpot, int sphpot, double radcut, int nthreads) {
    const MolecularGrid g = becke_grid(w, radpot, sphpot, radcut, resolve_nthreads(nthreads));
    py::dict d;
    d["points"] = points_matrix(g.pts);
    d["atom"] = g.atom;
    py::list atom1;
    for (int a : g.atom) atom1.append(a + 1);
    d["atom1"] = atom1;
    d["w_grid"] = g.w_grid;
    d["w_becke"] = g.w_becke;
    d["radpot"] = g.radpot; d["sphpot"] = g.sphpot; d["iradcut"] = g.iradcut;
    return d;
  }, py::arg("wfn"), py::arg("radpot") = 75, py::arg("sphpot") = 434, py::arg("radcut") = 10.0,
     py::arg("nthreads") = 1, "Generate the Multiwfn Becke integration grid");

  // ---- main menu 2: topology analysis (one Topology object = one session of the menu)
  py::class_<TopoParams>(m, "TopoParams")
      .def_readwrite("maxcyc", &TopoParams::maxcyc)
      .def_readwrite("stepscale", &TopoParams::stepscale)
      .def_readwrite("gradconv", &TopoParams::gradconv)
      .def_readwrite("dispconv", &TopoParams::dispconv)
      .def_readwrite("minicpdis", &TopoParams::minicpdis)
      .def_readwrite("vdwsumcrit", &TopoParams::vdwsumcrit)
      .def_readwrite("singularcrit", &TopoParams::singularcrit)
      .def_readwrite("value_low", &TopoParams::value_low)
      .def_readwrite("value_high", &TopoParams::value_high)
      .def_readwrite("trustrad", &TopoParams::trustrad)
      .def_readwrite("method", &TopoParams::method)
      .def_readwrite("maxpathpttry", &TopoParams::maxpathpttry)
      .def_readwrite("pathstepsize", &TopoParams::pathstepsize)
      .def_readwrite("discritpathfin", &TopoParams::discritpathfin)
      .def_readwrite("nsurfpt", &TopoParams::nsurfpt)
      .def_readwrite("nsurfpathpercp", &TopoParams::nsurfpathpercp)
      .def_readwrite("surfpathstpsiz", &TopoParams::surfpathstpsiz)
      .def_readwrite("sphrad", &TopoParams::sphrad)
      .def_readwrite("numsearchpt", &TopoParams::numsearchpt)
      .def_readwrite("sphcen", &TopoParams::sphcen);

  py::class_<Topology>(m, "Topology",
                       "Topology analysis of a real-space function (main menu 2). Methods return the screen text of the "
                       "original; file exports return the file text. Atom, CP and path indices are 1-based.")
      .def(py::init<const Wavefunction&, int>(), py::arg("wfn"), py::arg("nthreads") = 1)
      .def_property_readonly("entry_report", &Topology::entry_report)
      .def_property_readonly("function", &Topology::function)
      .def_property_readonly("params", [](Topology& t) -> TopoParams& { return t.params(); },
                             py::return_value_policy::reference_internal)
      .def_property_readonly("cps", [](const Topology& t) {
        std::vector<Vec3> r;
        for (const auto& c : t.cps()) r.push_back(c.r);
        return points_matrix(r);
      }, "CP positions (Bohr), shape (n, 3)")
      .def_property_readonly("cp_types", [](const Topology& t) {
        std::vector<int> ty;
        for (const auto& c : t.cps()) ty.push_back(c.type);
        return ty;
      }, "CP types: 1 (3,-3), 2 (3,-1), 3 (3,+1), 4 (3,+3)")
      .def_property_readonly("paths", [](const Topology& t) {
        py::list l;
        for (const auto& p : t.paths()) l.append(points_matrix(p));
        return l;
      }, "path points (Bohr), one (npt, 3) array per path")
      .def("select_function", [](Topology& t, int func, int orbital, int iri_type, int user, const py::object& user_par) {
        const FuncParams par = user_func_params(orbital, user, user_par);
        return t.select_function(func, par, iri_type);
      }, py::arg("func"), py::arg("orbital") = 1, py::arg("iri_type") = 1, py::arg("user") = 0, py::arg("user_par") = py::none(),
         "-11: select the real-space function (resets CPs, paths, surfaces and function-dependent parameters)")
      .def("restore_search_defaults", &Topology::restore_search_defaults)
      .def("set_search_atoms", &Topology::set_search_atoms, py::arg("atoms"))
      .def("set_search_fragments", &Topology::set_search_fragments, py::arg("frag1"), py::arg("frag2"))
      .def("search_from_points", [](Topology& t, const py::array_t<double, py::array::c_style | py::array::forcecast>& pts,
                                    const std::string& unit) { return t.search_from_points(to_points(pts, unit)); },
           py::arg("points"), py::arg("unit") = "bohr", "1: search from the given starting points")
      .def("search_nuclei", &Topology::search_nuclei, "2")
      .def("search_pairs", &Topology::search_pairs, "3")
      .def("search_triangles", &Topology::search_triangles, "4")
      .def("search_pyramids", &Topology::search_pyramids, "5")
      .def("search_sphere", &Topology::search_sphere, py::arg("centers") = std::vector<int>{}, py::arg("seed") = 1ULL,
           "6: random points in a sphere (std::mt19937_64, not the Fortran generator)")
      .def("summary", &Topology::summary, "0")
      .def("poincare_hopf", &Topology::poincare_hopf)
      .def("cp_summary", &Topology::cp_summary, py::arg("angstrom") = false, "-4 -> 1 / -1")
      .def("cps_txt", &Topology::cps_txt, "-4 -> 4: CPs.txt text")
      .def("load_cps_txt", &Topology::load_cps_txt, py::arg("text"), "-4 -> 5")
      .def("add_cp", &Topology::add_cp, py::arg("r"), py::arg("type"), "-4 -> 3 (Bohr)")
      .def("delete_cps", &Topology::delete_cps, py::arg("mode"), py::arg("atoms") = std::vector<int>{},
           py::arg("low") = 0.0, py::arg("high") = 0.0, py::arg("factor") = 0.0,
           "-4 -> 2: mode -1 all, 1 CP list, 2 value range (low, high), 3-6 by type, 7 far from fragment (factor, atoms)")
      .def("cp_properties", [](const Topology& t, int icp) {
        if (icp < 1) throw std::invalid_argument("cp_properties takes a 1-based CP index; use cpprop_txt for all CPs");
        return t.cp_properties(icp);
      }, py::arg("icp"), "7: properties of one CP")
      .def("cpprop_txt", [](const Topology& t, bool esp) {
        std::string ft;
        std::string s = t.cp_properties(esp ? 0 : -1, &ft);
        return py::make_tuple(s, ft);
      }, py::arg("esp") = true, "7 -> 0 (esp=False: -1): (screen text, CPprop.txt text)")
      .def("generate_paths", &Topology::generate_paths, py::arg("kind"),
           "kind 1 (menu 8): (3,-1) -> (3,-3) paths; kind 2 (menu 9): (3,+1) -> (3,+3) paths")
      .def("path_summary", &Topology::path_summary, "-5 -> 1")
      .def("path_detail", &Topology::path_detail, py::arg("ipath"), "-5 -> 2")
      .def("delete_paths", &Topology::delete_paths, py::arg("paths"), "-5 -> 3; [0] deletes all")
      .def("paths_txt", &Topology::paths_txt, "-5 -> 4: paths.txt text")
      .def("load_paths_txt", &Topology::load_paths_txt, py::arg("text"), "-5 -> 5")
      .def("retain_paths", &Topology::retain_paths, py::arg("frag1"), py::arg("frag2"), py::arg("delete_bcps"), "-5 -> 8")
      .def("bpcp_txt", [](const Topology& t) {
        std::string ft;
        std::string s = t.bpcp_txt(&ft);
        return py::make_tuple(s, ft);
      }, "-5 -> 9: (screen text, bpcp.txt text)")
      .def("surfaces", &Topology::surfaces, py::arg("icp"), "10: icp > 0 add, icp < 0 delete, 0 all")
      .def("surpath_txt", [](const Topology& t, int icp) {
        std::string ft;
        std::string s = t.surpath_txt(icp, &ft);
        return py::make_tuple(s, ft);
      }, py::arg("icp"), "10 -> o icp: (screen text, surpath.txt text)")
      .def("shannon_aromaticity", &Topology::shannon_aromaticity, py::arg("cps"), "20 (function 1 only)")
      .def("curvature", [](const Topology& t, int icp, const Vec3& point, const Vec3& direction,
                           const std::vector<int>& plane_atoms, const std::string& unit) {
        const double f = unit_factor(unit);
        return t.curvature(icp, {point[0] * f, point[1] * f, point[2] * f}, direction, plane_atoms);
      }, py::arg("icp") = 0, py::arg("point") = Vec3{0, 0, 0}, py::arg("direction") = Vec3{0, 0, 0},
         py::arg("plane_atoms") = std::vector<int>{}, py::arg("unit") = "bohr",
         "21: gradient and curvature of rho along a direction at CP icp (> 0) or at point; plane_atoms gives the fitted-plane normal")
      .def("measure", &Topology::measure, py::arg("spec"), "-9, e.g. 'a1 c3', 'c6 a2 a5'");

  // ---- main menu 17: basin analysis (one Basins object = one session of the menu)
  py::class_<BasinGridSetup>(m, "BasinGridSetup")
      .def(py::init<>())
      .def_readwrite("mode", &BasinGridSetup::mode)
      .def_readwrite("extension", &BasinGridSetup::extension)
      .def_readwrite("ext_distance", &BasinGridSetup::ext_distance)
      .def_readwrite("ext_scale", &BasinGridSetup::ext_scale)
      .def_readwrite("rho_iso", &BasinGridSetup::rho_iso)
      .def_readwrite("spacing", &BasinGridSetup::spacing)
      .def_readwrite("n", &BasinGridSetup::n)
      .def_readwrite("origin", &BasinGridSetup::origin)
      .def_readwrite("step", &BasinGridSetup::step)
      .def_readwrite("center", &BasinGridSetup::center)
      .def_readwrite("lengths", &BasinGridSetup::lengths);

  py::class_<Basins>(m, "Basins",
                     "Basin analysis (main menu 17). Methods return the screen text of the original; file exports return "
                     "the file text. Basin, attractor, atom and orbital indices are 1-based.")
      .def(py::init<const Wavefunction&, int>(), py::arg("wfn"), py::arg("nthreads") = 1)
      .def(py::init([](const py::dict& cube, int nthreads) {
             // grid data as the main input (as the CLI with a .cub file): atoms only, the grid in memory (function 0);
             // regenerate() then generates the basins
             const Cube c = dict_cube(cube);
             Wavefunction w;
             w.atoms = c.atoms;
             for (auto& at : w.atoms) at.symbol = std::string(element_symbol(at.Z));
             auto b = std::make_unique<Basins>(w, resolve_nthreads(nthreads));
             b->set_grid(c);
             return b;
           }),
           py::arg("cube"), py::arg("nthreads") = 1, "from a read_cube dict: grid data in memory, then regenerate()")
      .def_readwrite("method", &Basins::method)
      .def_readwrite("locate_minima", &Basins::locate_minima)
      .def_readwrite("valcritclus", &Basins::valcritclus)
      .def_readwrite("mergeattdist", &Basins::mergeattdist)
      .def_readwrite("low_value_action", &Basins::low_value_action)
      .def("generate", [](Basins& b, int func, const BasinGridSetup& g, int orbital, int user, const py::object& user_par) {
        const FuncParams par = user_func_params(orbital, user, user_par);
        return b.generate(func, g, par);
      }, py::arg("func"), py::arg("grid") = BasinGridSetup{}, py::arg("orbital") = 1, py::arg("user") = 0, py::arg("user_par") = py::none(), "1: generate basins of a function on a grid")
      .def("regenerate", &Basins::regenerate, "1 -> 2: regenerate from the grid data in memory")
      .def("cluster", &Basins::cluster, py::arg("attractors"), "-6 -> 3")
      .def("attractor_info", &Basins::attractor_info, py::arg("sorted") = true, "-3")
      .def("measure", &Basins::measure, py::arg("spec"), "-2")
      .def("attractors_file", &Basins::attractors_file, py::arg("kind"), "-4: 1 pdb, 2 pqr, 3 txt, 4 gjf (file text)")
      .def("export_basinana", [](const Basins& b) {
        std::string t, c;
        std::string s = b.export_basinana(&t, &c);
        return py::make_tuple(s, t, c);
      }, "-45: (screen text, basinana.txt, basinana.cub)")
      .def("integrate", [](const Basins& b, int func, int orbital, int user, const py::object& user_par) {
        const FuncParams par = user_func_params(orbital, user, user_par);
        return b.integrate(func, par);
      }, py::arg("func"), py::arg("orbital") = 1, py::arg("user") = 0, py::arg("user_par") = py::none(),
         "2: func 0 = grid data in memory, else a real-space function")
      .def("multipoles", [](const Basins& b, int ibasin) {
        std::string f;
        std::string s = b.multipoles(ibasin, &f);
        return py::make_tuple(s, f);
      }, py::arg("ibasin"), "3: (screen text, multipole.txt text for ibasin = -2)")
      .def("lidi", [](Basins& b, int grid_kind) {
        std::string f;
        std::string s = b.lidi(grid_kind, &f);
        return py::make_tuple(s, f);
      }, py::arg("grid_kind") = 1, "4: (screen text, LIDI.txt text); grid_kind 1 uniform, 2 mixed (AIM basins)")
      .def("bom_txt", [](Basins& b, int k) {
        std::string f;
        std::string s = b.bom_txt(k, &f);
        return py::make_tuple(s, f);
      }, py::arg("grid_kind") = 1, "5")
      .def("aom_txt", [](Basins& b, int k) {
        std::string f;
        std::string s = b.aom_txt(k, &f);
        return py::make_tuple(s, f);
      }, py::arg("grid_kind") = 1, "6")
      .def("integrate_mixed", [](Basins& b, int type, int func, int orbital, int user, const py::object& user_par) {
        const FuncParams par = user_func_params(orbital, user, user_par);
        return b.integrate_mixed(type, func, par);
      }, py::arg("type"), py::arg("func"), py::arg("orbital") = 1, py::arg("user") = 0, py::arg("user_par") = py::none(),
         "7: type 1, 2 (exact refinement) or 3 (approximate refinement)")
      .def("multipoles_mixed", [](Basins& b) {
        std::string m, a;
        std::string s = b.multipoles_mixed(&m, &a);
        return py::make_tuple(s, m, a);
      }, "8: (screen text, multipole.txt, atom_moment.txt)")
      .def("help_helv", &Basins::help_helv, py::arg("basins"), py::arg("elf_thres") = 0.5, py::arg("rho_thres") = 0.001, "10")
      .def("orbital_composition", [](Basins& b, const std::vector<std::string>& q) {
        std::string f;
        std::string s = b.orbital_composition(q, &f);
        return py::make_tuple(s, f);
      }, py::arg("queries"), "11: queries as menu inputs ('5', '3b', '-1', '-4', '-9:1,3'); (screen text, orbcomp.txt)")
      .def("elf_labels", &Basins::elf_labels, "12")
      .def_property_readonly("function", &Basins::function)
      .def_property_readonly("attractors", [](const Basins& b) { return points_matrix(b.attractor_positions()); },
                             "real attractors (Bohr), shape (n, 3)")
      .def_property_readonly("attractor_values", &Basins::attractor_values)
      .def_property_readonly("grid_origin", &Basins::grid_origin, "grid origin (Bohr)")
      .def_property_readonly("grid_vectors", &Basins::grid_vectors, "grid translation vectors (Bohr), rows")
      .def_property_readonly("labels", [](const Basins& b) {
        const auto& n = b.grid_size();
        py::array_t<int> a({n[0], n[1], n[2]});
        auto r = a.mutable_unchecked<3>();
        const auto& l = b.labels();
        for (int i = 0; i < n[0]; ++i)
          for (int j = 0; j < n[1]; ++j)
            for (int k = 0; k < n[2]; ++k) r(i, j, k) = l[static_cast<size_t>(i + n[0] * (j + n[1] * k))];
        return a;
      }, "basin index of each grid point, shape (nx, ny, nz): >0 basin, 0 unassigned, -1 went to box boundary, -2 box boundary")
      .def_property_readonly("grid_values", [](const Basins& b) {
        const auto& n = b.grid_size();
        return grid_array(b.grid_values(), n[0], n[1], n[2]);
      }, "grid data of the partitioning function, shape (nx, ny, nz)");

  // ---- main menu 12: quantitative molecular surface analysis (one Surface object = one session of the menu)
  using StrPair = std::pair<std::string, std::string>;
  auto with_file = [](auto f) {
    return [f](Surface& s) {
      std::string t;
      std::string r = f(s, &t);
      return py::make_tuple(r, t);
    };
  };
  py::class_<Surface>(m, "Surface",
                      "Quantitative molecular surface analysis (main menu 12). Methods return the screen text of the "
                      "original; file exports return (screen text, file text). Atom, vertex and extremum indices are "
                      "1-based.")
      .def(py::init<const Wavefunction&, int>(), py::arg("wfn"), py::arg("nthreads") = 1)
      .def("set_surface", [](Surface& s, int type, double isovalue, int func, int orbital, const std::vector<int>& fragment,
                             const std::string& cube, int user, const py::object& user_par) {
        const FuncParams par = user_func_params(orbital, user, user_par);
        if (type == 10) {
          const Cube c = read_cube(cube);
          return s.set_surface(10, isovalue, 1, {}, {}, &c);
        }
        return s.set_surface(type, isovalue, func, par, fragment);
      }, py::arg("type"), py::arg("isovalue") = 0.001, py::arg("func") = 1, py::arg("orbital") = 1,
         py::arg("fragment") = std::vector<int>{}, py::arg("cube") = "", py::arg("user") = 0, py::arg("user_par") = py::none(),
         "1: type 1 rho, 2 function `func`, 5 Hirshfeld / 6 Becke surface of `fragment`, 10 grid data of file `cube`")
      .def("set_mapped", [](Surface& s, int imapfunc, const std::vector<std::pair<std::string, double>>& charges, double edr_d,
                            int edr_n, double edr_start, double edr_inc, int user, const py::object& user_par) {
        return s.set_mapped(imapfunc, charges, edr_d, edr_n, edr_start, edr_inc, user_func_params(1, user, user_par));
      }, py::arg("imapfunc"),
           py::arg("charges") = std::vector<std::pair<std::string, double>>{}, py::arg("edr_d") = 0.85,
           py::arg("edr_n") = 20, py::arg("edr_start") = 2.5, py::arg("edr_inc") = 1.5, py::arg("user") = 0, py::arg("user_par") = py::none(),
           "2: mapped function; charges = [(element, charge), ...] for 3; user, user_par for -1 (user-defined function)")
      .def("set_spacing", &Surface::set_spacing, py::arg("grdspc"), "3")
      .def("set_vdw_scale", &Surface::set_vdw_scale, py::arg("scale"), "4 -> 1")
      .def("toggle_elimination", &Surface::toggle_elimination, py::arg("critmerge") = 0.0, "4 -> 2")
      .def("set_bisections", &Surface::set_bisections, py::arg("n"), "4 -> 3")
      .def("analyze", &Surface::analyze, py::arg("mapped") = true, "0 (mapped) or 6 (surface only)")
      .def("surf_cube", with_file([](Surface& s, std::string* t) { return s.surf_cube(t); }), "-2: surf.cub")
      .def("extrema_txt", with_file([](Surface& s, std::string* t) { return s.extrema_txt(t); }), "1: surfanalysis.txt")
      .def("extrema_pdb", with_file([](Surface& s, std::string* t) { return s.extrema_pdb(t); }), "2: surfanalysis.pdb")
      .def("discard_minima", &Surface::discard_minima, py::arg("range"), "3: 'lo,hi' or 'd'")
      .def("discard_maxima", &Surface::discard_maxima, py::arg("range"), "4")
      .def("vtx_pdb", [](Surface& s, bool conect, double scale) {
        std::string t;
        std::string r = s.vtx_pdb(conect, scale, &t);
        return py::make_tuple(r, t);
      }, py::arg("conect") = false, py::arg("scale") = 1.0, "6 / 66: vtx.pdb")
      .def("vtx_txt", with_file([](Surface& s, std::string* t) { return s.vtx_txt(t); }), "7: vtx.txt")
      .def("vtx_pqr", [](Surface& s) {
        std::string v, e;
        std::string r = s.vtx_pqr(&v, &e);
        return py::make_tuple(r, v, e);
      }, "8: (screen text, vtx.pqr, mapped extrema pqr)")
      .def("area_in_range", &Surface::area_in_range, py::arg("fragment"), py::arg("low"), py::arg("high"),
           py::arg("nintervals"), py::arg("unit") = 1, "9")
      .def("distances", &Surface::distances, py::arg("spec"), "10: 'x,y,z' (Angstrom), atom index, 'g' or 'f'")
      .def("local_properties", [](Surface& s, const std::vector<int>& frag, bool per_atom) {
        std::string t;
        std::string r = s.local_properties(frag, per_atom, &t);
        return py::make_tuple(r, t);
      }, py::arg("fragment") = std::vector<int>{}, py::arg("per_atom") = true, "11 / 12: (screen text, locsurf.pqr)")
      .def("mapfunc_cube", with_file([](Surface& s, std::string* t) { return s.mapfunc_cube(t); }), "13: mapfunc.cub")
      .def("extreme_area", [](Surface& s, int type, int index, double crit) {
        std::string t;
        std::string r = s.extreme_area(type, index, crit, &t);
        return py::make_tuple(r, t);
      }, py::arg("type"), py::arg("index"), py::arg("crit"), "14: type 1 minimum, 2 maximum; selsurf.pqr")
      .def("surface_basins", with_file([](Surface& s, std::string* t) { return s.surface_basins(t); }), "15: surfbasin.pdb")
      .def("tri_pdb", with_file([](Surface& s, std::string* t) { return s.tri_pdb(t); }), "16: tri.pdb")
      .def("discard_extrema", &Surface::discard_extrema, py::arg("type"), py::arg("indices"), "18: type 1 maxima, 2 minima")
      .def("merge_extrema", &Surface::merge_extrema, py::arg("type"), py::arg("indices"), "19")
      .def("set_contact_atoms", &Surface::set_contact_atoms, py::arg("inside"), py::arg("atoms"), py::arg("element") = "",
           "20 -> 1 / 2")
      .def("contact_analysis", [](Surface& s) {
        std::vector<StrPair> f;
        std::string r = s.contact_analysis(&f);
        py::dict d;
        for (const auto& [name, text] : f) d[py::str(name)] = text;
        return py::make_tuple(r, d);
      }, "20 -> 0: (screen text, {file name: text})")
      .def("element_contacts", &Surface::element_contacts, "20 -> 3")
      .def_property_readonly("num_vertices", &Surface::num_vertices, "vertices not eliminated")
      .def_property_readonly("vertices", [](const Surface& s) { return points_matrix(s.vertices()); },
                             "all surface vertices (Bohr), shape (n, 3), including eliminated ones")
      .def_property_readonly("vertex_values", &Surface::vertex_values, "mapped function value of each vertex (a.u.)")
      .def_property_readonly("eliminated", [](const Surface& s) {
        std::vector<bool> e(s.eliminated().begin(), s.eliminated().end());
        return e;
      })
      .def_property_readonly("triangles", [](const Surface& s) {
        const auto& t = s.triangles();
        py::array_t<int> a({static_cast<py::ssize_t>(t.size()), static_cast<py::ssize_t>(3)});
        auto r = a.mutable_unchecked<2>();
        for (size_t i = 0; i < t.size(); ++i)
          for (int k = 0; k < 3; ++k) r(static_cast<py::ssize_t>(i), k) = t[i][static_cast<size_t>(k)];
        return a;
      }, "vertex indices (0-based) of each triangle, shape (n, 3)")
      .def_property_readonly("eliminated_triangles", [](const Surface& s) {
        std::vector<bool> e(s.eliminated_triangles().begin(), s.eliminated_triangles().end());
        return e;
      })
      .def_property_readonly("area", &Surface::area, "surface area (Bohr^2)")
      .def_property_readonly("volume", &Surface::volume, "enclosed volume (Bohr^3)");

  m.def("aim_charges", [](const Wavefunction& w, int quality, int nthreads) {
    Eigen::VectorXd q;
    std::string chg;
    std::string s = aim_charges(w, quality, &q, &chg, resolve_nthreads(nthreads));
    py::dict d;
    d["report"] = s;
    d["charges"] = q;
    d["chg"] = chg;
    return d;
  }, py::arg("wfn"), py::arg("quality") = 1, py::arg("nthreads") = 1, "AIM charges (main 7 -> 14): report, charges, .chg text");
  m.def("aim_di", [](const Wavefunction& w, int quality, double bndordthres, int nthreads) {
    Eigen::MatrixXd di;
    std::string s = aim_di(w, quality, bndordthres, &di, resolve_nthreads(nthreads));
    py::dict d;
    d["report"] = s;
    d["di"] = di;
    return d;
  }, py::arg("wfn"), py::arg("quality") = 1, py::arg("bndordthres") = 0.05, py::arg("nthreads") = 1,
     "AIM delocalization indices (main 9 -> 12): report, atom DI matrix");

  m.def("command_specs", [] { return py::module_::import("json").attr("loads")(command_specs_json()); },
        "P8-M2 command registry: commands, options, types, defaults, units, Python names");
  m.def("command_help", [](const std::string& command) {
    const CommandSpec* spec = find_command_spec(command);
    if (!spec) throw py::value_error("unknown command '" + command + "'");
    return command_help(*spec);
  }, py::arg("command"), "Help text of a command, generated from the registry (same as `openmtf help`)");
  m.def("run", &run_command, py::arg("command"), py::arg("path"),
        "Run a stable command; returns the canonical JSON envelope as a dict (same as the CLI --json-envelope)");
  m.def("load", [](const std::string& path) { return read_wavefunction(path); }, py::arg("path"),
        "Load .wfn/.wfx/.fch/.fchk/.molden/.molden.input/.mwfn");

  // ---- P6 M7: remaining analyses of main functions 100/200/300 and 1000 (otherfunc.hpp). Each returns the screen text
  // of the original; functions that write files return (text, {file name: content}). Atom/orbital indices are 1-based.
  py::module_ o = m.def_submodule("other", "Main functions 100/200/300 remaining analyses (P6 M7)");
  using Files = std::map<std::string, std::string>;
  o.def("session", [](const std::string& path, const std::vector<std::string>& actions, int nthreads) {
        Files f;
        std::string t = other_session(path, actions, &f, nthreads);
        return py::make_tuple(t, f);
      }, py::arg("path"), py::arg("actions"), py::arg("nthreads") = 1,
      "Same as `openmtf other FILE --actions \"A;B;...\"` (action list: otherfunc.hpp other_session); returns (text, files)");
  o.def("hellmann_feynman", &hellmann_feynman_text, py::arg("wfn"), "100 -> 20");
  o.def("correlation_index", &correlation_index_text, py::arg("wfn"), "200 -> 15");
  o.def("energy_index", &energy_index_text, py::arg("wfn"), py::arg("atoms"), "200 -> 12");
  o.def("fermi_level", &fermi_level_text, py::arg("wfn"), py::arg("inputs"),
        "300 -> 9; inputs: \"\" (298.15 K), temperature, or \"thres=X\"; may change occupations of wfn");
  o.def("sph_atom_radial_density", [](const Wavefunction& w, int nthreads) {
        Files f;
        std::string t = sph_atom_radial_density_text(w, &f, nthreads);
        return py::make_tuple(t, f);
      }, py::arg("wfn"), py::arg("nthreads") = 1, "100 -> 10 (sphavgval.txt)");
  o.def("function_moment", &function_moment_text, py::arg("wfn"), py::arg("inputs"), py::arg("nthreads") = 1, "200 -> 11");
  o.def("cvb", &cvb_text, py::arg("wfn"), py::arg("donor"), py::arg("hydrogen"), py::arg("acceptor"), py::arg("nthreads") = 1,
        "200 -> 1");
  o.def("rdf", [](const Wavefunction& w, const std::vector<std::string>& inputs, int nthreads) {
        Files f;
        std::string t = rdf_text(w, inputs, &f, nthreads);
        return py::make_tuple(t, f);
      }, py::arg("wfn"), py::arg("inputs"), py::arg("nthreads") = 1, "200 -> 5");
  o.def("integrate_difference", &integrate_difference_text, py::arg("wfn"), py::arg("itype"), py::arg("func"),
        py::arg("path2"), py::arg("denscut") = 0.0, py::arg("nthreads") = 1, "100 -> -4 (itype 1) / -5 (itype 2)");
  o.def("fukui_shannon", [](const Wavefunction& w, const std::string& path2, int nthreads) {
        Files f;
        std::string t = fukui_shannon_text(w, path2, &f, nthreads);
        return py::make_tuple(t, f);
      }, py::arg("wfn"), py::arg("path2"), py::arg("nthreads") = 1, "100 -> 4a");
  o.def("kinetic_functionals", &kinetic_functionals_text, py::arg("wfn"), py::arg("nthreads") = 1, "1000 -> 92");
  o.def("energy_information", [](const Wavefunction& w, int info, int density, bool scaled, const py::object& reference,
                                 const std::string& atomwfn, const std::string& grid, const py::object& user_par, int nthreads) {
        EnergyInfoOptions e;
        e.info = info;
        e.density = density;
        e.scaled = scaled;
        e.grid = grid;
        set_user_parameters(e.par, user_par);
        Files f;
        std::string t;
        Wavefunction r;
        if (!reference.is_none()) {
          r = reference.cast<Wavefunction>();
          e.reference = &r;
        } else if (!atomwfn.empty()) {
          r = w;
          t = promolecular_wavefunction(r, atomwfn, true);
          e.reference = &r;
        }
        t += energy_information_text(w, e, &f, resolve_nthreads(nthreads));
        return py::make_tuple(t, f);
      }, py::arg("wfn"), py::arg("info"), py::arg("density"), py::arg("scaled") = false, py::arg("reference") = py::none(),
         py::arg("atomwfn") = "", py::arg("grid") = "", py::arg("user_par") = py::none(), py::arg("nthreads") = 1,
         "2000: integral, or grid data ITA.cub, of the information type `info` (1-6) of the energy density `density`; the "
         "reference of 4-6 is another wavefunction or the promolecule from the folder `atomwfn`");
  o.def("becke_points", [](const Wavefunction& w, bool weights, int nthreads) {
        Files f;
        std::string t = becke_points_text(w, weights, &f, nthreads);
        return py::make_tuple(t, f);
      }, py::arg("wfn"), py::arg("weights") = true, py::arg("nthreads") = 1, "1000 -> 93 (intpt.txt)");
  o.def("atomic_rad_file", &atomic_rad_file_text, py::arg("wfn"), "1000 -> 14 (.rad text)");
  o.def("multi_orbital_cube", [](const Wavefunction& w, const std::string& sel, const std::string& grid, int mode, int nthreads) {
        Files f;
        std::string t = multi_orbital_cube_text(w, sel, grid, mode, &f, nthreads);
        return py::make_tuple(t, f);
      }, py::arg("wfn"), py::arg("orbitals"), py::arg("grid"), py::arg("mode"), py::arg("nthreads") = 1, "200 -> 3");
  o.def("lolipop", [](const Wavefunction& w, const std::vector<std::string>& inputs, int nthreads) {
        Files f;
        std::string t = lolipop_text(w, inputs, &f, nthreads);
        return py::make_tuple(t, f);
      }, py::arg("wfn"), py::arg("inputs"), py::arg("nthreads") = 1, "100 -> 14");
  o.def("orbital_fit_grid", [](const Wavefunction& w, const std::string& cube, const std::vector<std::string>& inputs, int nthreads) {
        Files f;
        std::string t = orbital_fit_grid_text(w, cube, inputs, &f, nthreads);
        return py::make_tuple(t, f);
      }, py::arg("wfn"), py::arg("cube"), py::arg("inputs"), py::arg("nthreads") = 1, "200 -> 13");
  o.def("function_scatter", [](const Wavefunction& w, const std::string& funcs, const std::string& grid,
                               const std::vector<std::string>& post, int nthreads) {
        Files f;
        std::string t = function_scatter_text(w, funcs, grid, post, &f, nthreads);
        return py::make_tuple(t, f);
      }, py::arg("wfn"), py::arg("funcs"), py::arg("grid"), py::arg("post") = std::vector<std::string>{},
      py::arg("nthreads") = 1, "100 -> 1");
  o.def("stm", [](const Wavefunction& w, const std::vector<std::string>& inputs, int nthreads) {
        Files f;
        std::string t = stm_text(w, inputs, &f, nthreads);
        return py::make_tuple(t, f);
      }, py::arg("wfn"), py::arg("inputs"), py::arg("nthreads") = 1, "300 -> 4");
  o.def("fit_function_atoms", [](const Wavefunction& w, const std::vector<std::string>& inputs, int nthreads) {
        Files f;
        std::string t = fit_function_atoms_text(w, inputs, &f, nthreads);
        return py::make_tuple(t, f);
      }, py::arg("wfn"), py::arg("inputs"), py::arg("nthreads") = 1, "100 -> 23");
  o.def("fit_atomic_density", [](const Wavefunction& w, const std::vector<std::string>& inputs, int nthreads) {
        Files f;
        std::string t = fit_atomic_density_text(w, inputs, &f, nthreads);
        return py::make_tuple(t, f);
      }, py::arg("wfn"), py::arg("inputs"), py::arg("nthreads") = 1, "300 -> 2");
  o.def("multicenter_search", [](const Wavefunction& w, int ncen, double thres, int mcbo_type) {
        McboOptions op;
        op.type = mcbo_type;
        return multicenter_search_text(w, ncen, thres, op);
      }, py::arg("wfn"), py::arg("ncenter"), py::arg("thres"), py::arg("mcbo_type") = 0, "25 -> 1 -> -3..-6");
  o.def("ring_ring_trajectory", [](const std::string& path, int isel, int nframe, const std::vector<int>& frag1,
                                   const std::vector<int>& frag2) {
        Files f;
        std::string t = ring_ring_trajectory_text(path, isel, nframe, frag1, frag2, &f);
        return py::make_tuple(t, f);
      }, py::arg("xyz_path"), py::arg("isel"), py::arg("nframe"), py::arg("frag1"), py::arg("frag2") = std::vector<int>{},
      "1000 -> 201");
  o.def("ring_rotation_trajectory", [](const std::string& path, int nframe, double timestep, const std::vector<int>& ring,
                                       const std::vector<int>& loop, double radius) {
        Files f;
        std::string t = ring_rotation_trajectory_text(path, nframe, timestep, ring, loop, radius, &f);
        return py::make_tuple(t, f);
      }, py::arg("xyz_path"), py::arg("nframe"), py::arg("timestep"), py::arg("ring"), py::arg("loop"),
      py::arg("radius_angstrom"), "1000 -> 202");
  o.def("fod", &wfn_fod, py::arg("wfn"), py::arg("orbitals"), "6 -> 26 -> fod (changes occupations of wfn)");
  o.def("fod_all", &wfn_fod_all, py::arg("wfn"), "main-menu fod (changes occupations of wfn)");
  o.def("random_displace", [](Wavefunction& w, const std::vector<int>& atoms, int itype, double sigma, int numgen,
                              unsigned long long seed) {
        std::string xyz;
        std::string t = geom_random_displace(w, atoms, itype, sigma, numgen, seed, &xyz);
        return py::make_tuple(t, xyz);
      }, py::arg("wfn"), py::arg("atoms"), py::arg("itype"), py::arg("sigma_angstrom"), py::arg("numgen"),
      py::arg("seed") = 1ULL, "26 -> 2 -> 18; returns (text, new.xyz content)");
}

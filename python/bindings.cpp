// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
// pybind11 module openmtf._core. Orbital indices are 1-based (same as the CLI and Multiwfn).
#include <pybind11/eigen.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "openmtf/density.hpp"
#include "openmtf/elements.hpp"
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
#include "openmtf/fuzzy_bond.hpp"
#include "openmtf/esp_fit.hpp"
#include "openmtf/point_report.hpp"
#include "openmtf/realspace.hpp"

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
    else throw std::invalid_argument("unknown function parameter: " + key);
  }
  return p;
}

EvalOptions eval_options(int nthreads) {
  if (nthreads < 1) throw std::invalid_argument("nthreads must be positive");
  EvalOptions o;
  o.nthreads = nthreads;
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
            o.nthreads = nthreads;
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
            o.nthreads = nthreads;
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
            if (!is_standard_func(func)) throw std::invalid_argument("func must be 1..25 or 44");
            const auto p = to_points(pts, unit);
            const FuncParams par = func_params(params);
            const EvalOptions opt = eval_options(nthreads);
            py::gil_scoped_release nogil;
            return evaluate(w, static_cast<Func>(func), p, par, opt);
          },
          py::arg("func"), py::arg("points"), py::arg("unit") = "bohr", py::arg("nthreads") = 1,
          "Evaluate a standard real-space function at points (n,3); returns shape (n,)")
      .def(
          "point_report",
          [](const Wavefunction& w, const std::array<double, 3>& xyz, int func, int orbital, int skip_nucleus,
             bool alie_decompose, bool as_text, const std::string& unit, int nthreads, py::kwargs params) {
            if (!is_standard_func(func)) throw std::invalid_argument("func must be 1..25 or 44");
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
            (void)eval_options(nthreads);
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
            if (!is_standard_func(func)) throw std::invalid_argument("func must be 1..25 or 44");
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
            const EvalOptions opt = eval_options(nthreads);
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
            if (!is_standard_func(func)) throw std::invalid_argument("func must be 1..25 or 44");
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
            const EvalOptions opt = eval_options(nthreads);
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
            if (!is_standard_func(func)) throw std::invalid_argument("func must be 1..25 or 44");
            GridSpec g;
            if (spec.contains("quality")) {
              const std::string q = spec["quality"].cast<std::string>();
              const int quality = q == "low" ? 1 : q == "medium" ? 2 : q == "high" ? 3 : 0;
              if (!quality) throw std::invalid_argument("quality must be 'low', 'medium' or 'high'");
              g = grid_quality(w, quality, spec.contains("aug") ? spec["aug"].cast<double>() : 6.0);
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
            const EvalOptions opt = eval_options(nthreads);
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
            d["values"] = grid_array(values, g.nx, g.ny, g.nz);
            d["min"] = st.min; d["max"] = st.max;
            d["min_at"] = Eigen::Vector3d(st.min_at[0], st.min_at[1], st.min_at[2]);
            d["max_at"] = Eigen::Vector3d(st.max_at[0], st.max_at[1], st.max_at[2]);
            d["sum"] = st.sum; d["sum_pos"] = st.sum_pos; d["sum_neg"] = st.sum_neg;
            return d;
          },
          py::arg("func"), py::arg("spec"), py::arg("cube") = "", py::arg("nthreads") = 1,
          "Evaluate a grid; spec has quality+aug or origin+spacing+n")
      .def(
          "integrate",
          [](const Wavefunction& w, int func, int radpot, int sphpot, double radcut, int nthreads, py::kwargs params) {
            if (!is_standard_func(func)) throw std::invalid_argument("func must be 1..25 or 44");
            const FuncParams par = func_params(params);
            const EvalOptions opt = eval_options(nthreads);
            const MolecularGrid g = becke_grid(w, radpot, sphpot, radcut, nthreads);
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
            opt.nthreads = nthreads;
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
             int nthreads) {
            CmbisOptions co;
            co.nthreads = nthreads;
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
          py::arg("variant") = 21, py::arg("nthreads") = 1,
          "frj MBIS family: variant 21 = cMBIS (multipoles, optional double integration and multipole constraints), "
          "22 = EMBIS (constraints allowed), 23 = AEMBIS (no constraint/dblint/plot)")
      .def(
          "orbcomp",
          [](const Wavefunction& w, int method, const std::vector<int>& orbitals,
             const std::optional<Fragment>& fragment1, const std::optional<Fragment>& fragment2,
             const std::string& atmrad_dir, int nthreads) {
            OrbCompOptions opt;
            opt.nthreads = nthreads;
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
             const std::optional<Fragment>& fragment2, int nthreads) {
            if (method == 7 || method == 8) {
              FuzzyBondOptions fo;
              fo.nthreads = nthreads;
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
          py::arg("nthreads") = 1,
          "Two-center bond order matrix; method 1/3/4/7/8 = Mayer/Wiberg/Mulliken/fuzzy (FBO)/Laplacian (LBO)")
      .def(
          "aom",
          [](const Wavefunction& w, int nthreads) {
            FuzzyBondOptions fo;
            fo.nthreads = nthreads;
            const AomResult r = atomic_overlap_matrices(w, fo);
            py::dict d;
            d["aom"] = r.aom;
            if (r.spin_resolved) d["aom_beta"] = r.aom_beta;
            d["sum"] = r.sum;
            d["error"] = r.error;
            d["file_text"] = r.file_text;
            return d;
          },
          py::arg("nthreads") = 1, "Atomic overlap matrices in Becke fuzzy atomic spaces (fuzzy menu 15 -> 3) and the AOM.txt text")
      .def(
          "bod_nado",
          [](const Wavefunction& w, int mode, const std::string& file, int center1, int center2, const Fragment& f1,
             const Fragment& f2) {
            BodOptions o;
            o.mode = mode;
            o.file = file;
            o.center1 = center1;
            o.center2 = center2;
            o.fragment1 = f1;
            o.fragment2 = f2;
            const BodResult r = bod_nado(w, o);
            py::dict d;
            d["eigenvalues"] = r.eigenvalues;
            d["nado_coef"] = r.nado_coef;
            if (r.eigenvalues_beta.size()) {
              d["eigenvalues_beta"] = r.eigenvalues_beta;
              d["nado_coef_beta"] = r.nado_coef_beta;
            }
            d["report"] = r.report;
            return d;
          },
          py::arg("mode") = 1, py::arg("file") = "", py::arg("center1") = 0, py::arg("center2") = 0,
          py::arg("fragment1") = Fragment{}, py::arg("fragment2") = Fragment{},
          "Bond order density / natural adaptive orbitals (bond order menu 20) from AOM/BOM/FOM files")
      .def(
          "loba",
          [](const Wavefunction& w, double threshold, bool mloba, const std::optional<Fragment>& fragment,
             int nthreads) {
            LobaOptions o;
            o.nthreads = nthreads;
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
            o.nthreads = nthreads;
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
            o.points.nthreads = nthreads;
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
            o.nthreads = nthreads;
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
            eo.nthreads = nthreads;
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
            o.nthreads = nthreads;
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
            const VdwPotentialGrids v = vdw_potential(w, vdw_grid(w, grid_quality), probe, nthreads);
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
        const AnciResult r = anci(fr, anci_grid(fr.front(), grid_quality), first, last, nthreads);
        const GridSpec& g = r.grid;
        py::dict d;
        d["grid"] = gridspec_dict(g);
        d["avgdens"] = grid_array(r.avgdens, g.nx, g.ny, g.nz);
        d["avgrdg"] = grid_array(r.avgrdg, g.nx, g.ny, g.nz);
        d["avgsl2r"] = grid_array(r.avgsl2r, g.nx, g.ny, g.nz);
        if (tfi) d["thermflu_cub"] = anci_tfi_cube_text(fr, r, nthreads);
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
        o.nthreads = nthreads;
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

  m.def("read_cube", [](const std::string& path, int mo_select) { return cube_dict(read_cube(path, mo_select)); },
        py::arg("path"), py::arg("mo_select") = 1, "Read a Gaussian/CP2K cube file");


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
    const MolecularGrid g = becke_grid(w, radpot, sphpot, radcut, nthreads);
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

  m.def("load", [](const std::string& path) { return read_wavefunction(path); }, py::arg("path"),
        "Load .wfn/.wfx/.fch/.fchk/.molden/.molden.input/.mwfn");
}

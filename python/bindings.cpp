// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
// pybind11 module openmtf._core. Orbital indices are 1-based (same as the CLI and Multiwfn).
#include <pybind11/eigen.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "openmtf/density.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/errors.hpp"
#include "openmtf/integrals.hpp"
#include "openmtf/io.hpp"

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
                             "MO coefficients in the basis-function layer (nmo x nbasis)");

  m.def("load", [](const std::string& path) { return read_wavefunction(path); }, py::arg("path"),
        "Load .wfn/.wfx/.fch/.fchk/.molden/.molden.input/.mwfn");
}

// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Grid data files other than cube (fileIO.f90 readvti, readdx, readgrd, readVASPgrd).
#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>

#include "fortran_io.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/grids.hpp"
#include "openmtf/io.hpp"
#include "pbc.hpp"

namespace openmtf {

namespace {
constexpr double b2a = kBohrToAngstrom;

std::vector<std::string> read_all(const std::string& path) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("cannot read " + path);
  std::vector<std::string> L;
  for (std::string l; std::getline(in, l);) {
    if (!l.empty() && l.back() == '\r') l.pop_back();
    L.push_back(l);
  }
  return L;
}
size_t find(const std::vector<std::string>& L, const std::string& lab, size_t from = 0) {
  for (size_t i = from; i < L.size(); ++i)
    if (L[i].find(lab) != std::string::npos) return i;
  throw std::runtime_error("cannot find \"" + lab + "\"");
}
/// list-directed read of n reals from records starting at L[i] (advances i past the last record used)
std::vector<double> list_reals(const std::vector<std::string>& L, size_t& i, size_t n) {
  std::vector<double> v;
  while (v.size() < n) {
    if (i >= L.size()) throw std::runtime_error("unexpected end of file");
    for (auto t : detail::tokens(L[i])) {
      if (v.size() == n) break;
      double x;
      if (!detail::parse_fortran_real(t, x)) throw std::runtime_error("bad number: " + std::string(t));
      v.push_back(x);
    }
    ++i;
  }
  return v;
}
/// readxmlline: the text from the line containing '<' up to the next '>' (lines joined after trimming)
std::string xmlline(const std::vector<std::string>& L, size_t i) {
  auto rt = [](const std::string& s) { const size_t e = s.find_last_not_of(' '); return e == std::string::npos ? std::string() : s.substr(0, e + 1); };
  std::string s = L[i];
  if (s.find('>') == std::string::npos)
    for (size_t j = i + 1; j < L.size(); ++j) {
      s = rt(s) + rt(L[j]);
      if (L[j].find('>') != std::string::npos) break;
    }
  return s;
}
std::string quoted(const std::string& s, int k) {  // content between the (2k-1)-th and 2k-th '"'
  size_t p = 0;
  for (int i = 0; i < 2 * k - 1; ++i) p = s.find('"', p) + 1;
  return s.substr(p, s.find('"', p) - p);
}
std::vector<double> nums(const std::string& s) {
  std::vector<double> v;
  for (auto t : detail::tokens(s)) {
    double x;
    if (detail::parse_fortran_real(t, x)) v.push_back(x);
  }
  return v;
}
}  // namespace

Cube read_vti(const std::string& path) {
  const auto L = read_all(path);
  const std::string s = xmlline(L, find(L, "<ImageData"));
  const auto e = nums(quoted(s, 1)), o = nums(quoted(s, 2)), d = nums(quoted(s, 3));
  Cube c;
  c.nx = static_cast<int>(e.at(1) - e.at(0) + 1);
  c.ny = static_cast<int>(e.at(3) - e.at(2) + 1);
  c.nz = static_cast<int>(e.at(5) - e.at(4) + 1);
  c.org = {o.at(0), o.at(1), o.at(2)};
  c.axes = {Vec3{d.at(0), 0, 0}, Vec3{0, d.at(1), 0}, Vec3{0, 0, d.at(2)}};
  const size_t da = find(L, "<DataArray");
  if (xmlline(L, da).find("scalars") == std::string::npos) throw std::runtime_error("Error: Only vti file recording scalar data is supported!");
  size_t i = da + 1;
  const auto v = list_reals(L, i, static_cast<size_t>(c.nx) * c.ny * c.nz);
  c.values = Eigen::Map<const Eigen::VectorXd>(v.data(), static_cast<Eigen::Index>(v.size()));
  return c;
}

Cube read_dx(const std::string& path) {
  const auto L = read_all(path);
  Cube c;
  {
    const std::string& l = L[find(L, "counts")];
    const auto n = nums(l.substr(l.find("counts") + 6));
    c.nx = static_cast<int>(n.at(0)), c.ny = static_cast<int>(n.at(1)), c.nz = static_cast<int>(n.at(2));
  }
  {
    const auto t = detail::tokens(L[find(L, "origin")]);
    double x[3];
    for (int k = 0; k < 3; ++k) detail::parse_fortran_real(t.at(static_cast<size_t>(k + 1)), x[k]);
    c.org = {x[0] / b2a, x[1] / b2a, x[2] / b2a};
  }
  const size_t dl = find(L, "delta");
  for (int r = 0; r < 3; ++r) {
    const auto t = detail::tokens(L[dl + static_cast<size_t>(r)]);
    double x[3];
    for (int k = 0; k < 3; ++k) detail::parse_fortran_real(t.at(static_cast<size_t>(k + 1)), x[k]);
    c.axes[static_cast<size_t>(r)] = {x[0] / b2a, x[1] / b2a, x[2] / b2a};
  }
  size_t i = find(L, "object 3") + 1;
  const auto v = list_reals(L, i, static_cast<size_t>(c.nx) * c.ny * c.nz);
  c.values.resize(static_cast<Eigen::Index>(v.size()));
  size_t q = 0;
  for (int a = 0; a < c.nx; ++a)
    for (int b = 0; b < c.ny; ++b)
      for (int k = 0; k < c.nz; ++k) c.values(a + c.nx * (b + c.ny * k)) = v[q++];
  return c;
}

Cube read_grd(const std::string& path) {
  const auto L = read_all(path);
  size_t i = 2;
  const auto cl = list_reals(L, i, 6);
  const auto n = list_reals(L, i, 3);
  const auto f = list_reals(L, i, 7);
  if (static_cast<int>(f[0]) != 1) throw std::runtime_error("Error: The first integer in the fifth line must be 1!");
  Cube c;
  c.cell = abc2cellv(cl[0] / b2a, cl[1] / b2a, cl[2] / b2a, cl[3], cl[4], cl[5]);
  c.cell.dims = 3;
  const int sx = static_cast<int>(n[0]), sy = static_cast<int>(n[1]), sz = static_cast<int>(n[2]);
  for (int d = 0; d < 3; ++d) {
    c.axes[0][static_cast<size_t>(d)] = c.cell.v[0][static_cast<size_t>(d)] / sx;
    c.axes[1][static_cast<size_t>(d)] = c.cell.v[1][static_cast<size_t>(d)] / sy;
    c.axes[2][static_cast<size_t>(d)] = c.cell.v[2][static_cast<size_t>(d)] / sz;
  }
  c.nx = sx + 1, c.ny = sy + 1, c.nz = sz + 1;
  const double ixb = f[1], iyb = f[3], izb = f[5];
  c.org = {(c.axes[0][0] + c.axes[1][0] + c.axes[2][0]) * ixb, (c.axes[0][1] + c.axes[1][1] + c.axes[2][1]) * iyb,
           (c.axes[0][2] + c.axes[1][2] + c.axes[2][2]) * izb};
  const size_t np = static_cast<size_t>(c.nx) * c.ny * c.nz;
  c.values.resize(static_cast<Eigen::Index>(np));
  for (size_t q = 0; q < np; ++q) {  // one value per record (read(10,*) cubmat(i,j,k))
    if (i >= L.size()) throw std::runtime_error("unexpected end of file");
    double x;
    const auto t = detail::tokens(L[i++]);
    if (t.empty() || !detail::parse_fortran_real(t[0], x)) throw std::runtime_error("bad grid value");
    c.values(static_cast<Eigen::Index>(q)) = x;
  }
  return c;
}

Cube read_vasp_grid(const std::string& path, const VaspGridOptions& o) {
  const Wavefunction w = read_structure_file(path, "POSCAR");
  Cube c;
  c.atoms = w.atoms;
  c.cell = w.cell;
  const auto L = read_all(path);
  size_t i = 0;
  for (; i < L.size(); ++i) {
    const std::string l = L[i].substr(0, std::min<size_t>(200, L[i].size()));
    if (l.find("Nval") != std::string::npos) {  // effective nuclear charges "Nval  C 4.0 H 1.0 ..."
      const auto t = detail::tokens(l.substr(5));
      for (size_t k = 0; k + 1 < t.size(); k += 2) {
        std::string e(t[k].substr(0, 2));
        if (!e.empty()) e[0] = static_cast<char>(std::toupper(static_cast<unsigned char>(e[0])));
        if (e.size() > 1) e[1] = static_cast<char>(std::tolower(static_cast<unsigned char>(e[1])));
        double q = 0;
        detail::parse_fortran_real(t[k + 1], q);
        for (Atom& a : c.atoms)
          if (a.symbol == e) a.nuclear_charge = q;
      }
    } else if (l.find_first_not_of(' ') == std::string::npos) {
      break;
    }
  }
  ++i;
  const auto n = list_reals(L, i, 3);
  c.nx = static_cast<int>(n[0]), c.ny = static_cast<int>(n[1]), c.nz = static_cast<int>(n[2]);
  const size_t np = static_cast<size_t>(c.nx) * c.ny * c.nz;
  auto v = list_reals(L, i, np);
  if (o.second) {  // loclabel of "(3i5) nx,ny,nz" after the first set
    char lab[32];
    std::snprintf(lab, sizeof lab, "%5d%5d%5d", c.nx, c.ny, c.nz);
    std::string sl = lab;
    sl = sl.substr(sl.find_first_not_of(' '));
    for (size_t j = i; j < L.size(); ++j)
      if (L[j].find(sl) != std::string::npos) {
        size_t k = j + 1;
        v = list_reals(L, k, np);
        break;
      }
  }
  c.values = Eigen::Map<const Eigen::VectorXd>(v.data(), static_cast<Eigen::Index>(np));
  const std::string name = path.substr(path.find_last_of('/') == std::string::npos ? 0 : path.find_last_of('/') + 1);
  if (path.find("CHG") != std::string::npos && o.chg_density) {
    const auto& a = c.cell.v;
    const double vol = std::abs(a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0]) +
                                a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]));
    c.values /= vol;
  } else if (path.find("LOCPOT") != std::string::npos) {
    if (o.locpot_esp) c.values = -c.values;
    if (o.locpot_au) c.values /= 27.2113838;
  }
  (void)name;
  c.org = {0, 0, 0};
  for (int d = 0; d < 3; ++d) {
    c.axes[0][static_cast<size_t>(d)] = c.cell.v[0][static_cast<size_t>(d)] / c.nx;
    c.axes[1][static_cast<size_t>(d)] = c.cell.v[1][static_cast<size_t>(d)] / c.ny;
    c.axes[2][static_cast<size_t>(d)] = c.cell.v[2][static_cast<size_t>(d)] / c.nz;
  }
  return c;
}

Cube read_grid_file(const std::string& path, const VaspGridOptions& vasp) {
  auto ends = [&](const std::string& s) { return path.size() >= s.size() && path.compare(path.size() - s.size(), s.size(), s) == 0; };
  const std::string name = path.substr(path.find_last_of('/') == std::string::npos ? 0 : path.find_last_of('/') + 1);
  if (ends("grd")) return read_grd(path);
  if (ends("vti")) return read_vti(path);
  if (ends("dx")) return read_dx(path);
  if (ends("cub") || ends("cube")) return read_cube(path);
  if (name.find("CHGCAR") != std::string::npos || name.find("CHG") != std::string::npos || name.find("ELFCAR") != std::string::npos ||
      name.find("LOCPOT") != std::string::npos)
    return read_vasp_grid(path, vasp);
  return read_cube(path);
}

}  // namespace openmtf

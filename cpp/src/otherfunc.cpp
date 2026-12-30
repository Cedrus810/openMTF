// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#include "openmtf/otherfunc.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <span>
#include <fstream>
#include <sstream>
#include <stdexcept>

#include <Eigen/Dense>

#include "esp_old.hpp"
#include "fortran_fmt.hpp"
#include "homo.hpp"
#include "krout.hpp"
#include "minpack.hpp"
#include "unitsphere.hpp"
#include "ked.hpp"
#include "orbeval.hpp"
#include "str2arr.hpp"
#include "openmtf/density.hpp"
#include "openmtf/elements.hpp"
#include "openmtf/geometry.hpp"
#include "openmtf/matrix_analysis.hpp"
#include "openmtf/grids.hpp"
#include "openmtf/integrals.hpp"
#include "openmtf/intgrid.hpp"
#include "openmtf/realspace.hpp"
#include "openmtf/tables.hpp"
#include "openmtf/weak.hpp"
#include "openmtf/io.hpp"
#include "openmtf/modwfn.hpp"
#include "openmtf/orbtools.hpp"

namespace openmtf {

namespace {

using detail::fmt_E;
using detail::fmt_F;
using detail::fmt_I;
constexpr double kAu2eV = 27.2113838, kBoltzcau = 3.1668114e-6, kPi = 3.141592653589793;

std::string name2(const Wavefunction& w, int i) {  // a(i)%name
  std::string s = w.atoms[static_cast<size_t>(i)].symbol;
  s.resize(2, ' ');
  return s;
}

std::string fmt_D(double x, int w, int d) {  // Dw.d
  std::string s = fmt_E(x, w, d);
  const size_t p = s.find('E');
  if (p != std::string::npos) s[p] = 'D';
  return s;
}

std::vector<std::string> split(const std::string& s, char c) {
  std::vector<std::string> r;
  size_t b = 0;
  while (true) {
    const size_t e = s.find(c, b);
    r.push_back(s.substr(b, e == std::string::npos ? std::string::npos : e - b));
    if (e == std::string::npos) break;
    b = e + 1;
  }
  return r;
}


/// selfunc_interface(1, ifunc) answer: "N", "N:K" (K = orbital of functions 4/44, negative = beta as the original) or
/// "100:ID[:NAME=VALUE...]" (user-defined function)
FuncParams select_function(const Wavefunction& w, const std::string& v, int& ifunc) {
  FuncParams par;
  par.esp_code = EspCode::Old;  // a fresh session has not initialized LIBRETA
  const size_t c = v.find(':');
  ifunc = std::stoi(v.substr(0, c));
  if (!is_real_space_func(ifunc)) throw std::invalid_argument("unsupported real space function " + v);
  if (ifunc == static_cast<int>(Func::User)) {  // "100:ID[:NAME=VALUE...]"
    const auto f = split(v, ':');
    if (f.size() < 2) throw std::invalid_argument("function 100 needs the user-defined function: 100:ID[:NAME=VALUE...]");
    par.user.id = std::stoi(f[1]);
    for (size_t i = 2; i < f.size(); ++i) set_user_parameter(par, f[i]);
  }
  if (ifunc == 4 || ifunc == 44) {
    int k = c == std::string::npos ? 1 : std::stoi(v.substr(c + 1));
    if (k < 0 && w.basis && w.kind != WfnKind::RestrictedSD) k = -k + w.basis->nbasis();
    if (k <= 0 || k > w.nmo()) k = 1;
    par.orbital = k - 1;
  }
  return par;
}

/// funclist (function.f90) with the settings.ini defaults (ipolarpara 0, ELFLOL_type 0, pairfunctype 1, refxyz 0,
/// srcfuncmode 1, ivdwprobe 6, iuserfunc 0); ifiletype 4 = .pqr/.chg (charges)
std::string funclist_text(const Wavefunction& w) {
  const bool chg = w.format == "pqr" || w.format == "chg";
  std::string o = "             ----------- Available real space functions -----------\n";
  if (w.nprims() > 0) {
    o += " 1 Electron density (rho)     2 Gradient norm of rho     3 Laplacian of rho\n"
         " 4 Value of orbital wavefunction         44 Orbital probability density\n"
         " 5 Electron spin density\n 6 Hamiltonian kinetic energy density K(r)\n 7 Lagrangian kinetic energy density G(r)\n";
    o += chg ? " 8 Electrostatic potential from atomic charges\n" : " 8 Electrostatic potential from nuclear charges\n";
    o += " 9 Electron localization function (ELF)\n 10 Localized orbital locator (LOL)\n 11 Local information entropy\n"
         " 12 Total electrostatic potential (ESP)\n"
         " 13 Reduced density gradient (RDG)       14 RDG with promolecular approximation\n"
         " 15 Sign(lambda2)*rho      16 Sign(lambda2)*rho with promolecular approximation\n"
         " 17 Correlation hole for alpha, ref. point:   0.00000   0.00000   0.00000\n"
         " 18 Average local ionization energy (ALIE)\n"
         " 19 Source function, mode: 1, ref. point:   0.00000   0.00000   0.00000\n"
         " 20 Electron delocal. range func. EDR(r;d)  21 Orbital overlap dist. func. D(r)\n"
         " 22 Delta-g (promolecular approximation)    23 Delta-g (Hirshfeld partition)\n"
         " 24 Interaction region indicator (IRI)    25 van der Waals potential (probe=C )\n"
         " 100 User-defined function (iuserfunc=    0), see Section 2.7 of manual\n";
  } else {
    o += " 1 Promolecular electron density \n";
    o += chg ? " 8 Electrostatic potential from atomic charges\n" : " 8 Electrostatic potential from nuclear charges\n";
    o += " 14 Reduced density gradient (RDG) with promolecular approximation\n 16 Sign(lambda2)*rho with promolecular approximation\n"
         " 22 Delta-g (promolecular approximation)\n 25 van der Waals potential (probe=C )\n"
         " 100 User-defined function (iuserfunc=    0)  See Section 2.7 of manual\n";
  }
  return o;
}

Eigen::VectorXd func_values(const Wavefunction& w, int ifunc, const FuncParams& par, std::span<const Vec3> pts, int nthreads) {
  EvalOptions opt;
  opt.nthreads = nthreads;
  return evaluate(w, static_cast<Func>(ifunc), pts, par, opt);
}

std::string grid_header(const MolecularGrid& g) {
  return " Radial points:" + fmt_I(g.radpot, 5) + "    Angular points:" + fmt_I(g.sphpot, 5) + "   Total:" + fmt_I(static_cast<long long>(g.radpot) * g.sphpot, 10) + " per center\n";
}

std::string processing(const Wavefunction& w, int i) {
  return " Processing center" + fmt_I(i + 1, 6) + "(" + name2(w, i) + ")   /" + fmt_I(w.natoms(), 6) + "\n";
}

/// setgrid(0, igridsel) (grid.f90:231) from "OPT[:ARG...]": 1-3; "4:nx,ny,nz" or "4:dx[,dy,dz]" (a '.' means spacings);
/// "5:ox,oy,oz:dx,dy,dz:nx,ny,nz" (Bohr); "6:cx,cy,cz:nx,ny,nz:ex,ey,ez" (centre in Angstrom); "7:i,j:nx,ny,nz:ex,ey,ez";
/// "8:cube"; "11:atoms:ext[ A]:spacing" (empty spacing = 0.2); "-10:aug3D:..." changes aug3D first. Periodic systems:
/// 1-4 cover the cell (setgrid_for_PBC). Appends the lines the original prints after setting the grid.
GridSpec setgrid_from(const Wavefunction& w, const std::string& spec, double aug3D, std::string& o) {
  std::vector<std::string> f = split(spec, ':');
  const bool pbc = w.cell.dims > 0;
  long ntot[3] = {125000, 512000, 1728000};
  const double qspc[3] = {0.4, 0.25, 0.15};
  if (pbc) {
    double len[3];
    for (size_t k = 0; k < 3; ++k) {
      const auto& v = w.cell.v[k];
      len[k] = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]) * kBohrToAngstrom;
    }
    for (int q = 0; q < 3; ++q)
      ntot[q] = (std::lround(len[0] / qspc[q]) + 1) * (std::lround(len[1] / qspc[q]) + 1) * (std::lround(len[2] / qspc[q]) + 1);
  }
  auto menu = [&]() {
    o += " \n Please select a method to set up grid\n";
    if (!pbc) {
      o += " -10 Set extension distance of grid range for mode 1~4, current:" + fmt_F(aug3D, 7, 3) + " Bohr\n"
           " 1 Low-quality grid,    covering whole system, about 125000 points in total\n"
           " 2 Medium-quality grid, covering whole system, about 512000 points in total\n"
           " 3 High-quality grid,   covering whole system, about 1728000 points in total\n"
           " 4 Input the number of points or grid spacing in X,Y,Z, covering whole system\n";
    } else {
      const char* q[3] = {" 1 Low-quality grid, covering whole cell,    spacing=", " 2 Medium-quality grid, covering whole cell, spacing=",
                          " 3 High-quality grid, covering whole cell,   spacing="};
      for (int k = 0; k < 3; ++k) o += std::string(q[k]) + fmt_F(qspc[k], 4, 2) + " Bohr, grids:" + fmt_I(ntot[k], 11) + "\n";
      o += " 4 Input the number of points or grid spacing in X,Y,Z, covering whole cell\n";
    }
    o += " 5 Input original point, grid spacings, and the number of points\n"
         " 6 Input center coordinate, number of points and extension distance\n"
         " 7 The same as 6, but input two atoms, the midpoint will be defined as center\n"
         " 8 Use grid setting of another cube file\n";
    if (pbc) o += " 9 Use translation vectors of current cell, manually specify origin, box lengths and grid spacing\n";
    o += " 10 Set box of grid data visually using a GUI window\n"
         " 11 Select a set of atoms, set extension distance around them and grid spacing\n";
  };
  menu();
  while (f.size() >= 2 && f[0] == "-10") {
    o += " Input extension distance in Bohr, e.g. 6.5\n";
    aug3D = std::stod(f[1]);
    f.erase(f.begin(), f.begin() + 2);
    menu();
  }
  const int sel = std::stoi(f.at(0));
  if (!pbc || sel > 4) {
    if (sel == 4)
      o += " Input the number of grid points in X,Y,Z directions, e.g. 139,59,80\n"
           " or input grid spacing (Bohr) in X,Y,Z directions, e.g. 0.05,0.08,0.08  (if only input one value, it will be applied to all directions)\n";
    if (sel == 5)
      o += " Input X,Y,Z coordinate of original point (Bohr), e.g. 0.1,4,-1\n Input grid spacings in X,Y,Z directions (Bohr), e.g. 0.1,0.1,0.15\n"
           " Input the number of points in X,Y,Z directions, e.g. 139,59,80\n";
    if (sel == 6) o += " Input X,Y,Z coordinate of center (Angstrom)\n";
    if (sel == 7) o += " Input index of the two atoms, e.g. 2,5\n If the two indices are identical, box center will be placed at the nucleus\n";
    if (sel == 6 || sel == 7)
      o += " Input the number of points in X,Y,Z directions, e.g. 40,40,25\n Input the extended distance in X,Y,Z directions (Bohr), e.g. 4.0,4.0,6.5\n";
    if (sel == 8) o += " Input path of a cube file, e.g. C:\\wake_up_girls.cub\n";
    if (sel == 11)
      o += " Input index of the atoms to define a fragment, e.g. 2,3,7-10\n Input extension distance around the fragment in Bohr, e.g. 7.5\n"
           " To input in Angstrom, add \"A\" suffix, e.g. 3.8 A\n Input grid spacing in Bohr, e.g. 0.15\n If pressing ENTER button directly, 0.2 will be used\n";
  }
  auto vec3 = [&](size_t i) {
    const auto v = split(f.at(i), ',');
    return Vec3{std::stod(v.at(0)), std::stod(v.at(1)), std::stod(v.at(2))};
  };
  GridSpec g;
  if (w.cell.dims > 0 && sel >= 1 && sel <= 4) {
    g = grid_pbc(w, sel);
  } else if (sel >= 1 && sel <= 3) {
    g = grid_quality(w, sel, aug3D);
  } else if (sel == 4) {
    const std::string a = f.at(1);
    const auto v = split(a, ',');
    if (a.find('.') != std::string::npos) {
      const double dx = std::stod(v.at(0)), dy = v.size() > 1 ? std::stod(v.at(1)) : dx, dz = v.size() > 2 ? std::stod(v.at(2)) : dx;
      g = grid_spacing(w, dx, dy, dz, aug3D);
    } else {
      g = grid_counts(w, std::stoi(v.at(0)), std::stoi(v.at(1)), std::stoi(v.at(2)), aug3D);
    }
  } else if (sel == 5) {
    const Vec3 org = vec3(1), d = vec3(2), n = vec3(3);
    g = grid_box(org, d[0], d[1], d[2], static_cast<int>(n[0]), static_cast<int>(n[1]), static_cast<int>(n[2]));
  } else if (sel == 6 || sel == 7) {
    Vec3 c;
    if (sel == 6) {
      c = vec3(1);
      for (double& x : c) x /= kBohrToAngstrom;
    } else {
      const auto v = split(f.at(1), ',');
      const auto& a = w.atoms.at(static_cast<size_t>(std::stoi(v.at(0)) - 1)).xyz_bohr;
      const auto& b = w.atoms.at(static_cast<size_t>(std::stoi(v.at(1)) - 1)).xyz_bohr;
      c = {(a[0] + b[0]) / 2.0, (a[1] + b[1]) / 2.0, (a[2] + b[2]) / 2.0};
    }
    const Vec3 n = vec3(2), e = vec3(3);
    g = grid_center(c, static_cast<int>(n[0]), static_cast<int>(n[1]), static_cast<int>(n[2]), e[0], e[1], e[2]);
  } else if (sel == 8) {
    const Cube cb = read_cube(f.at(1));
    g = grid_box(cb.org, cb.axes[0][0], cb.axes[1][1], cb.axes[2][2], cb.nx, cb.ny, cb.nz);
  } else if (sel == 11) {
    const std::vector<int> at = detail::str2arr(f.at(1));
    double ext = std::stod(f.at(2));
    if (f.at(2).find('A') != std::string::npos) ext /= kBohrToAngstrom;
    const double d = f.size() > 3 && f[3].find_first_not_of(' ') != std::string::npos ? std::stod(f[3]) : 0.2;
    Vec3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
    for (int a : at)
      for (size_t k = 0; k < 3; ++k) {
        lo[k] = std::min(lo[k], w.atoms.at(static_cast<size_t>(a - 1)).xyz_bohr[k]);
        hi[k] = std::max(hi[k], w.atoms.at(static_cast<size_t>(a - 1)).xyz_bohr[k]);
      }
    Vec3 org, end;
    for (size_t k = 0; k < 3; ++k) org[k] = lo[k] - ext, end[k] = hi[k] + ext;
    g = grid_box(org, d, d, d, static_cast<int>(std::lround((end[0] - org[0]) / d)), static_cast<int>(std::lround((end[1] - org[1]) / d)),
                 static_cast<int>(std::lround((end[2] - org[2]) / d)));
  } else {
    throw std::invalid_argument("setgrid option " + f.at(0) + " is not available here");
  }
  o += grid_setup_text(g);
  return g;
}

/// orblabsel (sub.f90): "h", "h-5", "l", "l+3", "ha", "hb-2", "la", "lb+1" -> 1-based orbital index, 0 if invalid
int orbital_label(const Wavefunction& w, std::string lab) {
  if (lab.find(',') != std::string::npos) return 0;
  const size_t b = lab.find_first_not_of(' ');
  lab = b == std::string::npos ? "" : lab.substr(b);
  lab.resize(std::max<size_t>(lab.size(), 3), ' ');
  const auto h = detail::homo_index(w, nullptr);
  int t = 0, iorb = 0;
  const std::string p2 = lab.substr(0, 2);
  auto num = [&](size_t from) { return std::stoi(lab.substr(from)); };
  if (p2 == "ha") {
    if (lab[2] == '-') t = num(2);
    iorb = h.first + t;
  } else if (p2 == "hb") {
    if (lab[2] == '-') t = num(2);
    iorb = h.second + t;
  } else if (p2 == "h " || p2 == "h-") {
    if (lab[1] == '-') t = num(1);
    iorb = h.first + t;
  } else if (p2 == "la") {
    if (lab[2] == '+') t = num(2);
    iorb = h.first + 1 + t;
  } else if (p2 == "lb") {
    if (lab[2] == '+') t = num(2);
    iorb = h.second + 1 + t;
  } else if (p2 == "l " || p2 == "l+") {
    if (lab[1] == '+') t = num(1);
    iorb = h.first + 1 + t;
  }
  return (iorb < 1 || iorb > w.nmo()) ? 0 : iorb;
}

/// setgridfixspc (grid.f90:576) from "OPT[:ARG...]": 1-4 (spacing 0.2/0.1/0.06/0.04), "5:spacing", "6:nx,ny,nz",
/// "7:ox,oy,oz:dx,dy,dz:nx,ny,nz", "8:x,y,z|aI|aI,aJ:spacing:lx,ly,lz", "9:cube", "-10:aug3D:...". Isolated systems.
GridSpec setgridfixspc_from(const Wavefunction& w, const std::string& spec, double& aug3D, std::string& o) {
  std::vector<std::string> f = split(spec, ':');
  double mn[3] = {1e300, 1e300, 1e300}, mx[3] = {-1e300, -1e300, -1e300};
  for (const auto& a : w.atoms)
    for (int c = 0; c < 3; ++c) mn[c] = std::min(mn[c], a.xyz_bohr[static_cast<size_t>(c)]), mx[c] = std::max(mx[c], a.xyz_bohr[static_cast<size_t>(c)]);
  const double q[4] = {0.2, 0.1, 0.06, 0.04};
  double len[3], org[3];
  auto menu = [&]() {
    for (int c = 0; c < 3; ++c) org[c] = mn[c] - aug3D, len[c] = (mx[c] + aug3D) - org[c];
    long nt[4];
    for (int k = 0; k < 4; ++k)
      nt[k] = (std::lround(len[0] / q[k]) + 1) * (std::lround(len[1] / q[k]) + 1) * (std::lround(len[2] / q[k]) + 1);
    o += " Please select a method for setting up grid\n -10 Set grid extension distance for modes 1-6, current:" + fmt_F(aug3D, 10, 5) + " Bohr\n";
    o += " 1 Low-quality grid, spacing=" + fmt_F(q[0], 4, 2) + " Bohr, number of grids:    " + fmt_I(nt[0], 14) + "\n";
    o += " 2 Medium-quality grid, spacing=" + fmt_F(q[1], 4, 2) + " Bohr, number of grids: " + fmt_I(nt[1], 14) + "\n";
    o += " 3 High-quality grid, spacing=" + fmt_F(q[2], 4, 2) + " Bohr, number of grids:   " + fmt_I(nt[2], 14) + "\n";
    o += " 4 Lunatic-quality grid, spacing=" + fmt_F(q[3], 4, 2) + " Bohr, number of grids:" + fmt_I(nt[3], 14) + "\n";
    o += " 5 Only input grid spacing, automatically set other parameters\n 6 Only input the number of points in X,Y,Z, automatically set other parameters\n"
         " 7 Input original point, grid spacings, and number of points\n 8 Set center position, grid spacing and box length\n"
         " 9 Use grid setting of another cube file\n 10 Set box of grid data visually using a GUI window\n";
  };
  menu();
  while (f.size() >= 2 && f[0] == "-10") {
    o += " Input extension distance (Bohr), e.g. 6.5\n";
    aug3D = std::stod(f[1]);
    f.erase(f.begin(), f.begin() + 2);
    menu();
  }
  const int sel = std::stoi(f.at(0));
  GridSpec g;
  auto v3 = [&](size_t i) {
    const auto v = split(f.at(i), ',');
    return Vec3{std::stod(v.at(0)), std::stod(v.at(1)), std::stod(v.at(2))};
  };
  if (sel >= 1 && sel <= 5) {
    double d = sel <= 4 ? q[sel - 1] : 0;
    if (sel == 5) o += " Input the grid spacing (Bohr), e.g. 0.08\n", d = std::stod(f.at(1));
    g = grid_box({org[0], org[1], org[2]}, d, d, d, static_cast<int>(std::lround(len[0] / d)) + 1, static_cast<int>(std::lround(len[1] / d)) + 1,
                 static_cast<int>(std::lround(len[2] / d)) + 1);
  } else if (sel == 6) {
    o += " Input the number of grid points in X,Y,Z direction, e.g. 139,59,80\n";
    const Vec3 n = v3(1);
    const int nx = static_cast<int>(n[0]), ny = static_cast<int>(n[1]), nz = static_cast<int>(n[2]);
    g = grid_box({org[0], org[1], org[2]}, len[0] / (nx - 1), len[1] / (ny - 1), len[2] / (nz - 1), nx, ny, nz);
  } else if (sel == 7) {
    o += " Input X,Y,Z coordinate of original point (Bohr), e.g. 0.1,4,-1\n Input grid spacings in X,Y,Z directions (Bohr), e.g. 0.1,0.1,0.15\n"
         " Input the number of points in X,Y,Z directions, e.g. 139,59,80\n";
    const Vec3 og = v3(1), d = v3(2), n = v3(3);
    g = grid_box(og, d[0], d[1], d[2], static_cast<int>(n[0]), static_cast<int>(n[1]), static_cast<int>(n[2]));
  } else if (sel == 8) {
    o += " Input X,Y,Z coordinate of box center (in Angstrom)\n or input such as a8 to take the coordinate of atom 8 as box center\n"
         " or input such as a3,a7 to take the midpoint of atom 3 and atom 7 as box center\n";
    Vec3 c;
    const std::string t = f.at(1);
    if (t[0] == 'a') {
      const size_t cm = t.find(',');
      if (cm == std::string::npos) {
        c = w.atoms.at(static_cast<size_t>(std::stoi(t.substr(1)) - 1)).xyz_bohr;
      } else {
        const auto& a = w.atoms.at(static_cast<size_t>(std::stoi(t.substr(1, cm - 1)) - 1)).xyz_bohr;
        const auto& b = w.atoms.at(static_cast<size_t>(std::stoi(t.substr(cm + 2)) - 1)).xyz_bohr;
        c = {(a[0] + b[0]) / 2.0, (a[1] + b[1]) / 2.0, (a[2] + b[2]) / 2.0};
      }
    } else {
      c = v3(1);
      for (double& x : c) x /= kBohrToAngstrom;
    }
    o += " Input the grid spacing (Bohr), e.g. 0.08\n Input the box lengths in X,Y,Z direction (Bohr), e.g. 8.0,8.0,13.5\n";
    const double d = std::stod(f.at(2));
    const Vec3 l = v3(3);
    g = grid_box({c[0] - l[0] / 2.0, c[1] - l[1] / 2.0, c[2] - l[2] / 2.0}, d, d, d, static_cast<int>(std::lround(l[0] / d)) + 1,
                 static_cast<int>(std::lround(l[1] / d)) + 1, static_cast<int>(std::lround(l[2] / d)) + 1);
  } else if (sel == 9) {
    o += " Input path of a cube file, e.g. C:\\oppai.cub\n";
    const Cube cb = read_cube(f.at(1));
    g = grid_box(cb.org, cb.axes[0][0], cb.axes[1][1], cb.axes[2][2], cb.nx, cb.ny, cb.nz);
  } else {
    throw std::invalid_argument("setgridfixspc option " + f.at(0) + " is not available here");
  }
  o += grid_setup_text(g);
  return g;
}

}  // namespace

std::string hellmann_feynman_text(const Wavefunction& w) {
  if (w.nprims() == 0) throw std::invalid_argument("this function needs GTF information (a wavefunction file)");
  const int n = w.natoms();
  const detail::OldEsp esp(w);
  std::vector<Vec3> fe(static_cast<size_t>(n)), fn(static_cast<size_t>(n), Vec3{0, 0, 0});
  std::string o = " Note: All units below are Hartree/Bohr\n \n Hellmann-Feynman forces contributed by electrons:\n"
                  "    Atom            X               Y               Z            Total\n";
  auto row = [&](int i, const Vec3& f) {
    return fmt_I(i + 1, 5) + "(" + name2(w, i) + ")" + fmt_F(f[0], 16, 8) + fmt_F(f[1], 16, 8) + fmt_F(f[2], 16, 8) +
           fmt_F(std::sqrt(f[0] * f[0] + f[1] * f[1] + f[2] * f[2]), 16, 8) + "\n";
  };
  const double diff = 1e-5;
  for (int i = 0; i < n; ++i) {
    const Vec3 r = w.atoms[static_cast<size_t>(i)].xyz_bohr;
    Vec3& f = fe[static_cast<size_t>(i)];
    for (int k = 0; k < 3; ++k) {
      Vec3 p = r, m = r;
      p[static_cast<size_t>(k)] = r[static_cast<size_t>(k)] + diff;
      m[static_cast<size_t>(k)] = r[static_cast<size_t>(k)] - diff;
      f[static_cast<size_t>(k)] = (esp(p) - esp(m)) / (2 * diff);
    }
    for (auto& x : f) x = -x * w.atoms[static_cast<size_t>(i)].nuclear_charge;
    o += row(i, f);
  }
  o += " \n Hellmann-Feynman forces contributed by nuclear charges:\n"
       "    Atom            X               Y               Z            Total\n";
  for (int i = 0; i < n; ++i) {
    const auto& a = w.atoms[static_cast<size_t>(i)];
    for (int j = 0; j < n; ++j) {
      if (j == i) continue;
      const auto& b = w.atoms[static_cast<size_t>(j)];
      const double dx = a.xyz_bohr[0] - b.xyz_bohr[0], dy = a.xyz_bohr[1] - b.xyz_bohr[1], dz = a.xyz_bohr[2] - b.xyz_bohr[2];
      const double d = std::sqrt(dx * dx + dy * dy + dz * dz);
      const double t = a.nuclear_charge * b.nuclear_charge / (d * d * d);
      auto& f = fn[static_cast<size_t>(i)];
      f[0] += t * dx;
      f[1] += t * dy;
      f[2] += t * dz;
    }
    o += row(i, fn[static_cast<size_t>(i)]);
  }
  o += " \n Total Hellmann-Feynman forces:\n    Atom            X               Y               Z            Total\n";
  for (int i = 0; i < n; ++i) {
    Vec3 t;
    for (size_t k = 0; k < 3; ++k) t[k] = fe[static_cast<size_t>(i)][k] + fn[static_cast<size_t>(i)][k];
    o += row(i, t);
  }
  return o;
}

std::string correlation_index_text(const Wavefunction& w) {
  std::string o = " See Section 4.A.7 of Multiwfn manual for details\n";
  double ind = 0, id = 0;
  const int wt = static_cast<int>(w.kind);
  if (wt == 3 || wt == 4) {
    std::vector<double> occ(w.occ);
    for (auto& x : occ) {
      if (wt == 3) x /= 2;
      if (x > 1) x = 1;
      if (x < 0) x = 0;
    }
    for (double x : occ) id += std::sqrt(x * (1 - x)) - 2 * x * (1 - x);
    id /= 4;
    for (double x : occ) ind += x * (1 - x);
    ind /= 2;
    if (wt == 3) {
      id *= 2;
      ind *= 2;
    }
  }
  o += " Nondynamic correlation index:" + fmt_F(ind, 12, 8) + "\n";
  o += " Dynamic correlation index:   " + fmt_F(id, 12, 8) + "\n";
  o += " Total correlation index:     " + fmt_F(ind + id, 12, 8) + "\n";
  return o;
}

std::string energy_index_text(const Wavefunction& w, const std::vector<int>& atoms) {
  const int wt = static_cast<int>(w.kind);
  if (wt == 3 || wt == 4) return " Error: Multiconfiguration wavefunction has not been supported yet!\n";
  if (!w.basis) throw std::invalid_argument("200 -> 12 needs basis functions (.fch/.molden/.mwfn)");
  int ninner = 0;  // getninnerele(ninnerele,0)
  for (const auto& a : w.atoms) {
    if (static_cast<int>(a.nuclear_charge) != a.Z) continue;
    const int z = a.Z;
    if (z > 2 && z <= 10) ninner += 2;
    if (z > 10 && z <= 18) ninner += 10;
    if (z > 18 && z <= 36) ninner += 18;
    if (z > 36 && z <= 54) ninner += 36;
    if (z > 54 && z <= 86) ninner += 54;
    if (z > 86) ninner += 86;
  }
  std::string o = " The number of inner electrons is assumed to be" + fmt_I(ninner, 5) + "\n \n";
  const int nb = w.basis->nbasis(), nmo = w.nmo();
  std::vector<int> bs(static_cast<size_t>(w.natoms()), 0), be(static_cast<size_t>(w.natoms()), -1);  // basstart/basend
  {
    std::vector<bool> seen(static_cast<size_t>(w.natoms()), false);
    int k = 0;
    for (const auto& sh : w.basis->shells) {
      if (!seen[static_cast<size_t>(sh.center)]) bs[static_cast<size_t>(sh.center)] = k, seen[static_cast<size_t>(sh.center)] = true;
      k += sh.size();
      be[static_cast<size_t>(sh.center)] = k - 1;
    }
  }
  const Eigen::MatrixXd S = overlap(*w.basis, w.atoms);
  auto compos = [&](int row, int iatm) {  // Mulliken composition of atom iatm in orbital row (0-based in basis_coef)
    double c = 0;
    for (int i = bs[static_cast<size_t>(iatm)]; i <= be[static_cast<size_t>(iatm)]; ++i) {
      const double ci = w.basis_coef(row, i);
      c += ci * ci;
      for (int j = 0; j < nb; ++j)
        if (j != i) c += ci * w.basis_coef(row, j) * S(i, j);
    }
    return c;
  };
  for (int iatm : atoms) {
    o += " Calculate EI index for which atom? e.g. 5\n Input 0 can exit\n";
    if (iatm < 1 || iatm > w.natoms()) throw std::invalid_argument("atom index out of range");
    double v1 = 0, v2 = 0;
    for (int imo = ninner / 2; imo < nb && imo < nmo; ++imo) {
      if (w.occ[static_cast<size_t>(imo)] == 0.0) break;
      const double c = compos(imo, iatm - 1);
      v1 += w.occ[static_cast<size_t>(imo)] * w.energy[static_cast<size_t>(imo)] * c;
      v2 += w.occ[static_cast<size_t>(imo)] * c;
    }
    if (wt == 1) {
      for (int imo = nb + ninner / 2; imo < nmo; ++imo) {
        if (w.occ[static_cast<size_t>(imo)] == 0.0) break;
        const double c = compos(imo, iatm - 1);
        v1 += w.occ[static_cast<size_t>(imo)] * w.energy[static_cast<size_t>(imo)] * c;
        v2 += w.occ[static_cast<size_t>(imo)] * c;
      }
    }
    o += " The numerator:  " + fmt_F(v1, 12, 6) + " a.u.\n";
    o += " The denominator:" + fmt_F(v2, 12, 6) + " a.u.\n";
    o += " The EI index:   " + fmt_F(v1 / v2, 12, 6) + " a.u.\n \n";
  }
  o += " Calculate EI index for which atom? e.g. 5\n Input 0 can exit\n";
  return o;
}

std::string fermi_level_text(Wavefunction& w, const std::vector<std::string>& inputs) {
  std::string o;
  std::vector<double> ene;
  int wt = 0, ih = 0, ihb = 0;
  double nelec = 0;
  if (w.nprims() > 0) {
    if (w.kind == WfnKind::RestrictedMC || w.kind == WfnKind::UnrestrictedMC) {
      o += " Note: Because orbital occupation numbers are not all integer, now make orbital occupations integer and satisfy Aufbau principle\n";
      o += wfn_aufbau_occupations(w);
    }
    const auto h = detail::homo_index(w, &o);
    ih = h.first;
    ihb = h.second;
    if (ih == w.nmo()) return o + " \n Error: This function cannot be used because there is no unoccupied orbitals!\n";
    ene = w.energy;
    wt = static_cast<int>(w.kind);
    nelec = w.n_electrons();
  } else {  // orbital energies from a plain text file
    std::ifstream f(w.source_path);
    if (!f) throw std::invalid_argument("cannot open " + w.source_path);
    std::vector<std::string> lines;
    for (std::string l; std::getline(f, l);) lines.push_back(l);
    size_t li = 0;
    auto read_n = [&](size_t n) {  // list-directed read of n values starting at a new record
      std::vector<double> v;
      while (v.size() < n) {
        if (li >= lines.size()) throw std::invalid_argument("unexpected end of " + w.source_path);
        std::stringstream ss(lines[li++]);
        for (std::string t; v.size() < n && ss >> t;) {
          for (auto& c : t)
            if (c == 'd' || c == 'D') c = 'E';
          if (t.back() == ',') t.pop_back();
          v.push_back(std::stod(t));
        }
      }
      return v;
    };
    std::stringstream ss(lines.empty() ? "" : lines[0]);
    li = 1;
    std::vector<long> h;
    for (std::string t; ss >> t;) {
      try {
        size_t p = 0;
        const long x = std::stol(t, &p);
        if (p != t.size()) break;
        h.push_back(x);
      } catch (...) {
        break;
      }
    }
    int nocc, nvir, noccb = 0, nvirb = 0;
    if (h.size() >= 4) {
      wt = 1;
      nocc = static_cast<int>(h[0]), nvir = static_cast<int>(h[1]), noccb = static_cast<int>(h[2]), nvirb = static_cast<int>(h[3]);
      nelec = nocc + noccb;
      ih = nocc;
      ihb = nocc + nvir + noccb;
    } else {
      if (h.size() < 2) throw std::invalid_argument("cannot read the numbers of occupied and virtual orbitals");
      wt = 0;
      nocc = static_cast<int>(h[0]), nvir = static_cast<int>(h[1]);
      nelec = 2.0 * nocc;
      ih = nocc;
    }
    auto add = [&](int n) {
      const auto v = read_n(static_cast<size_t>(n));
      ene.insert(ene.end(), v.begin(), v.end());
    };
    add(nocc);
    add(nvir);
    if (wt == 1) {
      add(noccb);
      add(nvirb);
    }
    o += " Loading orbital energies from input file finished!\n";
  }
  const int nmo = static_cast<int>(ene.size());
  auto e = [&](int i) { return ene[static_cast<size_t>(i - 1)]; };
  auto nelec_ef = [&](double ef, double t) {  // nelec_Ef_T
    double s = 0;
    for (int i = 1; i <= nmo; ++i) {
      if (e(i) == 0) continue;
      s += 1.0 / (1 + std::exp((e(i) - ef) / (kBoltzcau * t)));
    }
    if (wt == 0 || wt == 2) s *= 2;
    return s;
  };
  double thres = 1e-6;
  size_t k = 0;
  while (true) {
    o += " \n Input temperature (K) for determining Fermi level, e.g. 400\n If press ENTER button directly, 298.15 K will be used\n"
         " Input \"q\" can exit. Input \"thres\" can modify convergence threshold\n";
    if (k >= inputs.size()) break;
    const std::string in = inputs[k++];
    if (in.find('q') != std::string::npos) break;
    double t;
    if (in.rfind("thres=", 0) == 0) {
      o += " Input threshold, e.g. 1E-8\n";
      thres = std::stod(in.substr(6));
      continue;
    }
    if (in.find_first_not_of(' ') == std::string::npos) t = 298.15;
    else t = std::stod(in);
    if (t == 0) {
      o += " Error: Fermi level is ill-defined at 0 K! Any value between E_HOMO and E_LUMO may be acceptable. Press ENTER button to return\n";
      continue;
    }
    double lo, hi;
    if (wt == 0) {
      lo = e(ih);
      hi = e(ih + 1);
    } else {
      lo = std::min(e(ih), e(ihb));
      hi = std::max(e(ih + 1), e(ihb + 1));
    }
    if (hi == 0) {
      o += " Warning: This file does not contain actually calculated unoccupied orbitals! The result is meaningless!\n Press ENTER button to return\n";
      break;
    }
    o += " Starting bisection method to determine Fermi level\n";
    o += " Expected number of electrons:" + fmt_F(nelec, 10, 1) + "\n";
    o += " Convergence threshold of deviation to expected number of electrons:" + detail::fmt_1PE(thres, 10, 1, 2) + "\n";
    o += " Initial lower and upper limits:" + fmt_F(lo, 14, 8) + fmt_F(hi, 14, 8) + " Hartree\n";
    o += " Corresponding number of electrons:" + fmt_F(nelec_ef(lo, t), 18, 8) + fmt_F(nelec_ef(hi, t), 18, 8) + "\n \n";
    for (int iter = 1;; ++iter) {
      const double ef = (lo + hi) / 2.0, ne = nelec_ef(ef, t);
      o += " Iter:" + fmt_I(iter, 5) + "  Nelec:" + fmt_F(ne, 16, 8) + "  Dev.:" + fmt_D(ne - nelec, 13, 5) + "  Ef:" + fmt_F(ef, 14, 8) + " a.u.\n";
      if (iter >= 1000) {
        o += " Error: Number of electrons failed to converge to 1E-6 within 1000 iterations!\n";
        break;
      } else if (std::abs(ne - nelec) < thres) {
        o += " Converged! Fermi level is" + fmt_F(ef, 14, 8) + " Hartree" + fmt_F(ef * kAu2eV, 14, 6) + " eV\n";
        break;
      }
      if (ne > nelec) {
        hi = ef;
        if (nelec_ef(lo, t) > nelec) {
          lo -= 0.01;
          o += " Decrease lower limit by 0.01 to " + fmt_F(lo, 16, 8) + " a.u.\n";
        }
      } else {
        lo = ef;
        if (nelec_ef(hi, t) < nelec) {
          hi += 0.01;
          o += " Increase upper limit by 0.01 to " + fmt_F(hi, 16, 8) + " a.u.\n";
        }
      }
    }
  }
  return o;
}

std::string sph_atom_radial_density_text(const Wavefunction& w, std::map<std::string, std::string>* files, int nthreads) {
  constexpr int nsph = 2030, nrad = 200;
  constexpr double trunc = 1e-8;
  std::vector<Vec3> dirs;
  std::vector<double> wt;
  lebedev(nsph, dirs, wt);
  std::vector<Vec3> pts;
  pts.reserve(static_cast<size_t>(nsph) * nrad);
  for (int ir = 1; ir <= nrad; ++ir) {
    const double x = std::cos(ir * kPi / (nrad + 1)), r = (1 + x) / (1 - x);
    for (const auto& d : dirs) pts.push_back({d[0] * r, d[1] * r, d[2] * r});
  }
  FuncParams par;
  const Eigen::VectorXd v = func_values(w, 1, par, pts, nthreads);
  std::vector<double> avg(static_cast<size_t>(nrad), 0.0);
  for (int ir = 0; ir < nrad; ++ir) {
    double t = 0;
    for (int k = 0; k < nsph; ++k) t += v(static_cast<Eigen::Index>(ir) * nsph + k) * wt[static_cast<size_t>(k)];
    avg[static_cast<size_t>(ir)] = t;
  }
  int n = 0;
  for (int ir = nrad - 1; ir >= 0; --ir)
    if (avg[static_cast<size_t>(ir)] > trunc) ++n;
  std::string f = "else if (iele==" + fmt_I(w.atoms.at(0).Z, 3) + ") then  !\n\tnpt=" + fmt_I(n, 5) + "\n";
  n = 0;
  for (int ir = nrad - 1; ir >= 0; --ir)
    if (avg[static_cast<size_t>(ir)] > trunc) f += "\trhoarr(" + fmt_I(++n, 3) + ")=" + fmt_F(avg[static_cast<size_t>(ir)], 25, 10) + "D0\n";
  if (files) (*files)["sphavgval.txt"] = f;
  return " Calculating...\n The result has been output to sphavgval.txt in current folder\n"
         " The second column is radial distance (Bohr), the third column is value\n";
}

std::string function_moment_text(const Wavefunction& w, const std::vector<std::string>& inputs, int nthreads) {
  int ifunc = 1, iabs = 0;
  FuncParams par;
  par.esp_code = EspCode::Old;
  Vec3 cen{0, 0, 0};
  std::string o;
  for (const auto& in : inputs) {
    const size_t c = in.find(':');
    const int isel = std::stoi(in.substr(0, c));
    const std::string arg = c == std::string::npos ? "" : in.substr(c + 1);
    if (isel == 0) break;
    if (isel == -1) {
      iabs = 1 - iabs;
      continue;
    }
    if (isel == 3) {
      par = select_function(w, arg, ifunc);
      continue;
    }
    if (isel == 4) {
      const auto v = split(arg, ',');
      for (size_t k = 0; k < 3; ++k) cen[k] = std::stod(v.at(k)) / kBohrToAngstrom;
      continue;
    }
    if (isel != 1 && isel != 2 && isel != 5) throw std::invalid_argument("200 -> 11: unknown option " + in);
    const MolecularGrid g = becke_grid(w, 75, 434, 10.0, nthreads);
    o += grid_header(g);
    const Eigen::VectorXd fv = func_values(w, ifunc, par, g.pts, nthreads);
    double intval = 0, rc[3] = {0, 0, 0};
    double m1[3] = {0, 0, 0}, m2[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
    int last = -1;
    for (size_t i = 0; i < g.pts.size(); ++i) {
      if (g.atom[i] != last) o += processing(w, last = g.atom[i]);
      double t = fv(static_cast<Eigen::Index>(i)) * g.w_grid[i] * g.w_becke[i];
      const double x = g.pts[i][0] - cen[0], y = g.pts[i][1] - cen[1], z = g.pts[i][2] - cen[2];
      if (isel == 5 || iabs == 1) t = std::abs(t);
      intval += t;
      m1[0] += x * t;
      m1[1] += y * t;
      m1[2] += z * t;
      m2[0][0] += x * x * t;
      m2[1][1] += y * y * t;
      m2[2][2] += z * z * t;
      m2[0][1] += x * y * t;
      m2[1][2] += y * z * t;
      m2[0][2] += x * z * t;
      rc[0] += g.pts[i][0] * t;
      rc[1] += g.pts[i][1] * t;
      rc[2] += g.pts[i][2] * t;
    }
    o += " Calculation took up wall clock time         0 s\n\n";
    auto E = [](double x) { return detail::fmt_1PE(x, 16, 8, 2); };
    if (isel == 1) {
      m2[2][0] = m2[0][2];
      m2[1][0] = m2[0][1];
      m2[2][1] = m2[1][2];
      o += " Note: Unless otherwise specified, all data shown below are in a.u.\n\n Integral over whole space:" + E(intval) + "\n\n";
      o += " The first moment:\n X= " + E(m1[0]) + "   Y= " + E(m1[1]) + "   Z= " + E(m1[2]) + "\n";
      // the original prints sum(moment1**2) as "Norm"; openMTF prints the norm (bug fix, see the P6-R ledger)
      o += " Norm= " + E(std::sqrt(m1[0] * m1[0] + m1[1] * m1[1] + m1[2] * m1[2])) + "\n\n";
      o += " The second moment:\n";
      const char* lab[3][3] = {{"XX", "XY", "XZ"}, {"YX", "YY", "YZ"}, {"ZX", "ZY", "ZZ"}};
      for (int r = 0; r < 3; ++r)
        o += std::string(" ") + lab[r][0] + "=" + E(m2[r][0]) + "   " + lab[r][1] + "=" + E(m2[r][1]) + "   " + lab[r][2] + "=" + E(m2[r][2]) + "\n";
      Eigen::Matrix3d M;
      for (int r = 0; r < 3; ++r)
        for (int q = 0; q < 3; ++q) M(r, q) = m2[r][q];
      const Eigen::Vector3d ev = Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d>(M, Eigen::EigenvaluesOnly).eigenvalues();
      o += " Eigenvalues:" + E(ev(0)) + E(ev(1)) + E(ev(2)) + "\n";
      o += " Sum of eigenvalues (trace of the second moment tensor):" + E(ev.sum()) + "\n";
      o += " Anisotropy:" + E(ev(2) - (ev(0) + ev(1)) / 2.0) + "\n\n";
      const double rg = std::sqrt((m2[0][0] + m2[1][1] + m2[2][2]) / intval);
      o += " Radius of gyration:" + E(rg) + " Bohr " + E(rg * kBohrToAngstrom) + " Angstrom\n";
      o += "\n Spatial extent of the function <r^2>:" + fmt_F(ev.sum(), 16, 6) + "\n";
      if (ifunc == 1) {
        double q[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
        for (const auto& a : w.atoms) {
          const double x = a.xyz_bohr[0] - cen[0], y = a.xyz_bohr[1] - cen[1], z = a.xyz_bohr[2] - cen[2], t = a.nuclear_charge;
          q[0][0] += x * x * t;
          q[1][1] += y * y * t;
          q[2][2] += z * z * t;
          q[0][1] += x * y * t;
          q[1][2] += y * z * t;
          q[0][2] += x * z * t;
        }
        q[2][0] = q[0][2];
        q[1][0] = q[0][1];
        q[2][1] = q[1][2];
        auto block = [&](double sgn) {
          std::string b;
          for (int r = 0; r < 3; ++r)
            b += std::string(" ") + lab[r][0] + "=" + fmt_F(q[r][0] - sgn * m2[r][0], 16, 8) + "   " + lab[r][1] + "=" +
                 fmt_F(q[r][1] - sgn * m2[r][1], 16, 8) + "   " + lab[r][2] + "=" + fmt_F(q[r][2] - sgn * m2[r][2], 16, 8) + "\n";
          return b;
        };
        // the original subtracts the second moment after diagmat has overwritten it with its eigenvalues (bug); openMTF
        // subtracts the second moment itself (see the P6-R ledger)
        o += " \n The quadrupole moment of nuclear charges:\n" + block(0) + " \n The quadrupole moment of the system:\n" + block(1);
      }
    } else {
      for (double& x : rc) x /= intval;
      if (isel == 2) o += " Integral of the function:" + E(intval) + " a.u.\n\n Center of the function:\n";
      else o += " Integral of the absolute of the function:" + E(intval) + " a.u.\n\n Center of the absolute of the function:\n";
      o += " X=" + fmt_F(rc[0] * kBohrToAngstrom, 16, 8) + " Y=" + fmt_F(rc[1] * kBohrToAngstrom, 16, 8) + " Z=" +
           fmt_F(rc[2] * kBohrToAngstrom, 16, 8) + " Angstrom\n\n Use this center for subsequent calculations? (y/n)\n";
      if (arg == "y") cen = {rc[0], rc[1], rc[2]};
    }
  }
  return o;
}

std::string sdi_text(const Wavefunction& w, const std::vector<std::string>& inputs, int nthreads, const MemoryGrid* mem) {
  if (w.cell.dims > 0) return " Error: PBC has not been supported by this function yet!\n";
  double expfac = 2.0;
  std::string o;
  for (const auto& in : inputs) {
    const size_t c = in.find(':');
    const int isel = std::stoi(in.substr(0, c));
    const std::string arg = c == std::string::npos ? "" : in.substr(c + 1);
    if (isel == 0) break;
    if (isel == -1) {
      expfac = std::stod(arg);
      continue;
    }
    if (isel == 1) {
      int ifunc = 1;
      const FuncParams par = select_function(w, arg, ifunc);
      const MolecularGrid g = becke_grid(w, 75, 434, 10.0, nthreads);
      o += grid_header(g);
      const Eigen::VectorXd fv = func_values(w, ifunc, par, g.pts, nthreads);
      double vabs = 0, v2 = 0;
      int last = -1;
      for (size_t i = 0; i < g.pts.size(); ++i) {
        if (g.atom[i] != last) o += processing(w, last = g.atom[i]);
        const double f = std::abs(fv(static_cast<Eigen::Index>(i)));
        vabs += f * g.w_grid[i] * g.w_becke[i];
        v2 += std::pow(f, expfac) * g.w_grid[i] * g.w_becke[i];
      }
      v2 /= std::pow(vabs, expfac);
      o += " Calculation took up wall clock time         0 s\n\n Spatial delocalization index is" + fmt_F(1.0 / std::sqrt(v2), 12, 6) + "\n";
    } else if (isel == 2) {
      o += " Input indices of the orbitals to calculate SDI, e.g. 2,3,7-10\n";
      const std::vector<int> orbs = detail::str2arr(arg);
      // iautointgrid = 1: 30 radial, 302 angular points, radcut 15 Bohr
      const MolecularGrid g = becke_grid(w, 30, 302, 15.0, nthreads);
      o += grid_header(g);
      std::vector<int> idx;
      for (int k : orbs) {
        if (k < 1 || k > w.nmo()) throw std::invalid_argument("orbital index out of range");
        idx.push_back(k - 1);
      }
      EvalOptions opt;
      opt.nthreads = nthreads;
      const Eigen::MatrixXd phi = orbital_values(w, g.pts, idx, opt);
      // the original accumulates into an array of the size of the selection indexed by orbital (bug); openMTF gives
      // each selected orbital its own value (see the P6-R ledger)
      std::vector<double> sdi(idx.size(), 0.0);
      int last = -1;
      for (size_t i = 0; i < g.pts.size(); ++i) {
        if (g.atom[i] != last) o += processing(w, last = g.atom[i]);
        for (size_t k = 0; k < idx.size(); ++k) {
          const double d = phi(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(k));
          sdi[k] += std::pow(d * d, expfac) * g.w_grid[i] * g.w_becke[i];
        }
      }
      o += " Calculation took up wall clock time         0 s\n \n";
      for (size_t k = 0; k < idx.size(); ++k) o += " SDI of orbital" + fmt_I(orbs[k], 6) + ":" + fmt_F(1.0 / std::sqrt(sdi[k]), 10, 4) + "\n";
      o += " \n Note: The unit of SDI of orbital density is a.u.\n";
    } else if (isel == 3 && mem) {
      const GridSpec& g = mem->grid;
      const double dvol = std::abs(g.dx * g.dy * g.dz);  // calc_dvol
      const double sumall = mem->values.cwiseAbs().sum(), vint = sumall * dvol;
      o += " Differential element:" + fmt_F(dvol, 15, 10) + " Bohr^3\n Sum of all values of grid data:" + detail::fmt_1PE(sumall, 16, 8, 2) +
           "\n Integral of absolute value of grid data:" + detail::fmt_1PE(vint, 16, 8, 2) + "\n";
      double s2 = 0;
      for (Eigen::Index p = 0; p < mem->values.size(); ++p) s2 += std::pow(std::abs(mem->values(p) / vint), expfac);
      o += "\n Spatial delocalization index is" + fmt_F(1.0 / std::sqrt(s2 * dvol), 12, 6) + "\n";
    } else {
      throw std::invalid_argument("200 -> 19: unsupported option " + in);
    }
    break;  // the original leaves the function after one calculation
  }
  return o;
}

std::string cvb_text(const Wavefunction& w, int iD, int iH, int iA, int nthreads) {
  constexpr int npt = 6000;
  std::string o = " Original paper of CVB index: Theor. Chem. Acc., 104, 13 (2000)\n \n"
                  " ------ Calculating core-valence bifurcation (CVB) and related quantities -----\n"
                  " Input index of donor atom, hydrogen and acceptor atom in the H-bond (D-H...A)\n For example: 1,3,4\n";
  double cvd = 0, cvxd = 0, cva = 0, cvxa = 0, dha = 0, dhax = 0;
  for (int itime = 1; itime <= 2; ++itime) {
    const Vec3 org = w.atoms.at(static_cast<size_t>(iH - 1)).xyz_bohr;
    const Vec3 end = w.atoms.at(static_cast<size_t>((itime == 1 ? iD : iA) - 1)).xyz_bohr;
    const double tx = (end[0] - org[0]) / npt, ty = (end[1] - org[1]) / npt, tz = (end[2] - org[2]) / npt;
    const double tr = std::sqrt(tx * tx + ty * ty + tz * tz);
    std::vector<Vec3> pts(npt);
    std::vector<double> ex(npt);
    for (int i = 1; i <= npt; ++i) {
      pts[static_cast<size_t>(i - 1)] = {org[0] + (i - 1) * tx, org[1] + (i - 1) * ty, org[2] + (i - 1) * tz};
      ex[static_cast<size_t>(i - 1)] = i * tr;
    }
    FuncParams par;
    const Eigen::VectorXd ey = func_values(w, 9, par, pts, nthreads);
    for (int i = 2; i <= npt - 1; ++i) {
      const double go = ey(i - 1) - ey(i - 2), gn = ey(i) - ey(i - 1);
      if (go * gn < 0 && gn > go) {
        if (itime == 1) {
          cvd = ey(i - 1), cvxd = ex[static_cast<size_t>(i - 1)];
          break;
        } else if (dhax == 0) {
          dha = ey(i - 1), dhax = ex[static_cast<size_t>(i - 1)];
        } else {
          cva = ey(i - 1), cvxa = ex[static_cast<size_t>(i - 1)];
          break;
        }
      }
    }
    if (itime == 1) {
      o += " Core-valence bifurcation value at donor, ELF(C-V,D):" + fmt_F(cvd, 8, 4) + "\n";
      o += " Distance between corresponding minimum and the hydrogen:" + fmt_F(cvxd * kBohrToAngstrom, 8, 3) + " Angstrom\n \n";
    } else {
      o += " Core-valence bifurcation value at acceptor, ELF(C-V,A):" + fmt_F(cva, 8, 4) + "\n";
      o += " Distance between corresponding minimum and the hydrogen:" + fmt_F(cvxa * kBohrToAngstrom, 8, 3) + " Angstrom\n \n";
      o += " Bifurcation value at H-bond, ELF(DH-A):" + fmt_F(dha, 8, 4) + "\n";
      o += " Distance between corresponding minimum and the hydrogen:" + fmt_F(dhax * kBohrToAngstrom, 8, 3) + " Angstrom\n \n";
    }
  }
  o += " The CVB index, namely ELF(C-V,D) - ELF(DH-A):" + fmt_F(cvd - dha, 12, 6) + "\n";
  return o;
}

std::string rdf_text(const Wavefunction& w, const std::vector<std::string>& inputs, std::map<std::string, std::string>* files, int nthreads) {
  int ifunc = 1, nsph = 2030, nrad = 500;
  FuncParams par;
  par.esp_code = EspCode::Old;
  Vec3 cen{0, 0, 0};
  double rlow = 0, rhigh = 5.0 / kBohrToAngstrom;
  std::string o;
  std::vector<double> radpos, radval, intval, sphavg;
  bool post = false;  // inside the export menu after "0"
  for (const auto& in : inputs) {
    const size_t c = in.find(':');
    const int isel = std::stoi(in.substr(0, c));
    const std::string arg = c == std::string::npos ? "" : in.substr(c + 1);
    if (post) {
      if (isel == 0) {
        post = false;
      } else if (isel == 5 || isel == 6) {
        std::string f;
        const auto& v = isel == 5 ? radval : intval;
        for (int i = 0; i < nrad; ++i) f += fmt_I(i + 1, 7) + fmt_F(radpos[static_cast<size_t>(i)] * kBohrToAngstrom, 12, 4) + fmt_F(v[static_cast<size_t>(i)], 22, 10) + "\n";
        if (files) (*files)[isel == 5 ? "RDF.txt" : "intRDF.txt"] = f;
        o += std::string(" The result has been output to ") + (isel == 5 ? "RDF.txt" : "intRDF.txt") +
             " in current folder\n The second column is radial distance (Angstrom), the third column is value\n";
      } else if (isel == 7) {
        std::string f;
        for (int i = 0; i < nrad; ++i) f += fmt_I(i + 1, 7) + fmt_F(radpos[static_cast<size_t>(i)], 12, 6) + fmt_F(sphavg[static_cast<size_t>(i)], 18, 7) + "\n";
        if (files) (*files)["sphavgval.txt"] = f;
        o += " The result has been output to sphavgval.txt in current folder\n The second column is radial distance (Bohr), the third column is value\n";
      } else if (isel != -1) {
        throw std::invalid_argument("200 -> 5: plotting options are not available (" + in + ")");
      }
      continue;
    }
    if (isel == -1) break;
    if (isel == 1) {
      par = select_function(w, arg, ifunc);
    } else if (isel == 2) {
      const auto v = split(arg, ',');
      for (size_t k = 0; k < 3; ++k) cen[k] = std::stod(v.at(k)) / kBohrToAngstrom;
    } else if (isel == 3) {
      const auto v = split(arg, ',');
      rlow = std::stod(v.at(0)) / kBohrToAngstrom;
      rhigh = std::stod(v.at(1)) / kBohrToAngstrom;
    } else if (isel == 4) {
      nsph = std::stoi(arg);
    } else if (isel == 5) {
      nrad = std::stoi(arg);
    } else if (isel == 0) {
      std::vector<Vec3> dirs;
      std::vector<double> wt;
      lebedev(nsph, dirs, wt);
      const double stp = (rhigh - rlow) / (nrad - 1);
      std::vector<Vec3> pts;
      pts.reserve(static_cast<size_t>(nsph) * static_cast<size_t>(nrad));
      radpos.assign(static_cast<size_t>(nrad), 0);
      for (int i = 0; i < nrad; ++i) {
        const double r = rlow + i * stp;
        radpos[static_cast<size_t>(i)] = r;
        for (const auto& d : dirs) pts.push_back({d[0] * r + cen[0], d[1] * r + cen[1], d[2] * r + cen[2]});
      }
      const Eigen::VectorXd fv = func_values(w, ifunc, par, pts, nthreads);
      radval.assign(static_cast<size_t>(nrad), 0);
      sphavg.assign(static_cast<size_t>(nrad), 0);
      for (int i = 0; i < nrad; ++i) {
        double t = 0;
        for (int k = 0; k < nsph; ++k) t += fv(static_cast<Eigen::Index>(i) * nsph + k) * wt[static_cast<size_t>(k)];
        const double r = radpos[static_cast<size_t>(i)];
        radval[static_cast<size_t>(i)] = 4 * kPi * t * r * r;
        sphavg[static_cast<size_t>(i)] = t;
      }
      intval.assign(static_cast<size_t>(nrad), 0);
      for (int i = 1; i < nrad; ++i) intval[static_cast<size_t>(i)] = intval[static_cast<size_t>(i - 1)] + radval[static_cast<size_t>(i - 1)] * stp;
      o += " Calculating...\n Integrating the RDF in the specified range is" + fmt_F(intval.back(), 22, 10) + "\n \n";
      post = true;
    }
  }
  return o;
}

std::string integrate_difference_text(const Wavefunction& w, int itype, const std::string& func, const std::string& path2,
                                      double denscut, int nthreads) {
  std::string o = itype == 1 ? " Note: The integrand is (f_wfn1 - f_wfn2)**2\n" : " Note: The integrand is |f_wfn1 - f_wfn2|\n";
  if (w.format != "wfn" && w.format != "wfx")
    o += " Hint: If you use .wfx or .wfn file as input instead, the calculation speed may be improved significantly!\n";
  o += " \n Select the function to be integrated over the whole space\n";
  int ifunc = 1;
  const FuncParams par = select_function(w, func, ifunc);
  o += " \n Input the filename of another wavefunction file, e.g. C:\\yuri.wfn\n \n"
       " Input density cutoff (e.g. 0.5), if electron density of the firstly loaded wavefunction at a point is larger than "
       "this value, then corresponding integration grid will be ignored\n If you do not want to enable this feature, input 0\n";
  const Wavefunction w2 = read_wavefunction(path2);
  const MolecularGrid g = becke_grid(w, 75, 434, 10.0, nthreads);
  o += grid_header(g);
  const Eigen::VectorXd f1 = func_values(w, ifunc, par, g.pts, nthreads), f2 = func_values(w2, ifunc, par, g.pts, nthreads);
  Eigen::VectorXd rho;
  if (denscut != 0 && ifunc != 1) rho = func_values(w, 1, FuncParams{}, g.pts, nthreads);
  double intval = 0, old = 0;
  for (size_t i = 0; i < g.pts.size(); ++i) {
    if (i == 0 || g.atom[i] != g.atom[i - 1]) o += processing(w, g.atom[i]);
    const auto k = static_cast<Eigen::Index>(i);
    bool skip = false;
    if (denscut != 0) skip = (ifunc == 1 ? f1(k) : rho(k)) > denscut;
    if (!skip) {
      const double d = f1(k) - f2(k);
      intval += (itype == 1 ? d * d : std::abs(d)) * g.w_grid[i] * g.w_becke[i];
    }
    if (i + 1 == g.pts.size() || g.atom[i + 1] != g.atom[i]) {
      o += " Accumulated value:" + fmt_F(intval, 20, 10) + "  Current center:" + fmt_F(intval - old, 20, 10) + "\n";
      old = intval;
    }
  }
  o += " Calculation took up wall clock time         0s\n\n Final result:" + fmt_F(intval, 24, 12) + "\n";
  return o;
}

std::string fukui_shannon_text(const Wavefunction& w, const std::string& path2, std::map<std::string, std::string>* files, int nthreads) {
  std::string o = " The first wavefunction file is that you loaded after booting up Multiwfn, now input the path of the second wavefunction file, e.g. C:\\yuri.wfn\n";
  const Wavefunction w2 = read_wavefunction(path2);
  const MolecularGrid g = becke_grid(w, 75, 434, 10.0, nthreads);
  o += "\n" + grid_header(g);
  const Eigen::VectorXd f1 = func_values(w, 1, FuncParams{}, g.pts, nthreads), f2 = func_values(w2, 1, FuncParams{}, g.pts, nthreads);
  double ip = 0, in = 0, op = 0, on = 0;
  long izero = 0, ineg = 0;
  std::string fpos, fneg, fzero;
  // the point index of the files is the index within the atom's full single-centre grid (1-based)
  const long per_atom = static_cast<long>(g.radpot) * g.sphpot;
  long ipt = 0;
  auto line = [&](long idx, const Vec3& p, double acc, double rd, double wg, double wb) {
    return fmt_I(idx, 7) + fmt_F(p[0], 12, 5) + fmt_F(p[1], 12, 5) + fmt_F(p[2], 12, 5) + detail::fmt_1PE(acc, 16, 8, 2) +
           detail::fmt_1PE(rd, 16, 8, 2) + detail::fmt_1PE(wg, 16, 8, 2) + detail::fmt_1PE(wb, 16, 8, 2) + "\n";
  };
  for (size_t i = 0; i < g.pts.size(); ++i) {
    if (i == 0 || g.atom[i] != g.atom[i - 1]) {
      o += "\n" + processing(w, g.atom[i]);
      ipt = static_cast<long>(g.iradcut) * g.sphpot;
    }
    ++ipt;
    (void)per_atom;
    const auto k = static_cast<Eigen::Index>(i);
    const double rd = f1(k) - f2(k);
    double acc = 0;
    if (rd == 0) {
      ++izero;
      fzero += line(ipt, g.pts[i], acc, rd, g.w_grid[i], g.w_becke[i]);
    } else if (rd < 0) {
      ++ineg;
      acc = -std::abs(rd) * std::log(std::abs(rd)) * g.w_grid[i] * g.w_becke[i];
      in += acc;
      fneg += line(ipt, g.pts[i], acc, rd, g.w_grid[i], g.w_becke[i]);
    } else {
      acc = -rd * std::log(rd) * g.w_grid[i] * g.w_becke[i];
      ip += acc;
      fpos += line(ipt, g.pts[i], acc, rd, g.w_grid[i], g.w_becke[i]);
    }
    if (i + 1 == g.pts.size() || g.atom[i + 1] != g.atom[i]) {
      o += " Accumulated (+ delta_rho):" + fmt_F(ip, 20, 10) + "  This cen.:" + fmt_F(ip - op, 20, 10) + "\n";
      o += " Accumulated (- delta_rho):" + fmt_F(in, 20, 10) + "  This cen.:" + fmt_F(in - on, 20, 10) + "\n";
      op = ip;
      on = in;
    }
  }
  o += "\n Calculation took up wall clock time         0s\n\n";
  o += " Final result (based on positive delta_rho):       " + fmt_F(ip, 24, 12) + "\n";
  if (ineg > 0) o += " Final result (based on abs of negative delta_rho):" + fmt_F(in, 24, 12) + "\n";
  o += " \n integrate.txt has been exported to current folder\n Column 1: Index of integration points\n"
       " Columns 2~4: X, Y, Z of integration points in Bohr\n Column 5: Contribution of this point to integral\n"
       " Column 6: Density difference\n Column 7: Lebedev integration weighting\n Column 8: Atom weighting function\n \n";
  if (files) {
    (*files)["integrate.txt"] = fpos;
    if (izero > 0) (*files)["zero_rhodiff.txt"] = fzero;
    if (ineg > 0) (*files)["neg_rhodiff.txt"] = fneg;
  }
  if (izero > 0)
    o += " Note:" + fmt_I(izero, 9) + " points have zero density difference, these points were skipped during calculation. Please check zero_rhodiff.txt in current folder for information of these points\n";
  if (ineg > 0)
    o += " Note:" + fmt_I(ineg, 9) + " points have negative density difference, their absolute values were considered during integration. Please check neg_rhodiff.txt in current folder for information of these points\n";
  return o;
}

namespace {

/// gencalchessmat(ider, ...) of a function without analytic derivatives, at many points: value, gradient (order >= 1)
/// and Laplacian (order 2) by central differences
struct SampledFunction {
  Eigen::VectorXd value, laplacian;
  Eigen::MatrixX3d gradient;
  void scale(double f) { value *= f, laplacian *= f, gradient *= f; }
};
SampledFunction sample_function(const Wavefunction& w, Func f, const FuncParams& par, const std::vector<Vec3>& pts, int order,
                                const EvalOptions& eo) {
  constexpr double diff = 8e-4, denom = 2 * diff;
  auto shifted = [&](int c, double step) {
    std::vector<Vec3> q = pts;
    for (Vec3& p : q) p[static_cast<size_t>(c)] += step;
    return evaluate(w, f, q, par, eo);
  };
  SampledFunction r;
  r.value = evaluate(w, f, pts, par, eo);
  if (order >= 1) {
    r.gradient.resize(r.value.size(), 3);
    for (int c = 0; c < 3; ++c) r.gradient.col(c) = (shifted(c, diff) - shifted(c, -diff)) / denom;
  }
  if (order >= 2) {
    r.laplacian = Eigen::VectorXd::Zero(r.value.size());
    for (int c = 0; c < 3; ++c)
      r.laplacian += (shifted(c, 2 * diff) - 2 * r.value + shifted(c, -2 * diff)) / (denom * denom);
  }
  return r;
}

double energy_information(int info, const SampledFunction& e, const SampledFunction& e0, Eigen::Index i) {
  const double v = e.value(i);
  switch (info) {
    case 1: return -v * std::log(v);
    case 2: return e.gradient.row(i).squaredNorm() / v;
    case 3: return -e.laplacian(i) * std::log(v);
    case 4: return v * std::log(v / e0.value(i));
    case 5: return v * (e.gradient.row(i) / v - e0.gradient.row(i) / e0.value(i)).squaredNorm();
    default: return e.laplacian(i) * std::log(v / e0.value(i));
  }
}

}  // namespace

std::string energy_information_text(const Wavefunction& w, const EnergyInfoOptions& opt, std::map<std::string, std::string>* files,
                                    int nthreads) {
  static const std::map<int, int> user_functions{{1, 11}, {3, 68}, {4, 1000}, {5, 5}, {6, 114}, {7, 69}, {-7, -69}};
  if (opt.info < 1 || opt.info > 6) throw std::invalid_argument("energy information: type must be 1..6");
  FuncParams par = opt.par;
  Func f = Func::User;
  if (opt.density == 2) f = Func::KineticK;
  else if (opt.density == -2) f = Func::KineticG;
  else if (const auto it = user_functions.find(opt.density); it != user_functions.end()) par.user.id = it->second;
  else throw std::invalid_argument("energy information: energy density must be 1..7, -2 or -7");
  const bool relative = opt.info >= 4;
  if (relative && !opt.reference) throw std::invalid_argument("energy information 4-6 needs the reference state");
  if (w.cell.dims > 0 && (opt.grid.empty() || opt.scaled))
    throw std::invalid_argument("energy information: the Becke integration does not support periodic systems");
  const int order = opt.info == 1 || opt.info == 4 ? 0 : opt.info == 2 || opt.info == 5 ? 1 : 2;
  EvalOptions eo;
  eo.nthreads = nthreads;

  std::string o;
  GridSpec gs;
  if (!opt.grid.empty()) gs = setgrid_from(w, opt.grid, 6.0, o);
  double norm = 1, norm0 = 1;
  MolecularGrid g;
  if (opt.grid.empty() || opt.scaled) {
    g = becke_grid(w, 75, 434, 10.0, nthreads);
    o += grid_header(g);
  }
  auto integral = [&](const Wavefunction& x) {
    const Eigen::VectorXd v = evaluate(x, f, g.pts, par, eo);
    double t = 0;
    for (size_t i = 0; i < g.pts.size(); ++i) t += v(static_cast<Eigen::Index>(i)) * g.w_grid[i] * g.w_becke[i];
    return t;
  };
  if (opt.scaled) {
    o += " Calculating integral of energy density over whole space...\n";
    norm = integral(w);
    o += " Integral of present system:" + detail::fmt_1PE(norm, 20, 10, 2) + "\n";
    if (relative) {
      norm0 = integral(*opt.reference);
      o += " Integral of reference system:" + detail::fmt_1PE(norm0, 20, 10, 2) + "\n";
    }
    o += " \n Start formal calculation\n";
  }
  auto evaluate_information = [&](const std::vector<Vec3>& pts) {
    SampledFunction e = sample_function(w, f, par, pts, order, eo), e0;
    if (relative) e0 = sample_function(*opt.reference, f, par, pts, std::min(order, 1), eo);
    if (opt.scaled) e.scale(1 / norm), e0.scale(1 / norm0);
    Eigen::VectorXd r(e.value.size());
    for (Eigen::Index i = 0; i < r.size(); ++i) r(i) = energy_information(opt.info, e, e0, i);
    return r;
  };

  if (!opt.grid.empty()) {
    std::vector<Vec3> pts;
    pts.reserve(static_cast<size_t>(gs.nx) * static_cast<size_t>(gs.ny) * static_cast<size_t>(gs.nz));
    for (int k = 0; k < gs.nz; ++k)
      for (int j = 0; j < gs.ny; ++j)
        for (int i = 0; i < gs.nx; ++i) pts.push_back(gs.point(i, j, k));
    const Eigen::VectorXd v = evaluate_information(pts);
    if (files) (*files)["ITA.cub"] = cube_text(w, gs, v);
    return o + " Exporting ITA.cub in current folder\n Done!\n";
  }
  const Eigen::VectorXd v = evaluate_information(g.pts);
  std::vector<double> center(static_cast<size_t>(w.natoms()), 0.0);
  for (size_t i = 0; i < g.pts.size(); ++i)
    center[static_cast<size_t>(g.atom[i])] += v(static_cast<Eigen::Index>(i)) * g.w_grid[i] * g.w_becke[i];
  double total = 0;
  for (int i = 0; i < w.natoms(); ++i) {
    const double c = center[static_cast<size_t>(i)];
    total += c;
    o += processing(w, i) + " Contribution of center" + fmt_I(i + 1, 6) + ":" + detail::fmt_1PE(c, 20, 10, 2) + "\n";
  }
  return o + " Note: The center contributions correspond to Becke partition\n\n Result is" + detail::fmt_1PE(total, 20, 10, 2) + "\n";
}

std::string kinetic_functionals_text(const Wavefunction& w, int nthreads) {
  if (w.cell.dims > 0) throw std::invalid_argument("1000 -> 92 does not support periodic systems");
  const double nelec = w.n_electrons();
  const MolecularGrid g = becke_grid(w, 75, 434, 10.0, nthreads);
  std::string o = grid_header(g);
  const detail::OccupiedOrbitals occ(w);
  std::vector<std::array<double, 25>> val(g.pts.size());
#pragma omp parallel for num_threads(nthreads) schedule(dynamic, 256)
  for (long ip = 0; ip < static_cast<long>(g.pts.size()); ++ip) {
    Eigen::MatrixXd G, Phi, tmp;
    detail::gtf_block(w, g.pts[static_cast<size_t>(ip)], 1, -40.0, G);
    occ.eval(w, G, Phi, tmp);
    val[static_cast<size_t>(ip)] = detail::kinetic_energy_densities(w, g.pts[static_cast<size_t>(ip)], Phi, nelec, false, 0);
  }
  std::array<double, 25> in{};
  for (size_t i = 0; i < g.pts.size(); ++i) {
    if (i == 0 || g.atom[i] != g.atom[i - 1]) o += processing(w, g.atom[i]);
    for (int k = 2; k <= 24; ++k) in[static_cast<size_t>(k)] += val[i][static_cast<size_t>(k)] * g.w_grid[i] * g.w_becke[i];
  }
  const char* nm[25] = {"", "", "Lagrangian):  ", "Thomas-Fermi):", "Weizsacker):  ", "GEA2):        ", "TF5W):        ",
                        "TFvW):        ", "TF9W):        ", "TF-N):        ", "Pearson):     ", "DK Pade):     ", "LLP):         ",
                        "OL1):         ", "OL2):         ", "Thakkar):     ", "Becke86A):    ", "Becke86B):    ", "DK87):        ",
                        "PW86):        ", "PW91):        ", "LG94):        ", "ABSP):        ", "GR):          ", "GEA4):        "};
  for (int k = 2; k <= 24; ++k) o += " KED" + fmt_I(k, 3) + "(" + nm[k] + fmt_F(in[static_cast<size_t>(k)], 20, 10) + "\n";
  o += " Press ENTER button to continue\n";
  return o;
}

std::string becke_points_text(const Wavefunction& w, bool weights, std::map<std::string, std::string>* files, int nthreads) {
  std::string o = " See Appendix 6 of Multiwfn manual for detail of this function\n \n Also export Becke's integration weights? (y/n)\n";
  const MolecularGrid g = becke_grid(w, 75, 434, 10.0, nthreads);
  o += grid_header(g);
  o += weights ? " Calculating and exporting, please wait...\n" : " Exporting, please wait...\n";
  std::string f;
  f.reserve(g.pts.size() * 96);
  for (size_t i = 0; i < g.pts.size(); ++i) {
    f += fmt_I(g.atom[i] + 1, 6) + fmt_E(g.pts[i][0], 16, 8) + fmt_E(g.pts[i][1], 16, 8) + fmt_E(g.pts[i][2], 16, 8) + fmt_E(g.w_grid[i], 16, 8);
    if (weights) f += fmt_E(g.w_becke[i], 16, 8);
    f += "\n";
  }
  if (files) (*files)["intpt.txt"] = f;
  o += " Done! All Becke's integration points have been exported to intpt.txt in current folder\n"
       " Column 1: Index of the atom that the point belongs to\n Column 2/3/4: X/Y/Z coordinate of the point in Bohr\n"
       " Column 5: Single center integration weight (second kind Gauss-Chebyshev for radial part and Lebedev for angular part\n";
  if (weights) o += " Column 6: Becke's integration weight\n";
  return o;
}

std::string atomic_rad_file_text(const Wavefunction& w) {
  constexpr int nsph = 974, nrad = 200;
  std::vector<Vec3> dirs;
  std::vector<double> wt;
  lebedev(nsph, dirs, wt);
  std::vector<Vec3> pts;
  std::vector<double> rpos(nrad);
  for (int ir = 1; ir <= nrad; ++ir) {
    const double x = std::cos(ir * kPi / (nrad + 1)), r = (1 + x) / (1 - x);
    rpos[static_cast<size_t>(ir - 1)] = r;
    for (const auto& d : dirs) pts.push_back({d[0] * r, d[1] * r, d[2] * r});
  }
  const Eigen::VectorXd v = func_values(w, 1, FuncParams{}, pts, 1);
  std::vector<double> avg(nrad, 0.0);
  for (int ir = 0; ir < nrad; ++ir)
    for (int k = 0; k < nsph; ++k) avg[static_cast<size_t>(ir)] += v(static_cast<Eigen::Index>(ir) * nsph + k) * wt[static_cast<size_t>(k)];
  int n = 0;
  for (double a : avg)
    if (a > 1e-8) ++n;
  std::string f = fmt_I(n, 12) + "\n";
  for (int ir = nrad - 1; ir >= 0; --ir)
    if (avg[static_cast<size_t>(ir)] > 1e-8) f += fmt_F(rpos[static_cast<size_t>(ir)], 20, 12) + fmt_E(avg[static_cast<size_t>(ir)], 18, 10) + "\n";
  return f;
}

std::string multi_orbital_cube_text(const Wavefunction& w, const std::string& sel, const std::string& grid, int mode,
                                    std::map<std::string, std::string>* files, int nthreads) {
  std::string o = " Input orbital index. e.g. 1,3-6,8,10-11 denotes 1,3,4,5,6,8,10,11\n";
  if (w.basis && (w.kind == WfnKind::RestrictedSD || w.kind == WfnKind::UnrestrictedSD)) {
    if (w.kind == WfnKind::RestrictedSD)
      o += " You can also input for example: (quotation marks should not be inputted)\n \"h\" for HOMO, \"h-5\" for HOMO-5, \"l\" for LUMO, \"l+3\" for LUMO+3\n";
    else
      o += " You can also input for example: (quotation marks should not be inputted)\n \"ha\" for HOMO(alpha), \"hb\" for HOMO(beta), \"hb-5\" for HOMO(beta)-5\n"
           " \"la\" for LUMO(alpha), \"lb\" for LUMO(beta), \"la+3\" for LUMO(alpha)+3\n";
  }
  o += " Input q can return\n";
  if (sel.find('q') != std::string::npos) return o;
  EvalOptions opt;
  opt.nthreads = nthreads;
  auto orb_grid = [&](const GridSpec& g, int iorb) {
    FuncParams par;
    par.orbital = iorb - 1;
    return evaluate_grid(w, Func::OrbitalValue, g, par, opt);
  };
  if (sel.find('h') == std::string::npos && sel.find('l') == std::string::npos) {
    const std::vector<int> orbs = detail::str2arr(sel);
    for (int k : orbs)
      if (k < 1 || k > w.nmo()) return o + " Error: The orbitals you selected exceeded valid range!\n";
    const GridSpec g = setgrid_from(w, grid, 6.0, o);
    o += " \n 1 Output the grid data of these orbitals as separate cube files\n 2 Output the grid data of these orbitals as a single cube file\n";
    if (mode == 1) {
      for (int k : orbs) {
        char nm[32];
        std::snprintf(nm, sizeof nm, "orb%06d.cub", k);
        o += " Calculating and exporting orbital" + fmt_I(k, 6) + "\n";
        if (files) (*files)[nm] = cube_text(w, g, orb_grid(g, k));
        o += " Orbital" + fmt_I(k, 7) + " has been exported to " + nm + " in current folder\n\n";
      }
    } else {
      std::vector<Eigen::VectorXd> v;
      for (int k : orbs) {
        o += " Calculating grid data for orbital" + fmt_I(k, 6) + "...\n";
        v.push_back(orb_grid(g, k));
      }
      o += " \n Exporting cube file, please wait...\n";
      std::string c = " Generated by Multiwfn\n Totally " + fmt_I(static_cast<long long>(g.size()), 12) + " grid points\n";
      c += fmt_I(-w.natoms(), 5) + fmt_F(g.org[0], 12, 6) + fmt_F(g.org[1], 12, 6) + fmt_F(g.org[2], 12, 6) + "\n";
      c += fmt_I(g.nx, 5) + fmt_F(g.dx, 12, 6) + fmt_F(0.0, 12, 6) + fmt_F(0.0, 12, 6) + "\n";
      c += fmt_I(g.ny, 5) + fmt_F(0.0, 12, 6) + fmt_F(g.dy, 12, 6) + fmt_F(0.0, 12, 6) + "\n";
      c += fmt_I(g.nz, 5) + fmt_F(0.0, 12, 6) + fmt_F(0.0, 12, 6) + fmt_F(g.dz, 12, 6) + "\n";
      for (const auto& a : w.atoms)
        c += fmt_I(a.Z, 5) + fmt_F(a.nuclear_charge, 12, 6) + fmt_F(a.xyz_bohr[0], 12, 6) + fmt_F(a.xyz_bohr[1], 12, 6) + fmt_F(a.xyz_bohr[2], 12, 6) + "\n";
      std::vector<int> head{static_cast<int>(orbs.size())};
      head.insert(head.end(), orbs.begin(), orbs.end());
      for (size_t i = 0; i < head.size(); ++i) c += fmt_I(head[i], 5) + ((i + 1) % 10 == 0 || i + 1 == head.size() ? "\n" : "");
      for (int ix = 0; ix < g.nx; ++ix)
        for (int iy = 0; iy < g.ny; ++iy) {
          int n = 0;
          for (int iz = 0; iz < g.nz; ++iz)
            for (const auto& vk : v) {
              double x = vk(ix + static_cast<Eigen::Index>(g.nx) * (iy + static_cast<Eigen::Index>(g.ny) * iz));
              if (std::abs(x) <= 1e-99) x = 0;
              c += detail::fmt_1PE(x, 13, 5, 2);
              if (++n % 6 == 0) c += "\n";
            }
          if (n % 6 != 0) c += "\n";
        }
      if (files) (*files)["orbital.cub"] = c;
      o += " The grid data of the orbitals have been stored to orbital.cub in current folder\n";
    }
  } else {
    if (sel.find(',') != std::string::npos)
      return o + " Error: In this selection mode, you can select only one orbital each time\n Press ENTER button to return\n";
    const int k = orbital_label(w, sel);
    if (k == 0) return o + " Error: The orbital label you inputted is wrong! Please double check\n";
    const GridSpec g = setgrid_from(w, grid, 6.0, o);
    const size_t b = sel.find_first_not_of(' '), e = sel.find_last_not_of(' ');
    const std::string nm = sel.substr(b, e - b + 1) + ".cub";
    o += " Calculating and exporting orbital...\n";
    if (files) (*files)[nm] = cube_text(w, g, orb_grid(g, k));
    o += " Orbital" + fmt_I(k, 7) + " has been exported to " + nm + " in current folder\n";
  }
  return o;
}

std::string lolipop_text(const Wavefunction& w, const std::vector<std::string>& inputs, std::map<std::string, std::string>* files,
                         int nthreads) {
  double intradi = 1.94, grdspc = 0.08, disaway = 0.5;
  constexpr double LOLiso = 0.55, vdwmulti = 0.8;
  std::vector<int> piorb;
  int iside = 0, ioutpt = 0;
  std::string o = " ## Kawaii moe loli, pop, pop!\n";
  static const std::vector<double> vdwr = [] {
    std::vector<double> t(kNumElements + 1, 0.0);
    for (const auto& row : data_table("element_vdwr")) t[static_cast<size_t>(row.at(0))] = row.at(1) / kBohrToAngstrom;
    return t;
  }();
  for (const auto& in : inputs) {
    const size_t c = in.find(':');
    const int isel = std::stoi(in.substr(0, c));
    const std::string arg = c == std::string::npos ? "" : in.substr(c + 1);
    if (isel == -1) break;
    if (isel == 1) piorb = detail::str2arr(arg);
    else if (isel == 2) grdspc = std::stod(arg);
    else if (isel == 3) intradi = std::stod(arg);
    else if (isel == 4) disaway = std::stod(arg);
    else if (isel == 5) iside = std::stoi(arg);
    else if (isel == 6) ioutpt = 1 - ioutpt;
    else if (isel == 7) continue;  // isosurface window (P7)
    else if (isel == 0) {
      if (piorb.empty()) {
        o += " Error: You should use option 1 first to choose which orbitals are pi orbitals\n \n";
        continue;
      }
      const std::vector<int> ring = detail::str2arr(arg);
      const int nr = static_cast<int>(ring.size());
      auto A = [&](int i) -> const Atom& { return w.atoms.at(static_cast<size_t>(ring.at(static_cast<size_t>(i)) - 1)); };
      double cen[3] = {0, 0, 0};
      for (int k = 0; k < 3; ++k) {
        double sum = 0;
        for (int i = 0; i < nr; ++i) sum += A(i).xyz_bohr[static_cast<size_t>(k)];
        cen[k] = sum / nr;
      }
      o += " Geometry center of the ring:" + fmt_F(cen[0] * kBohrToAngstrom, 12, 6) + fmt_F(cen[1] * kBohrToAngstrom, 12, 6) +
           fmt_F(cen[2] * kBohrToAngstrom, 12, 6) + " Angstrom\n";
      double org[3], end[3];
      for (int k = 0; k < 3; ++k) {
        org[k] = 1e300, end[k] = -1e300;
        for (int i = 0; i < nr; ++i) {
          const double r = vdwmulti * vdwr[static_cast<size_t>(A(i).Z)];
          end[k] = std::max(end[k], A(i).xyz_bohr[static_cast<size_t>(k)] + r);
          org[k] = std::min(org[k], A(i).xyz_bohr[static_cast<size_t>(k)] - r);
        }
      }
      const double dvol = grdspc * grdspc * grdspc;
      o += " Spatial range of grid data to be calculated:\n";
      const char* ax = "XYZ";
      for (int k = 0; k < 3; ++k) o += std::string(" ") + ax[k] + " is from" + fmt_F(org[k], 10, 4) + "  to" + fmt_F(end[k], 10, 4) + " Bohr\n";
      o += " Differential element:" + fmt_F(dvol, 12, 6) + " Bohr**3\n";
      const int nx = static_cast<int>(std::lround((end[0] - org[0]) / grdspc)) + 1, ny = static_cast<int>(std::lround((end[1] - org[1]) / grdspc)) + 1,
                nz = static_cast<int>(std::lround((end[2] - org[2]) / grdspc)) + 1;
      const GridSpec g = grid_box({org[0], org[1], org[2]}, grdspc, grdspc, grdspc, nx, ny, nz);
      o += " Number of points in x,y,z:" + fmt_I(nx, 6) + fmt_I(ny, 6) + fmt_I(nz, 6) + "  Total:" + fmt_I(static_cast<long long>(nx) * ny * nz, 10) + "\n \n";
      o += " Pi orbitals:\n";
      for (size_t i = 0; i < piorb.size(); ++i) o += fmt_I(piorb[i], 5) + ((i + 1) % 15 == 0 || i + 1 == piorb.size() ? "\n" : "");
      Wavefunction wp = w;  // occupations of all but the pi orbitals set to zero
      for (int i = 0; i < wp.nmo(); ++i)
        if (std::find(piorb.begin(), piorb.end(), i + 1) == piorb.end()) wp.occ[static_cast<size_t>(i)] = 0;
      EvalOptions opt;
      opt.nthreads = nthreads;
      const Eigen::VectorXd lol = evaluate_grid(wp, Func::LOL, g, FuncParams{}, opt);
      o += " \n";
      const Vec3 a1 = A(0).xyz_bohr, a3 = A(2).xyz_bohr, a5 = A(4).xyz_bohr;
      const double dple = (disaway / kBohrToAngstrom) * (disaway / kBohrToAngstrom), dcen = (intradi / kBohrToAngstrom) * (intradi / kBohrToAngstrom);
      // pointABCD(1, 3, 5)
      const double v1x = a3[0] - a1[0], v1y = a3[1] - a1[1], v1z = a3[2] - a1[2], v2x = a5[0] - a1[0], v2y = a5[1] - a1[1], v2z = a5[2] - a1[2];
      const double pA = v1y * v2z - v1z * v2y, pB = -(v1x * v2z - v1z * v2x), pC = v1x * v2y - v1y * v2x;
      const double pD = pA * (-a1[0]) + pB * (-a1[1]) + pC * (-a1[2]);
      const double vn = std::sqrt(pA * pA + pB * pB + pC * pC);
      const double t1[3] = {pA / vn + cen[0], pB / vn + cen[1], pC / vn + cen[2]}, t2[3] = {-pA / vn + cen[0], -pB / vn + cen[1], -pC / vn + cen[2]};
      double accum = 0;
      long ncount = 0;
      std::string pt;
      for (int iz = 0; iz < nz; ++iz)
        for (int iy = 0; iy < ny; ++iy)
          for (int ix = 0; ix < nx; ++ix) {
            const double x = org[0] + grdspc * ix, y = org[1] + grdspc * iy, z = org[2] + grdspc * iz;  // getgridxyz
            const double v = lol(ix + static_cast<Eigen::Index>(nx) * (iy + static_cast<Eigen::Index>(ny) * iz));
            const double t = (pD + pA * x + pB * y + pC * z) / (pA * pA + pB * pB + pC * pC);  // pointprjple
            const double px = x - t * pA, py = y - t * pB, pz = z - t * pC;
            if (v > LOLiso) {
              const double d2 = (x - px) * (x - px) + (y - py) * (y - py) + (z - pz) * (z - pz);
              const double c2 = (px - cen[0]) * (px - cen[0]) + (py - cen[1]) * (py - cen[1]) + (pz - cen[2]) * (pz - cen[2]);
              if (d2 > dple && c2 < dcen) {
                if (iside != 0) {
                  const double e1 = (x - t1[0]) * (x - t1[0]) + (y - t1[1]) * (y - t1[1]) + (z - t1[2]) * (z - t1[2]);
                  const double e2 = (x - t2[0]) * (x - t2[0]) + (y - t2[1]) * (y - t2[1]) + (z - t2[2]) * (z - t2[2]);
                  if ((iside == 1 && e1 > e2) || (iside == 2 && e1 < e2)) continue;
                }
                accum += v;
                ++ncount;
                pt += "C " + fmt_F(x * kBohrToAngstrom, 12, 6) + fmt_F(y * kBohrToAngstrom, 12, 6) + fmt_F(z * kBohrToAngstrom, 12, 6) + "\n";
              }
            }
          }
      o += " Number of points actually considered in the LOLIPOP integration:" + fmt_I(ncount, 10) + "\n";
      if (ioutpt == 1) {
        if (files) (*files)["pt.xyz"] = fmt_I(ncount, 12) + "\nExported by Multiwfn, LOLIPOP value is" + fmt_F(accum * dvol, 12, 6) + "\n" + pt;
        o += " Done! pt.xyz has been exported to current folder. You may use VMD program to load the file to visualize distribution of the points\n\n";
      }
      o += " LOLIPOP value is" + fmt_F(accum * dvol, 12, 6) + "\n";
    }
  }
  return o;
}

std::string orbital_fit_grid_text(const Wavefunction& w, const std::string& cubepath, const std::vector<std::string>& inputs,
                                  std::map<std::string, std::string>* files, int nthreads) {
  std::string o = " \n Input path of a cube file containing density difference (or other kind of grid data), e.g. C:\\rize\\f+.cub\n";
  const Cube cb = read_cube(cubepath);
  o += " Loading finished\n";
  const GridSpec g = grid_box(cb.org, cb.axes[0][0], cb.axes[1][1], cb.axes[2][2], cb.nx, cb.ny, cb.nz);
  const Eigen::Index npt = static_cast<Eigen::Index>(g.size());
  const Eigen::VectorXd& edd = cb.values;  // index i + nx*(j + ny*k) = Fortran column order
  int isetcons = 1, imode = 1;
  double consval = 1;
  size_t k = 0;
  auto next = [&]() -> std::string { return k < inputs.size() ? inputs[k++] : "-1"; };
  EvalOptions opt;
  opt.nthreads = nthreads;
  while (true) {
    const std::string in = next();
    const auto f = split(in, ':');
    const int isel = std::stoi(f.at(0));
    if (isel == -1) break;
    if (isel == 1) {
      if (std::stoi(f.at(1)) == 1) isetcons = 0;
      else isetcons = 1, consval = std::stod(f.at(2));
      continue;
    }
    if (isel == 2) {
      imode = 3 - imode;
      continue;
    }
    // isel == 0
    o += " \n Input index of the orbitals to be taken into account, e.g. 2,3,7-10\n"
         " If pressing ENTER button directly, all orbitals will be taken into account\n"
         " If inputting \"o\", all orbitals with non-zero occupation will be taken into account\n";
    const std::string sel = f.size() > 1 ? f[1] : "";
    std::vector<int> orbs;
    if (sel.find_first_not_of(' ') == std::string::npos) {
      for (int i = 1; i <= w.nmo(); ++i) orbs.push_back(i);
    } else if (sel == "o") {
      for (int i = 1; i <= w.nmo(); ++i)
        if (w.occ[static_cast<size_t>(i - 1)] != 0) orbs.push_back(i);
    } else {
      orbs = detail::str2arr(sel);
    }
    const int norb = static_cast<int>(orbs.size());
    Eigen::MatrixXd og(npt, norb);  // |psi|^2 on the grid
    std::vector<std::string> made;
    if (imode == 1) {
      o += " Calculating orbital density...\n";
      std::vector<Vec3> pts(static_cast<size_t>(npt));
      for (int kz = 0; kz < g.nz; ++kz)
        for (int jy = 0; jy < g.ny; ++jy)
          for (int ix = 0; ix < g.nx; ++ix)
            pts[static_cast<size_t>(ix + static_cast<long>(g.nx) * (jy + static_cast<long>(g.ny) * kz))] = {
                g.org[0] + g.dx * ix, g.org[1] + g.dy * jy, g.org[2] + g.dz * kz};  // getgridxyz
      std::vector<int> idx;
      for (int i : orbs) idx.push_back(i - 1);
      const Eigen::MatrixXd phi = orbital_values(w, pts, idx, opt);
      og = phi.cwiseProduct(phi);
    } else {
      for (int c = 0; c < norb; ++c) {
        char nm[32];
        std::snprintf(nm, sizeof nm, "rho_%05d.cub", orbs[static_cast<size_t>(c)]);
        o += " Calculating orbital density for orbital" + fmt_I(orbs[static_cast<size_t>(c)], 6) + "\n";
        FuncParams par;
        par.orbital = orbs[static_cast<size_t>(c)] - 1;
        Eigen::VectorXd v = evaluate_grid(w, Func::OrbitalValue, g, par, opt);
        v = v.cwiseProduct(v);
        const std::string t = cube_text(w, g, v);
        if (files) (*files)[nm] = t;
        made.push_back(nm);
        // readcube: the values the original uses are those read back from the file
        std::istringstream is(t);
        std::string line;
        for (int h = 0; h < 6 + w.natoms(); ++h) std::getline(is, line);
        for (Eigen::Index p = 0; p < npt;) {
          // file order: x outer, y, z inner
          std::string tok;
          is >> tok;
          const long iz = p % g.nz, iy = (p / g.nz) % g.ny, ix = p / (static_cast<long>(g.nz) * g.ny);
          og(ix + static_cast<long>(g.nx) * (iy + static_cast<long>(g.ny) * iz), c) = std::stod(tok);
          ++p;
        }
      }
    }
    const int ndim = isetcons == 1 ? norb + 1 : norb;
    Eigen::MatrixXd A = Eigen::MatrixXd::Zero(ndim, ndim);
    Eigen::VectorXd B = Eigen::VectorXd::Zero(ndim);
    o += " Calculating fitted coefficients...\n";
    for (int i = 0; i < norb; ++i) {  // sum(a*b) of the original is vectorized (partial sums); Eigen's dot likewise
      for (int j = i; j < norb; ++j) A(i, j) = A(j, i) = og.col(i).dot(og.col(j));
      B(i) = og.col(i).dot(edd);
    }
    if (isetcons == 1) {
      for (int i = 0; i < norb; ++i) A(ndim - 1, i) = A(i, ndim - 1) = 1;
      A(ndim - 1, ndim - 1) = 0;
      B(ndim - 1) = consval;
    }
    const Eigen::VectorXd fv = detail::invmat_krout(A) * B;  // invmat
    std::vector<int> order(static_cast<size_t>(norb));
    for (int i = 0; i < norb; ++i) order[static_cast<size_t>(i)] = i;
    std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return fv(a) < fv(b); });
    o += " \n";
    double sum = 0;
    for (int i : order) {
      o += " Orbital" + fmt_I(orbs[static_cast<size_t>(i)], 6) + "   Value:" + fmt_F(fv(i), 10, 3) + "\n";
      sum += fv(i);
    }
    o += " Sum of all values:" + fmt_F(sum, 12, 3) + "\n";
    Eigen::VectorXd fit = Eigen::VectorXd::Zero(npt);
    for (int i = 0; i < norb; ++i) fit += fv(i) * og.col(i);
    const double dvol = std::abs(g.dx * g.dy * g.dz);
    double e1 = 0, e2 = 0;
    for (Eigen::Index p = 0; p < npt; ++p) {
      const double d = std::abs(edd(p) - fit(p));
      e1 += d;
      e2 += d * d;
    }
    o += " Fitting error (definition 1):" + fmt_F(e1 * dvol, 12, 4) + "\n Fitting error (definition 2):" + fmt_F(e2 * dvol, 12, 6) + "\n";
    while (true) {
      o += " \n 0 Exit\n 1 Output fitted grid data to fitted.cub in current folder\n 2 Visualize isosurface of provided grid data\n"
           " 3 Visualize isosurface of fitted grid data\n"
           " 4 Visualize isosurface of difference between the provided grid data and the fitted grid data\n";
      const std::string s2 = next();
      if (s2 == "0" || s2 == "-1") break;
      if (s2 == "1") {
        if (files) (*files)["fitted.cub"] = cube_text(w, g, fit);
        o += " Outputting finished!\n";
      }
    }
    if (imode == 2) {
      o += " Do you want to clean all .cub files involved in this run? (y/n)\n";
      if (next() == "y") {
        if (files)
          for (const auto& nm : made) files->erase(nm);
        o += " Done! All rho_xxxxx.cub files in current folder have been deleted\n";
      }
    }
  }
  return o;
}

std::string function_scatter_text(const Wavefunction& w, const std::string& funcs, const std::string& grid,
                                  const std::vector<std::string>& post, std::map<std::string, std::string>* files, int nthreads,
                                  const MemoryGrid* mem) {
  std::string o;
  const auto fs = split(funcs, ',');
  int f1 = 0, f2 = 0;
  const bool direct = mem && fs.size() == 2 && fs[0] == "0" && fs[1] == "0";
  FuncParams p1, p2;
  if (!direct) p1 = select_function(w, fs.at(0), f1), p2 = select_function(w, fs.at(1), f2);
  o += w.nprims() > 0 ? " Select function 1 (as X axis) and function 2 (as Y axis)  e.g. 15,13\n"
                      : " Select function 1 (as X axis) and function 2 (as Y axis)  e.g. 16,14\n";
  if (mem)
    o += " Note: If input 0,0, then the grid data in memory will be directly taken as function 1, and you need to input path of a "
         "cube file, whose data will be taken as function 2\n";
  if (f1 == 4) o += " Select which orbital (for function 1)? Input the index\n";
  if (f2 == 4) o += " Select which orbital (for function 2)? Input the index\n";
  WeakScatter s;
  s.f1name = (f1 == 15 || f1 == 16) ? "sign(lambda2)rho" : "function 1";
  s.f2name = (f2 == 13 || f2 == 14) ? "RDG" : (f2 == 24 ? "IRI" : "function 2");
  bool dropped = false;
  if (direct) {  // grid data in memory as function 1, a cube file as function 2 (readcubetmp, fileIO.f90:3180)
    o += " Input file path for cube file of function 2, e.g. C:\\test.cub\n";
    const Cube c2 = read_cube(grid);
    const GridSpec& g = mem->grid;
    const Vec3 v1{c2.axes[0][0], c2.axes[0][1], c2.axes[0][2]}, v2{c2.axes[1][0], c2.axes[1][1], c2.axes[1][2]},
        v3{c2.axes[2][0], c2.axes[2][1], c2.axes[2][2]};
    auto off = [](const Vec3& a, double x, double y, double z) {
      return std::max({std::abs(a[0] - x), std::abs(a[1] - y), std::abs(a[2] - z)}) > 0.005;
    };
    if (c2.nx != g.nx || c2.ny != g.ny || c2.nz != g.nz || off(v1, g.dx, 0, 0) || off(v2, 0, g.dy, 0) || off(v3, 0, 0, g.dz))
      return o + " Error: The grid setting of this cube file is inconsistent with that of the grid data stored in memory!\n"
                 " Press ENTER button to return\n"
                 " Error: The grid setting of this cube file is inconsistent with that of present grid data, exit...\n";
    o += "\n Loading grid data, please wait...\n";
    s.grid = g;
    s.f1 = mem->values;
    s.f2 = c2.values;
  } else {
  s.grid = setgrid_from(w, grid, 6.0, o);
  // delvirorb(1): orbitals above LUMO+9 are dropped (only the note matters: no function here needs them)
  if (w.basis && (w.kind == WfnKind::RestrictedSD || w.kind == WfnKind::UnrestrictedSD || w.kind == WfnKind::RestrictedOpenShell)) {
    const auto h = detail::homo_index(w, nullptr);
    dropped = w.kind == WfnKind::UnrestrictedSD ? w.nmo() / 2 > h.first + 10 : w.nmo() > h.first + 10;
    if (dropped) o += " Note: Virtual orbitals higher than LUMO+9 have been temporarily discarded for saving computational time\n\n";
  }
  EvalOptions opt;
  opt.nthreads = nthreads;
  const GridSpec& g = s.grid;
  if ((f1 == 15 && f2 == 13) || (f1 == 16 && f2 == 14) || (f1 == 15 && f2 == 24)) {  // savecubmat 1513 / 1614 / 1599
    std::vector<Vec3> pts(g.size());
    for (int k = 0; k < g.nz; ++k)
      for (int j = 0; j < g.ny; ++j)
        for (int i = 0; i < g.nx; ++i)
          pts[static_cast<size_t>(i) + static_cast<size_t>(g.nx) * (static_cast<size_t>(j) + static_cast<size_t>(g.ny) * static_cast<size_t>(k))] = {
              detail::round_D20_13(g.org[0] + i * g.dx), detail::round_D20_13(g.org[1] + j * g.dy), detail::round_D20_13(g.org[2] + k * g.dz)};
    const WeakPair kind = f2 == 13 ? WeakPair::Nci : (f2 == 14 ? WeakPair::NciPromol : WeakPair::Iri);
    evaluate_weak_pair(w, kind, pts, s.f1, s.f2, FuncParams{}, opt);
  } else {
    o += " Calculating " + s.f2name + "...\n";
    s.f2 = evaluate_grid(w, static_cast<Func>(f2), g, p2, opt);
    o += " Calculating " + s.f1name + "...\n";
    s.f1 = evaluate_grid(w, static_cast<Func>(f1), g, p1, opt);
  }
  }
  if (dropped) o += " Note: Previous orbital information has been restored\n";  // delvirorb_back(1)
  // stddevarray / covarray (scatter arrays in Fortran order i, j, k = the index order here)
  const double n = static_cast<double>(s.f1.size());
  const double a1 = s.f1.sum() / n, a2 = s.f2.sum() / n;
  const double sd1 = std::sqrt((s.f1.array() - a1).square().sum() / n), sd2 = std::sqrt((s.f2.array() - a2).square().sum() / n);
  const double cov = ((s.f1.array() - a1) * (s.f2.array() - a2)).sum() / n;
  o += " Standard deviation of function 1 and 2:" + fmt_E(sd1, 18, 10) + fmt_E(sd2, 18, 10) + "\n";
  const double r = cov / sd1 / sd2;
  o += " Pearson correlation coefficient r:" + fmt_F(r, 12, 6) + "  r^2:" + fmt_F(r * r, 12, 6) + "\n";
  for (const auto& in : post) {
    const auto f = split(in, ':');
    const int isel = std::stoi(f.at(0));
    if (isel == 0) break;
    if (isel == -4) {
      weak_restore_f2(s);
      o += " Done! Original grid data and scatter data have been restored\n";
    } else if (isel == -2 || isel == -3) {
      const auto lim = split(f.at(1), ',');
      o += " Input lower and upper limit of the range of " + s.f1name + ", e.g. 0.5,2.3\n Input the expected value of " + s.f2name + ", e.g. 100\n";
      weak_set_f2(s, isel == -2, std::stod(lim.at(0)), std::stod(lim.at(1)), std::stod(f.at(2)));
      o += " Done! Then if you want to restore original data, you can use option -4\n";
    } else if (isel == 2) {
      o += " Outputting output.txt in current folder...\n Finished!\n Column 1/2/3: X/Y/Z in Angstrom\n Column 4/5: " + s.f1name + " and " +
           s.f2name + " in a.u.\n Obviously, if you will plot scatter map between " + s.f1name + " and " + s.f2name +
           " in external tools such as Origin, the last two columns should be taken as X and Y axes data\n";
      if (files) (*files)["output.txt"] = weak_scatter_text(s);
    } else if (isel == 3) {
      o += " Exporting...\n The cube file of " + s.f1name + " has been exported to func1.cub in current folder\n The cube file of " + s.f2name +
           " has been exported to func2.cub in current folder\n";
      if (files) {
        (*files)["func1.cub"] = weak_cube_text(w, s, 1);
        (*files)["func2.cub"] = weak_cube_text(w, s, 2);
      }
    } else if (isel == 8) {
      const auto lim = split(f.at(1), ',');
      o += " Input range of " + s.f2name + ", e.g. 0.0009, 0.0011\n";
      const GridProcText t = weak_points_in_f2_range(s, std::stod(lim.at(0)), std::stod(lim.at(1)));
      o += " Finished!\n Column 1/2/3: X/Y/Z in Angstrom\n Column 4/5: " + s.f1name + " and " + s.f2name + " in a.u.\n" + t.report;
      if (files) (*files)["output.txt"] = t.file;
    } else if (isel == 9) {  // hidden for iwork 0 but executed (P6-R ledger)
      weak_screen_covalent(s);
      o += " Done!\n";
    } else if (isel == 4 || isel == 5) {
      continue;  // plot ranges
    } else {
      throw std::invalid_argument("100 -> 1: post-processing option " + in + " is not available (plots: P7)");
    }
  }
  return o;
}

std::string stm_text(const Wavefunction& w, const std::vector<std::string>& inputs, std::map<std::string, std::string>* files, int nthreads) {
  std::string o;
  if (w.nprims() == 0)
    return " Error: In order to use this function, the input file must at least contain GTF information! See Section 2.5 of manual for detail.\n"
           " Press ENTER button to return\n";
  const int wt = static_cast<int>(w.kind);
  if (wt == 3 || wt == 4)
    return " Error: This function does not formally support wavefunction with non-integer orbital occupancy!\n"
           " Please enter subfunction 9 of main function 300 to determine Fermi level, which can be used in the present function, and at the same time, all orbital occupancies will be set to integer\n"
           " Press ENTER button to return\n";
  if (wt == 2)
    return " Error: Restricted open-shell wavefunction is not directly supported by this function. You should first use subfunction 37 in main function 6 to transform the wavefunction to equivalent unrestricted open-shell form!\n"
           " Press ENTER button to return\n";
  if (w.cell.dims > 0) throw std::invalid_argument("300 -> 4: periodic systems are not supported here");
  int imode = 2, nx = 200, ny = 200, nz = 0;
  double mn[3] = {1e300, 1e300, 1e300}, mx[3] = {-1e300, -1e300, -1e300};
  for (const auto& a : w.atoms)
    for (int k = 0; k < 3; ++k) mn[k] = std::min(mn[k], a.xyz_bohr[static_cast<size_t>(k)]), mx[k] = std::max(mx[k], a.xyz_bohr[static_cast<size_t>(k)]);
  double orgx = mn[0] - 3, endx = mx[0] + 3, orgy = mn[1] - 3, endy = mx[1] + 3;
  double orgz = mx[2] + 0.7 / kBohrToAngstrom, endz = orgz + 1.8 / kBohrToAngstrom;
  double ef, bias = 0;
  if (w.basis) {
    const auto h = detail::homo_index(w, nullptr);
    ef = (w.energy.at(static_cast<size_t>(h.first - 1)) + w.energy.at(static_cast<size_t>(h.first))) / 2;
    bias = w.energy.at(static_cast<size_t>(h.first - 1)) - ef;
    o += wt == 0 ? " Note: The default Fermi level has been set to average of E(HOMO) and E(LUMO)\n"
                 : " Note: The default Fermi level has been set to average of E(HOMO) and E(LUMO) of alpha spin. In this case, the result will be problematic if bias voltage is set to positive value (electron flows from tip to sample)\n";
    o += " The default bias voltage has been set to the difference between E(HOMO) and Fermi level, therefore under default setting only HOMO will be imaged\n";
  } else {
    ef = *std::max_element(w.energy.begin(), w.energy.end());
    o += " Note: The default Fermi level has been set to HOMO\n"
         " Note: Since there is no unoccupied MO, the bias voltage must be set to negative value (electron flows from sample to tip)\n";
  }
  EvalOptions opt;
  opt.nthreads = nthreads;
  auto ldos = [&](const std::vector<Vec3>& pts, int ib, int ie) {  // LDOS_STM: sum of |psi|^2 of MOs ib..ie (1-based)
    std::vector<int> idx;
    for (int i = ib; i <= ie; ++i) idx.push_back(i - 1);
    const Eigen::MatrixXd phi = orbital_values(w, pts, idx, opt);
    Eigen::VectorXd v = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(pts.size()));
    for (Eigen::Index p = 0; p < v.size(); ++p)
      for (Eigen::Index c = 0; c < phi.cols(); ++c) v(p) += phi(p, c) * phi(p, c);
    return v;
  };
  const char* tname[3] = {"Alpha&Beta", "Alpha", "Beta"};
  size_t k = 0;
  auto next = [&]() -> std::string { return k < inputs.size() ? inputs[k++] : "-1"; };
  // planemap_interface "-2": STM.txt; x/y from the plane origin orgx2D/orgy2D, which STM never sets (0 in a fresh session).
  // openMTF uses the STM range (bug fix, see the P6-R ledger).
  auto planemap = [&](const Eigen::MatrixXd& pm, double dx, double dy) {
    Eigen::MatrixXd m = pm;
    while (true) {
      o += " \n";  // the menu (plotting options, P7) is not printed
      const auto f = split(next(), ':');
      const int s = std::stoi(f.at(0));
      if (s == -1) break;
      if (s == -4) {
        o += " Input the value to be multiplied to the current plane data, e.g. 0.3\n";
        m *= std::stod(f.at(1));
      } else if (s == -2) {
        std::string t;
        for (int ix = 0; ix < m.rows(); ++ix)
          for (int iy = 0; iy < m.cols(); ++iy)
            t += fmt_F((orgx + ix * dx) * kBohrToAngstrom, 12, 6) + fmt_F((orgy + iy * dy) * kBohrToAngstrom, 12, 6) + fmt_F(m(ix, iy), 16, 8) + "\n";
        if (files) (*files)["STM.txt"] = t;
        o += " Done! plane data has been exported to STM.txt in current folder. The first two column correspond to X and Y coordinates in Angstrom, the last column is data\n";
      }
    }
  };
  while (true) {
    const auto f = split(next(), ':');
    const int isel = std::stoi(f.at(0));
    if (isel == -1) break;
    if (isel == 1) {
      if (imode == 1) imode = 2, nx = 200, ny = 200;
      else imode = 1, nx = 150, ny = 150, nz = 80;
    } else if (isel == 2) {
      bias = std::stod(f.at(1)) / kAu2eV;
    } else if (isel == 3) {
      ef = std::stod(f.at(1)) / kAu2eV;
    } else if (isel == 4) {
      const auto v = split(f.at(1), ',');
      if (imode == 1 && v.size() == 1) {
        const int q = std::stoi(v[0]);
        if (q == 1) nx = 100, ny = 100, nz = 40;
        else if (q == 2) nx = 150, ny = 150, nz = 70;
        else if (q == 3) nx = 200, ny = 200, nz = 100;
      } else {
        nx = std::stoi(v.at(0)), ny = std::stoi(v.at(1));
        if (imode == 1) nz = std::stoi(v.at(2));
      }
    } else if (isel == 5 || isel == 6) {
      const auto v = split(f.at(1), ',');
      double& lo = isel == 5 ? orgx : orgy;
      double& hi = isel == 5 ? endx : endy;
      const int ax = isel == 5 ? 0 : 1;
      if (v.size() >= 2) lo = std::stod(v[0]) / kBohrToAngstrom, hi = std::stod(v[1]) / kBohrToAngstrom;
      else lo = mn[ax] - std::stod(v.at(0)) / kBohrToAngstrom, hi = mx[ax] + std::stod(v.at(0)) / kBohrToAngstrom;
    } else if (isel == 7) {
      const auto v = split(f.at(1), ',');
      orgz = std::stod(v.at(0)) / kBohrToAngstrom;
      if (imode == 1) endz = std::stod(v.at(1)) / kBohrToAngstrom;
    } else if (isel == 0) {
      const double elow = bias <= 0 ? ef + bias : ef, ehigh = bias <= 0 ? ef : ef + bias;
      o += "\n Lower limit of MO energy considered in the calculation:" + fmt_F(elow * kAu2eV, 12, 3) + " eV\n";
      o += " Upper limit of MO energy considered in the calculation:" + fmt_F(ehigh * kAu2eV, 12, 3) + " eV\n";
      o += " The MOs taken into account in the current STM simulation:\n";
      int ab = 0, ae = 0, bb = 0, be = 0, ncons = 0;
      for (int i = 1; i <= w.nmo(); ++i) {
        const double oc = w.occ[static_cast<size_t>(i - 1)], e = w.energy[static_cast<size_t>(i - 1)];
        const bool add = (bias <= 0 && oc != 0 && e >= elow && e <= ehigh) || (bias > 0 && oc == 0 && e >= elow && e <= ehigh);
        if (!add) continue;
        const int ty = static_cast<int>(w.spin[static_cast<size_t>(i - 1)]);
        o += " MO" + fmt_I(i, 6) + "   Occ=" + fmt_F(oc, 6, 3) + "   Energy=" + fmt_F(e * kAu2eV, 12, 4) + " eV   Type: " + tname[ty] + "\n";
        if (ty <= 1) {
          if (ab == 0) ab = i;
          ae = i;
        } else {
          if (bb == 0) bb = i;
          be = i;
        }
        ++ncons;
      }
      if (ncons == 0) {
        o += " None. Therefore the calculation is canceled\n";
        continue;
      }
      if (wt == 0) o += " Range of MOs to be taken into account:" + fmt_I(ab, 8) + fmt_I(ae, 8) + "\n";
      else o += " Range of alpha MOs to be taken into account:" + fmt_I(ab, 8) + fmt_I(ae, 8) + "\n Range of beta MOs to be taken into account: " + fmt_I(bb, 8) + fmt_I(be, 8) + "\n";
      o += " Totally" + fmt_I(ncons, 5) + " MOs are taken into account\n\n";
      const double dx = (endx - orgx) / (nx - 1), dy = (endy - orgy) / (ny - 1);
      auto total = [&](const std::vector<Vec3>& pts) {
        Eigen::VectorXd v = ldos(pts, ab, ae);
        if (wt == 0) v *= 2;
        else if (wt == 1 && be != 0) v += ldos(pts, bb, be);
        return v;
      };
      if (imode == 1) {
        const double dz = (endz - orgz) / (nz - 1);
        o += " Grid spacings in X,Y,Z are" + fmt_F(dx, 12, 6) + fmt_F(dy, 12, 6) + fmt_F(dz, 12, 6) + " Bohr\n Calculating, please wait...\n";
        std::vector<Vec3> pts(static_cast<size_t>(nx) * ny * nz);
        for (int iz = 0; iz < nz; ++iz)
          for (int iy = 0; iy < ny; ++iy)
            for (int ix = 0; ix < nx; ++ix)
              pts[static_cast<size_t>(ix) + static_cast<size_t>(nx) * (static_cast<size_t>(iy) + static_cast<size_t>(ny) * iz)] = {orgx + dx * ix, orgy + dy * iy, orgz + dz * iz};
        const Eigen::VectorXd cub = total(pts);
        const double vmax = cub.maxCoeff();
        o += " Calculation took up time         0 s\n Maximal value (LDOS) is" + fmt_F(vmax, 12, 6) + " a.u.\n";
        const GridSpec g = grid_box({orgx, orgy, orgz}, dx, dy, dz, nx, ny, nz);
        while (true) {
          const auto f2 = split(next(), ':');
          const int s2 = std::stoi(f2.at(0));
          if (s2 == 0 || s2 == -1) break;
          if (s2 == 2) {
            if (files) (*files)["STM.cub"] = cube_text(w, g, cub);
            o += " Exporting finished!\n";
          } else if (s2 == 3) {
            const double cc = std::stod(f2.at(1));
            o += " Input constant current value, e.g. 0.004\n Note: The value should be larger than 0 and smaller than" + fmt_F(vmax, 10, 6) +
                 "\n Calculating constant current map, please wait...\n";
            Eigen::MatrixXd pm(nx, ny);
            for (int iy = 0; iy < ny; ++iy)
              for (int ix = 0; ix < nx; ++ix) {
                double zmin = 0;
                int iz = nz;
                for (; iz >= 2; --iz) {
                  const double znext = orgz + (iz - 2) * dz;
                  const double v = cub(ix + static_cast<Eigen::Index>(nx) * (iy + static_cast<Eigen::Index>(ny) * (iz - 1)));
                  const double vn = cub(ix + static_cast<Eigen::Index>(nx) * (iy + static_cast<Eigen::Index>(ny) * (iz - 2)));
                  if (v < cc && vn > cc) {
                    zmin = znext + (cc - vn) / (v - vn) * dz;
                    break;
                  }
                }
                if (iz == 1) zmin = orgz;
                pm(ix, iy) = zmin * kBohrToAngstrom;
              }
            o += " Minimal Z is" + fmt_F(pm.minCoeff(), 12, 6) + " Angstrom\n Maximal Z is" + fmt_F(pm.maxCoeff(), 12, 6) + " Angstrom\n";
            planemap(pm, dx, dy);
          }
        }
      } else {
        o += " Grid spacings in X and Y are" + fmt_F(dx, 12, 6) + fmt_F(dy, 12, 6) + " Bohr\n Calculating, please wait...\n";
        std::vector<Vec3> pts(static_cast<size_t>(nx) * ny);
        for (int iy = 0; iy < ny; ++iy)
          for (int ix = 0; ix < nx; ++ix) pts[static_cast<size_t>(ix) + static_cast<size_t>(nx) * iy] = {orgx + ix * dx, orgy + iy * dy, orgz};
        const Eigen::VectorXd v = total(pts);
        Eigen::MatrixXd pm(nx, ny);
        for (int iy = 0; iy < ny; ++iy)
          for (int ix = 0; ix < nx; ++ix) pm(ix, iy) = v(ix + static_cast<Eigen::Index>(nx) * iy);
        o += " Maximal value (LDOS) is" + fmt_F(pm.maxCoeff(), 12, 6) + " a.u.\n";
        planemap(pm, dx, dy);
      }
    }
  }
  return o;
}

std::string fit_function_atoms_text(const Wavefunction& w, const std::vector<std::string>& inputs, std::map<std::string, std::string>* files,
                                    int nthreads) {
  std::string o;
  int nlayer = 4, iconstot = 0;
  double densperarea = 6.0 * kBohrToAngstrom * kBohrToAngstrom, constot = 0;
  std::vector<double> scl(100, 2.2);
  scl[0] = 1.4, scl[1] = 1.6, scl[2] = 1.8, scl[3] = 2.0;
  std::string addcen, extpt;
  size_t k = 0;
  auto next = [&]() -> std::string { return k < inputs.size() ? inputs[k++] : "0"; };
  std::string func;
  while (true) {
    const std::string in = next();
    const size_t c = in.find(':');
    const int isel = std::stoi(in.substr(0, c));
    const std::string arg = c == std::string::npos ? "" : in.substr(c + 1);
    if (isel == -2) {
      addcen = arg;
      o += " Input the name of the file recording coordinates of additional fitting centers\n Done!\n";
    } else if (isel == -1) {
      extpt = arg;
      o += " Input the name of the file recording coordinates of fitting points\n OK, the points recorded in this file will be used as fitting points\n";
    } else if (isel == 0) {
      return o;
    } else if (isel == 1) {
      func = arg;
      break;
    } else if (isel == 2) {
      densperarea = std::stod(arg) * kBohrToAngstrom * kBohrToAngstrom;
    } else if (isel == 3) {
      nlayer = std::stoi(arg);
    } else if (isel == 4) {
      const auto v = split(arg, ',');
      for (int l = 0; l < nlayer; ++l) scl[static_cast<size_t>(l)] = std::stod(v.at(static_cast<size_t>(l)));
    } else if (isel == 5) {
      // the original reads the answer into a 1-character variable, so "0.3" becomes 0 (bug); openMTF reads the value
      if (!arg.empty() && arg[0] == 'u') iconstot = 0;
      else iconstot = 1, constot = std::stod(arg);
    }
  }
  std::vector<double> rad(kNumElements + 1, -1.0);
  const double r17[17] = {1.20, 1.20, 1.37, 1.45, 1.45, 1.50, 1.50, 1.40, 1.35, 1.30, 1.57, 1.36, 1.24, 1.17, 1.80, 1.75, 1.70};
  for (int z = 1; z <= 17; ++z) rad[static_cast<size_t>(z)] = r17[z - 1] / kBohrToAngstrom;
  o += " Atomic radii used:\n";
  for (int z = 1; z <= kNumElements; ++z) {
    const bool present = std::any_of(w.atoms.begin(), w.atoms.end(), [&](const Atom& a) { return a.Z == z; });
    if (present && rad[static_cast<size_t>(z)] != -1.0) {
      std::string nm(element_symbol(z));
      nm.resize(2, ' ');
      o += " Element:" + nm + "     vdW radius (Angstrom):" + fmt_F(rad[static_cast<size_t>(z)] * kBohrToAngstrom, 6, 3) + "\n";
    }
  }
  for (const auto& a : w.atoms)
    if (rad[static_cast<size_t>(a.Z)] == -1.0) {
      std::string nm(element_symbol(a.Z));
      nm.resize(2, ' ');
      o += " vdW radius used in fitting for element " + nm + " is missing, input the radius (Bohr)\n"
           " Hint: If you do not know how to deal with the problem, simply input 3.4. (However, the radius of 3.4 Bohr may be not very appropriate for current element)\n";
      rad[static_cast<size_t>(a.Z)] = std::stod(next());
    }
  std::vector<Vec3> cen;
  std::vector<double> cvdw;
  for (const auto& a : w.atoms) cen.push_back(a.xyz_bohr), cvdw.push_back(rad[static_cast<size_t>(a.Z)]);
  const int ncenter = w.natoms();
  if (!addcen.empty()) {
    std::ifstream f(addcen);
    int n = 0;
    f >> n;
    for (int i = 0; i < n; ++i) {
      Vec3 p;
      f >> p[0] >> p[1] >> p[2];
      cen.push_back(p), cvdw.push_back(0.0);
    }
  }
  const int nfit = static_cast<int>(cen.size());
  o += " \n";
  std::vector<Vec3> pts;
  std::vector<double> val;
  bool skipcalc = false;
  if (extpt.empty()) {
    double cut = 1e300;
    for (int l = 0; l < nlayer; ++l) cut = std::min(cut, scl[static_cast<size_t>(l)]);
    o += " Note: If distance between a fitting point and any atom is smaller than" + fmt_F(cut, 6, 3) +
         " multiplied by corresponding vdW radius, then the point will be discarded\n";
    for (int ic = 0; ic < ncenter; ++ic)
      for (int l = 0; l < nlayer; ++l) {
        const double r = cvdw[static_cast<size_t>(ic)] * scl[static_cast<size_t>(l)];
        int num = static_cast<int>(std::lround(4.0 * kPi * r * r * densperarea));
        const std::vector<Vec3> sp = detail::unitspherept(num);
        for (int ip = 0; ip < num; ++ip) {
          const Vec3 p{sp[static_cast<size_t>(ip)][0] * r + cen[static_cast<size_t>(ic)][0], sp[static_cast<size_t>(ip)][1] * r + cen[static_cast<size_t>(ic)][1],
                       sp[static_cast<size_t>(ip)][2] * r + cen[static_cast<size_t>(ic)][2]};
          bool ok = true;
          for (int j = 0; j < ncenter && ok; ++j) {
            if (j == ic) continue;
            const auto& q = cen[static_cast<size_t>(j)];
            const double d2 = (q[0] - p[0]) * (q[0] - p[0]) + (q[1] - p[1]) * (q[1] - p[1]) + (q[2] - p[2]) * (q[2] - p[2]);
            if (d2 < (cvdw[static_cast<size_t>(j)] * cut) * (cvdw[static_cast<size_t>(j)] * cut)) ok = false;
          }
          if (ok) pts.push_back(p);
        }
      }
    o += " Number of fitting points used:" + fmt_I(static_cast<long long>(pts.size()), 10) + "\n";
  } else {
    std::ifstream f(extpt);
    long n = 0;
    f >> n;
    if (n < 0) {
      skipcalc = true;
      o += " Function value of all fitting points are read from external file directly\n";
    }
    n = std::abs(n);
    o += " Number of fitting points used:" + fmt_I(n, 10) + "\n";
    for (long i = 0; i < n; ++i) {
      Vec3 p;
      f >> p[0] >> p[1] >> p[2];
      pts.push_back(p);
      if (skipcalc) {
        double v;
        f >> v;
        val.push_back(v);
      }
    }
  }
  const long npt = static_cast<long>(pts.size());
  if (!skipcalc) {
    o += " Select the real space function to be fitted\n" + funclist_text(w);
    int ifunc = 1;
    const FuncParams par = select_function(w, func, ifunc);
    o += " Calculating function value, please wait...\n";
    const Eigen::VectorXd v = func_values(w, ifunc, par, pts, nthreads);
    val.assign(v.data(), v.data() + v.size());
    o += " Done!\n";
  }
  const int md = nfit + 1;
  Eigen::MatrixXd A = Eigen::MatrixXd::Zero(md, md);
  auto dist = [&](long ip, int ic) {
    const auto& p = pts[static_cast<size_t>(ip)];
    const auto& q = cen[static_cast<size_t>(ic)];
    return std::sqrt((p[0] - q[0]) * (p[0] - q[0]) + (p[1] - q[1]) * (p[1] - q[1]) + (p[2] - q[2]) * (p[2] - q[2]));
  };
  for (int i = 0; i < nfit; ++i)
    for (int j = i; j < nfit; ++j)
      for (long ip = 0; ip < npt; ++ip) A(i, j) += 1.0 / dist(ip, i) / dist(ip, j);
  A = (A + A.transpose()).eval();
  for (int i = 0; i < nfit; ++i) A(i, i) /= 2.0;
  A.row(md - 1).setOnes();
  A.col(md - 1).setOnes();
  A(md - 1, md - 1) = 0;
  Eigen::VectorXd B = Eigen::VectorXd::Zero(md);
  for (int i = 0; i < nfit; ++i)
    for (long ip = 0; ip < npt; ++ip) B(i) += val[static_cast<size_t>(ip)] / dist(ip, i);
  B(md - 1) = constot;
  Eigen::VectorXd av(md);
  if (iconstot == 1) {
    av = detail::invmat_krout(A) * B;
  } else {
    av.head(nfit) = detail::invmat_krout(A.topLeftCorner(nfit, nfit)) * B.head(nfit);
  }
  o += "  Center       X           Y           Z             Value\n";
  for (int i = 0; i < ncenter; ++i) {
    std::string nm(element_symbol(w.atoms[static_cast<size_t>(i)].Z));
    nm.resize(2, ' ');
    o += fmt_I(i + 1, 6) + nm + fmt_F(cen[static_cast<size_t>(i)][0], 12, 6) + fmt_F(cen[static_cast<size_t>(i)][1], 12, 6) +
         fmt_F(cen[static_cast<size_t>(i)][2], 12, 6) + fmt_F(av(i), 16, 6) + "\n";
  }
  for (int i = ncenter; i < nfit; ++i)
    o += fmt_I(i + 1, 6) + "  " + fmt_F(cen[static_cast<size_t>(i)][0], 12, 6) + fmt_F(cen[static_cast<size_t>(i)][1], 12, 6) +
         fmt_F(cen[static_cast<size_t>(i)][2], 12, 6) + fmt_F(av(i), 16, 6) + "\n";
  double sum = 0;
  for (int i = 0; i < nfit; ++i) sum += av(i);
  o += " Sum of values:" + fmt_F(sum, 12, 6) + "\n";
  double rmse = 0, sv2 = 0;
  for (long ip = 0; ip < npt; ++ip) {
    double e = 0;
    for (int i = 0; i < nfit; ++i) e += av(i) / dist(ip, i);
    rmse += (val[static_cast<size_t>(ip)] - e) * (val[static_cast<size_t>(ip)] - e);
    sv2 += val[static_cast<size_t>(ip)] * val[static_cast<size_t>(ip)];
  }
  const double rrmse = std::sqrt(rmse / sv2);
  rmse = std::sqrt(rmse / static_cast<double>(npt));
  o += " RMSE:" + fmt_F(rmse, 12, 6) + "   RRMSE:" + fmt_F(rrmse, 12, 6) + "\n \n";
  o += " If outputting coordinates and function value of all fitting points to funcfitpt.txt in current folder? (y/n)\n";
  const std::string yn = next();
  if (yn == "y" || yn == "Y") {
    std::string t = fmt_I(npt, 12) + "\n";
    for (long ip = 0; ip < npt; ++ip)
      t += fmt_F(pts[static_cast<size_t>(ip)][0], 13, 7) + fmt_F(pts[static_cast<size_t>(ip)][1], 13, 7) + fmt_F(pts[static_cast<size_t>(ip)][2], 13, 7) +
           fmt_E(val[static_cast<size_t>(ip)], 20, 10) + "\n";
    if (files) (*files)["funcfitpt.txt"] = t;
    o += " Data have been outputted to funcfitpt.txt in current folder\n All units are in a.u. The first line shows the number of fitting points, "
         "the first three columns are X,Y,Z coordinates, the last column corresponds to function value\n";
  }
  return o;
}

std::string domain_analysis_text(const Wavefunction& w, const MemoryGrid* mem, const std::vector<std::string>& inputs,
                                 std::map<std::string, std::string>* files, int nthreads) {
  static constexpr int V26[26][3] = {{1, 0, 0},   {-1, 0, 0}, {0, 1, 0},   {0, -1, 0},  {0, 0, 1},   {0, 0, -1},  {1, 1, 0},
                                     {-1, 1, 0},  {-1, -1, 0}, {1, -1, 0}, {1, 0, 1},   {-1, 0, 1},  {-1, 0, -1}, {1, 0, -1},
                                     {0, 1, 1},   {0, 1, -1}, {0, -1, -1}, {0, -1, 1},  {1, 1, 1},   {-1, 1, 1},  {-1, -1, 1},
                                     {1, -1, 1},  {1, -1, -1}, {1, 1, -1}, {-1, 1, -1}, {-1, -1, -1}};  // setupmovevec
  std::string o;
  int ifunciso = 24, pbcgrid = w.cell.dims > 0 ? 1 : 0;
  FuncParams fpar;
  fpar.esp_code = EspCode::Old;
  std::string defdomain = "<1.0";
  double aug3D = 6.0;
  size_t k = 0;
  auto next = [&]() -> std::string { return k < inputs.size() ? inputs[k++] : "0"; };
  GridSpec g;
  Eigen::VectorXd cub;
  EvalOptions opt;
  opt.nthreads = nthreads;
  while (true) {
    const std::string in = next();
    const auto f = split(in, ':');
    const int isel = std::stoi(f.at(0));
    if (isel == 0) return o;
    if (isel == 2) {
      fpar = select_function(w, in.substr(2), ifunciso);
    } else if (isel == 3) {
      defdomain = in.substr(2);
    } else if (isel == 4) {
      pbcgrid = 1 - pbcgrid;
    } else if (isel == 1) {
      g = setgridfixspc_from(w, in.substr(2), aug3D, o);
      cub = evaluate_grid(w, static_cast<Func>(ifunciso), g, fpar, opt);
      break;
    } else if (isel == -1) {
      if (!mem) throw std::invalid_argument("200 -> 14 -1: no grid data in memory (load a cube file)");
      g = mem->grid;
      cub = mem->values;
      break;
    }
  }
  const int nx = g.nx, ny = g.ny, nz = g.nz;
  const double dvol = std::abs(g.dx * g.dy * g.dz);
  auto at = [&](int ix, int iy, int iz) { return static_cast<long>(ix) + static_cast<long>(nx) * (iy + static_cast<long>(ny) * iz); };
  const double valiso = std::stod(defdomain.substr(1));
  const char cmp = defdomain[0];
  if (cmp != '<' && cmp != '>') return o + " Error: Parsing of the domain definition failed!\n";
  auto meets = [&](double v) { return cmp == '<' ? v < valiso : v > valiso; };
  long ngrid = 0;
  for (Eigen::Index p = 0; p < cub.size(); ++p) ngrid += meets(cub(p));
  o += "\n The number of grids satisfying the criterion:" + fmt_I(ngrid, 10) + "\n";
  o += " Yielding domains...\n Initializing grid indices...\n";
  std::vector<std::array<int, 3>> dogrid;
  std::vector<Vec3> gxyz;
  std::vector<long> gidx(static_cast<size_t>(cub.size()), -1);
  for (int iz = 0; iz < nz; ++iz)
    for (int iy = 0; iy < ny; ++iy)
      for (int ix = 0; ix < nx; ++ix)
        if (meets(cub(at(ix, iy, iz)))) {
          dogrid.push_back({ix, iy, iz});
          gidx[static_cast<size_t>(at(ix, iy, iz))] = static_cast<long>(dogrid.size());
          gxyz.push_back({g.org[0] + g.dx * ix, g.org[1] + g.dy * iy, g.org[2] + g.dz * iz});  // getgridxyz
        }
  o += " Determining which grids are boundary grids...\n";
  std::vector<char> bound(static_cast<size_t>(ngrid), 0);
  for (long ig = 0; ig < ngrid; ++ig) {
    const auto [ix, iy, iz] = dogrid[static_cast<size_t>(ig)];
    if (ix == 0 || ix == nx - 1 || iy == 0 || iy == ny - 1 || iz == 0 || iz == nz - 1) {
      bound[static_cast<size_t>(ig)] = 1;
      continue;
    }
    for (const auto& m : V26) {
      const int jx = ix + m[0], jy = iy + m[1], jz = iz + m[2];
      if (jx < 0 || jx >= nx || jy < 0 || jy >= ny || jz < 0 || jz >= nz) continue;
      const double v = cub(at(jx, jy, jz));
      if ((cmp == '<' && v > valiso) || (cmp == '>' && v < valiso)) {
        bound[static_cast<size_t>(ig)] = 1;
        break;
      }
    }
  }
  o += " Iteratively updating indices of grids in each domain...\n";
  auto wrap = [](int i, int n) { return ((i % n) + n) % n; };  // PBCgrididx
  while (true) {
    bool upd = false;
    for (long ig = 0; ig < ngrid; ++ig) {
      const auto [ix, iy, iz] = dogrid[static_cast<size_t>(ig)];
      for (const auto& m : V26) {
        int jx = ix + m[0], jy = iy + m[1], jz = iz + m[2];
        if (pbcgrid == 0) {
          if (jx < 0 || jx >= nx || jy < 0 || jy >= ny || jz < 0 || jz >= nz) continue;
        } else {
          jx = wrap(jx, nx), jy = wrap(jy, ny), jz = wrap(jz, nz);
        }
        long& mine = gidx[static_cast<size_t>(at(ix, iy, iz))];
        const long other = gidx[static_cast<size_t>(at(jx, jy, jz))];
        if (mine < other) {
          mine = other;
          upd = true;
          break;
        }
      }
    }
    if (!upd) break;
  }
  o += " Building the array recording domain index of each grid...\n";
  long ndone = 0;
  int ndomain = 0;
  while (true) {
    ++ndomain;
    long mint = 2147483647;
    for (long ig = 0; ig < ngrid; ++ig) {
      const auto& d = dogrid[static_cast<size_t>(ig)];
      const long v = gidx[static_cast<size_t>(at(d[0], d[1], d[2]))];
      if (v < ndomain) continue;
      if (v < mint) mint = v;
    }
    for (long ig = 0; ig < ngrid; ++ig) {
      const auto& d = dogrid[static_cast<size_t>(ig)];
      long& v = gidx[static_cast<size_t>(at(d[0], d[1], d[2]))];
      if (v == mint) v = ndomain, ++ndone;
    }
    if (ndone == ngrid) break;
  }
  o += " Counting number of grids in each domain and building list of grids in each domain...\n";
  std::vector<std::vector<long>> dgrid(static_cast<size_t>(ndomain));
  for (int id = 1; id <= ndomain; ++id)
    for (long ig = 0; ig < ngrid; ++ig) {
      const auto& d = dogrid[static_cast<size_t>(ig)];
      if (gidx[static_cast<size_t>(at(d[0], d[1], d[2]))] == id) dgrid[static_cast<size_t>(id - 1)].push_back(ig);
    }
  o += " Calculating domain geometry centers...\n";
  std::vector<Vec3> dxyz(static_cast<size_t>(ndomain));
  auto centre = [&](int id) {
    Vec3 t{0, 0, 0};
    for (long ig : dgrid[static_cast<size_t>(id)])
      for (size_t c = 0; c < 3; ++c) t[c] += gxyz[static_cast<size_t>(ig)][c];
    for (double& x : t) x /= static_cast<double>(dgrid[static_cast<size_t>(id)].size());
    return t;
  };
  for (int id = 0; id < ndomain; ++id) dxyz[static_cast<size_t>(id)] = centre(id);
  const double b3 = kBohrToAngstrom * kBohrToAngstrom * kBohrToAngstrom;
  o += " Yielding domains finished!\n Totally took up wall clock time         0 s\n \n";
  o += "  Domain   N_Grids   Volume(Angs^3)       X,Y,Z of domain center (Angs)\n";
  for (int id = 0; id < ndomain; ++id) {
    const auto n = static_cast<long>(dgrid[static_cast<size_t>(id)].size());
    o += fmt_I(id + 1, 7) + fmt_I(n, 9) + fmt_F(n * dvol * b3, 15, 4) + "     " + fmt_F(dxyz[static_cast<size_t>(id)][0] * kBohrToAngstrom, 12, 5) +
         fmt_F(dxyz[static_cast<size_t>(id)][1] * kBohrToAngstrom, 12, 5) + fmt_F(dxyz[static_cast<size_t>(id)][2] * kBohrToAngstrom, 12, 5) + "\n";
  }
  auto sl2r_rho = [&](const std::vector<long>& idx, Eigen::VectorXd& s, std::vector<double>& rho) {
    std::vector<Vec3> p;
    for (long ig : idx) p.push_back(gxyz[static_cast<size_t>(ig)]);
    std::vector<std::array<double, 3>> grad;
    evaluate_sl2r_rho_grad(w, p, s, rho, grad, opt);
  };
  // integrand of 1 / 2: grid data in memory, a function, or a cube file of the same grid
  auto values_for = [&](const std::vector<long>& idx, const std::vector<std::string>& f, size_t from, Eigen::VectorXd& v) -> bool {
    const int type = std::stoi(f.at(from));
    o += " Which data will be integrated in the selected domain?\n 1 The grid data in memory\n"
         " 2 Choose a real space function, which will be directly calculated\n 3 Grid data loaded from a .cub file\n";
    v.resize(static_cast<Eigen::Index>(idx.size()));
    if (type == 1) {
      for (size_t i = 0; i < idx.size(); ++i) {
        const auto& d = dogrid[static_cast<size_t>(idx[i])];
        v(static_cast<Eigen::Index>(i)) = cub(at(d[0], d[1], d[2]));
      }
    } else if (type == 2) {
      o += " Select the real space function to be integrated, e.g. 1\n" + funclist_text(w);
      int fi = 1;
      std::string fs = f.at(from + 1);
      for (size_t j = from + 2; j < f.size(); ++j) fs += ":" + f[j];
      const FuncParams p = select_function(w, fs, fi);
      std::vector<Vec3> pts;
      for (long ig : idx) pts.push_back(gxyz[static_cast<size_t>(ig)]);
      v = func_values(w, fi, p, pts, nthreads);
    } else {
      o += " Input path of the cube file, e.g. D:\\ltwd\\rho.cub\n Note: Distribution of the grids in this file must be exactly identical to that of grid data in memory\n";
      const Cube c = read_cube(f.at(from + 1));
      if (c.nx != nx || c.ny != ny || c.nz != nz) {
        o += " Error: Distribution of the grids in this file is not exactly identical to that of grid data in memory\n Press ENTER button to return\n";
        return false;
      }
      for (size_t i = 0; i < idx.size(); ++i) {
        const auto& d = dogrid[static_cast<size_t>(idx[i])];
        v(static_cast<Eigen::Index>(i)) = c.values(at(d[0], d[1], d[2]));
      }
    }
    return true;
  };
  auto parse_list = [&](const std::string& s) {
    std::vector<int> r;
    if (s.find_first_not_of(' ') == std::string::npos)
      for (int i = 1; i <= ndomain; ++i) r.push_back(i);
    else
      r = detail::str2arr(s);
    return r;
  };
  while (true) {
    o += " \n  ----------------- Post-processing menu of domain analysis -----------------\n";
    const std::string in = next();
    const auto f = split(in, ':');
    const std::string s0 = f.at(0);
    if (s0 == "0") break;
    if (s0 == "-1") {
      if (ndomain < 2) {
        o += " Error: At least two domains must be presented!\n";
        continue;
      }
      o += " Input indices of the domains you want to merge, e.g. 4,5,8-10\n";
      std::vector<int> ml = detail::str2arr(f.at(1));
      std::sort(ml.begin(), ml.end());
      const int idom = ml[0];
      for (size_t j = ml.size() - 1; j >= 1; --j) {
        const int jdom = ml[j];
        auto& gi = dgrid[static_cast<size_t>(idom - 1)];
        gi.insert(gi.end(), dgrid[static_cast<size_t>(jdom - 1)].begin(), dgrid[static_cast<size_t>(jdom - 1)].end());
        dgrid.erase(dgrid.begin() + (jdom - 1));
        // the original moves domainsize/domaingrid forward but leaves domainxyz and the grid labels of the later
        // domains in place (bug); openMTF keeps them consistent and recomputes the merged centre (P6-R ledger)
        dxyz.erase(dxyz.begin() + (jdom - 1));
        for (auto& v : gidx) {
          if (v == jdom) v = idom;
          else if (v > jdom) --v;
        }
        --ndomain;
      }
      dxyz[static_cast<size_t>(idom - 1)] = centre(idom - 1);
      o += " Done! The domains you selected have been merged as domain" + fmt_I(idom, 6) + "\n Size of current domains:\n";
      for (int id = 0; id < ndomain; ++id) o += " Domain:" + fmt_I(id + 1, 6) + "     Grids:" + fmt_I(static_cast<long>(dgrid[static_cast<size_t>(id)].size()), 8) + "\n";
    } else if (s0 == "1") {
      o += " Input the index of the domain to be integrated, e.g. 3\n";
      const int d = std::stoi(f.at(1));
      if (d < 1 || d > ndomain) {
        o += " Error: The index of the domain to be integrated is incorrect\n";
        continue;
      }
      const auto& idx = dgrid[static_cast<size_t>(d - 1)];
      Eigen::VectorXd v;
      if (!values_for(idx, f, 2, v)) continue;
      double vi = 0, vmin = 1e100, vmax = -1e100, lo[3] = {1e100, 1e100, 1e100}, hi[3] = {-1e100, -1e100, -1e100};
      for (size_t i = 0; i < idx.size(); ++i) {
        const double t = v(static_cast<Eigen::Index>(i));
        vi += t;
        vmin = std::min(vmin, t), vmax = std::max(vmax, t);
        for (int c = 0; c < 3; ++c) {
          const double x = gxyz[static_cast<size_t>(idx[i])][static_cast<size_t>(c)];
          if (x < lo[c]) lo[c] = x;
          if (x > hi[c]) hi[c] = x;
        }
      }
      const double avg = vi / static_cast<double>(idx.size()), vol = static_cast<double>(idx.size()) * dvol;
      o += " Integration result:" + fmt_E(vi * dvol, 20, 10) + " a.u.\n Volume:" + fmt_F(vol, 12, 6) + " Bohr^3  (" + fmt_F(vol * b3, 12, 6) + " Angstrom^3 )\n";
      o += " Average:" + fmt_E(avg, 20, 10) + "\n Maximum:" + fmt_E(vmax, 20, 10) + "   Minimum:" + fmt_E(vmin, 20, 10) + "\n";
      o += "\n Position statistics for coordinates of domain points (Angstrom):\n";
      const char* ax = "XYZ";
      for (int c = 0; c < 3; ++c)
        o += std::string(" ") + ax[c] + " minimum:" + fmt_F(lo[c] * kBohrToAngstrom, 10, 4) + "  " + ax[c] + " maximum:" + fmt_F(hi[c] * kBohrToAngstrom, 10, 4) +
             "  Span:" + fmt_F((hi[c] - lo[c]) * kBohrToAngstrom, 10, 4) + "\n";
    } else if (s0 == "2") {
      std::vector<long> all;
      for (const auto& dg : dgrid) all.insert(all.end(), dg.begin(), dg.end());
      Eigen::VectorXd v;
      if (!values_for(all, f, 1, v)) continue;
      o += " Domain    Integral (a.u.)     Volume (Bohr^3)      Average\n";
      double ti = 0, tv = 0;
      size_t off = 0;
      for (int id = 0; id < ndomain; ++id) {
        const auto& dg = dgrid[static_cast<size_t>(id)];
        double vi = 0;
        for (size_t i = 0; i < dg.size(); ++i) vi += v(static_cast<Eigen::Index>(off + i));
        off += dg.size();
        const double avg = vi / static_cast<double>(dg.size()), vol = static_cast<double>(dg.size()) * dvol;
        o += fmt_I(id + 1, 6) + fmt_E(vi * dvol, 20, 10) + fmt_F(vol, 17, 6) + fmt_E(avg, 20, 10) + "\n";
        ti += vi * dvol, tv += vol;
      }
      o += " Integration result of all domains:" + fmt_E(ti, 20, 10) + " a.u.\n Volume of all domains:" + fmt_F(tv, 13, 6) + " Bohr^3  " + fmt_F(tv * b3, 13, 6) + " Angstrom^3\n";
    } else if (s0 == "2b") {
      o += " Input indices of the domains you want to integrate, e.g. 2,3,7-10\n If pressing ENTER button directly, all domains will be selected\n";
      const std::vector<int> list = parse_list(f.at(1));
      o += " Integrate which part of the selected domains?\n 0 All region\n 1 Subregion with positive sign(lambda_2)*rho\n"
           " 2 Subregion with negative sign(lambda_2)*rho\n 3 Subregion within specific range of sign(lambda_2)*rho\n";
      const int reg = std::stoi(f.at(2));
      double rl = -1e200, rh = 1e200;
      size_t fi = 3;
      if (reg == 1) rl = 0;
      if (reg == 2) rh = 0;
      if (reg == 3) {
        o += " Please input lower and upper limits of sign(lambda_2)*rho in a.u.\n For example, -0.03,0.02\n";
        const auto l = split(f.at(3), ',');
        rl = std::stod(l.at(0)), rh = std::stod(l.at(1));
        fi = 4;
      }
      o += " Select the real space function to be integrated, e.g. 3\n" + funclist_text(w);
      int func = 1;
      std::string fs = f.at(fi);
      for (size_t j = fi + 1; j < f.size(); ++j) fs += ":" + f[j];
      const FuncParams p = select_function(w, fs, func);
      o += " \n Meaning of outputted terms:\n int(tot): Total integral in specific subregion of selected domains, in a.u.\n"
           " vol(tot): Total volume in specific subregion of selected domains, in Bohr\n"
           " int(pos) and int(neg): The integrals where lambda_2 is positive and negative in the subregion, respectively. They sum to int(tot)\n"
           " vol(pos) and vol(neg): The volumes where lambda_2 is positive and negative in the subregion, respectively. They sum to vol(tot)\n"
           "\n Domain     int(tot)    vol(tot)    int(pos)    vol(pos)    int(neg)    vol(neg)\n";
      double sn = 0, sp = 0, vn = 0, vp = 0;
      for (int d : list) {
        const auto& idx = dgrid.at(static_cast<size_t>(d - 1));
        Eigen::VectorXd s;
        std::vector<double> rho;
        sl2r_rho(idx, s, rho);
        std::vector<Vec3> pts;
        std::vector<size_t> sel;
        for (size_t i = 0; i < idx.size(); ++i)
          if (s(static_cast<Eigen::Index>(i)) >= rl && s(static_cast<Eigen::Index>(i)) <= rh) sel.push_back(i), pts.push_back(gxyz[static_cast<size_t>(idx[i])]);
        const Eigen::VectorXd fv = func_values(w, func, p, pts, nthreads);
        double rn = 0, rp = 0, cn = 0, cp = 0;
        for (size_t j = 0; j < sel.size(); ++j) {
          if (s(static_cast<Eigen::Index>(sel[j])) < 0) rn += fv(static_cast<Eigen::Index>(j)), cn += 1;
          else rp += fv(static_cast<Eigen::Index>(j)), cp += 1;
        }
        rn *= dvol, rp *= dvol, cn *= dvol, cp *= dvol;
        o += fmt_I(d, 6) + " " + detail::fmt_E(rn + rp, 15, 6) + fmt_F(cn + cp, 9, 3) + fmt_E(rp, 15, 6) + fmt_F(cp, 9, 3) + fmt_E(rn, 15, 6) + fmt_F(cn, 9, 3) + "\n";
        sn += rn, sp += rp, vn += cn, vp += cp;
      }
      o += "  sum  " + fmt_E(sn + sp, 15, 6) + fmt_F(vn + vp, 9, 3) + fmt_E(sp, 15, 6) + fmt_F(vp, 9, 3) + fmt_E(sn, 15, 6) + fmt_F(vn, 9, 3) + "\n";
    } else if (s0 == "4") {
      o += " Sorting, please wait...\n";
      for (int i = 1; i <= ndomain; ++i)
        for (int j = 1; j <= ndomain - i; ++j)
          if (dgrid[static_cast<size_t>(j - 1)].size() < dgrid[static_cast<size_t>(j)].size()) {
            std::swap(dgrid[static_cast<size_t>(j - 1)], dgrid[static_cast<size_t>(j)]);
            std::swap(dxyz[static_cast<size_t>(j - 1)], dxyz[static_cast<size_t>(j)]);
            for (auto& v : gidx) {
              if (v == j + 1) v = j;
              else if (v == j) v = j + 1;
            }
          }
      o += " Domain information after sorting:\n";
      for (int id = 0; id < ndomain; ++id) {
        const auto n = static_cast<long>(dgrid[static_cast<size_t>(id)].size());
        o += " Domain:" + fmt_I(id + 1, 7) + "    Grids:" + fmt_I(n, 9) + "    Volume:" + fmt_F(n * dvol * b3, 11, 4) + " Angstrom^3\n";
      }
    } else if (s0 == "5") {
      o += " Input the index of the domain to be integrated, e.g. 3\n";
      const int d = std::stoi(f.at(1));
      if (d < 1 || d > ndomain) {
        o += " Error: The index of the domain to be integrated is incorrect\n";
        continue;
      }
      o += " Input exponent of electron density. For example, if you input 1.1, then rho^1.1 will be taken as the integrand\n"
           " If pressing ENTER button directly, then 4/3 will be used\n";
      const std::string e = f.size() > 2 ? f[2] : "";
      const double ex = e.find_first_not_of(' ') == std::string::npos ? 4.0 / 3.0 : std::stod(e);
      Eigen::VectorXd s;
      std::vector<double> rho;
      sl2r_rho(dgrid[static_cast<size_t>(d - 1)], s, rho);
      double qa = 0, qr = 0, vn = 0, vp = 0;
      for (Eigen::Index i = 0; i < s.size(); ++i) {
        if (s(i) < 0) qa += std::pow(rho[static_cast<size_t>(i)], ex), vn += 1;
        else qr += std::pow(rho[static_cast<size_t>(i)], ex), vp += 1;
      }
      qa *= dvol, qr *= dvol, vn *= dvol, vp *= dvol;
      o += " q_att: " + fmt_F(qa, 16, 8) + " a.u.\n q_rep: " + fmt_F(qr, 16, 8) + " a.u.\n q_bind:" + fmt_F(-(qa - qr), 16, 8) + " a.u.\n";
      // the original passes one value to a two-value format: the record stops before the Angstrom^3 value
      o += " Volume (lambda2<0):" + fmt_F(vn, 13, 6) + " Bohr^3  \n";
      o += " Volume (lambda2>0):" + fmt_F(vp, 13, 6) + " Bohr^3  \n";
      o += " Volume (Total):    " + fmt_F(vn + vp, 13, 6) + " Bohr^3  \n";
    } else if (s0 == "6" || s0 == "6b") {
      o += " Input indices of the domains to be integrated, e.g. 2-5,8\n If pressing ENTER button directly, all domains will be considered\n"
           " If you input e.g. a 5,9, then the domain whose geometric center is closest to the midpoint of atoms 5 and 9 will be integrated\n";
      const std::string sel = f.at(1);
      std::vector<int> list;
      if (sel.find('a') != std::string::npos) {
        const auto v = split(sel.substr(sel.find('a') + 1), ',');
        const auto& a = w.atoms.at(static_cast<size_t>(std::stoi(v.at(0)) - 1)).xyz_bohr;
        const auto& b = w.atoms.at(static_cast<size_t>(std::stoi(v.at(1)) - 1)).xyz_bohr;
        const double t[3] = {(a[0] + b[0]) / 2, (a[1] + b[1]) / 2, (a[2] + b[2]) / 2};
        double dmin = 1e100;
        int imin = 1;
        for (int id = 0; id < ndomain; ++id) {
          const auto& c = dxyz[static_cast<size_t>(id)];
          const double d = std::sqrt((c[0] - t[0]) * (c[0] - t[0]) + (c[1] - t[1]) * (c[1] - t[1]) + (c[2] - t[2]) * (c[2] - t[2]));
          if (d < dmin) dmin = d, imin = id + 1;
        }
        list = {imin};
        o += " Domain" + fmt_I(imin, 5) + " is closet to the midpoint\n";
      } else {
        list = parse_list(sel);
        if (std::any_of(list.begin(), list.end(), [&](int d) { return d < 1 || d > ndomain; })) {
          o += " Error: The domain index you inputted is incorrect\n";
          continue;
        }
      }
      std::string t, outname;
      if (s0 == "6b") {
        std::string stem = w.source_path.substr(w.source_path.find_last_of('/') + 1);
        stem = stem.substr(0, stem.find('.')) + ".txt";  // path2filename + ".txt"
        o += " Input file path to export the result, e.g. D:\\Yohane\\Riko\\IRIdescriptor.txt\n If pressing ENTER button directly, result will be exported to " + stem + "\n";
        outname = f.size() > 2 && f[2].find_first_not_of(' ') != std::string::npos ? f[2] : stem;
      }
      t += " Meaning of output:\n satt: Strong attraction   (sign(lambda2)rho< -0.05 a.u.)\n matt: Moderate attraction (-0.05 <= sign(lambda2)rho < -0.013 a.u.)\n"
           " watt: Weak attraction     (-0.013 <= sign(lambda2)rho < +0.009 a.u.)\n rep:  Repulsion           (+0.009 a.u. <= sign(lambda2)rho)\n"
           " att (attraction) = satt + matt + watt\n tot (total) = att + rep\n \n Number of electrons (q):\n"
           "  Domain  q_satt    q_matt    q_watt    q_att     q_rep     q_tot   q_att/q_tot\n";
      const size_t n = list.size();
      std::vector<double> vs(n, 0), vm(n, 0), vw(n, 0), vr(n, 0), qatl(n), qrl(n), qtl(n), lo(n, 1e100), hi(n, -1e100);
      const double addvol = dvol * b3;
      double as = 0, am = 0, aw = 0, ar = 0;
      for (size_t it = 0; it < n; ++it) {
        Eigen::VectorXd s;
        std::vector<double> rho;
        sl2r_rho(dgrid[static_cast<size_t>(list[it] - 1)], s, rho);
        double qs = 0, qm = 0, qw = 0, qr = 0;
        for (Eigen::Index i = 0; i < s.size(); ++i) {
          const double add = rho[static_cast<size_t>(i)] * dvol, x = s(i);
          if (x < -0.05) qs += add, vs[it] += addvol;
          else if (x < -0.013) qm += add, vm[it] += addvol;
          else if (x < 0.009) qw += add, vw[it] += addvol;
          else qr += add, vr[it] += addvol;
          if (x < lo[it]) lo[it] = x;
          if (x > hi[it]) hi[it] = x;
        }
        const double qa = qs + qm + qw, qt = qa + qr;
        qatl[it] = qa, qrl[it] = qr, qtl[it] = qt;
        t += fmt_I(list[it], 6) + fmt_F(qs, 10, 5) + fmt_F(qm, 10, 5) + fmt_F(qw, 10, 5) + fmt_F(qa, 10, 5) + fmt_F(qr, 10, 5) + fmt_F(qt, 10, 5) + fmt_F(qa / qt, 10, 5) + "\n";
        as += qs, am += qm, aw += qw, ar += qr;
      }
      {
        const double qa = as + am + aw, qt = qa + ar;
        t += " Total" + fmt_F(as, 10, 5) + fmt_F(am, 10, 5) + fmt_F(aw, 10, 5) + fmt_F(qa, 10, 5) + fmt_F(ar, 10, 5) + fmt_F(qt, 10, 5) + fmt_F(qa / qt, 10, 5) + "\n";
      }
      t += " \n Volumes (Angstrom^3):\n  Domain  V_satt    V_matt    V_watt    V_att     V_rep     V_tot   V_att/V_tot\n";
      std::vector<double> val(n), vtl(n);
      double ss = 0, sm = 0, sw = 0, sr = 0;
      for (size_t it = 0; it < n; ++it) {
        const double va = vs[it] + vm[it] + vw[it], vt = va + vr[it];
        val[it] = va, vtl[it] = vt;
        t += fmt_I(list[it], 6) + fmt_F(vs[it], 10, 5) + fmt_F(vm[it], 10, 5) + fmt_F(vw[it], 10, 5) + fmt_F(va, 10, 5) + fmt_F(vr[it], 10, 5) + fmt_F(vt, 10, 5) + fmt_F(va / vt, 10, 5) + "\n";
        ss += vs[it], sm += vm[it], sw += vw[it], sr += vr[it];
      }
      {
        const double va = ss + sm + sw, vt = va + sr;
        t += " Total" + fmt_F(ss, 10, 5) + fmt_F(sm, 10, 5) + fmt_F(sw, 10, 5) + fmt_F(va, 10, 5) + fmt_F(sr, 10, 5) + fmt_F(vt, 10, 5) + fmt_F(va / vt, 10, 5) + "\n";
      }
      t += " \n Ratios between q and V (Bohr^3) correspond to average electron density (a.u.)\n sl2r_low and sl2r_high: Lowest and highest sign(lambda2)rho (a.u.)\n"
           "  Domain    q_att/V_att  q_rep/V_rep  q_tot/V_tot   sl2r_low     sl2r_high\n";
      for (size_t it = 0; it < n; ++it)
        t += fmt_I(list[it], 6) + "  " + fmt_F(qatl[it] / (val[it] / b3), 13, 5) + fmt_F(qrl[it] / (vr[it] / b3), 13, 5) + fmt_F(qtl[it] / (vtl[it] / b3), 13, 5) +
             fmt_F(lo[it], 13, 5) + fmt_F(hi[it], 13, 5) + "\n";
      if (s0 == "6b") {
        if (files) (*files)[outname] = t;
        o += " Done! Result has been exported to " + outname + "\n";
      } else {
        o += t;
      }
    } else if (s0 == "10") {
      o += " Input the index of the domain to be exported, e.g. 4\n Outputting domain.cub...\n";
      const long d = std::stol(f.at(1));
      std::string c = " Generated by Multiwfn\n Totally " + fmt_I(static_cast<long long>(nx) * ny * nz, 12) + " grid points\n";
      c += fmt_I(w.natoms(), 5) + fmt_F(g.org[0], 12, 6) + fmt_F(g.org[1], 12, 6) + fmt_F(g.org[2], 12, 6) + "\n";
      c += fmt_I(nx, 5) + fmt_F(g.dx, 12, 6) + fmt_F(0.0, 12, 6) + fmt_F(0.0, 12, 6) + "\n";
      c += fmt_I(ny, 5) + fmt_F(0.0, 12, 6) + fmt_F(g.dy, 12, 6) + fmt_F(0.0, 12, 6) + "\n";
      c += fmt_I(nz, 5) + fmt_F(0.0, 12, 6) + fmt_F(0.0, 12, 6) + fmt_F(g.dz, 12, 6) + "\n";
      for (const auto& a : w.atoms)
        c += fmt_I(a.Z, 5) + fmt_F(a.nuclear_charge, 12, 6) + fmt_F(a.xyz_bohr[0], 12, 6) + fmt_F(a.xyz_bohr[1], 12, 6) + fmt_F(a.xyz_bohr[2], 12, 6) + "\n";
      int cnt = 0;
      for (int ix = 0; ix < nx; ++ix)
        for (int iy = 0; iy < ny; ++iy)
          for (int iz = 0; iz < nz; ++iz) {
            const bool edge = ix == 0 || ix == nx - 1 || iy == 0 || iy == ny - 1 || iz == 0 || iz == nz - 1;
            c += detail::fmt_1PE(!edge && gidx[static_cast<size_t>(at(ix, iy, iz))] == d ? 1.0 : 0.0, 13, 5, 2);
            if (++cnt == 6) c += "\n", cnt = 0;
          }
      if (cnt != 0) c += "\n";
      if (files) (*files)["domain.cub"] = c;
      o += " Done! domain.cub has been outputted to current folder. The grids belonging and not belonging the domain have value of 1 and 0, respectively\n";
    } else if (s0 == "11") {
      o += " Input index of the domain, e.g. 4\n Outputting domain.pdb...\n";
      const int d = std::stoi(f.at(1));
      std::string c;
      const auto& dg = dgrid.at(static_cast<size_t>(d - 1));
      for (size_t i = 0; i < dg.size(); ++i)
        if (bound[static_cast<size_t>(dg[i])]) {
          const auto& p = gxyz[static_cast<size_t>(dg[i])];
          c += "HETATM" + fmt_I(static_cast<long>(i + 1), 5) + " " + " C  " + std::string(14, ' ') + fmt_F(p[0] * kBohrToAngstrom, 8, 3) +
               fmt_F(p[1] * kBohrToAngstrom, 8, 3) + fmt_F(p[2] * kBohrToAngstrom, 8, 3) + "\n";
        }
      if (files) (*files)["domain.pdb"] = c;
      o += " Done! domain.pdb has been outputted to current folder\n";
    } else if (s0 == "12") {
      o += " Input index of the domain, e.g. 4\n Outputting domain.txt...\n";
      const int d = std::stoi(f.at(1));
      std::string c;
      for (long ig : dgrid.at(static_cast<size_t>(d - 1))) {
        const auto& p = gxyz[static_cast<size_t>(ig)];
        const auto& q = dogrid[static_cast<size_t>(ig)];
        c += fmt_F(p[0] * kBohrToAngstrom, 11, 5) + fmt_F(p[1] * kBohrToAngstrom, 11, 5) + fmt_F(p[2] * kBohrToAngstrom, 11, 5) + detail::fmt_1PE(cub(at(q[0], q[1], q[2])), 16, 8, 2) + "\n";
      }
      if (files) (*files)["domain.txt"] = c;
      o += " Done! domain.txt has been outputted to current folder\n Column 1,2,3: X,Y,Z (in Angstrom) of grids in this domain\n"
           " Column 4: Value of the grid data recorded in memory at corresponding grids\n Note: Volume of each grid is" + fmt_F(dvol, 10, 5) + " Bohr^3 (" +
           fmt_F(dvol * b3, 10, 5) + " Angstrom^3)\n";
    } else if (s0 == "3") {
      continue;  // visualization (P7)
    } else {
      throw std::invalid_argument("200 -> 14: unknown post-processing option " + in);
    }
  }
  return o;
}

std::string fit_atomic_density_text(const Wavefunction& w, const std::vector<std::string>& inputs, std::map<std::string, std::string>* files,
                                    int nthreads) {
  constexpr int maxfit = 1000, nsph = 170;
  const char* lab[3] = {"", "STO", "GTF"};
  std::string o;
  const auto& a0 = w.atoms.at(0);
  if (w.natoms() != 1 || a0.xyz_bohr[0] != 0 || a0.xyz_bohr[1] != 0 || a0.xyz_bohr[2] != 0)
    o += " Error: In order to use this function, there must be only one atom and at (0,0,0) point!\n Press ENTER button to return\n";
  // module fitatmdens_mod defaults (they persist in the original session)
  int ifittype = 2, ifunctype = 1, ifixexp = 0, nfit = 0, npoint_cb = 0, iscale = 1, isort = 1, idelredun = 1, maxcall = 10000, npoint = 4000;
  double tol = 1e-5, radstep = 0.001 / kBohrToAngstrom;
  std::vector<double> parm(2 * maxfit + 2, 0.0), expfit(maxfit, 0.0);  // parm(1:2*maxfitfunc), 1-based below via P()
  auto P = [&](int i) -> double& { return parm[static_cast<size_t>(i - 1)]; };
  size_t k = 0;
  auto next = [&]() -> std::string { return k < inputs.size() ? inputs[k++] : "0"; };
  auto fitdens = [&](double r, const double* p, int nf) {  // calcfitdens
    double s = 0;
    for (int f = 0; f < nf; ++f) s += ifunctype == 1 ? p[f] * std::exp(-p[nf + f] * r) : p[f] * std::exp(-p[nf + f] * r * r);
    return s;
  };
  auto fitdensint = [&](int nrad, const double* p, int nf) {
    std::vector<double> rr(static_cast<size_t>(nrad)), rw(static_cast<size_t>(nrad));
    for (int i = 1; i <= nrad; ++i) {
      const double x = std::cos(i * kPi / (nrad + 1));
      rr[static_cast<size_t>(i - 1)] = (1 + x) / (1 - x);
      rw[static_cast<size_t>(i - 1)] = 2 * kPi / (nrad + 1) * std::pow(1 + x, 2.5) / std::pow(1 - x, 3.5) * 4 * kPi;
    }
    double s = 0;
    for (int i = nrad; i >= 1; --i) s += fitdens(rr[static_cast<size_t>(i - 1)], p, nf) * rw[static_cast<size_t>(i - 1)];
    return s;
  };
  auto print_parm = [&]() {
    std::string t;
    for (int f = 1; f <= nfit; ++f)
      t += std::string(" ") + lab[ifunctype] + fmt_I(f, 3) + ":" + detail::fmt_1PE(P(f), 16, 6, 2) + detail::fmt_1PE(P(nfit + f), 16, 6, 2) + "\n";
    return t;
  };
  EvalOptions opt;
  opt.nthreads = nthreads;
  opt.expcutoff = 1.0;  // expcutoff=1: no exponent truncation
  std::vector<Vec3> dirs;
  std::vector<double> wts;
  lebedev(nsph, dirs, wts);
  auto sph_avg = [&](const std::vector<double>& rs) {
    std::vector<Vec3> pts;
    for (double r : rs)
      for (const auto& d : dirs) pts.push_back({d[0] * r, d[1] * r, d[2] * r});
    const Eigen::VectorXd v = evaluate(w, Func::Rho, pts, FuncParams{}, opt);
    std::vector<double> out(rs.size());
    for (size_t i = 0; i < rs.size(); ++i) {
      double t = 0;
      for (int s = 0; s < nsph; ++s) t += v(static_cast<Eigen::Index>(i) * nsph + s) * wts[static_cast<size_t>(s)];
      out[i] = t;
    }
    return out;
  };
  while (true) {
    const auto f = split(next(), ':');
    const int isel = std::stoi(f.at(0));
    if (isel == 0) break;
    if (isel == 2) {
      ifunctype = 3 - ifunctype;
    } else if (isel == 3) {
      for (size_t q = 1;; ++q) {  // sub-menu answers follow in the same item, e.g. "3:4" or "3:1:file" or "3:10:1,3"
        if (nfit > 0) o += " \n Current initial guess:\n            Coefficient       Exponent\n" + print_parm();
        else o += " Note: Fitting functions have not been set\n";
        const int s2 = q < f.size() ? std::stoi(f[q]) : 0;
        if (s2 == 0) break;
        if (s2 == 1) {
          const std::string path = f.at(++q);
          std::ifstream in(path);
          std::vector<std::pair<double, double>> rows;
          for (std::string l; std::getline(in, l);) {
            std::stringstream ss(l);
            double c, e;
            if (ss >> c >> e) rows.emplace_back(c, e);
          }
          nfit = static_cast<int>(rows.size());
          for (int i = 1; i <= nfit; ++i) P(i) = rows[static_cast<size_t>(i - 1)].first, P(nfit + i) = rows[static_cast<size_t>(i - 1)].second;
        } else if (s2 == 2) {
          ifixexp = 0, ifunctype = 1, idelredun = 1;
          if (a0.Z <= 2) {
            nfit = 1, P(1) = 1.0, P(2) = 2.0;
          } else if (a0.Z <= 10) {
            nfit = 2, P(1) = 100, P(2) = 1, P(3) = 10, P(4) = 2;
          } else if (a0.Z <= 36) {
            nfit = 4;
            const double c[4] = {1000, 300, 20, 1}, e[4] = {27, 9, 3, 1};
            for (int i = 1; i <= 4; ++i) P(i) = c[i - 1], P(4 + i) = e[i - 1];
          } else {
            nfit = 6;
            for (int i = nfit; i >= 1; --i) {
              long p15 = 1;
              for (int t = 1; t < i; ++t) p15 *= 15;
              P(i) = static_cast<double>(p15);
            }
            for (int i = 1; i <= nfit; ++i) {
              long p3 = 1;
              for (int t = 0; t < i; ++t) p3 *= 3;
              P(nfit + i) = static_cast<double>(0.5f * static_cast<float>(p3));
            }
          }
        } else if (s2 == 3) {
          ifixexp = 1, ifunctype = 2, nfit = 30, idelredun = 1;
          for (int i = 1; i <= nfit; ++i) P(nfit + i) = 0.05 * std::pow(2.0, i - 1), P(i) = 1;
        } else if (s2 == 4 || s2 == 5) {
          ifixexp = 0, ifunctype = 2, idelredun = 1;
          nfit = s2 == 4 ? 15 : 10;
          for (int i = 1; i <= nfit; ++i) P(nfit + i) = 0.1 * std::pow(s2 == 4 ? 2.0 : 2.5, i - 1), P(i) = 1;
          tol = static_cast<double>(1e-4f);  // tol=1E-4 (single-precision literal)
        } else if (s2 == 7) {
          ifixexp = 0, ifunctype = 2, idelredun = 1;
          nfit = a0.Z <= 18 ? 6 : 10;
          const double b = a0.Z <= 18 ? 0.15 : 0.1;
          for (int i = 1; i <= nfit; ++i) P(nfit + i) = b * std::pow(2.5, i - 1), P(i) = 1;
        } else if (s2 == 10) {
          const auto v = split(f.at(++q), ',');
          const int f1 = std::stoi(v.at(0)), f2 = std::stoi(v.at(1));
          P(f1) = P(f1) + P(f2);
          P(nfit + f1) = (P(nfit + f1) + P(nfit + f2)) / 2;
          for (int i = f2; i <= f2 + 2 * nfit; ++i) P(i) = P(i + 1);  // parm(f2:f2+2n)=parm(f2+1:f2+2n+1), element-wise forward
          --nfit;
          for (int i = nfit + f2; i <= nfit + f2 + nfit; ++i) P(i) = P(i + 1);
          o += " Done!\n";
        }
      }
      maxcall = 10000 * 2 * nfit;
    } else if (isel == 4) {
      tol = std::stod(f.at(1));
    } else if (isel == 5) {
      npoint = std::stoi(f.at(1));
    } else if (isel == 6) {
      radstep = std::stod(f.at(1)) / kBohrToAngstrom;
    } else if (isel == 7) {
      iscale = 1 - iscale;
    } else if (isel == 8) {
      ifittype = std::stoi(f.at(1));
    } else if (isel == 9) {
      ifixexp = 1 - ifixexp;
    } else if (isel == 10) {
      isort = 1 - isort;
    } else if (isel == 11) {
      idelredun = 1 - idelredun;
    } else if (isel == 12) {
      npoint_cb = std::stoi(f.at(1));
    } else if (isel == 13) {
      maxcall = std::stoi(f.at(1));
    } else if (isel == 1) {
      if (nfit == 0) {
        o += " Error: You should use option 3 to set initial guess of fitting functions first!\n Press ENTER button to return\n";
        continue;
      }
      o += " Initial guess of fitting functions:\n            Coefficient       Exponent\n" + print_parm() + " \n";
      o += " Calculating sphericalized radial density...\n";
      std::vector<double> radr(static_cast<size_t>(npoint));
      for (int i = 1; i <= npoint; ++i) radr[static_cast<size_t>(i - 1)] = radstep * i;
      std::vector<double> radrho = sph_avg(radr), rcb;
      int np = npoint;
      if (npoint_cb > 0) {
        for (int i = 1; i <= npoint_cb; ++i) {
          const double x = std::cos(i * kPi / (npoint_cb + 1));
          rcb.push_back((1 + x) / (1 - x));
        }
        const std::vector<double> rhocb = sph_avg(rcb);
        for (int i = 0; i < npoint_cb; ++i) {
          if (rcb[static_cast<size_t>(i)] > 10 / kBohrToAngstrom) continue;
          radr.push_back(rcb[static_cast<size_t>(i)]);
          radrho.push_back(rhocb[static_cast<size_t>(i)]);
          ++np;
        }
        std::vector<int> ix(static_cast<size_t>(np));
        for (int i = 0; i < np; ++i) ix[static_cast<size_t>(i)] = i;
        std::stable_sort(ix.begin(), ix.end(), [&](int a, int b) { return radr[static_cast<size_t>(a)] < radr[static_cast<size_t>(b)]; });  // sortr8
        std::vector<double> r2(static_cast<size_t>(np)), d2(static_cast<size_t>(np));
        for (int i = 0; i < np; ++i) r2[static_cast<size_t>(i)] = radr[static_cast<size_t>(ix[static_cast<size_t>(i)])], d2[static_cast<size_t>(i)] = radrho[static_cast<size_t>(ix[static_cast<size_t>(i)])];
        radr = r2, radrho = d2;
      }
      int nparm = 2 * nfit;
      o += "\n Maximum number of function calls:" + fmt_I(maxcall, 8) + "\n Convergence tolerance:" + fmt_F(tol, 16, 8) + "\n";
      if (ifixexp == 1) o += " Exponents are kept fixed as requested\n";
      if (ifittype == 1) o += " Fitting type: Minimizing absolute error\n";
      if (ifittype == 2) o += " Fitting type: Minimizing of relative error\n";
      if (ifittype == 3) o += " Fitting type: Minimizing radial distribution function error\n";
      o += " Fitting via Levenberg-Marquardt algorithm...\n \n";
      std::vector<double> fiterr(static_cast<size_t>(np));
      auto fcn = [&](int m, int n, const double* x, double* fv, int& iflag) {  // atmdens_fiterr
        (void)n;
        for (int ip = 0; ip < m; ++ip) {
          double t = 0;
          for (int q = 0; q < nfit; ++q) {
            const double e = ifixexp == 0 ? x[nfit + q] : expfit[static_cast<size_t>(q)];
            t = t + (ifunctype == 1 ? x[q] * std::exp(-e * radr[static_cast<size_t>(ip)]) : x[q] * std::exp(-e * radr[static_cast<size_t>(ip)] * radr[static_cast<size_t>(ip)]));
          }
          if (iflag == -999) fv[ip] = t;
          else if (ifittype == 1) fv[ip] = t - radrho[static_cast<size_t>(ip)];
          else if (ifittype == 2) fv[ip] = std::abs(t - radrho[static_cast<size_t>(ip)]) / radrho[static_cast<size_t>(ip)];
          else fv[ip] = (t - radrho[static_cast<size_t>(ip)]) * radr[static_cast<size_t>(ip)] * radr[static_cast<size_t>(ip)];
        }
      };
      int info = 0;
      auto run = [&]() {
        if (ifixexp == 0) {
          info = detail::lmdif1(fcn, np, nparm, parm.data(), fiterr.data(), tol, maxcall);
        } else {
          for (int q = 0; q < nfit; ++q) expfit[static_cast<size_t>(q)] = parm[static_cast<size_t>(nfit + q)];
          info = detail::lmdif1(fcn, np, nfit, parm.data(), fiterr.data(), tol, maxcall);
        }
      };
      if (idelredun == 0) {
        run();
      } else {
        int nremove = 0;
        while (true) {
          run();
          int irem = 0;
          for (int q = 1; q <= nfit; ++q) {
            const double c = P(q), e = P(nfit + q);
            if ((e > 1e5 && std::abs(c) < 5) || (e < 3 && std::abs(c) < 1e-4)) {
              irem = q;
              break;
            }
          }
          if (irem == 0) {
            for (int ip = 1; ip <= npoint_cb + 2 * npoint; ++ip) {
              const double rt = ip <= npoint_cb ? rcb[static_cast<size_t>(ip - 1)] : radstep / 2 * (ip - npoint_cb - 1);
              double cmin = 0, t = 0;
              int imin = 0;
              for (int q = 1; q <= nfit; ++q) {
                const double cv = ifunctype == 1 ? P(q) * std::exp(-P(nfit + q) * rt) : P(q) * std::exp(-P(nfit + q) * rt * rt);
                t += cv;
                if (q == 1 || cv < cmin) imin = q, cmin = cv;
              }
              if (t < 0) {
                irem = imin;
                o += " Negative fitted density is found at r=" + fmt_F(rt * kBohrToAngstrom, 8, 4) + " Angstrom\n";
                break;
              }
            }
          }
          if (irem == 0) {
            double old = 0;
            for (int ip = 1; ip <= npoint; ++ip) {
              const double rt = radstep / 2 * (ip - 1);
              const double v = fitdens(rt, parm.data(), nfit);
              if (ip == 1) {
                old = v;
                continue;
              }
              if (v > old) {
                o += " Fitted density is not monotonically decreased at r=" + fmt_F(rt * kBohrToAngstrom, 8, 4) + " Angstrom\n";
                irem = static_cast<int>(std::max_element(parm.begin() + nfit, parm.begin() + nparm) - (parm.begin() + nfit)) + 1;  // maxloc
                break;
              }
              old = v;
            }
          }
          if (irem == 0) break;
          o += " Delete redundant function (coeff=" + detail::fmt_1PE(P(irem), 12, 5, 2) + " exp=" + detail::fmt_1PE(P(nfit + irem), 12, 5, 2) + "), refitting...\n";
          for (int i = nfit + irem; i <= nfit + nfit - 1; ++i) P(i) = P(i + 1);
          for (int i = irem; i <= nfit + nfit - 2; ++i) P(i) = P(i + 1);
          --nfit;
          nparm = 2 * nfit;
          ++nremove;
        }
        o += nremove == 0 ? " No redundant fitting functions were found\n" : " Totally" + fmt_I(nremove, 3) + " redundant fitting functions have been eliminated\n";
        o += " \n";
      }
      if (info == 1 || info == 2 || info == 3) o += " Fitting has successfully finished!\n";
      else if (info == 5) o += " Warning: Convergence tolerance has not met while the maximum number of function calls has reached" + fmt_I(maxcall, 7) + "\n";
      else if (info == 6 || info == 7) o += " Error: Tolerance is too small, unable to reach the tolerance!\n";
      if (isort == 1) {
        o += " Sorting fitting functions according to their exponents...\n";
        std::vector<int> seq(static_cast<size_t>(nfit));
        for (int i = 0; i < nfit; ++i) seq[static_cast<size_t>(i)] = i;
        std::stable_sort(seq.begin(), seq.end(), [&](int a, int b) { return parm[static_cast<size_t>(nfit + a)] < parm[static_cast<size_t>(nfit + b)]; });
        std::vector<double> c(static_cast<size_t>(nfit)), e(static_cast<size_t>(nfit));
        for (int i = 0; i < nfit; ++i) c[static_cast<size_t>(i)] = parm[static_cast<size_t>(seq[static_cast<size_t>(i)])], e[static_cast<size_t>(i)] = parm[static_cast<size_t>(nfit + seq[static_cast<size_t>(i)])];
        for (int i = 0; i < nfit; ++i) parm[static_cast<size_t>(i)] = c[static_cast<size_t>(i)], parm[static_cast<size_t>(nfit + i)] = e[static_cast<size_t>(i)];
      }
      const double nelec = w.n_electrons();
      double rhoint = fitdensint(100, parm.data(), nfit);
      o += "\n Integral of fitted density calculated using 100 points:" + fmt_F(rhoint, 14, 8) + "\n";
      if (iscale == 1) {
        o += " Fitted coefficients are scaled by" + fmt_F(nelec / rhoint, 16, 8) + "\n";
        for (int i = 1; i <= nfit; ++i) P(i) = P(i) / rhoint * nelec;
      }
      o += std::string(" \n") + (iscale == 0 ? " Fitted parameters (a.u.):\n" : " Fitted parameters (a.u.) after scaling:\n") +
           "            Coefficient       Exponent\n" + print_parm() + " \n";
      std::vector<double> fitrho(static_cast<size_t>(np));
      {
        int flag = -999;
        fcn(np, nparm, parm.data(), fitrho.data(), flag);
      }
      double se = 0, m1 = 0, m2 = 0;
      for (int i = 0; i < np; ++i) se += (fitrho[static_cast<size_t>(i)] - radrho[static_cast<size_t>(i)]) * (fitrho[static_cast<size_t>(i)] - radrho[static_cast<size_t>(i)]);
      o += " RMSE of fitting error at all points:" + fmt_F(std::sqrt(se / np), 20, 6) + " a.u.^2\n";
      for (int i = 0; i < np; ++i) m1 += radrho[static_cast<size_t>(i)], m2 += fitrho[static_cast<size_t>(i)];
      m1 /= np, m2 /= np;
      double v1 = 0, v2 = 0, cv = 0;
      for (int i = 0; i < np; ++i) {
        const double d1 = radrho[static_cast<size_t>(i)] - m1, d2 = fitrho[static_cast<size_t>(i)] - m2;
        v1 += d1 * d1, v2 += d2 * d2, cv += d1 * d2;
      }
      const double pr = (cv / np) / std::sqrt(v1 / np) / std::sqrt(v2 / np);
      o += " Pearson correlation coefficient r:" + fmt_F(pr, 12, 6) + "  r^2:" + fmt_F(pr * pr, 12, 6) + "\n";
      if (std::any_of(fitrho.begin(), fitrho.end(), [](double x) { return x < 0; })) o += "\n Warning: Fitted density at one or more fitting points is negative!\n";
      while (true) {
        const auto f2 = split(next(), ':');
        const int s2 = std::stoi(f2.at(0));
        if (s2 == 0) break;
        if (s2 == -2) {  // the original tests isel2==2 here (bug): its "-2" does nothing and "2" writes fitparm.txt
          std::string t;
          for (int i = 1; i <= nfit; ++i) t += detail::fmt_1PE(P(i), 16, 6, 2) + detail::fmt_1PE(P(nfit + i), 16, 6, 2) + "\n";
          if (files) (*files)["fitparm.txt"] = t;
          o += " Done! fitparm.txt has been exported in current folder\n Column 1: Coefficients (a.u.)\n Column 2: Exponents (a.u.)\n";
        } else if (s2 == -1) {
          o += " Note: Units are in a.u.\n            Coefficient       Exponent\n" + print_parm();
        } else if (s2 == 1) {
          o += " Radial distance (Angstrom), actual density (a.u.), difference between fitted and actual density (a.u.) as well as relative difference\n";
          for (int i = 0; i < np; ++i) {
            const double r = radr[static_cast<size_t>(i)], a = radrho[static_cast<size_t>(i)], fr = fitrho[static_cast<size_t>(i)];
            o += " #" + fmt_I(i + 1, 5) + "  r:" + fmt_F(r * kBohrToAngstrom, 8, 5) + "  rho:" + fmt_F(a, 18, 8) + "  Diff:" + fmt_F(fr - a, 16, 8) + " (" + fmt_F((fr - a) / a * 100, 8, 2) + " %)\n";
          }
        } else if (s2 == 2) {  // reachable in openMTF (bug fix)
          std::string t;
          for (int i = 0; i < np; ++i)
            t += fmt_F(radr[static_cast<size_t>(i)] * kBohrToAngstrom, 8, 4) + fmt_F(radrho[static_cast<size_t>(i)], 20, 10) + fmt_F(fitrho[static_cast<size_t>(i)], 20, 10) +
                 fmt_F(fitrho[static_cast<size_t>(i)] - radrho[static_cast<size_t>(i)], 20, 10) + "\n";
          if (files) (*files)["radfit.txt"] = t;
          o += " \n Data has been exported to radfit.txt in current folder. Content:\n Column 1: Radial distance (Angstrom)\n Column 2: Actual density (a.u.)\n"
               " Column 3: Fitted density (a.u.)\n Column 4: Fitting error (a.u.)\n";
        } else if (s2 == 5) {
          std::string t;
          double rt = 0;
          while (true) {
            t += fmt_F(rt * kBohrToAngstrom, 8, 4) + fmt_F(fitdens(rt, parm.data(), nfit), 35, 12) + "\n";
            rt += radstep / 2;
            if (rt * kBohrToAngstrom > 10) break;
          }
          if (files) (*files)["fitdens.txt"] = t;
          o += " Done! fitdens.txt has been exported in current folder\n Column 1: Radial distance (Angstrom)\n Column 2: Fitted density (a.u.)\n";
        } else if (s2 == 6) {
          for (int nt = 40; nt <= 300; nt += 20) o += " Number of integration points:" + fmt_I(nt, 5) + "    Integral:" + fmt_F(fitdensint(nt, parm.data(), nfit), 16, 8) + "\n";
        } else if (s2 == 7) {
          o += " Input radial distance in Angstrom, e.g. 3.8\n Fitted density is" + detail::fmt_1PE(fitdens(std::stod(f2.at(1)) / kBohrToAngstrom, parm.data(), nfit), 16, 8, 2) + " a.u.\n";
        } else if (s2 == 8) {
          char nm[32];
          std::string el(element_symbol(a0.Z));
          std::snprintf(nm, sizeof nm, "%03d_%s.txt", a0.Z, el.c_str());
          std::string t = "case(" + fmt_I(a0.Z, 3) + ")\n" + (ifunctype == 1 ? "    nSTO=" : "    nGTF=") + fmt_I(nfit, 2) + "\n";
          auto D = [](double x) {
            std::string s = detail::fmt_1PE(x, 16, 8, 2);
            const size_t e = s.find('E');
            if (e != std::string::npos) s[e] = 'D';
            return s;
          };
          for (int i = 1; i <= nfit; ++i) t += "    atomcoeff(" + fmt_I(i, 2) + ")=" + D(P(i)) + "\n";
          for (int i = 1; i <= nfit; ++i) t += "    atomexp(" + fmt_I(i, 2) + ")=" + D(P(nfit + i)) + "\n";
          if (files) (*files)[nm] = t;
          o += std::string(" Data has been outputted to ") + nm + "\n";
        }
      }
    }
  }
  return o;
}

std::string other_session(const std::string& path, const std::vector<std::string>& actions,
                          std::map<std::string, std::string>* files, int nthreads) {
  // a cube file as the main file: atoms from the cube, its grid data become the "grid data in memory" (ifiletype 7)
  const bool is_cube = path.size() > 4 && (path.substr(path.size() - 4) == ".cub" || (path.size() > 5 && path.substr(path.size() - 5) == ".cube"));
  Wavefunction w;
  MemoryGrid mem;
  bool have_mem = false;
  if (is_cube) {
    const Cube c = read_cube(path);
    w.source_path = path;
    w.format = "cube";
    w.atoms = c.atoms;
    mem.grid = grid_box(c.org, c.axes[0][0], c.axes[1][1], c.axes[2][2], c.nx, c.ny, c.nz);
    mem.values = c.values;
    have_mem = true;
  } else {
    w = read_wavefunction(path);
  }
  std::string o;
  for (const auto& a : actions) {
    const size_t eq = a.find('=');
    const std::string key = a.substr(0, eq), val = eq == std::string::npos ? "" : a.substr(eq + 1);
    if (key == "hfforce") {
      o += hellmann_feynman_text(w);
    } else if (key == "corridx") {
      o += correlation_index_text(w);
    } else if (key == "ei") {
      std::vector<int> at;
      for (const auto& x : split(val, ','))
        if (!x.empty()) at.push_back(std::stoi(x));
      o += energy_index_text(w, at);
    } else if (key == "sphrad") {
      o += sph_atom_radial_density_text(w, files, nthreads);
    } else if (key == "moment") {
      o += function_moment_text(w, split(val, '|'), nthreads);
    } else if (key == "sdi") {
      o += sdi_text(w, split(val, '|'), nthreads, have_mem ? &mem : nullptr);
    } else if (key == "cvb") {
      const auto v = split(val, ',');
      o += cvb_text(w, std::stoi(v.at(0)), std::stoi(v.at(1)), std::stoi(v.at(2)), nthreads);
    } else if (key == "rdf") {
      o += rdf_text(w, split(val, '|'), files, nthreads);
    } else if (key == "intdiff2" || key == "intdiffabs") {  // 100 -> -4 / -5: FUNC|FILE2|DENSCUT
      const auto v = split(val, '|');
      o += integrate_difference_text(w, key == "intdiff2" ? 1 : 2, v.at(0), v.at(1), std::stod(v.at(2)), nthreads);
    } else if (key == "fukui-shannon") {  // 100 -> 4a: FILE2
      o += fukui_shannon_text(w, val, files, nthreads);
    } else if (key == "ked") {  // 1000 -> 92
      o += kinetic_functionals_text(w, nthreads);
    } else if (key == "energy-info") {  // 2000
      const auto v = split(val, '|'), first = split(v.at(0), ',');
      EnergyInfoOptions e;
      e.info = std::stoi(first.at(0));
      e.density = std::stoi(first.at(1));
      if (first.size() > 2 && first[2] != "scaled") throw std::invalid_argument("energy-info: INFO,DENSITY[,scaled]");
      e.scaled = first.size() > 2;
      Wavefunction reference;
      for (size_t i = 1; i < v.size(); ++i) {
        const size_t eq = v[i].find('=');
        const std::string name = v[i].substr(0, eq), text = eq == std::string::npos ? "" : v[i].substr(eq + 1);
        if (name == "promol") {
          reference = w;
          o += promolecular_wavefunction(reference, text, true);
          e.reference = &reference;
        } else if (name == "ref") {
          reference = read_wavefunction(text);
          e.reference = &reference;
        } else if (name == "grid") {
          e.grid = text;
        } else {
          set_user_parameter(e.par, v[i]);
        }
      }
      o += energy_information_text(w, e, files, nthreads);
    } else if (key == "intpt") {  // 1000 -> 93: y|n (Becke weights)
      o += becke_points_text(w, val == "y", files, nthreads);
    } else if (key == "atmrad") {  // 1000 -> 14: <input without extension>.rad next to the input file
      const size_t dot = path.rfind('.');
      const std::string out = path.substr(0, dot == std::string::npos ? path.size() : dot + 1) + (dot == std::string::npos ? ".rad" : "rad");
      o += " Converting to " + out + "\n";
      const std::string t = atomic_rad_file_text(read_wavefunction(path));
      std::ofstream(out) << t;
      o += " Done!\n";
    } else if (key == "multicube") {  // 200 -> 3: ORBITALS|GRID|MODE (MODE 1 separate files, 2 orbital.cub)
      const auto v = split(val, '|');
      o += multi_orbital_cube_text(w, v.at(0), v.size() > 1 ? v[1] : "", v.size() > 2 ? std::stoi(v[2]) : 1, files, nthreads);
    } else if (key == "lolipop") {  // 100 -> 14: menu inputs I1|I2|... ("1:orbs", "2:spc", ..., "0:ring atoms", "-1")
      o += lolipop_text(w, split(val, '|'), files, nthreads);
    } else if (key == "orbfit") {  // 200 -> 13: CUBE|I1|I2|... (see orbital_fit_grid_text)
      auto v = split(val, '|');
      const std::string cube = v.at(0);
      v.erase(v.begin());
      o += orbital_fit_grid_text(w, cube, v, files, nthreads);
    } else if (key == "scatter") {  // 100 -> 1: F1,F2|GRID|POST1|POST2|...
      auto v = split(val, '|');
      const std::string fs = v.at(0), gr = v.at(1);
      v.erase(v.begin(), v.begin() + 2);
      o += function_scatter_text(w, fs, gr, v, files, nthreads, have_mem ? &mem : nullptr);
    } else if (key == "stm") {  // 300 -> 4: I1|I2|... (see stm_text)
      o += stm_text(w, split(val, '|'), files, nthreads);
    } else if (key == "fitfunc") {  // 100 -> 23: I1|I2|... (see fit_function_atoms_text)
      o += fit_function_atoms_text(w, split(val, '|'), files, nthreads);
    } else if (key == "domain") {  // 200 -> 14: I1|I2|... (see domain_analysis_text)
      o += domain_analysis_text(w, have_mem ? &mem : nullptr, split(val, '|'), files, nthreads);
    } else if (key == "fukui-shannon-grid") {  // 100 -> 4b: info_rhodiff_grid on the grid data in memory
      if (!have_mem) throw std::invalid_argument("100 -> 4b needs grid data in memory (load a cube file)");
      for (Eigen::Index p = 0; p < mem.values.size(); ++p) {
        const double a = std::abs(mem.values(p));
        mem.values(p) = -a * std::log(a);
      }
      o += " Done!\n";
    } else if (key == "ringring") {  // 1000 -> 201: ISEL|NFRAME|FRAG1[|FRAG2]
      const auto v = split(val, '|');
      o += ring_ring_trajectory_text(path, std::stoi(v.at(0)), std::stoi(v.at(1)), detail::str2arr(v.at(2)),
                                     v.size() > 3 ? detail::str2arr(v[3]) : std::vector<int>{}, files);
    } else if (key == "ringrot") {  // 1000 -> 202: NFRAME|TIMESTEP|RING|LOOP|RADIUS
      const auto v = split(val, '|');
      o += ring_rotation_trajectory_text(path, std::stoi(v.at(0)), std::stod(v.at(1)), detail::str2arr(v.at(2)), detail::str2arr(v.at(3)),
                                         std::stod(v.at(4)), files);
    } else if (key == "mcbo-search") {  // 25 -> 1 -> -N: N|THRES
      const auto v = split(val, '|');
      o += " Calculating PS matrix, please wait...\n";
      o += multicenter_search_text(w, std::stoi(v.at(0)), std::stod(v.at(1)));
    } else if (key == "fitatm") {  // 300 -> 2: I1|I2|... (see fit_atomic_density_text)
      o += fit_atomic_density_text(w, split(val, '|'), files, nthreads);
    } else if (key == "fermi") {
      o += fermi_level_text(w, eq == std::string::npos ? std::vector<std::string>{} : split(val, '|'));
    } else {
      throw std::invalid_argument("unknown action " + a);
    }
  }
  return o;
}

}  // namespace openmtf

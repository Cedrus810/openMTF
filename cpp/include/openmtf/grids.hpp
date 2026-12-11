// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Real-space functions on a line, a plane and a 3D grid, and cube files (P2-M3), reproducing Multiwfn main functions
// 3 (study1dim), 4 (study2dim, plane types 1-7), 5 (study3dim/setgrid/savecubmat) and fileIO outcube/readcube.
// All coordinates in Bohr. See docs/plans/P2_detail_design.md §3 for the original rules and line numbers.
#pragma once
#include <array>
#include <string>
#include <vector>

#include "openmtf/realspace.hpp"

namespace openmtf {

// ---------------------------------------------------------------- line (main function 3)
struct LineSpec {
  Vec3 org{}, end{};
  int npts = 3000;  ///< num1Dpoints (3000); Multiwfn uses num1Dpoints/6 for function 12 (decided by the caller)
  Vec3 trans{};     ///< (end - org) / npts: the end point itself is never sampled
  double transr = 0;
};
/// Mode 1: two atoms (0-based), extended by aug1D beyond both atoms.
LineSpec line_from_atoms(const Wavefunction& w, int a1, int a2, int npts, double aug1D = 1.5);
/// Mode 2: two points.
LineSpec line_from_points(const Vec3& p1, const Vec3& p2, int npts);
std::vector<Vec3> line_points(const LineSpec& s);  ///< org + (ipt-1)*trans, ipt = 1..npts
struct LineStats {
  double min = 0, max = 0, sum = 0, integral = 0;  ///< "Minimal/Maximum value", "Summing up all values", sum*transr
};
LineStats line_stats(const LineSpec& s, const Eigen::VectorXd& v);
/// line.txt (format (4f12.6,1PE20.10E3)): x y z in Angstrom, ipt*transr in Angstrom, value.
std::string line_txt(const LineSpec& s, const Eigen::VectorXd& v);
void write_line_txt(const std::string& path, const LineSpec& s, const Eigen::VectorXd& v);

// ---------------------------------------------------------------- plane (main function 4)
struct PlaneSpec {
  int type = 5;  ///< Multiwfn plane type (plesel) 1..7
  Vec3 org{}, v1{}, v2{};
  int n1 = 100, n2 = 100;
  double d1 = 0, d2 = 0;  ///< step lengths written to plane.txt for types 4-7
};
/// Types 1/2/3 (XY at z / XZ at y / YZ at x), molecule present, drawing type without gradient/vector maps.
PlaneSpec plane_axis(const Wavefunction& w, int type, double fixed, int n1, int n2, double aug2D = 4.5);
/// Types 4/5: corner p2, directions p1-p2 and (p3-p2 orthogonalized), extended by aug2D; translation (transd1,
/// transd2) and rotation (degrees) as the original's options. Throws if the points are (nearly) collinear.
PlaneSpec plane_three_points(const Vec3& p1, const Vec3& p2, const Vec3& p3, int n1, int n2, double aug2D = 4.5,
                             double transd1 = 0, double transd2 = 0, double rotplane_deg = 0, int type = 5);
/// Type 6: origin and translation vectors.
PlaneSpec plane_vectors(const Vec3& org, const Vec3& v1, const Vec3& v2, int n1, int n2);
/// Type 7: parallel to bond (i1,i2), normal to the plane of atoms (j1,j2,j3); lengths dist1, dist2 (0-based atoms).
PlaneSpec plane_bond(const Wavefunction& w, int i1, int i2, int j1, int j2, int j3, double dist1, double dist2, int n1,
                     int n2);
/// Type 8: fit a plane through atoms, offset it by distance_angstrom along the fitted normal, and draw a
/// square of side length_angstrom. Internally converted to type 5 with aug2D=0, as define_parallel_plane does.
PlaneSpec plane_parallel(const Wavefunction& w, const std::vector<int>& atoms, double distance_angstrom,
                         double length_angstrom, int n1, int n2);
std::vector<Vec3> plane_points(const PlaneSpec& s);  ///< index i*n2 + j  (i outer), point org+(i-1)v1+(j-1)v2
/// Multiwfn planeesp: electronic ESP from the old code or LIBRETA, plus nuclear ESP. The external cubegen
/// branch is intentionally not used.
Eigen::VectorXd evaluate_plane_esp(const Wavefunction& w, const PlaneSpec& s, EspCode code = EspCode::Libreta,
                                   const EvalOptions& opt = {});
/// plane.txt: types 4-7 (5f10.5,1PE20.10E3) x y z i*d1 j*d2 (Angstrom); types 1-3 (3f10.5,1PE20.10E3).
std::string plane_txt(const PlaneSpec& s, const Eigen::VectorXd& v);
void write_plane_txt(const std::string& path, const PlaneSpec& s, const Eigen::VectorXd& v);

// ---------------------------------------------------------------- 3D grid (main function 5) and cube
struct GridSpec {
  Vec3 org{};
  double dx = 0, dy = 0, dz = 0;  ///< orthogonal axes (setgrid ends with gridv = diag(dx,dy,dz))
  int nx = 0, ny = 0, nz = 0;
  /// Grid vectors along the cell (setgrid_for_PBC: options 1-4 and 9 of periodic systems); then dx, dy, dz are
  /// gridv1(1), gridv2(2), gridv3(3) as the original sets them.
  bool vectors = false;
  std::array<Vec3, 3> gv{};
  size_t size() const { return static_cast<size_t>(nx) * static_cast<size_t>(ny) * static_cast<size_t>(nz); }
  /// getgridxyz (0-based indices): org + gridv1*i + gridv2*j + gridv3*k
  Vec3 point(int i, int j, int k) const;
  std::array<Vec3, 3> axes() const;  ///< gv, or diag(dx, dy, dz)
};
/// setgrid_for_PBC (grid.f90:498) for periodic systems: grid vectors along the cell vectors, nx = nint(len/spacing),
/// spacing adjusted to len/nx (the last point is one spacing short of the next cell). option 1/2/3: spacing
/// 0.4/0.25/0.15 Bohr, origin 0, lengths of the cell; option 4: given spacing (0 = 0.25); option 9: origin, lengths
/// (0 = cell length) and spacing (0 = 0.25), all in Bohr.
GridSpec grid_pbc(const Wavefunction& w, int option, double spacing = 0, const Vec3& org = {0, 0, 0},
                  const Vec3& lengths = {0, 0, 0});
/// The lines setgrid prints after the grid is set (origin, end point, spacing or grid vectors, point counts).
std::string grid_setup_text(const GridSpec& g);
/// setgrid options 1/2/3 (about 125000 / 512000 / 1728000 points), extension aug3D.
GridSpec grid_quality(const Wavefunction& w, int quality, double aug3D = 6.0);
/// setgrid option 4 with point counts / with spacings (note: nx = int(len/dx)+1, truncation as the original).
GridSpec grid_counts(const Wavefunction& w, int nx, int ny, int nz, double aug3D = 6.0);
GridSpec grid_spacing(const Wavefunction& w, double dx, double dy, double dz, double aug3D = 6.0);
/// setgrid option 5 (origin, spacing, counts) and 6 (centre in Bohr, counts, half extents).
GridSpec grid_box(const Vec3& org, double dx, double dy, double dz, int nx, int ny, int nz);
GridSpec grid_center(const Vec3& center, int nx, int ny, int nz, double ax, double ay, double az);
/// Values at all grid points, index i + nx*(j + ny*k). Coordinates are rounded through "(D20.13)" text as savecubmat
/// (isolated systems); periodic systems use getgridxyz directly and set w.pbc_neigh (gen_neigh_GTF).
Eigen::VectorXd evaluate_grid(const Wavefunction& w, Func f, const GridSpec& g, const FuncParams& par = {},
                              const EvalOptions& opt = {});
struct GridStats {
  double min = 0, max = 0;
  Vec3 min_at{}, max_at{};  ///< last grid point (i outer, j, k inner) holding the value, as findvalincub
  double sum = 0, sum_pos = 0, sum_neg = 0;  ///< already multiplied by dvol
};
GridStats grid_stats(const GridSpec& g, const Eigen::VectorXd& v);
/// Cube file as Multiwfn outcube: two title lines, (i5,3f12.6) headers, (i5,4f12.6) atoms (Z, nuclear charge, xyz),
/// data 6(1PE14.5E3) per record, z fastest, one record group per (x, y).
void write_cube(const std::string& path, const Wavefunction& w, const GridSpec& g, const Eigen::VectorXd& v);
/// The text write_cube writes.
std::string cube_text(const Wavefunction& w, const GridSpec& g, const Eigen::VectorXd& v);
struct Cube {
  std::string title1, title2;
  std::vector<Atom> atoms;
  Vec3 org{};
  std::array<Vec3, 3> axes{};
  int nx = 0, ny = 0, nz = 0;
  Eigen::VectorXd values;  ///< index i + nx*(j + ny*k)
  Cell cell;               ///< cell of VASP grid files (and .grd lattice); dims 0 otherwise
};
/// readcube: free-format; negative natoms means MO cube, then mo_select (1-based) picks one orbital.
Cube read_cube(const std::string& path, int mo_select = 1);
/// read_cube() on the file content `text`; `path` only names the file in error messages.
Cube parse_cube(const std::string& text, const std::string& path, int mo_select = 1);

/// readvti (fileIO.f90:3433): VTK image data, scalar data in x-fastest order.
Cube read_vti(const std::string& path);
/// readdx (fileIO.f90:3275): OpenDX; origin and deltas in Angstrom, data in z-fastest order.
Cube read_dx(const std::string& path);
/// readgrd (fileIO.f90:3329): Dmol3 .grd; cell lengths (Angstrom) and angles; the counts are numbers of spacings.
/// The original's origin uses ixback for all three grid vectors (orgx = (gridv1(1)+gridv2(1)+gridv3(1))*ixback,
/// orgy likewise with iyback, orgz with izback); kept.
Cube read_grd(const std::string& path);
/// readVASPgrd (fileIO.f90:2220): CHGCAR/CHG/ELFCAR/LOCPOT. second: load the second data set when present
/// (spin density / beta ELF / beta potential); chg_density: divide CHGCAR/CHG data by the cell volume;
/// locpot_esp / locpot_au: negate / convert from eV for LOCPOT (the original's y/n questions).
struct VaspGridOptions {
  bool second = false, chg_density = false, locpot_esp = false, locpot_au = false;
};
Cube read_vasp_grid(const std::string& path, const VaspGridOptions& o = {});
/// Grid file by name as readinfile dispatches: .cub/.cube, .grd, .vti, .dx, CHGCAR/CHG/ELFCAR/LOCPOT.
Cube read_grid_file(const std::string& path, const VaspGridOptions& vasp = {});

}  // namespace openmtf

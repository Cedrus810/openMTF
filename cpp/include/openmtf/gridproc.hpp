// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Main menu 13 "Process grid data" (procgriddata.f90) on a grid held in memory (Cube: cubmat, orgx/y/z, gridv1-3, the
// atoms a(:) of the loaded cube). Each option is one function; text files the original writes (output.txt, the
// exported cube, grid.xyz, intcurve.txt, ...) are returned as strings, and `report` holds the screen lines of the
// original that carry computed values (prompts without values are not reproduced). Lengths are in Bohr unless the
// name says Angstrom, as in the original's prompts.
#pragma once
#include <array>
#include <optional>
#include <string>
#include <vector>

#include "openmtf/grids.hpp"

namespace openmtf {

struct GridProcText {
  std::string report;  ///< screen lines with computed values
  std::string file;    ///< file written by the option (output.txt, the cube, grid.xyz); empty if none
};

/// 0: outcube_wrapper / outcube (fileIO.f90:7703).
GridProcText gridproc_export_cube(const Cube& c);
/// 1: all points to output.txt, (3f10.5,f22.15), Angstrom.
GridProcText gridproc_all_points(const Cube& c);
/// 2/3/4: points of the XY / YZ / XZ plane closest to the given Z / X / Y (Angstrom). Orthogonal grids only.
GridProcText gridproc_plane(const Cube& c, int option, double position_angstrom);
/// 5/6/7: average of XY / YZ / XZ planes within (low, high) of Z / X / Y (Angstrom). Orthogonal grids only.
GridProcText gridproc_plane_average(const Cube& c, int option, double low_angstrom, double high_angstrom);
/// 8 (three atoms, 1-based) and 9 (three points, Angstrom): doproject. tolerance_angstrom = 0 uses the recommended
/// value; project_to_xy = answer 1 to "If projecting data to XY plane?".
GridProcText gridproc_plane_atoms(const Cube& c, const std::array<int, 3>& atoms, double tolerance_angstrom,
                                  bool project_to_xy);
GridProcText gridproc_plane_points(const Cube& c, const std::array<Vec3, 3>& points_angstrom,
                                   double tolerance_angstrom, bool project_to_xy);
/// 10: points with value in [low, high] (identical limits: +-3%).
GridProcText gridproc_value_range(const Cube& c, double low, double high);
/// 11: grid data calculation, sub-option 1-22. `value`: the constant (1/3/5/7/9) or the factor of 18; `other`: the
/// second grid (2/4/6/8/10/11/12/18/19/21/22), which must have the same grid (readcubetmp check); `variable`: 'X',
/// 'Y' or 'Z' for 20.
GridProcText gridproc_calculate(Cube& c, int op, double value = 0.0, const Cube* other = nullptr, char variable = 'X');
/// 12: values of `other` at the points of `c` within value +- deviation_percent % (output.txt).
GridProcText gridproc_map_isosurface(const Cube& c, double value, double deviation_percent, const Cube& other);
/// 13: vdw_scale > 0: points outside vdw_scale x vdW radius of all listed atoms are set to set_value;
/// vdw_scale < 0: points inside |vdw_scale| x radius of any listed atom are set. Atoms 1-based.
GridProcText gridproc_set_by_atom_distance(Cube& c, double vdw_scale, double set_value, const std::vector<int>& atoms);
/// 14: points outside the overlap region of the two fragments are set to set_value.
GridProcText gridproc_set_outside_overlap(Cube& c, double vdw_scale, double set_value, const std::vector<int>& fragment1,
                                          const std::vector<int>& fragment2);
/// 15: values in [low, high] are set to set_value.
GridProcText gridproc_set_range(Cube& c, double low, double high, double set_value);
/// 16: scale [original_low, original_high] (both 0 = data min/max) to [new_low, new_high].
GridProcText gridproc_scale_range(Cube& c, double original_low, double original_high, double new_low, double new_high);

/// 17: statistics. region 0 = all points (sub-option 1); 1 rectangle, 2 cylinder, 3 sphere (sub-option 2).
struct GridStatOptions {
  int region = 0;
  std::optional<std::pair<double, double>> value_range;  ///< sub-option 2 value limits; unset = ENTER
  /// Rectangle limits as typed (Angstrom). The original only reads them when the input contains "a" (which then
  /// fails to parse), so numeric input leaves the grid extent in place; this is reproduced: the limits are ignored.
  std::optional<std::array<double, 6>> rectangle_angstrom;
  Vec3 cylinder_end1_angstrom{}, cylinder_end2_angstrom{};
  double cylinder_radius_angstrom = 0;
  Vec3 sphere_center_angstrom{};
  double sphere_radius_angstrom = 0;
};
GridProcText gridproc_statistics(const Cube& c, const GridStatOptions& o);  ///< file = grid.xyz (region != 0)

/// 18: integral curves along X / Y / Z. range_angstrom unset = entire range.
struct IntegralCurves {
  std::vector<double> position, integral, local_integral, plane_average;  ///< Bohr; unset outside the range = 0
  double low = 0, high = 0;  ///< Bohr
  std::string report;        ///< min/max lines
  std::string intcurve_txt, locintcurve_txt, pleavgcurve_txt;
  /// sub-option 11: linear interpolation of curve 1 (integral), 2 (local integral) or 3 (plane-averaged), Bohr.
  double interpolate(int curve, double position_bohr) const;
};
IntegralCurves gridproc_integral_curves(const Cube& c, char direction,
                                        std::optional<std::pair<double, double>> range_angstrom = std::nullopt);

/// 19: translate by fractions of the box along the three axes (-1..1, negative values add 1). Atoms move with the
/// grid; if any atom is then outside the box (cell = gridv x n) and wrap_atoms is true, atoms are wrapped as
/// PBCwrap_atoms does. report notes whether the original would ask about wrapping.
GridProcText gridproc_translate(Cube& c, double fraction1, double fraction2, double fraction3, bool wrap_atoms);
/// 20: duplicate the grid n1 x n2 x n3 times; duplicate_atoms also builds the supercell of the atoms.
GridProcText gridproc_duplicate(Cube& c, int n1, int n2, int n3, bool duplicate_atoms);

}  // namespace openmtf

// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
// P8-M4 batch 3: structured commands gridproc (main function 13), weak and igm (20), topo (2), basin (17) and
// surface (12). The CLI and openmtf.run() fill the argument structs from validated registry values (ArgValues) and
// render the same Result<...>: the screen text is Result::report, the files the original writes are
// Result::artifacts (in the order written; a name may occur twice, the last one is the file's content).
//
// topo, basin and surface are sessions: their options are actions run in the order given (ArgValues::entries()).
// A file an earlier action wrote is read back from the artifacts (e.g. basin --export then --load), so the result
// does not depend on the working directory between actions. A failure after output was produced throws
// CommandFailure with the report text and files produced until then.
#pragma once

#include <array>
#include <map>
#include <optional>
#include <string>
#include <vector>

#include "openmtf/command_spec.hpp"
#include "openmtf/result.hpp"
#include "openmtf/wavefunction.hpp"

namespace openmtf {

/// Grid of a result: origin and the three axis vectors (Bohr), point counts.
struct GridBox {
  Vec3 origin{};
  std::array<Vec3, 3> axes{};
  std::array<int, 3> n{};
};

// ---- weak (main function 20 options 1/2/4/5)
struct WeakArgs {
  std::map<std::string, std::string> parameters;  ///< given and default values by Python name (envelope)
  int option = 1;                                 ///< 1 NCI, 2 NCI (promolecular), 4 IRI, 5 DORI
  int grid_quality = 1;
  int nthreads = 1;
  bool scatter = false, cubes = false, restore = false, screen_covalent = false;
  std::string set_within, set_outside, f2_range;  ///< "low,high,value" / "low,high"; empty = not given
};

struct WeakCommandResult {
  int option = 0;
  GridBox grid;  ///< axes = diag(dx, dy, dz) as the legacy JSON reports the spacing
};

WeakArgs weak_args(const ArgValues& v);
Result<WeakCommandResult> run_weak(const std::string& path, const WeakArgs& a);

// ---- igm (main function 20 options 10/-10/11)
struct IgmArgs {
  std::map<std::string, std::string> parameters;
  int type = 1;
  int sl2r = 0;
  int grid_quality = 1;
  double vdwscl = 0;
  int nthreads = 1;
  std::vector<std::string> fragments;  ///< --frag values in order ("a", "c" or a LIST)
  std::string screen_intra, set_dg, set_dginter, pairs;
  int pair_grid = 2;
  bool scatter = false, cubes = false, pdb = false;
};

struct IgmCommandResult {
  int type = 0;
  GridBox grid;
};

IgmArgs igm_args(const ArgValues& v);
Result<IgmCommandResult> run_igm(const std::string& path, const IgmArgs& a);

// ---- gridproc (main function 13)
struct GridprocArgs {
  std::map<std::string, std::string> parameters;
  int option = 0;
  int calc = -1;
  int region = 0;
  std::optional<double> value, value2;
  bool project = true, wrap = false, dup_atoms = false;
  bool vasp_second = false, chg_density = false, locpot_esp = false, locpot_au = false;
  double tol = 0;
  std::string file2, var = "X", atoms, frag1, frag2, points, range, range2, vrange, cyl, sphere, dir = "Z",
                      fractions, dup, export_path;
  std::vector<std::string> interps;
};

struct GridprocCommandResult {
  int option = 0;
  GridBox grid;  ///< the grid after the operation
};

GridprocArgs gridproc_args(const ArgValues& v);
Result<GridprocCommandResult> run_gridproc(const std::string& path, const GridprocArgs& a);

// ---- topo, basin, surface: ordered actions
struct SessionArgs {
  std::map<std::string, std::string> parameters;  ///< "steps" (the actions as given) and nthreads
  int nthreads = 1;
  std::vector<ArgValues::Entry> steps;  ///< every action in order (without --nthreads/--json/--json-envelope)
};

SessionArgs session_args(const ArgValues& v);

struct TopoCp {
  int type = 0;  ///< 1 (3,-3), 2 (3,-1), 3 (3,+1), 4 (3,+3)
  Vec3 xyz{};
};

struct TopoCommandResult {
  std::vector<TopoCp> cps;
  int num_paths = 0;
};

Result<TopoCommandResult> run_topo(const std::string& path, const SessionArgs& a);

struct BasinCommandResult {
  int function = 0;
  std::vector<Vec3> attractors;
  std::vector<double> attractor_values;
  GridBox grid;
};

Result<BasinCommandResult> run_basin(const std::string& path, const SessionArgs& a);

struct SurfaceCommandResult {
  int num_vertices = 0;
  int num_triangles = 0;  ///< not eliminated
  double area = 0;        ///< Bohr^2
  double volume = 0;      ///< Bohr^3
};

Result<SurfaceCommandResult> run_surface(const std::string& path, const SessionArgs& a);

}  // namespace openmtf

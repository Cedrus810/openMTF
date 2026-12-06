// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Basin analysis (main menu 17, basin.f90 basinana), isolated systems. A Basins object is one session of the menu:
// it holds the grid data of the partitioning function, the attractors, the basin index of every grid point and the
// menu parameters; each method corresponds to one menu action and returns the screen text of the original (without
// prompts, progress bars and wall-clock lines). File exports return the file text.
//
// The basin generation is the single-thread order of the original (z outer, x inner): attractor numbering and the
// labels of the near-grid refinement depend on that order.
//
// Also the P3 entries that run basin analysis: AIM charges (main 7 -> 14) and AIM delocalization indices
// (main 9 -> 12).
#pragma once
#include <array>
#include <string>
#include <vector>

#include <Eigen/Dense>

#include "openmtf/grids.hpp"
#include "openmtf/realspace.hpp"
#include "openmtf/wavefunction.hpp"

namespace openmtf {

/// setgridforbasin (basin.f90:1475): grid used for generating basins. Lengths in Bohr.
struct BasinGridSetup {
  /// 1-4 quality (spacing 0.2/0.1/0.06/0.04), 5 spacing, 6 counts, 7 origin/step/counts, 8 centre; 11 periodic systems:
  /// grid along the cell vectors (setgrid_for_PBC(0.1,0)) from `origin` (Bohr), `lengths` (0 = cell length) and `spacing`.
  int mode = 1;
  int extension = 3;         ///< -10: 1 fixed distance, 2 scaled vdW radii (vdwr_tianlu), 3 box enclosing rho = rho_iso
  double ext_distance = 5.0;  ///< extension 1
  double ext_scale = 2.1;     ///< extension 2
  double rho_iso = 1e-6;      ///< extension 3
  double spacing = 0.1;       ///< modes 5, 8 and 11
  std::array<int, 3> n{};     ///< modes 6 and 7
  Vec3 origin{}, step{};      ///< mode 7 (origin also mode 11)
  Vec3 center{}, lengths{};   ///< mode 8 (lengths also mode 11)
};

class Basins {
 public:
  explicit Basins(const Wavefunction& w, int nthreads = 1);

  // ---- menu -1 and -6 parameters, and the answer to the low-value attractor prompt of generation
  int method = 3;               ///< 1 on-grid, 2 near-grid, 3 near-grid with boundary refinement
  bool locate_minima = false;   ///< -1 -> 2 (settings.ini ibasinlocmin)
  double valcritclus = 0.005;   ///< -6 -> 1 (fraction, the menu takes percent)
  int mergeattdist = 5;         ///< -6 -> 2
  int low_value_action = 3;     ///< 1 do nothing, 2 unassign, 3 assign to the nearest significant attractor

  // ---- 1: generate basins
  /// From a real-space function computed on the grid (savecubmat). Function 24 is computed with IRI_rhocut = 0.
  std::string generate(int func, const BasinGridSetup& grid, const FuncParams& par = {});
  /// 1 -> 2: regenerate from the grid data in memory (function label unchanged).
  std::string regenerate();
  /// Grid data loaded as the main input (cube): set_grid stores it (function label 0); regenerate() then generates
  /// the basins ("grid data in memory"). generate_from_cube does both.
  void set_grid(const Cube& cube);
  std::string generate_from_cube(const Cube& cube);

  // ---- attractors and exports
  std::string cluster(const std::vector<int>& attractors);  ///< -6 -> 3: merge the given (real) attractors
  std::string attractor_info(bool sorted) const;           ///< -3 (sorted: also the list sorted by value)
  std::string measure(const std::string& spec) const;      ///< -2, e.g. "a1 c3", "c6 a2 a5", "d3 a1"
  std::string attractors_file(int kind) const;             ///< -4: 1 pdb, 2 pqr, 3 txt, 4 gjf (file text)
  /// -5: "a" basin.cub; "b" mono/disynaptic (basinsyn.cub and basinfunc.cub); "c" selected basins (basinsel.cub);
  /// list with igrid 0-3 (basinNNNN.cub). Returns screen text; files are (name, text).
  std::string basin_cubes(const std::string& sel, std::vector<std::pair<std::string, std::string>>& files,
                          int igrid = 1, const std::vector<int>& list2 = {}, double outside = 0) const;
  std::string export_basinana(std::string* txt, std::string* cub) const;  ///< -45
  /// 1 with basinana.txt/.cub present and "y": load instead of regenerating.
  std::string load_basinana(const std::string& txt, const Cube& cub);

  // ---- analyses
  /// 2: func -1 external grid (values), 0 grid data in memory, else a real-space function.
  std::string integrate(int func, const FuncParams& par = {}, const Eigen::VectorXd* external = nullptr) const;
  /// 3: one basin (> 0), all (-1, screen) or all into multipole.txt (-2, *file).
  /// Expansion centers for option 3 taken from another session's basinana.txt (its pristine attractor grid indices
  /// and conversion table, evaluated on this grid, averaged as updaterealattprop): multipoles about the same origin
  /// as a reference whose representative attractor points differ. Empty text restores the own attractors.
  void set_multipole_centers_from(const std::string& basinana_txt);
  /// note: print the AIM note of the menu entry (once per entry of option 3).
  std::string multipoles(int ibasin, std::string* file = nullptr, bool note = true) const;
  /// 4: LI/DI; grid_kind 1 uniform, 2 mixed (AIM basins only). lidi_txt receives LIDI.txt if not null.
  std::string lidi(int grid_kind, std::string* lidi_txt = nullptr);
  std::string bom_txt(int grid_kind, std::string* file);  ///< 5
  std::string aom_txt(int grid_kind, std::string* file);  ///< 6
  /// 7: type 1 mixed grid, 2 exact boundary refinement, 3 approximate refinement (2 and 3 update the labels);
  /// -2 AIM charges (P3), returning charges and the .chg text.
  std::string integrate_mixed(int type, int func, const FuncParams& par = {}, Eigen::VectorXd* charges = nullptr);
  /// 8: multipoles in AIM basins with mixed grids; files multipole.txt and atom_moment.txt if not null.
  std::string multipoles_mixed(std::string* multipole_txt = nullptr, std::string* atom_moment_txt = nullptr);
  /// 9: population of attractor `att` in basin `ext_basin` of an external basin.cub with the same grid.
  std::string external_basin(const Cube& basin_cub, const std::vector<std::pair<int, int>>& queries) const;
  /// 10: HELP/HELV of the given ELF basins.
  std::string help_helv(const std::vector<int>& basins, double elf_thres = 0.5, double rho_thres = 0.001) const;
  /// 11: orbital composition. Each query is the menu input: orbital ("5", "3b", "h", "l+1"), "-1", "-4" (orbcomp.txt
  /// into *file), or "-9:LIST" (define fragment; "-9:" undefines).
  std::string orbital_composition(const std::vector<std::string>& queries, std::string* orbcomp_txt = nullptr);
  std::string elf_labels() const;  ///< 12

  // ---- state
  int function() const { return ifuncbasin_; }
  int num_attractors() const { return static_cast<int>(realatt_.size()); }
  /// Real attractors (after clustering): position (Bohr) and value.
  const std::vector<Vec3>& attractor_positions() const { return realatt_; }
  const std::vector<double>& attractor_values() const { return realattval_; }
  /// Basin index of each grid point, index i + nx*(j + ny*k): >0 basin, 0 unassigned, -1 went to box boundary,
  /// -2 box boundary.
  const std::vector<int>& labels() const { return gridbas_; }
  const std::vector<char>& interbasin() const { return interbas_; }
  const std::array<int, 3>& grid_size() const { return n_; }
  const Vec3& grid_origin() const { return org_; }
  const std::array<Vec3, 3>& grid_vectors() const { return gv_; }
  const Eigen::VectorXd& grid_values() const { return cub_; }

 private:
  friend struct BasinImpl;
  friend std::string aim_charges(const Wavefunction&, int, Eigen::VectorXd*, std::string*, int);
  friend std::string aim_di(const Wavefunction&, int, double, Eigen::MatrixXd*, int);
  Wavefunction w_;
  int nthreads_ = 1;
  int ifuncbasin_ = 0;
  FuncParams par_{};
  // grid (getgridxyz: org + v1*(i-1) + v2*(j-1) + v3*(k-1))
  Vec3 org_{};
  std::array<Vec3, 3> gv_{};
  std::array<int, 3> n_{};
  double dx_ = 0, dy_ = 0, dz_ = 0;
  Eigen::VectorXd cub_;  // cubmat
  bool from_cube_ = false;
  std::vector<int> gridbas_;
  std::vector<char> interbas_;
  // attractors: pristine (attgrid/attxyz/attval), conversion, real (after clustering)
  std::vector<std::array<int, 3>> attgrid_;
  std::vector<Vec3> attxyz_;
  std::vector<double> attval_;
  std::vector<int> attconv_;  // index iatt (1-based) -> real attractor; [0] unused
  std::vector<Vec3> realatt_;
  std::vector<double> realattval_;
  std::vector<std::vector<int>> realtable_;  // members (1-based pristine indices)
  std::vector<int> frag_;                    // option 11 fragment (1-based atoms)
  std::vector<Vec3> mp_centers_;             // option 3 centers if set (set_multipole_centers_from)
  // integratebasinmix(10) results: per basin (offset +1, from -1) ele,x,y,z,xx,yy,zz,xy,yz,xz; NCP positions; att2atm
  std::vector<std::array<double, 10>> mixed_moments_;
  std::vector<Vec3> mixed_cppos_;
  std::vector<int> mixed_a2a_;
  std::string multipoles_mixed_text(std::string* atom_moment, bool file) const;
  // BOM (basin overlap matrices) of the last genBOM: [basin] nmatsize x nmatsize; beta for U
  std::vector<Eigen::MatrixXd> bom_, bomb_;
};

/// AIM atomic charges (main 7 -> 14): basins of rho on grid `quality` (1-4) + integratebasinmix(-2).
/// Returns the screen text; *charges and *chg_text (the .chg file) if not null.
std::string aim_charges(const Wavefunction& w, int quality, Eigen::VectorXd* charges = nullptr,
                        std::string* chg_text = nullptr, int nthreads = 1);
/// AIM delocalization indices (main 9 -> 12): basins of rho on grid `quality` + LIDIbasin(2). As in the original
/// (ifuncbasin is still 0 there), the basin overlap matrices are integrated on the uniform grid.
std::string aim_di(const Wavefunction& w, int quality, double bndordthres = 0.05, Eigen::MatrixXd* di = nullptr,
                   int nthreads = 1);

}  // namespace openmtf

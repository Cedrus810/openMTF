// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024);
// T. Lu, F. Chen, J. Mol. Graph. Model. 38, 314 (2012) (improved Marching Tetrahedra).
//
// Quantitative molecular surface analysis (main menu 12, surfana.f90), isolated systems. A Surface object is one
// session of the menu: the settings of items 1-5 (surface definition, mapped function, grid spacing, advanced
// options), the generated surface (vertices, connectivity, triangles, mapped values, extrema) and the
// post-processing items. Methods return the screen text of the original (without prompts, progress bars and wall
// clock lines); file exports return the file text.
#pragma once
#include <array>
#include <string>
#include <vector>

#include <Eigen/Dense>

#include "openmtf/grids.hpp"
#include "openmtf/realspace.hpp"
#include "openmtf/wavefunction.hpp"

namespace openmtf {

class Surface {
 public:
  explicit Surface(const Wavefunction& w, int nthreads = 1);

  // ---- menu 1: surface definition. type 1 rho isosurface, 2 isosurface of function `func`, 5 Hirshfeld surface and
  // 6 Becke surface of the fragment `frag` (1-based atoms; isovalue 0.5), 10 isosurface of grid data (`cube`).
  std::string set_surface(int type, double isovalue, int func = 1, const FuncParams& par = {},
                          const std::vector<int>& frag = {}, const Cube* cube = nullptr);
  // ---- menu 2: mapped function. 1 ESP, 2 ALIE, 3 ESP of atomic charges (`charges`, names checked against the
  // atoms), 4 LEA, -4 LEAE, 5 EDR(r;d) (edr_d), 6 D(r) (edr_n/start/inc), 11 rho, 12 sign(lambda2)rho, 20 d_i,
  // 21 d_e, 22 d_norm (Hirshfeld/Becke surfaces), -1 the user-defined function of `par`.
  std::string set_mapped(int imapfunc, const std::vector<std::pair<std::string, double>>& charges = {}, double edr_d = 0.85,
                         int edr_n = 20, double edr_start = 2.5, double edr_inc = 1.5, const FuncParams& par = {});
  void set_spacing(double grdspc);  ///< menu 3
  // ---- menu 4
  void set_vdw_scale(double s) { vdwmulti_ = s; }
  /// 4 -> 2: toggles; switching elimination on takes the merging criterion (Bohr).
  void toggle_elimination(double critmerge = 0);
  void set_bisections(int n) { nbisec_ = n; }
  /// 0 (mapped = true) or 6 (mapped = false): generate the surface and analyze.
  std::string analyze(bool mapped = true);

  // ---- post-processing menu
  std::string surf_cube(std::string* file) const;                                ///< -2: surf.cub
  std::string extrema_txt(std::string* file) const;                              ///< 1: surfanalysis.txt
  std::string extrema_pdb(std::string* file) const;                              ///< 2: surfanalysis.pdb
  std::string discard_minima(const std::string& range);                          ///< 3: "lo,hi" or "d"
  std::string discard_maxima(const std::string& range);                          ///< 4
  std::string vtx_pdb(bool conect, double scale, std::string* file) const;       ///< 6 / 66 (scale for 11/12)
  std::string vtx_txt(std::string* file) const;                                  ///< 7
  std::string vtx_pqr(std::string* vtx, std::string* extrema) const;             ///< 8
  /// 9: area in value ranges; frag empty = whole surface; unit 1 a.u., 2 eV, 3 kcal/mol (ESP/ALIE/LEA only).
  std::string area_in_range(const std::vector<int>& frag, double low, double high, int nintervals, int unit = 1) const;
  /// 10: "x,y,z" (Angstrom), atom index, "g" (geometry centre) or "f" (farthest pair of vertices).
  std::string distances(const std::string& spec) const;
  /// 11 (frag empty: every atom) / 12 (one fragment); locsurf receives locsurf.pqr if not null.
  std::string local_properties(const std::vector<int>& frag, bool per_atom, std::string* locsurf = nullptr);
  std::string mapfunc_cube(std::string* file) const;                             ///< 13: mapfunc.cub
  /// 14: region around extreme `index` (type 1 minimum, 2 maximum) bounded by `crit`; selsurf.pqr.
  std::string extreme_area(int type, int index, double crit, std::string* selsurf) const;
  std::string surface_basins(std::string* pdb) const;                            ///< 15: surfbasin.pdb
  std::string tri_pdb(std::string* file) const;                                  ///< 16: tri.pdb
  std::string discard_extrema(int type, const std::vector<int>& list);           ///< 18 (type 1 maxima, 2 minima)
  std::string merge_extrema(int type, const std::vector<int>& list);             ///< 19
  // ---- 20: fingerprint plot and local contacts (Hirshfeld/Becke surfaces)
  /// 20 -> 1 / 2: set inside / outside atoms (empty list = the defaults, element filter optional).
  std::string set_contact_atoms(bool inside, const std::vector<int>& atoms, const std::string& element = "");
  /// 20 -> 0: contact-surface statistics; files: finger.pqr, finger_all.pqr, di_de.txt, di_de_all.txt (20 -> 0 -> 4/5).
  std::string contact_analysis(std::vector<std::pair<std::string, std::string>>* files = nullptr);
  std::string element_contacts() const;  ///< 20 -> 3

  // ---- results
  int num_vertices() const;  ///< not eliminated
  const std::vector<Vec3>& vertices() const { return vtx_; }
  const std::vector<double>& vertex_values() const { return val_; }
  const std::vector<char>& eliminated() const { return elimvtx_; }
  const std::vector<std::array<int, 3>>& triangles() const { return tri_; }  ///< 0-based vertex indices
  const std::vector<char>& eliminated_triangles() const { return elimtri_; }
  double area() const { return area_; }
  double volume() const { return volume_; }

 private:
  friend struct SurfImpl;
  Wavefunction w_;
  int nthreads_ = 1;
  // settings (surfana defaults)
  int isurftype_ = 1, imapfunc_ = 1, ifelim_ = 1, nbisec_ = 3, ifuncintp_ = 1;
  double surfisoval_ = 0.001, grdspc_ = 0.25, spcmergeratio_ = 0.5, critmerge_ = 0.125, vdwmulti_ = 1.7;
  FuncParams par_{};
  FuncParams mapped_par_{};  ///< user-defined mapped function (-1)
  std::vector<int> frag_;  // HirBecatm (1-based)
  Cube cube_{};
  bool has_cube_ = false;
  std::vector<double> chg_;  // charges of mapped function 3 (replace nuclear charges)
  double edr_d_ = 0.85;
  int edr_n_ = 20;
  double edr_start_ = 2.5, edr_inc_ = 1.5;
  // grid
  Vec3 org_{};
  double dx_ = 0, dy_ = 0, dz_ = 0;
  int nx_ = 0, ny_ = 0, nz_ = 0;
  Eigen::VectorXd cub_;  // cubmat, index (i-1) + nx*((j-1) + ny*(k-1))
  // surface
  std::vector<Vec3> vtx_;
  std::vector<double> val_;
  std::vector<std::vector<int>> conn_;  // 0-based neighbours in the original order
  std::vector<char> elimvtx_, elimtri_;
  std::vector<std::array<int, 3>> tri_;
  std::vector<double> triarea_, trival_;
  double area_ = 0, volume_ = 0;
  bool analyzed_ = false, mapped_ = false;
  int indsurfmin_ = -1, indsurfmax_ = -1;
  std::vector<int> locmin_, locmax_;  // 0-based vertex index, -1 = discarded
  int iespev_ = 0;
  std::vector<int> inarr_, outarr_;  // fingerprint inside/outside atoms (1-based)
};

}  // namespace openmtf

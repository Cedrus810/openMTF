// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Topology analysis of real-space functions (main menu 2, topology.f90 topo_main), isolated systems. A Topology object
// is one session of the menu: it holds the selected function, the parameters of menus -1/-2/-3, the critical points
// (CPs), the paths and the interbasin surfaces, and each method corresponds to one menu action. Methods return the
// screen text of the original (without prompts and progress bars); file exports return the file text.
//
// As topo_main does on entry, the session works on a copy of the wavefunction with virtual orbitals above LUMO+9
// discarded (delvirorb, idelvirorb=1) and duplicate GTFs merged (gen_GTFuniq).
#pragma once
#include <random>
#include <string>
#include <vector>

#include "openmtf/realspace.hpp"
#include "openmtf/wavefunction.hpp"

namespace openmtf {

/// CP type: 1 (3,-3), 2 (3,-1), 3 (3,+1), 4 (3,+3) (Multiwfn CPtype).
struct CriticalPoint {
  Vec3 r{};
  int type = 0;
};

/// Parameters of menus -1 (CP search), -2 (paths), -3 (interbasin surfaces) and option 6, defaults of module topo.
struct TopoParams {
  int maxcyc = 120;
  double stepscale = 1.0, gradconv = 1e-6, dispconv = 1e-7, minicpdis = 0.03, vdwsumcrit = 1.5, singularcrit = 5e-22;
  double value_low = 0, value_high = 0;  ///< -1 -> 9: reserve CPs with value in [low, high]; equal = all
  double trustrad = 0;
  int method = 1;  ///< 1 Newton, 2 Barzilai-Borwein, 3 steepest ascent, 4 steepest descent
  int maxpathpttry = 451;
  double pathstepsize = 0.03, discritpathfin = 0.05;
  int nsurfpt = 100, nsurfpathpercp = 40;
  double surfpathstpsiz = 0.02;
  double sphrad = 3.0;  ///< option 6
  int numsearchpt = 1000;
  Vec3 sphcen{0.0, 0.0, 0.0};
};

/// topology.f90 findcp: search a CP of function `func` from `start` on `w` as given (no delvirorb / gen_GTFuniq).
/// The CP is appended to `cps` if it converges, lies farther than p.minicpdis from every CP already in `cps` and
/// passes the value range; returns true in that case.
bool find_cp(const Wavefunction& w, int func, const FuncParams& par, const TopoParams& p, const Vec3& start,
             std::vector<CriticalPoint>& cps);

class Topology {
 public:
  explicit Topology(const Wavefunction& w, int nthreads = 1);

  /// Text printed on entering the module (delvirorb / gen_GTFuniq notes).
  const std::string& entry_report() const { return entry_; }
  const Wavefunction& wavefunction() const { return w_; }
  TopoParams& params() { return p_; }
  int function() const { return func_; }
  const std::vector<CriticalPoint>& cps() const { return cps_; }
  /// Paths: points (Bohr) of each path, in generation/sorting order.
  const std::vector<std::vector<Vec3>>& paths() const { return paths_; }

  /// -11: select real-space function (resets CPs/paths/surfaces and the function-dependent parameters).
  /// iri_type: 1 IRI, 2 IRI-pi (only for function 24).
  std::string select_function(int func, const FuncParams& par = {}, int iri_type = 1);
  /// -1 -> -1: restore default searching parameters.
  void restore_search_defaults();
  /// -1 -> 10: confine modes 2-5 to an atom list (1-based), or search between two lists; empty = all atoms.
  std::string set_search_atoms(const std::vector<int>& atoms);
  std::string set_search_fragments(const std::vector<int>& list1, const std::vector<int>& list2);

  // ---- CP search (1-6)
  /// 1: search from given starting points (Bohr); one call = one sub-option of menu 1. `lines` are printed before.
  std::string search_from_points(const std::vector<Vec3>& starts, const std::vector<std::string>& lines = {});
  std::string search_nuclei();     ///< 2
  std::string search_pairs();      ///< 3
  std::string search_triangles();  ///< 4
  std::string search_pyramids();   ///< 5
  /// 6: random points in a sphere; centers = 1-based atoms used in turn (empty = the current sphere center).
  /// The original uses the Fortran RANDOM_NUMBER generator; openMTF uses std::mt19937_64 with `seed`.
  std::string search_sphere(const std::vector<int>& centers, unsigned long long seed = 1);

  // ---- outputs
  std::string summary() const;                    ///< 0 / 00 (showtoposummary)
  std::string poincare_hopf() const;              ///< showPHrelat
  std::string cp_summary(bool angstrom) const;    ///< -4 -> 1 / -1
  std::string cps_txt() const;                    ///< -4 -> 4: CPs.txt
  std::string load_cps_txt(const std::string& text);  ///< -4 -> 5
  std::string add_cp(const Vec3& r, int type);   ///< -4 -> 3
  /// -4 -> 2: mode -1 all, 1 index list, 2 rho range (lo,hi), 3/4/5/6 by type, 7 far from fragment (factor, atoms).
  std::string delete_cps(int mode, const std::vector<int>& list = {}, double lo = 0, double hi = 0, double factor = 0);
  /// 7: properties of one CP (1-based) or, with icp = 0 / -1, CPprop.txt text (-1 omits the electronic ESP).
  std::string cp_properties(int icp, std::string* file_text = nullptr) const;

  // ---- paths (8, 9, -5) and surfaces (10)
  std::string generate_paths(int kind);           ///< 8: kind 1, (3,-1) -> (3,-3); 9: kind 2, (3,+1) -> (3,+3)
  std::string path_summary() const;               ///< -5 -> 1
  std::string path_detail(int ipath) const;       ///< -5 -> 2
  std::string delete_paths(const std::vector<int>& list);  ///< -5 -> 3; {0} deletes all
  std::string paths_txt() const;                  ///< -5 -> 4: paths.txt
  std::string load_paths_txt(const std::string& text);  ///< -5 -> 5
  std::string retain_paths(const std::vector<int>& frag1, const std::vector<int>& frag2, bool delete_bcps);  ///< -5 -> 8
  std::string bpcp_txt(std::string* file_text) const;  ///< -5 -> 9: bpcp.txt
  std::string surfaces(int icp);                  ///< 10: icp>0 add, icp<0 delete, 0 all (generate or delete)
  std::string surpath_txt(int icp, std::string* file_text) const;  ///< 10 -> "o icp"

  // ---- misc (20, 21, -9)
  std::string shannon_aromaticity(const std::vector<int>& cps) const;  ///< 20 (function 1 only)
  /// 21: gradient/curvature of rho along a unit direction at a CP (icp > 0) or point; direction from `dir`, or (if
  /// plane_atoms is not empty) the normal of the plane fitted to these atoms.
  std::string curvature(int icp, const Vec3& point, const Vec3& dir, const std::vector<int>& plane_atoms = {}) const;
  /// -9: one measurement, e.g. "a1 c3", "c6 a2 a5", "c2 c4 a3 c7".
  std::string measure(const std::string& spec) const;

 private:
  void findcp(const Vec3& start);
  void sort_cps(size_t first);
  void findpath(int icp, int kind);
  void sort_paths();
  void path_cp(int ipath, int& icp1, int& icp2, int& type) const;
  double path_length(int ipath) const;
  int ncp_atom(int icp) const;
  void bcp_atoms(int icp, int& iatm, int& jatm) const;
  void gen_surface(int icp, std::vector<std::vector<Vec3>>& surf) const;
  void grad_at(const Vec3& r, double& value, double g[3]) const;
  std::vector<int> search_list() const;
  std::string new_cp_summary(size_t numcpold) const;

  Wavefunction w_;
  std::string entry_;
  int nthreads_ = 1;
  int func_ = 1;
  FuncParams par_{};
  TopoParams p_{};
  int isearch_ = 0;
  std::vector<int> searchlist_;            // 0-based
  std::vector<bool> inlist1_, inlist2_;
  std::vector<CriticalPoint> cps_;
  std::vector<std::vector<Vec3>> paths_;
  std::vector<int> cp2surf_;               // per CP: 0 = none, else 1-based surface index
  std::vector<std::vector<std::vector<Vec3>>> surfs_;  // [surface][path][point]
  std::mt19937_64 rng_{1};
};

}  // namespace openmtf

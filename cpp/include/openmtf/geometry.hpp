// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Geometry-related analysis (main menu 26) and structure export. Functions take the system (atoms and cell of a
// Wavefunction, also from structure-only files) and return the text the original writes.
#pragma once
#include <array>
#include <map>
#include <optional>
#include <string>
#include <vector>

#include "openmtf/wavefunction.hpp"

namespace openmtf {

/// getcellabc (PBC.f90:428): cell lengths (Angstrom) and angles (degree).
struct CellParameters {
  double a = 0, b = 0, c = 0, alpha = 0, beta = 0, gamma = 0;
};
CellParameters cell_parameters(const Cell& cell);

/// outxyz (fileIO.f90:5686): .xyz text; periodic systems carry "Tv_n:" vectors in the title line.
std::string xyz_text(const Wavefunction& w);
/// outpdb (fileIO.f90:5567): .pdb text (CRYST1 for periodic systems; residue "MOL" when none was loaded).
std::string pdb_text(const Wavefunction& w);
/// outcif (fileIO.f90:9638): .cif text with fractional coordinates; the original offers it for 3D cells only.
std::string cif_text(const Wavefunction& w);

/// 26 -> 1 (calcmolinfo, otherfunc.f90:3425): mass, geometry/mass centres, nuclear (or .chg) charges and dipole,
/// their electrostatic interaction, radius of gyration, coordinate extremes, distance extremes, atoms closest to /
/// farthest from the geometry centre, inertia tensor, rotational constants and principal axes. `atoms` 1-based;
/// empty = whole system. Screen text of the original.
std::string geometry_properties(const Wavefunction& w, const std::vector<int>& atoms = {});

/// 26 -> 3 (calcMPP, otherfunc.f90:3796): plane fitted to the atoms (ptsfitplane, SVD), deviations, MPP and SDP.
/// `atoms` 1-based (empty = all; heavy_only = the "h" selection). pqr receives the .pqr the original offers (charge
/// column = signed distance to the plane in Angstrom for the selected atoms) if not null.
std::string planarity(const Wavefunction& w, const std::vector<int>& atoms, bool heavy_only = false, std::string* pqr = nullptr);
/// 26 -> 8 (calcmolsize, otherfunc.f90:3578): farthest atom pair, diameter/radius including vdW radii, box lengths
/// in the principal-axis orientation. new_pdb receives the new.pdb of suboption 2 if not null.
std::string molecular_size(const Wavefunction& w, std::string* new_pdb = nullptr);
/// 26 -> 16 (calcringsize, otherfunc.f90:3687): area (fan of triangles) and perimeter of a ring given in order.
std::string ring_size(const Wavefunction& w, const std::vector<int>& ring);
/// 26 -> 17 (calcfragdist, otherfunc.f90:3735): minimum/maximum atom distances and centre distances of two fragments.
std::string fragment_distance(const Wavefunction& w, const std::vector<int>& frag1, const std::vector<int>& frag2);

/// genZmat (sub.f90:5210): Z-matrix references i1/i2/i3 (1-based, 0 = none) of each atom and the bond length (Bohr),
/// angle and signed dihedral (degrees) they define (atomdist/atomang/atomdih without images). nullopt when no reference
/// atom satisfies the 0.5-179.5 degree condition (the original's ierror=1).
struct ZmatRow {
  int i1 = 0, i2 = 0, i3 = 0;
  double r = 0, angle = 0, dihedral = 0;
};
std::optional<std::vector<ZmatRow>> zmatrix(const Wavefunction& w);

/// 26 -> 4 (conn_coordnum, otherfunc.f90:112): connectivity index 1/(1+exp(-16 (4/3 (r_i+r_j)/r - 1))) with the
/// covr_pyy radii (nearest images for periodic systems), pairs >= print_threshold, per-atom sums. connmat receives
/// connmat.txt if not null.
std::string connectivity(const Wavefunction& w, double print_threshold = 0.1, std::string* connmat = nullptr);
/// 26 -> 5 (atmavgdist, otherfunc2.f90:815): bonds between two elements within `cutoff_angstrom` (nearest images),
/// their average/minimum/maximum length, optionally the average coordination number. Element names may be empty
/// when the system has a single element (the original does not ask then).
std::string average_bond_length(const Wavefunction& w, std::string element1, std::string element2, double cutoff_angstrom,
                                bool coordination = false);
/// 26 -> 6 (BLABOA, otherfunc2.f90:2648): atom sequence of the chain from `begin` to `end` (begin == end: closed
/// path) through bonded atoms (the .mol/.mol2 bond table or genconnmat), bond lengths and Mayer bond orders (if
/// the wavefunction has basis functions), BLA/BOA, optionally angles and dihedrals along the path. chain empty =
/// all atoms. bondalter receives bondalter.txt if not null.
std::string bla_boa(const Wavefunction& w, const std::vector<int>& chain, int begin, int end, bool angles = false,
                    std::string* bondalter = nullptr);

// ---- 26 -> 2: geometry operations (geom_operation, otherfunc3.f90:1972). They change `w` and return the screen text
// of the original (results and notes, without prompts). Atom lists are 1-based; empty = whole system. Whole-system
// orthogonal operations (3-11) of a system with a wavefunction also transform the wavefunction in the original
// (transwfn_orth); that is not implemented yet and those calls throw Unsupported (periodic systems: geometry only,
// with the original's note).
using Mat33 = std::array<std::array<double, 3>, 3>;
std::string geom_translate(Wavefunction& w, const std::vector<int>& atoms, const Vec3& shift_angstrom);       ///< 1
std::string geom_center_at_origin(Wavefunction& w, int center_type, const std::vector<int>& atoms);           ///< 2 (1 geometry, 2 mass, 3 nuclear charge)
/// 3: how 1/2/3 = around X/Y/Z, 4 = around the bond bond_atoms[0] -> bond_atoms[1], 5 = around `axis`.
std::string geom_rotate(Wavefunction& w, const std::vector<int>& atoms, int how, double degrees, const std::array<int, 2>& bond_atoms = {0, 0},
                        const Vec3& axis = {0, 0, 0});
std::string geom_apply_matrix(Wavefunction& w, const std::vector<int>& atoms, const Mat33& m, int apply);   ///< 4 (1 M v, 2 v M)
/// 5/6/8: make a bond (atoms), a vector, or the longest axis of `atoms` parallel to X/Y/Z (target_axis 1-3) or to
/// `target` (target_axis 4). what: 5 bond, 6 vector, 8 longest axis (7, dipole, needs the wavefunction transform).
std::string geom_align(Wavefunction& w, int what, const std::vector<int>& atoms, const Vec3& vector, int target_axis,
                       const Vec3& target = {0, 0, 0});
std::string geom_mirror(Wavefunction& w, const std::vector<int>& atoms, int plane);  ///< 9: 1 XY, 2 YZ, 3 XZ
std::string geom_invert(Wavefunction& w, const std::vector<int>& atoms);             ///< 10
std::string geom_plane_parallel(Wavefunction& w, const std::vector<int>& atoms, int plane);  ///< 11: 1 XY, 2 YZ, 3 XZ
std::string geom_scale(Wavefunction& w, const std::vector<int>& atoms, int coord, double factor, bool scale_cell = false);  ///< 12
/// 13: mode -1 reverse, 1/2/3 by X/Y/Z, 4 by bonded fragments, 5 element index (large to small), 6 hydrogens last,
/// 7 exchange pairs, 8 given order (list), 9 given atoms first (list). The wavefunction is not reordered (original).
std::string geom_reorder(Wavefunction& w, int mode, const std::vector<int>& list = {}, const std::vector<std::array<int, 2>>& pairs = {});
std::string geom_add_atom(Wavefunction& w, const std::string& element, const Vec3& xyz_angstrom);  ///< 15
std::string geom_remove_atoms(Wavefunction& w, const std::vector<int>& atoms);                     ///< 16
std::string geom_crop_atoms(Wavefunction& w, const std::vector<int>& atoms);                       ///< 17

// ---- 26 -> 2, periodic systems (19-28). Each throws std::invalid_argument for isolated systems (the original's
// "cell information must be provided" error).
std::string geom_supercell(Wavefunction& w, int n1, int n2 = 1, int n3 = 1);   ///< 19 (negative = duplicate backwards)
std::string geom_make_molecules_whole(Wavefunction& w);                       ///< 20 (makemolwhole)
std::string geom_scale_cell(Wavefunction& w, int which, double factor);       ///< 21: 0 all, 1/2/3 a/b/c
std::string geom_wrap(Wavefunction& w);                                       ///< 22 (PBCwrap_atoms)
std::string geom_translate_cell_axes(Wavefunction& w, double d1, double d2 = 0, double d3 = 0);  ///< 23 (Angstrom)
std::string geom_center_in_cell(Wavefunction& w, const std::vector<int>& atoms);                 ///< 24
/// 25: molecule of `atom` and the neighbouring molecules (closest contact < crit x vdW radii sum) from a 5x5x5
/// supercell; the result is non-periodic. crit 0 = the molecule only.
std::string geom_extract_cluster(Wavefunction& w, int atom, double crit = 1.2);
/// 26: option -1 restore (original_cell), 1-6 set a/b/c (Angstrom) or alpha/beta/gamma (degree) = values[0],
/// 7-9 set cell vector 1-3 (Angstrom, values[0..2]), 10 align a along X and ab in XY, 11 (hidden) zero the
/// off-axis components of vectors 2 and 3. Atoms are not moved.
std::string geom_set_cell(Wavefunction& w, int option, const std::vector<double>& values = {}, const Cell* original_cell = nullptr);
std::string geom_add_boundary_atoms(Wavefunction& w);                         ///< 27
std::string geom_swap_axes(Wavefunction& w, int which);                       ///< 28: 1 a<->b, 2 a<->c, 3 b<->c

// ---- 26 -> 2 -> 29-33: cell transformations (PBC.f90 cell_trans_driver, cpp/src/cell_transform.cpp)
/// 30 (mode_cell_transform_custom): new cell vectors a' = M11 a + M12 b + M13 c, ... (rows of `M`; for 2D cells
/// only the first two rows/columns are used). align: rotate a' to +X and a'b' to the XY plane. The original's
/// prompts become flags: allow_negative (det < 0), force (fractional M that breaks the translational symmetry).
std::string geom_transform_cell(Wavefunction& w, const Mat33& M, bool align = true, bool allow_negative = false,
                                bool force = false);

/// 29 (mode_orthocell_auto): (quasi-)orthogonal supercell. nmax: maximum cell-size multiplier of each search round
/// (the original starts with 24; option -1 searches again with a new value). select: candidate chosen from the last
/// round's table (0 = cancel); ignored when an exact orthogonal cell (<= 0.01 deg, multiplier <= 12) is applied
/// automatically. force_ortho: option 2 for a quasi-orthogonal candidate (shear to exact 90 deg).
std::string geom_orthogonal_cell(Wavefunction& w, const std::vector<int>& nmax = {24}, int select = 0, bool force_ortho = false);

/// 31 (mode_find_primcell): reduce to the primitive cell with the translational symmetry found within symprec
/// (Angstrom; the original default 0.01). The tolerance is refined automatically as in the original.
std::string geom_primitive_cell(Wavefunction& w, double symprec_angstrom = 0.01);

/// 32 (mode_cleave_slab): surface slab of the (hkl) plane. The fields are the original's menu options (applied in
/// the order 7, 8, 9, 2-6, then 0); defaults are the original's initial settings.
struct SlabOptions {
  std::vector<int> miller;          ///< h,k,l or Bravais-Miller h,k,i,l (h+k+i = 0); reduced to coprime integers
  int thickness_mode = 0;           ///< option 2: 0 default (repeat units, max(1, nint(8 A / d_hkl))), 1 repeat units, 2 sublayers, 3 minimum thickness
  int thickness_count = 0;          ///< number of repeat units (mode 1) or atomic sublayers (mode 2)
  double min_thickness = 8.0;       ///< mode 3, Angstrom (atom-to-atom)
  double vacuum = 15.0;             ///< option 3, Angstrom; 0 = oriented bulk cell
  int cut = 0;                      ///< option 4: 0 automatic default, k = detected cleavage plane k, -1 custom shift
  double shift = 0;                 ///< custom fractional shift along the normal (cut = -1)
  int size_na = 1, size_nb = 1;     ///< option 5 mode 1: in-plane repetitions
  double target_a = 0, target_b = 0;  ///< option 5 mode 2: approximate surface lengths (Angstrom), > 0 to use
  std::optional<double> bottom_z;   ///< option 6: bottom atom at this Z (Angstrom); unset = centred in c
  bool use_primitive = true;        ///< option 7: use the primitive cell when the input cell is not primitive
  bool orthogonal = false;          ///< option 8: exact orthogonal surface supercell (if one with area x <= 12 exists)
  double layer_tolerance = 0.05;    ///< option 9: sublayer grouping tolerance along the normal (Angstrom)
};
std::string geom_cleave_slab(Wavefunction& w, const SlabOptions& options);

/// 33 (mode_build_hetero): heterostructure of the current system (Part A, bottom; 2D or 3D periodic) and `part_b`
/// (top). Lattice matching (Zur-McGill search with polar-decomposition strain), candidate table, and optionally the
/// build of one candidate. The fields are the original's menu options (applied in the order 8, 9, 7, 1-6, then 0 and
/// the candidate menu -2, -5, -3, index); defaults are the original's initial settings.
struct HeteroOptions {
  double max_strain_pct = 3.0;      ///< option 1: maximum principal strain (%), (0, 40]
  int max_atoms = 300;              ///< option 2 (>= n_A + n_B)
  int strain_mode = 1;              ///< option 3: 1 strain B to match A, 2 strain A to match B, 3 average lattice
  int gamma_mode = 1;               ///< option 4: 1 any reduced cell, 2 90 deg, 3 60/120 deg, 4 [gamma_min, gamma_max]
  double gamma_min = 60, gamma_max = 120;
  bool twist = false;               ///< option 5 mode 2: twist angle within twist_target +/- twist_tolerance (deg)
  double twist_target = 0, twist_tolerance = 1.0;
  double interlayer = 3.0, vacuum = 15.0;  ///< option 6 (Angstrom)
  int shift_mode = 1;               ///< option 7: 1 fractional (du, dv) of the final cell, 2 Cartesian (dx, dy) in Angstrom
  double shift1 = 0, shift2 = 0;
  bool flip_b = false, rot180_b = false;  ///< option 7: flip Part B upside down; rotate it by 180 deg in-plane
  bool swap = false;                ///< option 8: swap Part A and Part B
  int axis_a = 3, axis_b = 3;       ///< option 9: stacking axes (1 a, 2 b, 3 c) of 3D parts
  std::optional<double> bottom_z;   ///< option 9: bottom atom at this Z (Angstrom); unset = centred in c
  double max_area = 0;              ///< option 9: maximum interface area (Angstrom^2), 0 unlimited
  int sort_mode = 1;                ///< candidate menu -2: 1 Pareto first, 2 RMS strain, 3 atoms, 4 Pareto only
  bool show_all = false;            ///< candidate menu -5 (otherwise the first 30 are listed)
  int inspect = 0;                  ///< candidate menu -3: details of this candidate (index in the listed order)
  int select = 0;                   ///< candidate to build (index in the listed order); 0 = only list the candidates
};
std::string geom_build_heterostructure(Wavefunction& w, const Wavefunction& part_b, const HeteroOptions& options);

/// 26 -> 10 / 300 -> 8 (molsurf_distmap, otherfunc3.f90:3776): surface distance projection map. For each (x, y) grid
/// point the scan goes down from zstart in steps of zstep until the point is inside the system surface; the value is
/// (z of the surface - zstart) in Angstrom (linear interpolation for density surfaces), zend - zstart if not found.
/// Unset ranges take the original's defaults (atoms' extent +/- 3 Bohr; zstart/zend = highest/lowest atom, zstart
/// 2 Angstrom higher for planar systems in XY).
struct DistMapOptions {
  int surface = 1;                  ///< 1 promolecular density, 2 electron density (wavefunction), 3 scaled vdW spheres
  double isovalue = 0.05;           ///< a.u., surfaces 1 and 2
  double vdw_scale = 1.0;           ///< surface 3
  std::optional<std::array<double, 2>> x_range, y_range;  ///< Angstrom
  int nx = 300, ny = 300;
  double zstep = 0.05;              ///< Angstrom
  std::optional<double> zstart, zend;  ///< Angstrom
  int zstart_atom = 0;              ///< > 0: zstart = Z of this atom (1-based; the original's "a N")
};
/// Returns the original's menu state (options 1-8); distmap_txt receives distmap.txt (X, Y in Angstrom, value) as
/// the original's plane map export (-2) writes it, with the X/Y coordinates offset by the lower range limits (the
/// original leaves the plane origin unset there and writes them from 0).
std::string surface_distance_map(const Wavefunction& w, const DistMapOptions& options, std::string* distmap_txt);

/// 26 -> 11 / 300 -> 1 (freeregion, otherfunc3.f90:46): free regions and free volume of a box (cell). A grid point is
/// occupied (raw value 0, else 1) when an atom is closer than scale x vdW radius (nearest image if `pbc`); the smoothed
/// grid is 1 - sum of switching functions (method 1 Gaussian with FWHM fwhm x vdW radius, 2 Becke with becke_iter
/// iterations, 3 error function with scale erf_scale), clipped at 0. Grid: origin and lengths in Angstrom (lengths 0 =
/// the cell vectors' lengths), spacing in Angstrom; nx = nint(len/spacing), vectors along the cell for 3D cells.
struct FreeRegionOptions {
  std::optional<bool> pbc;        ///< default: the system is periodic
  bool smooth = true;
  int smooth_method = 3;
  double fwhm = 2.0, erf_scale = 1.0;
  int becke_iter = 1;
  bool close_boundary = true;     ///< zero the boundary layers of both grids (after the volume)
  double scale = 1.0;             ///< vdW radius scale of the raw region
  Vec3 origin{0, 0, 0};           ///< Angstrom
  std::optional<Vec3> lengths;    ///< Angstrom; empty = the cell lengths
  double spacing = 0.25;          ///< Angstrom
};
/// Returns the screen lines from the grid report on; files receives free_prim.cub and (smooth) free_smooth.cub.
std::string free_region(const Wavefunction& w, const FreeRegionOptions& options, std::map<std::string, std::string>* files);

/// 26 -> 15 / "cav" (cavity_diameter, otherfunc.f90:3983): largest sphere free of the vdW spheres of `atoms` (1-based;
/// empty = all), contact distance to the nearest image. initcen 1: geometric centre of the atoms, 2: `point` in
/// Angstrom, 3: cell centre, 4: `point` as fractional coordinates (3/4 periodic only). adjust 0: keep the centre;
/// 1-7: maximize the radius along all / X / Y / Z / XY / XZ / YZ by finite-difference ascent with line search.
std::string cavity_diameter(const Wavefunction& w, const std::vector<int>& atoms, int initcen, const Vec3& point, int adjust);

/// 26 -> 13 / 100 -> 3 (molvol_MC + calcvolume, otherfunc.f90:2045/2082): Monte Carlo molecular volume from
/// int(100 * 2^pointexp) uniform points in the atoms' box enlarged by enlarbox x vdW radius. method 1 (MCvolmethod=1):
/// union of vdW spheres (enlarbox 1); method 2: rho > isovalue (needs a wavefunction). The original uses
/// RANDOM_NUMBER without a seed; here point i takes its three numbers from a counter-based generator (splitmix64 of
/// seed and i), so the result does not depend on the thread count. Returns the original's screen lines.
std::string vdw_volume_mc(const Wavefunction& w, int method, double pointexp, double isovalue = 0.001, double enlarbox = 1.7,
                          unsigned long long seed = 0);

/// 25 -> 6 / 6a / 6b (HOMA_Bird, HOMA_reparm; deloc_aromat.f90:347, 587): a session of menu actions in order, the
/// HOMA/Bird parameter tables kept across actions as the original's SAVEd arrays. Actions: "homa:RING[/RING...]",
/// "homapar:Z1,Z2,R,SIGMA[/...]", "bird:RING[/...]", "birdab:Z1,Z2,A,B[/...]", "birdv:N,V", "homac:RING[/...]",
/// "homer:RING[/...]" (RING = atom indices in bonding order, e.g. 1,2,3-6). Returns the screen lines.
std::string homa_bird_session(const Wavefunction& w, const std::vector<std::string>& actions);

/// 21 -> 1 EDA-FF (EDA.f90:50, EDA_forcefield): a session of menu actions in order. Atomic charges are those of a
/// .chg/.pqr input, otherwise zero until "load". Actions: "pqr" (-4 toggle atom-contribution .pqr files), "pairs" (-3
/// toggle interatm.txt), "ele=1|2" (-2: 1/r or 1/r^2), "vdw=1|2" (-1: UFF or AMBER99 & GAFF, default 2),
/// "frag=LIST/LIST/..." (2: fragments by atom lists), "fragfile=[PATH]" (2 with 0: one fragment per line, default
/// fragdef.txt), "load=[PATH]" (3: molecule list file, default mollist.txt; relative paths from the current folder),
/// "show" (4), "start" (1). Files (interatm.txt, atmint_*.pqr) go to `files`. Returns the screen lines.
std::string eda_ff_session(const Wavefunction& w, const std::vector<std::string>& actions, std::map<std::string, std::string>* files);

/// 1000 -> 201 ringring_geom (otherfunc.f90:4813) on the frames of the loaded .xyz trajectory: isel 1 distance between the
/// geometric centres of two fragments and angles involving the normal of fragment 1 (distangle.txt), isel 2 angles of
/// fragment 1 with the Cartesian planes (angle.txt). Atom indices 1-based.
std::string ring_ring_trajectory_text(const std::string& path, int isel, int nframe, const std::vector<int>& frag1,
                                      const std::vector<int>& frag2, std::map<std::string, std::string>* files);
/// 1000 -> 202 ring_rotate (otherfunc.f90:4921): rotation of a ring inside a loop along the trajectory (rotate.txt,
/// ring.xyz); frames whose ring centre is > 3 Angstrom from the loop centre are skipped, as is the frame after them.
std::string ring_rotation_trajectory_text(const std::string& path, int nframe, double timestep, const std::vector<int>& ring,
                                          const std::vector<int>& loop, double radius_angstrom, std::map<std::string, std::string>* files);

/// 26 -> 2 -> 18 displace_geom: random Gaussian displacements (Box-Muller as the original) of the selected atoms (empty =
/// all) along itype 1 X, 2 Y, 3 Z, 4 XY, 5 YZ, 6 XZ, 7 XYZ with standard deviation sigma (Angstrom); numgen geometries
/// written to new.xyz (newxyz), the geometry in memory restored after each (as the original). The original's random
/// sequence (ifort RANDOM_NUMBER, default seed) cannot be reproduced: openMTF uses std::mt19937_64(seed).
std::string geom_random_displace(Wavefunction& w, const std::vector<int>& atoms, int itype, double sigma_angstrom, int numgen,
                                 unsigned long long seed, std::string* newxyz);

}  // namespace openmtf

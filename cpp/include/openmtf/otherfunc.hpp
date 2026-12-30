// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Remaining analyses of main functions 100/200/300 (otherfunc*.f90), P6 M7. Each function returns the text the original
// prints on screen for the same input.
#pragma once
#include <map>
#include <string>
#include <vector>

#include <Eigen/Dense>

#include "openmtf/grids.hpp"
#include "openmtf/realspace.hpp"
#include "openmtf/wavefunction.hpp"

namespace openmtf {

/// 100 -> 20 hellmann_feynman (otherfunc.f90:4655): electronic part = -Z * d(eleesp)/dR by central differences
/// (step 1e-5 Bohr, eleesp1 as in a fresh session), nuclear part, total.
std::string hellmann_feynman_text(const Wavefunction& w);

/// 200 -> 15 elecorridx (otherfunc2.f90:1880): nondynamic/dynamic/total correlation indices from natural-orbital
/// occupations (wfntype 3/4; other types print zeros, as the original).
std::string correlation_index_text(const Wavefunction& w);

/// 200 -> 12 calcEIBPI (otherfunc2.f90:1043): EI index of each atom (1-based) in turn. Needs basis functions.
std::string energy_index_text(const Wavefunction& w, const std::vector<int>& atoms);

/// 300 -> 9 calc_Fermi_level (otherfunc3.f90:3986). `inputs` are the answers to "Input temperature (K) ...": "" =
/// 298.15 K, a number, or "thres=X" (the original's "thres" followed by X). Without GTFs (plain-text file) the orbital
/// energies are read from the file as the original does. May modify occupations (make_occ_integer_Aufbau).
std::string fermi_level_text(Wavefunction& w, const std::vector<std::string>& inputs);

/// 100 -> 10 sphatmraddens (otherfunc.f90:4752): spherically averaged density around the origin on 200 Becke-transformed
/// radial points (2030 Lebedev points), written as Fortran code to sphavgval.txt (`files`).
std::string sph_atom_radial_density_text(const Wavefunction& w, std::map<std::string, std::string>* files, int nthreads);

/// 200 -> 11 funcmoment (otherfunc2.f90:3294). `inputs`: menu choices in order, "-1" (toggle |f|), "3:N[:orb]" (function),
/// "4:x,y,z" (centre, Angstrom), "1", "2:y|n", "5:y|n" (y = use the centre found), "0". Fixed original bug: "Norm" of
/// the first moment is the norm (the original prints its square).
std::string function_moment_text(const Wavefunction& w, const std::vector<std::string>& inputs, int nthreads);



/// 200 -> 1 CVB_index (otherfunc2.f90:2129) for D-H...A (1-based atoms).
std::string cvb_text(const Wavefunction& w, int iD, int iH, int iA, int nthreads);

/// 200 -> 5 plotraddis (otherfunc2.f90:417): "1:N[:orb]", "2:x,y,z", "3:low,high" (Angstrom), "4:nsph", "5:nrad",
/// "0" (calculate), then export choices "5" RDF.txt, "6" intRDF.txt, "7" sphavgval.txt, "0" back, "-1" exit.
std::string rdf_text(const Wavefunction& w, const std::vector<std::string>& inputs, std::map<std::string, std::string>* files,
                     int nthreads);

/// 100 -> -4 / -5 intdiff (otherfunc.f90:1816): integral of (f1 - f2)^2 (itype 1) or |f1 - f2| (itype 2) on the
/// Becke grid of the first wavefunction; func as select_function ("N" or "N:orb"); points where rho (or f, for function
/// 1) of the first wavefunction exceeds denscut are skipped (0 = off). The original's reuse file is not written.
std::string integrate_difference_text(const Wavefunction& w, int itype, const std::string& func, const std::string& path2,
                                      double denscut, int nthreads);

/// 100 -> 4a info_rhodiff (LSB.f90:1498): Shannon-type integral of drho = rho1 - rho2; integrate.txt / neg_rhodiff.txt /
/// zero_rhodiff.txt into `files`.
std::string fukui_shannon_text(const Wavefunction& w, const std::string& path2, std::map<std::string, std::string>* files, int nthreads);

/// 1000 -> 92 intKED (LSB.f90:1079): KEDall functionals 2..24 integrated on the Becke grid (iKEDsel = 0, uservar = 0:
/// first derivatives only, so 24 (GEA4) is 0 as in the original). Fixed original bug: LG94 uses s^6, not 6 s.
std::string kinetic_functionals_text(const Wavefunction& w, int nthreads);

/// 1000 -> 93 outBeckeintpt (sub.f90): intpt.txt (atom, x, y, z, single-centre weight[, Becke weight]).
std::string becke_points_text(const Wavefunction& w, bool weights, std::map<std::string, std::string>* files, int nthreads);

/// 1000 -> 14 atmwfn2atmrad (population.f90:4727): text of the .rad file (974 Lebedev x 200 Becke radial points,
/// density > 1e-8 only, from the outermost point inwards).
std::string atomic_rad_file_text(const Wavefunction& w);

/// 200 -> 3 genmultiorbcube (otherfunc2.f90:311). sel: orbital list (str2arr) or one label (h, h-1, l+2, ha, lb ...);
/// grid: setgrid answer ("1"-"3", "4:..", "5:..", "6:..", "7:..", "8:cube", "11:..", "-10:aug:.."; see otherfunc.cpp);
/// mode 1: orbNNNNNN.cub each, 2: orbital.cub with all orbitals.
std::string multi_orbital_cube_text(const Wavefunction& w, const std::string& sel, const std::string& grid, int mode,
                                    std::map<std::string, std::string>* files, int nthreads);

/// 100 -> 14 LOLIPOP (otherfunc.f90:2156): menu inputs "1:pi orbitals", "2:spacing", "3:radius (A)", "4:distance (A)",
/// "5:side", "6" (toggle pt.xyz), "7" (isosurface window, ignored), "0:ring atoms" (calculate), "-1".
std::string lolipop_text(const Wavefunction& w, const std::vector<std::string>& inputs, std::map<std::string, std::string>* files,
                         int nthreads);

/// 200 -> 13 orbfitEDD (otherfunc2.f90:2226): least-squares fit of the grid data of a cube file by orbital densities.
/// inputs: "1:1" (no constraint) or "1:2:value", "2" (toggle memory / cube-file mode), "0:ORBS" (ORBS empty = all,
/// "o" = occupied, else a list) followed by the post-menu answers ("1" fitted.cub, "0" exit) and, in cube-file mode,
/// "y"/"n" for deleting rho_NNNNN.cub; "-1" returns. Cube-file mode uses the values read back from rho_NNNNN.cub.
std::string orbital_fit_grid_text(const Wavefunction& w, const std::string& cubepath, const std::vector<std::string>& inputs,
                                  std::map<std::string, std::string>* files, int nthreads);

/// 100 -> 1 funcvsfunc(0) (otherfunc.f90:397): grids of two functions ("F1[:orb],F2[:orb]"; 15&13, 16&14, 15&24 use the
/// combined savecubmat codes), standard deviations and Pearson r, then post-processing answers: "-2:lo,hi:v",
/// "-3:lo,hi:v", "-4", "2" (output.txt), "3" (func1.cub, func2.cub), "8:lo,hi", "9", "4"/"5" (plot ranges, ignored), "0".
/// With grid data in memory (`mem`, a cube file as the main file) funcs "0,0" takes it as function 1 and the cube file
/// `grid` as function 2 (readcubetmp; inconsistent grids print the original's errors and return).
struct MemoryGrid;
std::string function_scatter_text(const Wavefunction& w, const std::string& funcs, const std::string& grid,
                                  const std::vector<std::string>& post, std::map<std::string, std::string>* files, int nthreads,
                                  const MemoryGrid* mem = nullptr);

/// 300 -> 4 STM (otherfunc3.f90:1104), isolated systems: menu answers "1" (toggle mode), "2:bias V", "3:Ef eV",
/// "4:n|nx,ny[,nz]", "5:lo,hi|ext", "6:..", "7:z|zlo,zhi" (Angstrom), "0" (calculate). Constant-current mode then takes
/// post answers "2" (STM.cub), "3:current" (followed by plane-map answers), "0"; constant-height mode goes straight to
/// the plane-map answers: "-4:factor", "-2" (STM.txt), "-1". Fixed original bug: STM.txt X/Y start at the STM range.
std::string stm_text(const Wavefunction& w, const std::vector<std::string>& inputs, std::map<std::string, std::string>* files, int nthreads);

/// 100 -> 23 fitfunc (otherfunc.f90:3094): values on atoms (plus extra centres) reproducing a function on vdW-layer
/// points via 1/r. Menu answers "-2:file", "-1:file", "2:points per A^2", "3:layers", "4:s1,s2,...", "5:value|u", then
/// "1:FUNC" (as select_function) followed by the radii asked for elements without one (Bohr) and "y"/"n" (funcfitpt.txt).
std::string fit_function_atoms_text(const Wavefunction& w, const std::vector<std::string>& inputs, std::map<std::string, std::string>* files,
                                    int nthreads);

/// Grid data held in memory (a cube file loaded as the main file, Multiwfn ifiletype 7).
struct MemoryGrid {
  GridSpec grid;
  Eigen::VectorXd values;  ///< index i + nx*(j + ny*k)
};

/// 200 -> 14 domainana (otherfunc2.f90:1098). Menu answers "2:FUNC", "3:<value|>value", "4" (periodicity toggle),
/// then "1:GRID" (setgridfixspc answers joined by ':', see otherfunc.cpp) or "-1" (grid data in memory). Post answers:
/// "-1:LIST" (merge), "1:DOM:1|2:FUNC|3:CUBE", "2:1|2:FUNC|3:CUBE", "2b:LIST:REGION[:lo,hi]:FUNC", "4" (sort),
/// "5:DOM[:exp]", "6:LIST|a i,j", "6b:LIST:OUT", "10:DOM" (domain.cub), "11:DOM" (domain.pdb), "12:DOM" (domain.txt),
/// "3" (visualization, ignored), "0". Fixed original bug: merging keeps domain centres and grid labels consistent.
std::string domain_analysis_text(const Wavefunction& w, const MemoryGrid* mem, const std::vector<std::string>& inputs,
                                 std::map<std::string, std::string>* files, int nthreads);

/// 200 -> 19 SDI (otherfunc2.f90:3500): "-1:p" (exponent), then "1:N[:orb]" (function), "2:LIST" (orbitals; fixed
/// original bug: each selected orbital gets its own value) or "3" (grid data in memory, needs mem).
std::string sdi_text(const Wavefunction& w, const std::vector<std::string>& inputs, int nthreads, const MemoryGrid* mem = nullptr);

/// 300 -> 2 fitatmdens (otherfunc3.f90:359): Levenberg-Marquardt fit (MINPACK lmdif1) of the spherically averaged
/// density of a single atom at the origin by STOs/GTFs. Menu answers "2", "3:SUB[:ARG]..." (initial guess sub-menu:
/// 1:file, 2, 3, 4, 5, 7, 10:i,j; ends with the implied 0), "4:tol", "5:npoint", "6:spacing (A)", "7", "8:type", "9",
/// "10", "11", "12:n", "13:maxcall", "1" (fit), then quality-check answers "-2" (fitparm.txt), "-1", "1", "2"
/// (radfit.txt), "5" (fitdens.txt), "6", "7:r (A)", "8" (ZZZ_El.txt), "0"; "0" returns. Fixed original bug: -2 and 2.
std::string fit_atomic_density_text(const Wavefunction& w, const std::vector<std::string>& inputs, std::map<std::string, std::string>* files,
                                    int nthreads);

/// 2000 energy_info_project (LSB.f90:1700): information quantities of an energy density e(r), as the integral over the
/// whole space (Becke partition) or as grid data (ITA.cub). Derivatives of e are central differences (step 8e-4 Bohr).
struct EnergyInfoOptions {
  /// 1 Shannon -e ln e, 2 Fisher |grad e|^2/e, 3 alternative Fisher -lapl(e) ln e, relative to a reference e0:
  /// 4 Shannon e ln(e/e0), 5 Fisher e|grad e/e - grad e0/e0|^2, 6 alternative Fisher lapl(e) ln(e/e0)
  int info = 1;
  /// 1 total energy, 2/-2 Hamiltonian/Lagrangian kinetic energy, 3 electrostatic, 4 exchange-correlation (user.xc),
  /// 5 Weizsacker, 6 Pauli (user.ked), 7/-7 Fermionic quantum energy (Hamiltonian/Lagrangian)
  int density = 1;
  bool scaled = false;                      ///< divide e (and e0) by its integral
  const Wavefunction* reference = nullptr;  ///< reference state of 4-6 (promolecular_wavefunction() or another system)
  std::string grid;                         ///< grid of ITA.cub ("" = integrate); syntax of the other grid actions
  FuncParams par;
};
std::string energy_information_text(const Wavefunction& w, const EnergyInfoOptions& opt, std::map<std::string, std::string>* files,
                                    int nthreads);

/// Session driver for `openmtf other FILE --actions "A;B;..."` (actions run in order on the same wavefunction):
///   hfforce            100 -> 20
///   corridx            200 -> 15
///   ei=I,J,...         200 -> 12 for atoms I, J, ...
///   fermi=T1|T2|...    300 -> 9 (empty field = ENTER, "thres=X" changes the threshold)
///   sphrad             100 -> 10
///   moment=I1|I2|...   200 -> 11 (menu inputs, see function_moment_text)
///   sdi=I1|I2|...      200 -> 19
///   cvb=D,H,A          200 -> 1
///   rdf=I1|I2|...      200 -> 5
///   intdiff2=F|FILE2|CUT, intdiffabs=F|FILE2|CUT   100 -> -4 / -5
///   fukui-shannon=FILE2  100 -> 4a
///   ked                1000 -> 92
///   intpt=y|n          1000 -> 93
///   atmrad             1000 -> 14 (writes <input>.rad next to the input file)
///   multicube=ORBS|GRID|MODE  200 -> 3
///   lolipop=I1|I2|...  100 -> 14
///   orbfit=CUBE|I1|...  200 -> 13
///   scatter=F1,F2|GRID|P1|...  100 -> 1
///   stm=I1|I2|...      300 -> 4
///   fitfunc=I1|I2|...  100 -> 23
///   domain=I1|I2|...   200 -> 14
///   fukui-shannon-grid 100 -> 4b (-|f| ln|f| of the grid data in memory)
///   mcbo-search=N|THRES  25 -> 1 -> -N
///   ringring=..., ringrot=...  1000 -> 201 / 202 (see geometry.hpp)
///   fitatm=I1|I2|...   300 -> 2
///   energy-info=INFO,DENSITY[,scaled][|promol=ATOMWFN_DIR or |ref=FILE][|grid=GRID][|NAME=VALUE...]  2000 (parameters
///                      ked and xc as set_user_parameter)
/// A cube file given as FILE provides the atoms and the "grid data in memory".
/// `files` receives files the original writes into the current folder (name -> content).
std::string other_session(const std::string& path, const std::vector<std::string>& actions,
                          std::map<std::string, std::string>* files, int nthreads);

}  // namespace openmtf

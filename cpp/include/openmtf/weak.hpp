// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Main menu 20 (visweak.f90, visual study of weak interaction).
// Options 1/2/4/5 run funcvsfunc (otherfunc.f90:397): a grid of sign(lambda2)rho (function 1) and RDG / promolecular
// RDG / IRI / DORI (function 2), followed by the post-processing menu (scatter points to output.txt, func1.cub and
// func2.cub, modifying function 2 by ranges of function 1, ...). The grid is set up by setgrid with aug3D = 1.5.
#pragma once
#include <string>
#include <vector>

#include <Eigen/Dense>

#include "openmtf/gridproc.hpp"
#include "openmtf/grids.hpp"
#include "openmtf/realspace.hpp"
#include "openmtf/wavefunction.hpp"

namespace openmtf {

struct WeakScatter {
  GridSpec grid;
  Eigen::VectorXd f1, f2;        ///< cubmat / cubmattmp, index i + nx*(j + ny*k)
  Eigen::VectorXd f2_original;   ///< backup made by the first -2/-3 (empty when not modified)
  std::string f1name, f2name;    ///< "sign(lambda2)rho", "RDG" / "IRI" / "DORI"
};

/// Grid of funcvsfunc: setgrid options 1/2/3 with aug3D = 1.5 Bohr (funcvsfunc sets it before setgrid).
GridSpec weak_grid(const Wavefunction& wfn, int quality);
/// option 1 (NCI), 2 (promolecular NCI), 4 (IRI), 5 (DORI). par: RDG_maxrho, IRI_rhocut, IRI exponent (settings.ini).
WeakScatter weak_scatter(const Wavefunction& wfn, int option, const GridSpec& grid, const FuncParams& par = {},
                         const EvalOptions& opt = {});

/// post-processing 2: all points, (3f12.6,2E16.8), coordinates in Angstrom.
std::string weak_scatter_text(const WeakScatter& s);
/// post-processing 3: func1.cub (function 1) and func2.cub (function 2), outcube format.
std::string weak_cube_text(const Wavefunction& wfn, const WeakScatter& s, int which);
/// post-processing -2 (within = true: function-1 value in [low, high]) / -3 (outside: >= high or <= low): set
/// function 2 to `value`; -4 restores the original function 2.
void weak_set_f2(WeakScatter& s, bool within, double low, double high, double value);
void weak_restore_f2(WeakScatter& s);
/// post-processing 8: points whose function 2 lies in [low, high] (output.txt) and the count / min-max lines.
GridProcText weak_points_in_f2_range(const WeakScatter& s, double low, double high);
/// post-processing 9 (IRI): set IRI to 100 where sign(lambda2)rho <= -0.1.
void weak_screen_covalent(WeakScatter& s);

// ------------------------------------------------------------------ IGM (options 10 / -10 / 11), visweak.f90:369
struct IgmOptions {
  int type = 1;  ///< 1 IGM (option 10), -1 mIGM (-10), 2 IGMH (11)
  std::vector<std::vector<int>> fragments;  ///< 1-based atoms per fragment (at least one fragment)
  /// sign(lambda2)rho: 1 actual density, 2 promolecular density (asked for IGM/mIGM when the file has a
  /// wavefunction; otherwise 2). IGMH always uses 1. 0 = 1 if the file has orbitals, else 2.
  int sl2r = 0;
  double vdw_scale = 0.0;  ///< settings.ini IGMvdwscl (0 = no prescreening)
  int nthreads = 1;
};
struct IgmResult {
  GridSpec grid;
  Eigen::VectorXd sl2r, dg, dg_inter, dg_intra;  ///< index i + nx*(j + ny*k); screened grids are 0
  double dg_int = 0, dg_inter_int = 0, dg_intra_int = 0;
  std::vector<std::vector<int>> fragments;
  int type = 1;
  double vdw_scale = 0.0;
  std::string report;  ///< prescreening percentage and the three integrals
};
/// setgrid options 1/2/3 with aug3D = 2 Bohr (IGM sets it before setgrid).
GridSpec igm_grid(const Wavefunction& wfn, int quality);
IgmResult igm_analysis(const Wavefunction& wfn, const GridSpec& grid, const IgmOptions& opts);
/// post-processing 2: output.txt, (4E16.8) of dg_inter, dg_intra, dg, sl2r (i outer, k inner).
std::string igm_scatter_text(const IgmResult& r);
/// post-processing 3: "sl2r", "dg_inter", "dg_intra", "dg" (the last two only when IGMvdwscl = 0).
std::string igm_cube_text(const Wavefunction& wfn, const IgmResult& r, const std::string& which);
/// post-processing 5: dg_intra = 0 where sign(lambda2)rho is outside [low, high].
void igm_screen_intra(IgmResult& r, double low, double high);
/// post-processing 7 (dg) / 8 (dg_inter): set to `value` where sign(lambda2)rho > high or < low.
void igm_set_outside(IgmResult& r, bool inter, double low, double high, double value);
/// post-processing 6: atomic and atomic pair delta-g indices (atmdg.txt), IBSIW (IBSIW.txt) and atmdg.pdb between
/// fragments ifrag and jfrag (1-based); grid 1-5 of calcatmpairdg (5 = radpot/sphpot).
struct IgmAtomPairs {
  Eigen::MatrixXd pair_dg;  ///< natm(ifrag) x natm(jfrag)
  std::string atmdg_txt, ibsiw_txt, atmdg_pdb;
  std::string warning;  ///< periodic systems: the original's screen warning (printed before the grid menu)
};
IgmAtomPairs igm_atom_pairs(const Wavefunction& wfn, const IgmResult& r, int ifrag, int jfrag, int grid,
                            int radpot = 75, int sphpot = 434);

// ------------------------------------------------------------------ aNCI (option 3), visweak.f90:72
/// Frames of a multi-frame .xyz file (readxyz / readxyztrj): element names and Angstrom coordinates, converted to
/// Bohr; nuclear charge = Z as for .xyz input.
std::vector<std::vector<Atom>> read_xyz_frames(const std::string& path);
struct AnciResult {
  GridSpec grid;
  Eigen::VectorXd avgdens, avgrdg, avgsl2r;  ///< index i + nx*(j + ny*k)
  std::vector<Atom> atoms;                   ///< atoms of the last frame read (written to the cube files)
  int first = 1, last = 1;
};
/// setgrid options 1/2/3 on the first frame with aug3D = settings.ini value (6 Bohr).
GridSpec anci_grid(const std::vector<Atom>& first_frame, int quality, double aug3D = 6.0);
/// avg_rhogradhess + avg_RDG_sl2r over frames first..last (1-based). rdg_promol_maxrho = RDGprodens_maxrho.
/// Note: the original misbehaves when first > 1 (its progress display gets an index beyond the frame count; in a
/// test it used 85 GB before being killed), so only first = 1 has reference data.
AnciResult anci(const std::vector<std::vector<Atom>>& frames, const GridSpec& grid, int first, int last,
                int nthreads = 1, double rdg_promol_maxrho = 0.1);
/// menu 5: output.txt, (3f12.6,2E16.8) of averaged sign(lambda2)rho and RDG.
std::string anci_scatter_text(const AnciResult& r);
/// menu 6 / 9: "avgRDG", "avgsl2r", "avgdens" cube files.
std::string anci_cube_text(const AnciResult& r, const std::string& which);
/// menu 7: thermal fluctuation index (thermflu.cub), calcexport_TFI.
std::string anci_tfi_cube_text(const std::vector<std::vector<Atom>>& frames, const AnciResult& r, int nthreads = 1);

// ------------------------------------------------------------------ aIGM / amIGM (options 12 / -12), visweak.f90:1177
struct AigmOptions {
  int type = 1;  ///< 1 aIGM, -1 amIGM
  std::vector<std::vector<int>> fragments;  ///< 1-based atoms, at least two fragments
  int first = 1, last = 0;  ///< frame range (1-based); last = 0: all frames (ENTER)
  double vdw_scale = 2.0;   ///< settings.ini amIGMvdwscl (0 = no prescreening)
  int nthreads = 1;
};
struct AigmResult {
  GridSpec grid;
  Eigen::VectorXd avgdens, avgrdg, avgsl2r, dg_inter;  ///< averaged quantities; screened grids keep their zero data
  std::vector<char> dogrid;                             ///< prescreening result (empty: none)
  std::vector<Atom> atoms;                              ///< last frame read (written to cube files)
  std::vector<std::vector<int>> fragments;
  int type = 1, first = 1, last = 1;
  std::string report;  ///< frame selection and prescreening lines
};
AigmResult aigm(const std::vector<std::vector<Atom>>& frames, const GridSpec& grid, const AigmOptions& opts);
/// post-processing 2: output.txt, (2E16.8) of averaged sign(lambda2)rho and dg_inter (i outer, k inner).
std::string aigm_scatter_text(const AigmResult& r);
/// post-processing 3 / 4: "avgdg_inter", "avgsl2r", "avgRDG".
std::string aigm_cube_text(const AigmResult& r, const std::string& which);
/// post-processing 5: thermal fluctuation index of the density (thermflu.cub).
std::string aigm_tfi_cube_text(const std::vector<std::vector<Atom>>& frames, const AigmResult& r, int nthreads = 1);
/// post-processing 8: standard deviation of dg_inter (stddg_inter.cub) and TFI(amIGM) = std / dg_inter
/// (TFI_amIGM.cub); both use IGMgrad_Hirshpromol for either type, as the original does.
std::pair<std::string, std::string> aigm_std_cube_texts(const std::vector<std::vector<Atom>>& frames, const AigmResult& r,
                                                        int nthreads = 1);

// ------------------------------------------------------------------ vdW potential (option 6), visweak.f90:1656
struct VdwPotentialGrids {
  GridSpec grid;
  Eigen::VectorXd repulsion, dispersion, vdw;  ///< kcal/mol, index i + nx*(j + ny*k)
  std::string report;                          ///< probe element and its UFF parameters
};
/// setgrid options 1/2/3 with aug3D = 8 Bohr.
GridSpec vdw_grid(const Wavefunction& wfn, int quality);
/// probe: element index of the probe atom (settings.ini ivdwprobe, default 6).
VdwPotentialGrids vdw_potential(const Wavefunction& wfn, const GridSpec& grid, int probe = 6, int nthreads = 1);
/// "repul" (repul.cub), "disp" (disp.cub), "vdW" (vdW.cub)
std::string vdw_cube_text(const Wavefunction& wfn, const VdwPotentialGrids& v, const std::string& which);

}  // namespace openmtf

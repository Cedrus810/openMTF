// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Input files of quantum chemistry programs with fixed templates (100 -> 2 -> 10, 11, 13, 14, 16-21, 26; 1000 -> 13),
// fileIO.f90 outgjf ... outQEinp. Each function returns the text of the file the original writes.
#pragma once
#include <optional>
#include <string>
#include <vector>

#include <Eigen/Dense>

#include "openmtf/wavefunction.hpp"

namespace openmtf {

/// path2filename (util.f90:1103): file name without directory and without everything from its first '.'.
std::string path_stem(const std::string& path);

struct GjfOptions {
  /// 1 Cartesian, 2 Z-matrix with variable names ("zmat"/"zmat1"), -2 Z-matrix with values ("zmat2")
  int coord = 1;
  /// "Do you also want to write current wavefunction as initial guess" (asked when the basis layer exists and the
  /// kind is R/U/RO): the (5E16.9) guess=cards block
  bool guess = false;
  /// "custom": net charge, multiplicity and the atoms (1-based, in this order) written
  std::optional<int> charge, multiplicity;
  std::vector<int> atoms;
  /// "Bq": atoms not in `real_atoms` are written as ghosts (name-Bq); needs coord = 1
  std::vector<int> real_atoms;
  bool bq = false;
  /// contents of template.gjf (empty = no template)
  std::string template_text;
  std::string out_path = "new.gjf";  ///< for %chk / [name] (path2filename of it)
};
/// outgjf (fileIO.f90:5869). Throws when the Z-matrix cannot be generated or the template has no [geometry].
std::string gjf_text(const Wavefunction& w, const GjfOptions& o = {});
/// outGAMESSinp (fileIO.f90:6086); guess: $VEC of the orbitals
std::string gamess_text(const Wavefunction& w, bool guess = false);
/// outNWCheminp (fileIO.f90:6808)
std::string nwchem_text(const Wavefunction& w);

struct MopacOptions {
  int method = 1;  ///< 1 PM6, 2 PM6-DH+, 3 PM6-D3H4X, 4 PM7
  int task = 2;    ///< 1 single point, 2 optimization (default of the original), 3 frequency
  std::optional<double> eps;  ///< COSMO dielectric constant (option -1; ENTER = 78.3553)
  bool mozyme = false;
  std::vector<int> frozen;  ///< 1-based atoms frozen in optimization (option -3)
};
/// outMOPACinp (fileIO.f90:6848)
std::string mopac_text(const Wavefunction& w, const MopacOptions& o = {});
std::string mrcc_text(const Wavefunction& w);    ///< outMRCCinp (MINP)
std::string cfour_text(const Wavefunction& w);   ///< outCFOURinp (ZMAT)
std::string molpro_text(const Wavefunction& w);  ///< outMolproinp
std::string molcas_text(const Wavefunction& w);  ///< outmolcasinp
std::string qchem_text(const Wavefunction& w);   ///< outQcheminp
/// outDaltoninp (fileIO.f90:7354): .dal text. guess_format 0 = no orbitals, 1 = 4F18.14, 2 = 4E20.12 (needs pure
/// functions only; unrestricted: alpha orbitals only, as the original).
std::string dalton_dal_text(const Wavefunction& w, int guess_format = 0);
std::string dalton_mol_text(const Wavefunction& w);  ///< outDaltoninp: .mol text
/// outQEinp (fileIO.f90:7560); `prefix` = path2filename of the loaded file
std::string qe_text(const Wavefunction& w, const std::string& prefix);

/// ORCA input generator (outORCAinp, fileIO.f90:6172; 100 -> 2 -> 12 and the "oi" shortcut). Defaults are the
/// original's initial menu state.
struct OrcaOptions {
  std::string level = "1";  ///< menu entry: 1, 1b, 2-14, 6b, 7b, 6c, 7c, 20, 21, 22, 23, 231, 24, 25
  int task = 1;             ///< 1 SP, 2 opt, 3 freq, 4 opt+freq, 5 optTS+freq, 6 MD, 7 / -7 counterpoise, 8 NMR, 9 stability
  bool fix_h_bonds = false; ///< task "6a"
  std::vector<int> frag1, frag2;  ///< counterpoise fragments (1-based)
  int version = 1;          ///< -11: 0 ORCA 4.x, 1 ORCA >= 5
  int nprocs = 1;           ///< -10 (the original starts from nthreads)
  int maxcore = 1000;
  bool diffuse = false;     ///< -2
  int solvation = 0;        ///< -1: 0 none, 1 SMD, 2 CPCM
  std::string solvent;      ///< SMD/CPCM solvent name ("custom" for CPCM with eps/refrac)
  double eps = 0, refrac = 0;
  std::vector<int> frozen;  ///< -3 (1-based)
  bool opt_h_only = false;  ///< -3 "H"
  Vec3 efield{};            ///< -4 -> 1 (a.u.)
  std::vector<std::string> atom_basis;  ///< -5: basis name per atom ("" = none); size natoms or empty
  std::string template_text;            ///< -100: template file contents (non-empty = template mode)
};
std::string orca_text(const Wavefunction& w, const OrcaOptions& o = {});

/// PSI4 input generator (outPSI4inp, fileIO.f90:6980; 100 -> 2 -> 15 and "pi").
struct Psi4Options {
  int kind = 2;   ///< -1 template, 1 SAPT, 2 single point/excitation, 3 optimization
  int level = 1;  ///< SAPT: 1, 2, 3, 10, 11, 20; SP: 1-5, 9-12, 19-22; opt: 1-5, 9-12, 20-22
  bool fch = false;  ///< -1 toggle writing a .fch (kind 2)
  std::vector<int> frag1, frag2;  ///< SAPT fragments
  std::string template_text;
  std::string out_path = "new.inp";  ///< for the .fch name
};
std::string psi4_text(const Wavefunction& w, const Psi4Options& o = {});

/// readmatgau(…, semi 0, "f14.8", 6, 5) of a bndmat.txt (section "Bond order matrix for all electron" when present,
/// otherwise the first "***" line), as 1000 -> 13 reads it.
Eigen::MatrixXd read_bndmat(const std::string& path, int natoms);
/// 1000 -> 13 (Multiwfn.f90:768): gau.gjf with geom=connectivity and the bond orders of the bonded pairs.
std::string bndmat_gjf_text(const Wavefunction& w, const Eigen::MatrixXd& bond_orders);

}  // namespace openmtf

// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// CP2K input file generator (cp2kmate.f90 outCP2Kinp, lines 68-3577, with testidx_contiguous, outCP2K_LIST and
// determine_vacuumsize; reached by main menu "cp2k", 100 -> 2 -> 25 or CP2Kmate 1).
//
// Cp2kOptions is the menu state of outCP2Kinp when option 0 ("Generate input file now!") is chosen; its defaults are the
// original's initial values. cp2k_apply() performs one menu action with the side effects the original's menu has
// (e.g. choosing an ADMM functional switches to OT, choosing task 9 switches to 6-31G* with GAPW), so a list of
// actions given in the order of the menu inputs reaches the same final state as the original. cp2k_text() returns the
// text of the .inp file.
//
// Not ported: option -11 (geometry operations; separate menu, already ported as `openmtf geom`) and the state kept
// between two entries of the interface in one session (`save` variables: one generation per call). The hidden
// diagonalization-library option (idiaglib, commented out in the original's menu) stays at its default.
//
// Action keys of cp2k_apply (CLI: --cp2k "key=value;key=value;...", Python: Wavefunction.cp2k_text(keys)), in menu
// order. "toggle" keys take no value. Atom lists use the str2arr syntax (1,3-5,8), 1-based.
//   main menu
//     pbc=STR            -7  periodic directions NONE, X, Y, Z, XY, XZ, YZ, XYZ (empty = NONE); also sets the Poisson
//                            solver (WAVELET / PERIODIC / MT) and the vacuum sizes as the original does
//     mdfreq=N           -6  trajectory writing frequency (MD/PIMD)
//     traj=N             -5  trajectory format: 1 xyz, 2 dcd, -2 dcd_aligned_cell, 3 pdb
//     charges=N          -4  atomic charges 0-7 (7 REPEAT on an isolated system: error, reset to 0, as the original)
//     cube=N[,NHOMO,NLUMO]  -3  cube files 0-7 (6: with NHOMO,NLUMO; -1 = HOMO and LUMO only)
//     molden             -2  toggle exporting .molden / .mokp
//     task=N[|...]       -1  1 energy, 2 energy+force, 3 opt, 4 cell opt, 5 freq, 6 MD, 7 TS (dimer), 8 BAND, 9 NMR,
//                            10 polarizability, 11 BSSE, 13 RT propagation, 14 PIMD, 15 XAS.
//                            BSSE: task=11|FRAG1|CHG1|MULTI1|FRAG2|CHG2|MULTI2|TOTMULTI; XAS: task=15|ATOMS
//     rihfx               1 -> 0 toggle RI-HFX
//     method=N[,X]        1  theoretical method (menu numbers: 1, ±2, -3, 3-5, ±6..±10, 11-18, 20-22, 25-28, 30-32, 40,
//                            50, 60, 61, ±80, 100); X = HF exchange % for ±80, GW type 1/2/3 for 60/61
//     basis=N             2  basis set index (-6..-1, 1-5, 7-9, 10-16, 19-22); RI methods accept only 20-22
//     disp=N              3  dispersion correction 0, 1 D3, 2 D3(BJ), 3 D4, 5 rVV10
//     ot                  4  toggle diagonalization / OT (refused with k-points or smearing, as the original)
//     mixing=N            5  density matrix mixing 1-5 (menu 5 under diagonalization)
//     outerscf            5  toggle outer SCF (menu 5 under OT)
//     smear               6  toggle smearing (sets the number of virtual orbitals)
//     smeartype=N,T      66  smearing function 1-4 and temperature (K)
//     sccs=N              7  SCCS solvation 0, 1 Andreussi, 2 solvent aware
//     kpoints=N1,N2,N3    8  Monkhorst-Pack k-points
//     freeze=LIST|optH    9  frozen atoms (tasks 3-8)
//     thermostat=N       10  (MD) 0-4
//     optimizer=N        10  (opt) 1 BFGS, 2 LBFGS, 3 CG
//     vibmol             10  (freq) toggle Molden file of vibrational modes
//     xassoc             10  (XAS) toggle spin-orbit coupling
//     cellfix=STR        11  (cell opt) constraint NONE, X, Y, Z, XY, XZ, YZ
//     keepcell           11  (freq) toggle keeping cell and coordinates
//     gw2x               11  (XAS) toggle GW2X correction
//     barostat=N         12  (MD) 0, 1 flexible, 2 isotropic
//     pressure=P         12 -> 1  (cell opt) isotropic external pressure (bar)
//     ptens=I,J,V|...    12 -> 2  (cell opt) anisotropic pressure: tensor components set, then "q"
//     tight              13  (force/opt/TS) toggle tighter threshold
//     raman              13  (freq) toggle Raman
//     noscfinfo          13  (MD) toggle suppressing SCF information
//     tddft[=N]          15  toggle TDDFT; on with N: "y" to the .molden question with N virtual orbitals
//     nstates=N          16  number of excited states
//     triplet            17  toggle triplet
//     stda               18  toggle sTDA
//     nto                19  toggle NTO analysis (hidden in the original's menu, still accepted)
//     stateforce=N       20  excited state for the force
//     soc                21  toggle spin-orbit coupling in TDDFT
//   -9 other settings
//     netchg=N 1, multi=N 2, nrep=N1,N2,N3 3, finexc 4 (toggle), cutoff=CUTOFF,REL_CUTOFF 5, moments 6 (toggle),
//     vacuum=X[,Y] 7 (Angstrom, one or two values according to the periodic directions), dftu 8 (toggle),
//     mag=ITEM|ITEM|... 9 (the inputs of the magnetization menu, "q" implied at the end: an atom list or *Element
//       followed by its magnetization, or "OLD NEW" to rename a kind; e.g. mag=*Fe|2.0|1,3|-1.5|Fe_1 Fe_B),
//     printlevel=N 10, efield=X,Y,Z 11 (a.u.), addedmos=N 12, center 13, orbene 14, sbas 15, ksbas 16,
//     hyperfine 18, cdft=ATOMS/TYPE/TARGET|... 19 (cdft=0 disables), lrigpw 20, lsscf 21, psolver=N 22,
//     dipcorr=N 23, pdos 24, gcscf 25, structfile 30 (toggles where no value is shown)
#pragma once
#include <array>
#include <optional>
#include <string>
#include <vector>

#include "openmtf/wavefunction.hpp"

namespace openmtf {

struct Cp2kCdftGroup {
  std::vector<int> atoms;  ///< 1-based
  int type = 3;            ///< 1 alpha, 2 beta, 3 all electrons, 4 spin population
  double target = 0;
};

struct Cp2kOptions {
  // ---- main menu
  std::string method = "PBE";  ///< 1 (character*22)
  double pbeh_hfx = 45;        ///< 1 -> ±80 HF exchange (%); also XAS (task 15)
  int ibas = 2;                ///< 2 basis set index
  int igapw = 0;               ///< 2 (10-16) and task 9: all-electron GAPW
  int itask = 1;               ///< -1
  int idispcorr = 0;           ///< 3
  int imolden = 0;             ///< -2; also 15 with "y"
  int ioutvibmol = 1;          ///< 10 (task 5)
  int ithermostat = 0;         ///< 10 (task 6)
  int ibarostat = 0;           ///< 12 (task 6)
  int inoscfinfo = 0;          ///< 13 (task 6)
  int isccs = 0;               ///< 7
  int iwfc = 0;                ///< 1: wavefunction-based correlation
  int ihfx = 0;                ///< 1: HF exchange
  int irihfx = 0;              ///< 1 -> 0
  std::optional<int> ioptmethod;  ///< 10 (tasks 3/4); unset = 1 BFGS, 2 LBFGS for more than 500 atoms
  int itddft = 0;              ///< 15
  int nstates_td = 3;          ///< 16
  int itdtriplet = 0;          ///< 17
  int istda = 0;               ///< 18
  int into = 0;                ///< 19
  int istate_force = 1;        ///< 20
  int isoctddft = 0;           ///< 21
  int icentering = 0;          ///< -9 -> 13 (also WAVELET solver, GCSCF)
  int itightopt = 0;           ///< 13 (tasks 2/3/4/7)
  int iraman = 0;              ///< 13 (task 5)
  int imdformat = 1;           ///< -5
  int nmdsavefreq = 1;         ///< -6
  int ioutcube = 0;            ///< -3
  int nhomo = 0, nlumo = 0;    ///< -3 -> 6
  int idiagot = 1;             ///< 4: 1 diagonalization, 2 OT
  int imixing = 2;             ///< 5 (diagonalization)
  int iouterscf = 1;           ///< 5 (OT)
  int ismear = 0;              ///< 6
  int ismeartype = 1;          ///< 66
  double t_smear = 300;        ///< 66 (K)
  int iatomcharge = 0;         ///< -4
  std::array<int, 3> kpoint{1, 1, 1};  ///< 8
  std::vector<int> atmcons;    ///< 9 frozen atoms (1-based)
  std::string cellfix = "NONE";  ///< 11 (task 4)
  int ikeepcell = 0;           ///< 11 (task 5); set by choosing task 5
  int iprestype = 1;           ///< 12 (task 4): 1 isotropic, 2 tensor
  double piso = 1.01325;       ///< 12 -> 1 (bar)
  std::array<std::array<double, 3>, 3> ptens{{{1.01325, 0, 0}, {0, 1.01325, 0}, {0, 0, 1.01325}}};  ///< 12 -> 2
  std::string pbcdir = "XYZ";  ///< -7
  int ixas_soc = 0;            ///< 10 (task 15)
  int igw2x = 0;               ///< 11 (task 15)
  std::vector<int> xas_atoms;  ///< task 15 (stays set when the task is changed afterwards, as the original)
  int niter_evgw = 1, niter_scgw0 = 1;  ///< 1 -> 60/61 GW type
  /// task 11 (BSSE) fragments and their charges/multiplicities
  std::vector<int> frag1, frag2;
  int frag1chg = 0, frag2chg = 0, frag1multi = 1, frag2multi = 1, totalmulti = 1;
  // ---- -9 other settings
  std::optional<int> netchg;     ///< 1; unset = sum(a%charge) - nint(nelec)
  std::optional<int> multispin;  ///< 2; unset = nint(naelec - nbelec) + 1 (also set by leaving 9)
  std::array<int, 3> nrep{1, 1, 1};  ///< 3
  int ifinexcgrid = 0;         ///< 4
  int cutoff = 350, rel_cutoff = 50;  ///< 5 (Ry); set by choosing a task
  int imoment = 0;             ///< 6 (also task 13)
  std::array<double, 3> vacsize{5 / 0.529177210903, 5 / 0.529177210903, 5 / 0.529177210903};  ///< 7, Bohr
  int idftplusu = 0;           ///< 8
  std::optional<int> iprintlevel;  ///< 10: 0-3; unset = 1 LOW (2 MEDIUM for *cutconv.inp)
  std::array<double, 3> efield{};  ///< 11 (a.u.)
  int nadded_mos = 0;          ///< 12 (also 6 and 15)
  int ioutorbene = 0;          ///< 14
  int ioutsbas = 0;            ///< 15
  int ioutksbas = 0;           ///< 16
  int ihyperfine = 0;          ///< 18
  std::vector<Cp2kCdftGroup> cdft;  ///< 19
  int ilrigpw = 0;             ///< 20
  int ilsscf = 0;              ///< 21
  int ipsolver = 1;            ///< 22: 1 PERIODIC, 2 ANALYTIC, 3 MT, 4 WAVELET
  int idipcorr = 0;            ///< 23
  int iprtpdos = 0;            ///< 24
  int igcscf = 0;              ///< 25
  int istructfile = 0;         ///< 30
  int idiaglib = 1;            ///< hidden (always 1 in the original)
  /// -9 -> 9 kinds (empty = one kind per element in order of first appearance, magnetization 0): kind of each atom
  /// (1-based kind index), kind names (character*8), element and magnetization of each kind
  std::vector<int> atmkind;
  std::vector<std::string> kindname;
  std::vector<int> kindeleidx;
  std::vector<double> kindmag;
};

/// Build the kind table of the loaded system if it is empty (the original's "Generating KIND information...").
void cp2k_init_kinds(Cp2kOptions& o, const Wavefunction& w);

/// One menu action (keys in the header comment). Messages the original prints for the action (notes and errors that
/// it recovers from) are appended to `note` when given. Throws std::invalid_argument for unknown keys or unusable values.
void cp2k_apply(Cp2kOptions& o, const Wavefunction& w, const std::string& key, const std::string& value,
                std::string* note = nullptr);
/// Apply "key=value;key=value;..." in order.
void cp2k_apply_all(Cp2kOptions& o, const Wavefunction& w, const std::string& keys, std::string* note = nullptr);

/// Text of the CP2K input file written to `out_path` (its file name gives the PROJECT name; names containing
/// "cutconv.inp" / "kpconv.inp" select the cutoff / k-point convergence-test templates). Screen notes of the original
/// (e.g. PERIODIC changed to XYZ) are appended to `note` when given.
std::string cp2k_text(const Wavefunction& w, const Cp2kOptions& o, const std::string& out_path, std::string* note = nullptr);

}  // namespace openmtf

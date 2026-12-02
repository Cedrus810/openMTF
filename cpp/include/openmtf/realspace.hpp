// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Standard real-space functions (P2-M2): Multiwfn function.f90 `calcfuncall`, numbered as in its function list
// (main functions 3/4/5). Defaults of FuncParams are Multiwfn's settings.ini defaults.
#pragma once
#include <span>

#include <Eigen/Dense>

#include "openmtf/density.hpp"
#include "openmtf/wavefunction.hpp"

namespace openmtf {

enum class Func : int {
  Rho = 1,                 ///< fdens (EDF included)
  GradNorm = 2,            ///< fgrad 't' (EDF included)
  Laplacian = 3,           ///< flapl 't' * laplfac (EDF included)
  OrbitalValue = 4,        ///< fmo
  SpinDensity = 5,         ///< fspindens 's' (spin polarization parameter if FuncParams::spin_polarization)
  KineticK = 6,            ///< Hamkin: Hamiltonian kinetic energy density K(r)
  KineticG = 7,            ///< Lagkin: Lagrangian kinetic energy density G(r)
  EspNuclear = 8,          ///< nucesp: ESP from nuclear (or effective) charges
  ELF = 9,                 ///< ELF_LOL "ELF"
  LOL = 10,                ///< ELF_LOL "LOL"
  InfoEntropy = 11,        ///< infoentro(1): local information entropy
  EspTotal = 12,           ///< totesp
  RDG = 13,                ///< fgrad 'r' (EDF included)
  RDGPromol = 14,          ///< RDGprodens
  SignL2Rho = 15,          ///< signlambda2rho (EDF included)
  SignL2RhoPromol = 16,    ///< signlambda2rho_prodens
  PairFunction = 17,       ///< pairfunc (pairfunctype, reference point)
  ALIE = 18,               ///< avglocion: average local ionization energy
  SourceFunction = 19,     ///< srcfunc (srcfuncmode, reference point)
  EDR = 20,                ///< edr: electron delocalization range EDR(r;d)
  EDRDmax = 21,            ///< edrdmax: orbital overlap distance D(r)
  DeltaGPromol = 22,       ///< delta_g_promol
  DeltaGHirshfeld = 23,    ///< delta_g_Hirsh
  IRI = 24,                ///< IRIfunc: interaction region indicator (EDF included)
  VdwPotential = 25,       ///< vdwpotfunc(1): van der Waals potential with a probe atom
  OrbitalDensity = 44,     ///< forbdens: |phi|^2
};

/// Settings that change function values; defaults = Multiwfn settings.ini defaults.
struct FuncParams {
  int orbital = 0;                 ///< 0-based orbital index for 4 and 44 (Multiwfn iorbsel - 1)
  double laplfac = 1.0;            ///< laplfac
  bool spin_polarization = false;  ///< ipolarpara = 1
  double rdg_maxrho = 0.05;        ///< RDG_maxrho (0 disables)
  int elflol_type = 0;             ///< ELFLOL_type 0..3
  bool elf_addminimal = true;      ///< ELF_addminimal
  double iri_rhocut = 5e-5;        ///< IRI_rhocut (0 disables)
  double iri_exponent = 1.1;       ///< IRI exponent a (Multiwfn uservar, 0 -> 1.1)
  Vec3 ref{0.0, 0.0, 0.0};         ///< refxyz (Bohr): reference point of 17 and 19
  int pairfunctype = 1;            ///< pairfunctype
  int paircorrtype = 3;            ///< paircorrtype
  int srcfuncmode = 1;             ///< srcfuncmode
  double edr_d = 0.85;             ///< length scale d of EDR(r;d) (Bohr; asked interactively by Multiwfn)
  int edr_n = 20;                  ///< D(r): number of EDR exponents (Multiwfn default set "2": 20, 2.5, 1.5)
  double edr_start = 2.5;
  double edr_inc = 1.5;
  int vdw_probe = 6;               ///< ivdwprobe: element of the probe atom of function 25
};

/// Values of function f at the points (Bohr), as Multiwfn calcfuncall. Throws std::invalid_argument for
/// unsupported combinations (e.g. orbital index out of range).
Eigen::VectorXd evaluate(const Wavefunction& wfn, Func f, std::span<const Vec3> points, const FuncParams& par = {},
                         const EvalOptions& opt = {});

/// True if Func value n is one of the standard functions above.
bool is_standard_func(int n);

}  // namespace openmtf

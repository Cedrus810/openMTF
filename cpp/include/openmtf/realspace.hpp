// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Standard real-space functions (P2-M2): Multiwfn function.f90 `calcfuncall`, numbered as in its function list
// (main functions 3/4/5). Defaults of FuncParams are Multiwfn's settings.ini defaults.
#pragma once
#include <array>
#include <span>
#include <string>
#include <vector>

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
  User = 100,              ///< userfunc: user-defined function FuncParams::user.id
};

/// Which of Multiwfn's electronic-ESP codes evaluates function 12. The original picks it by context, not by a
/// setting: LIBRETA (eleesp2) after doinitlibreta, i.e. main functions 3, 4 (iESPcode 2), 5 and the point list of 5;
/// the old code (eleesp1) where LIBRETA is not initialized, i.e. main function 1 and main function 100 -> 4.
enum class EspCode : int { Libreta = 2, Old = 1 };

/// Settings of the user-defined functions (function 100); see doc/user-functions.md for the list.
struct UserFunctionParams {
  int id = 0;                    ///< iuserfunc
  double uservar = 0;            ///< uservar: density cutoff of 7 and 1204, Laplacian divisor of the KEDs, atom of 910-914
  int ked = 0;                   ///< iKEDsel: kinetic energy density 1..24
  int xc = 84;                   ///< iDFTxcsel: exchange-correlation functional
  int skipnuc = 0;               ///< iskipnuc: nucleus (1-based) left out of 39
  int special = 0;               ///< ispecial: 1 = strict definition of the Pauli and quantum potentials (needs ked)
  double steric_add = 1e-4;      ///< steric_addminimal
  double steric_cutrho = 0;      ///< steric_potcutrho: density for 41 and 42, its logarithm for 44-47
  double steric_const = 0;       ///< steric_potcons
  double orbwei_delta = 0.1;     ///< delta of the orbital-weighted functions 95-98
  std::array<double, 3> plane{0, 0, 0};  ///< normal of the plane of 38
  double alpha = 0;              ///< 1303: order of the fractional derivative (<= p)
  int p = 1;                     ///< 1303: order of the inner derivative, 0 or 1
  std::string atomwfn;           ///< 49, 57-59: folder of the element .wfn files
  std::string grid;              ///< -1, -3: grid data file to interpolate
  std::string frag1, frag2;      ///< 91: atoms of the two fragments
};

/// Settings that change function values; defaults = Multiwfn settings.ini defaults.
struct FuncParams {
  EspCode esp_code = EspCode::Libreta;  ///< see EspCode; integrate() always uses Old, as intfunc does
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
  UserFunctionParams user;         ///< function 100
};

/// Set a parameter of the user-defined functions from "NAME=VALUE" (uservar, ked, xc, skipnuc, special, steric-add,
/// steric-cutrho, steric-const, orbwei-delta, plane, alpha, p, probe, atomwfn, grid, frag1, frag2).
void set_user_parameter(FuncParams& par, const std::string& assignment);

/// True if n is an implemented iuserfunc value; 10000 + N stands for standard function N.
bool is_user_function(int n);

/// Values of function f at the points (Bohr), as Multiwfn calcfuncall. Throws std::invalid_argument for
/// unsupported combinations (e.g. orbital index out of range).
Eigen::VectorXd evaluate(const Wavefunction& wfn, Func f, std::span<const Vec3> points, const FuncParams& par = {},
                         const EvalOptions& opt = {});

/// True if Func value n is one of the standard functions above (not 100).
bool is_standard_func(int n);

/// True for 1..25, 44 and 100 (the user-defined function chosen by FuncParams::user).
bool is_real_space_func(int n);

/// Combined grid functions of funcvsfunc (main menu 20 -> 1/2/4/5), evaluated as savecubmat does:
///   Nci       (1513): signlambda2rho_IRI_RDG(1): sign(lambda2)rho and RDG from one calchessmat_dens(2) call
///   NciPromol (1614): signlambda2rho_RDG_prodens: promolecular sign(lambda2)rho and RDG
///   Iri       (1599): IRI_s2lr: sign(lambda2)rho and IRI
///   Dori:             function 15 (sign(lambda2)rho) and user function 20 (DORI)
/// f1 is sign(lambda2)rho, f2 the second function. par supplies RDG_maxrho, IRI_rhocut and the IRI exponent;
/// RDGprodens_maxrho is rdg_promol_maxrho.
/// signlambda2rho_IRI_RDG(1,...,rho,grad) at each point: sign(lambda2)rho plus the density and gradient of the same
/// calchessmat_dens(2) call (used by IGMH, visweak.f90:548).
void evaluate_sl2r_rho_grad(const Wavefunction& wfn, std::span<const Vec3> points, Eigen::VectorXd& sl2r,
                            std::vector<double>& rho, std::vector<std::array<double, 3>>& grad, const EvalOptions& opt = {});
enum class WeakPair { Nci, NciPromol, Iri, Dori };
void evaluate_weak_pair(const Wavefunction& wfn, WeakPair kind, std::span<const Vec3> points, Eigen::VectorXd& f1,
                        Eigen::VectorXd& f2, const FuncParams& par = {}, const EvalOptions& opt = {},
                        double rdg_promol_maxrho = 0.1);

}  // namespace openmtf

// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Promolecular (free-atom) densities used by real-space functions 14, 16, 22, 23, built from Multiwfn's built-in
// tables (data/atmrad_*.txt, element_YWTatom*.txt; see tools/extract_tables.py).
#pragma once
#include "openmtf/wavefunction.hpp"

namespace openmtf::detail {

/// Multiwfn calchessmat_prodens (non-periodic, atomdenscut = 1): promolecular rho, gradient and (if hess != nullptr)
/// Hessian (xx yy zz xy xz yz). H..Ar: Yang-Weitao 3-STO fits with element-specific cutoffs; heavier: Lagrangian
/// interpolation of the radial density table.
void promol_density(const Wavefunction& w, const Vec3& p, double& rho, double grad[3], double* hess);

/// Multiwfn proatmgrad for one atom. itype 1: interpolated radial density table; 2: STO fit.
void promol_atom(const Wavefunction& w, int iatm, const Vec3& p, int itype, double& rho, double grad[3]);
/// The inline STO evaluation of aIGM_amIGM (visweak.f90:1379): as proatmgrad(2) but with the atmrhocutsqr_1En5 cutoff.
void promol_atom_sto_1en5(const Wavefunction& w, int iatm, const Vec3& p, double& rho, double grad[3]);

/// Multiwfn util.f90 lagintpol (4-point Lagrangian interpolation, itype 1/2/3 = value / +1st / +2nd derivative).
/// der1/der2 are left untouched where the original leaves them unassigned.
void lagintpol(const double* pos, const double* val, int npt, double r, double& v, double& der1, double& der2,
               int itype);

}  // namespace openmtf::detail

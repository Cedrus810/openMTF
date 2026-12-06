// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#pragma once
#include <vector>

#include "openmtf/wavefunction.hpp"

namespace openmtf::detail {

/// Shell as read from a file, with Multiwfn shell-type codes: 0 s, 1 p, -1 sp, 2 6d, -2 5d, 3 10f, -3 7f,
/// 4 15g, -4 9g, 5 21h, -5 11h.
struct RawShell {
  int center = 0;  ///< 0-based
  int type = 0;
  std::vector<double> exps, coefs, sp_coefs;  ///< sp_coefs only for type -1 (P part)
};

/// Number of basis functions of a shell type (Multiwfn shtype2nbas).
int shell_nbas(int type);

/// Expand shells into the GTF layer, as in Multiwfn readfch/readmolden: spherical shells are converted to
/// Cartesian ones with gensphcartab(prog), each Cartesian GTF gets coefficient
///   basis_coef(:, cart fn) * contraction * normgau(type, exp),
/// and the BasisSet (SP split into S and P) is stored in w.basis. Requires w.basis_coef (nmo x nbasis in the
/// file's basis). prog = 1 (.fch Cartesian/g order) or 2 (.molden). Throws std::runtime_error on size mismatch.
void expand_shells(Wavefunction& w, const std::vector<RawShell>& shells, int prog);

/// Multiwfn CObas2CO: recompute w.gtf.coef from w.basis_coef with the shells of w.basis, in the GTF layout of
/// expand_shells (shell by shell, Cartesian component outer, primitive inner). The GTF list (centres, types,
/// exponents) is left unchanged.
void regenerate_gtf_coef(Wavefunction& w);

}  // namespace openmtf::detail

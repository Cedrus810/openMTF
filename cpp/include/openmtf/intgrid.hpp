// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Becke multi-centre integration grid and whole-space integration (P2-M4), reproducing Multiwfn:
//   Lebedevgen / LDnnnn / gen_oh (Lebedev-Laikov.F)  angular points, weights summing to 1
//   gen1cintgrid (sub.f90:3093)                       second-kind Gauss-Chebyshev radial points with Becke's map
//   gen1cbeckewei / BeckePvec (sub.f90:3164, 3191)    Becke weights with covr_tianlu size adjustment, 3 iterations
//   intfunc (otherfunc.f90:1663)                      serial accumulation, atoms outer, points inner
#pragma once
#include <vector>

#include "openmtf/realspace.hpp"

namespace openmtf {

/// Lebedev-Laikov angular grid with npt points (6, 14, ..., 5810), in Multiwfn's point order; weights sum to 1.
/// Throws std::invalid_argument for unsupported npt.
void lebedev(int npt, std::vector<Vec3>& dirs, std::vector<double>& weights);

/// Single-centre grid of gen1cintgrid: radial index outer (r decreasing), angular inner. iradcut = number of
/// outermost radial shells to drop (first i with r_i < radcut gives iradcut = i-1; radcut = 0 disables).
struct CentreGrid {
  std::vector<Vec3> pts;      ///< relative to the centre, radpot*sphpot points
  std::vector<double> w;      ///< radial weight (incl. 4 pi) * angular weight
  int radpot = 0, sphpot = 0, iradcut = 0;
};
CentreGrid centre_grid(int radpot = 75, int sphpot = 434, double radcut = 10.0);

/// Becke atomic weight of atom `iatm` (0-based) at point r (BeckePvec, nbeckeiter = 3, radii covr_tianlu).
double becke_weight(const Wavefunction& w, int iatm, const Vec3& r);

/// BeckePvec weights of all atoms at a point (nbeckeiter = 3, covr_tianlu), with the interatomic distances cached.
class BeckeWeights {
 public:
  explicit BeckeWeights(const Wavefunction& w);
  /// BeckePvec(..., radinp, nbeckeiter) with an arbitrary radius table indexed by Z (Bohr), as fuzzyana's covr_becke.
  BeckeWeights(const Wavefunction& w, std::vector<double> radii_by_z, int nbeckeiter);
  void operator()(const Vec3& r, std::vector<double>& P) const;  ///< P resized to natoms, normalized
 private:
  const Wavefunction& w_;
  std::vector<double> ad_;
  std::vector<double> radii_;
  int niter_ = 3;
  bool custom_ = false;
};

/// covr_tianlu in Bohr indexed by Z (0 = Bq), the default Becke radii.
const std::vector<double>& covr_tianlu_table();

/// All points actually used by Multiwfn (shells beyond iradcut dropped), atoms in input order.
struct MolecularGrid {
  std::vector<int> atom;        ///< 0-based owning atom
  std::vector<Vec3> pts;        ///< absolute coordinates (Bohr)
  std::vector<double> w_grid;   ///< single-centre weight (gridatmorg%value)
  std::vector<double> w_becke;  ///< Becke weight of the owning atom
  int radpot = 0, sphpot = 0, iradcut = 0;
};
/// allow_periodic: callers that use gen1cbeckewei directly (no periodic check, cell ignored), e.g. calcatmpairdg.
MolecularGrid becke_grid(const Wavefunction& w, int radpot = 75, int sphpot = 434, double radcut = 10.0,
                         int nthreads = 1, bool allow_periodic = false);

/// intfunc: total = sum over atoms and points of f * w_becke * w_grid, accumulated serially in Multiwfn's order;
/// per_atom[i] = contribution of centre i ("Current center").
struct IntegralResult {
  double total = 0;
  std::vector<double> per_atom;     ///< "Current center": intval - intvalold after each centre
  std::vector<double> accumulated;  ///< "Accumulated value": intval after each centre
  double elf_sqr = 0, elf_sqr_r2 = 0;  ///< functions 9/10 only: int(f*f) and int(f*r^2*f), r from the origin
};
IntegralResult integrate(const Wavefunction& w, Func f, const MolecularGrid& g, const FuncParams& par = {},
                         const EvalOptions& opt = {});

}  // namespace openmtf

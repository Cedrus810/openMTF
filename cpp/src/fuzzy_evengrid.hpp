// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Uniform-grid integration of fuzzy atomic spaces for periodic systems (fuzzy.f90 intatmspace_evengrid /
// AOMFOM_evengrid), Hirshfeld partition with the built-in free-atom radial densities (ipartition=3).
#pragma once
#include <sstream>
#include <string>
#include <vector>

#include <Eigen/Dense>

#include "openmtf/grids.hpp"
#include "openmtf/wavefunction.hpp"

#include "atomic_partition.hpp"

namespace openmtf::detail {

/// Warning printed by intatmspace_evengrid / AOMFOM_evengrid for all-electron wavefunctions (Z > 4, charge = Z).
std::string evengrid_warning(const Wavefunction& w);

/// Free-atom densities of every atom at p, summed over the cells -PBCn..PBCn around cell 0 (atmrhocut applied):
/// built-in radial densities (eleraddens, ipartition=3), or the refined tables `rad` of Hirshfeld-I / MBIS (lagintpol).
void evengrid_atmrho(const Wavefunction& w, const Vec3& p, std::vector<double>& atmrho,
                     const std::vector<RadialDensity>* rad = nullptr);

/// |det| of the grid vectors (calc_dvol for setgrid_for_PBC grids).
double evengrid_dvol(const GridSpec& g);

/// AOMFOM_evengrid (fuzzy.f90:2571) from the blank line after the prompts: uniform grid of the given spacing along the
/// cell (setgrid_for_PBC(spc,1)), atomic overlap matrices of the atoms flagged in `todo` for orbitals 0..na-1 (A) and,
/// when beta (wfntype 1/4 with nb > 0), iendalpha..iendalpha+nb-1 (B); both already multiplied by dvol.
/// closed_print: wfntype 0/3 (one "Number of orbitals" line instead of the alpha/beta pair).
void aom_evengrid(const Wavefunction& w, const std::vector<bool>& todo, int na, int nb, int iendalpha, bool beta,
                  bool closed_print, double spacing, int nthreads, std::vector<Eigen::MatrixXd>& A,
                  std::vector<Eigen::MatrixXd>& B, std::ostringstream& rep, const std::vector<RadialDensity>* rad = nullptr);

/// gen_orbatmcomp_space(1, ...) for periodic systems (orbcomp.f90:1182): uniform grid of `spacing` along the cell
/// (setgrid_for_PBC(spc,2)), quick-path orbital values, Hirshfeld weights from the built-in free-atom densities summed
/// over the cells -PBCn..PBCn around cell 0, times dvol; each column (orbital) normalized to 1 (natoms x orbs.size()).
/// `sums` (optional) receives the sum over atoms before the normalization.
Eigen::MatrixXd orbcomp_evengrid(const Wavefunction& w, const std::vector<int>& orbs, double spacing, int nthreads,
                                 std::vector<double>* sums = nullptr);

}  // namespace openmtf::detail

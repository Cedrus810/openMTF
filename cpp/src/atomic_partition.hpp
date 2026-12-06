// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Internal: refined atomic radial densities shared by the charge methods (P3, matrix_analysis.cpp) and the fuzzy atomic
// space analysis (P4-M3, fuzzy.cpp). They play the role of Multiwfn's global atmraddens/atmradnpt used by fdens_rad.
#pragma once
#include <string>
#include <vector>

#include <Eigen/Dense>

#include "openmtf/wavefunction.hpp"

namespace openmtf {

/// One radial density table: val[1..npt] on the global atmradpos grid pos[1..200] (index 0 unused).
struct RadialDensity {
  std::vector<double> pos, val;
  int npt = 0;
};

RadialDensity read_radial(const std::string& path);
/// fdens_rad: lagintpol(atmradpos(1:npt), atmraddens(1:npt), npt, r, value, -, -, 1)
double radial_value(const RadialDensity& r, double x);

struct HirshfeldIState {
  Eigen::VectorXd charge;               ///< raw (unnormalized) charges of the last cycle
  int iterations = 0;
  std::vector<RadialDensity> radial;    ///< atmraddens/atmradnpt when the loop ends (population.f90:4151-4152)
  std::vector<double> changes;          ///< varmax of each cycle
  int iradcut = 0;
  bool converged = false;
};

/// "atmrad/" relative to the working directory (population.f90:3991), or dir + "/".
std::string atmrad_folder(const std::string& d);
/// Subroutine Hirshfeld_I (population.f90:3855), imode=2, ignorefar=1, vdwsumcut=2, maxcyc=50, crit=0.0002.
HirshfeldIState hirshfeld_i_core(const Wavefunction& w, const std::string& dir, int radpot, int sphpot, int nthreads);

/// Subroutine MBIS (population.f90:4847), imode=0 (atomic centre grids), ignorefar=1, maxcyc=500, crit=1e-4.
struct MbisState {
  Eigen::VectorXd charge;                       ///< charges of the last cycle (EDF core electrons included)
  std::vector<std::vector<double>> pop, sigma;  ///< shpop / shsig at loop exit (not updated in the exiting cycle)
  std::vector<double> changes;                  ///< varmax of each cycle
  bool converged = false;
  int iradcut = 0, radpot = 0, sphpot = 0;
};
MbisState mbis_core(const Wavefunction& w, int radpot, int sphpot, int nthreads);
/// MBIS itype=2: atmraddens(ipt,iatm) = sum_shells pop/sigma^3/8/pi*exp(-atmradpos(ipt)/sigma), truncated after the first
/// point below 1e-8 (population.f90, end of MBIS).
std::vector<RadialDensity> mbis_radial(const MbisState& s);
/// The screen lines of MBIS from "Radial grids:" to the convergence message.
std::string mbis_iteration_report(const MbisState& s);
MbisState mbis_initial_shells(const Wavefunction& w);

/// Periodic systems, uniform grid along the cell of the given spacing (setgrid_for_PBC(spc,1), EDF disabled):
/// Hirshfeld_I_evengrid(itype,1) (population.f90:4176; images around the point's cell, maxcyc=50, crit=0.0002, radial
/// densities from dir) and MBIS(itype,1) (images around cell 0, maxcyc=500, crit=1e-4). The reports run from
/// "Calculating electron density grid data..." to the convergence message.
HirshfeldIState hirshfeld_i_evengrid_core(const Wavefunction& w, const std::string& dir, double spacing, int nthreads);
std::string hirshfeld_i_evengrid_report(const HirshfeldIState& st);
MbisState mbis_core_evengrid(const Wavefunction& w, double spacing, int nthreads);
std::string mbis_evengrid_report(const MbisState& s);

}  // namespace openmtf

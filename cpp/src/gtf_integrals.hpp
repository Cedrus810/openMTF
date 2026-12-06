// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// One-electron integrals over GTFs and basis functions as Multiwfn's integral.f90 evaluates them (Gauss-Hermite
// quadrature in each direction, Chen's book p103), and the basis-function matrices built from them (genSbas,
// genDbas, genMagbas, genVelbas, genTbas, genMultipolebas, matCar2curr). Periodic systems: the overlap matrix sums
// over the image cells (genSbas PBC branch, k = 0); the other matrices are not available.
#pragma once
#include <array>
#include <vector>

#include <Eigen/Dense>

#include "openmtf/wavefunction.hpp"

namespace openmtf::detail {

/// Multiwfn's Cartesian basis layer: GTFs [start[i], end[i]) of w.gtf.prims belong to Cartesian basis function i
/// (primstart/primend), primconnorm[k] = contraction coefficient x normgau(type, exp) of GTF k.
struct CartBasis {
  int ncart = 0;
  std::vector<int> start, end;
  std::vector<double> primconnorm;
  bool spherical = false;  ///< isphergau: some shell is pure
  int sph_prog = 1;        ///< gensphcartab convention for matCar2curr
};
CartBasis cart_basis(const Wavefunction& w);

/// doSintactual: overlap of GTFs i, j with angular shifts.
double gtf_overlap(const Wavefunction& w, int i, int j, int ix1p = 0, int iy1p = 0, int iz1p = 0, int ix2p = 0, int iy2p = 0, int iz2p = 0);
/// doSintactual_disp: overlap of GTF i and GTF j displaced by `disp` (no angular shifts).
double gtf_overlap_disp(const Wavefunction& w, int i, int j, const Vec3& disp);
/// dodipoleint: <i|-x|j>, <i|-y|j>, <i|-z|j> (with shifts).
std::array<double, 3> gtf_dipole(const Wavefunction& w, int i, int j, int ix1p = 0, int iy1p = 0, int iz1p = 0, int ix2p = 0, int iy2p = 0, int iz2p = 0);
std::array<double, 3> gtf_magnetic(const Wavefunction& w, int i, int j);  ///< doMagint
std::array<double, 3> gtf_velocity(const Wavefunction& w, int i, int j);  ///< doVelint
double gtf_kinetic(const Wavefunction& w, int i, int j);                  ///< doTint
/// domultipoleint: D(3) X Y Z, Quad(6) XX YY ZZ XY YZ XZ, Octo(10) XXX YYY ZZZ YZZ XZZ XXZ YYZ XXY XYY XYZ,
/// Hexde(15) XXXX YYYY ZZZZ XXXY XXXZ YYYX YYYZ ZZZX ZZZY XXYY XXZZ YYZZ XXYZ YYXZ ZZXY (all with the -1 sign).
void gtf_multipole(const Wavefunction& w, int i, int j, double D[3], double Q[6], double O[10], double H[15]);

/// Basis-function matrices in the current basis (Cartesian, or converted to the pure shells with matCar2curr).
Eigen::MatrixXd basis_overlap(const Wavefunction& w);                 ///< genSbas_curr (periodic: image sum)
std::array<Eigen::MatrixXd, 3> basis_dipole(const Wavefunction& w);   ///< genDbas_curr
std::array<Eigen::MatrixXd, 3> basis_magnetic(const Wavefunction& w); ///< genMagbas_curr
std::array<Eigen::MatrixXd, 3> basis_velocity(const Wavefunction& w); ///< genVelbas_curr
Eigen::MatrixXd basis_kinetic(const Wavefunction& w);                 ///< genTbas_curr
/// genMultipolebas_curr: components 0-2 dipole, 3-8 quadrupole, 9-18 octopole, 19-33 hexadecapole (orders above).
std::vector<Eigen::MatrixXd> basis_multipoles(const Wavefunction& w);

/// matCar2curr for one matrix (ncart x ncart -> nbasis x nbasis).
Eigen::MatrixXd mat_cart_to_current(const Wavefunction& w, const CartBasis& cb, Eigen::MatrixXd m);

}  // namespace openmtf::detail

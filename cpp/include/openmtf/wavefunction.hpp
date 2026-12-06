// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Core data model (P1). Immutable after loading: readers build it, everything else takes it by const&.
// Replaces Multiwfn's global `defvar` arrays a(:), b(:), CO, MOocc, MOene, MOtype, wfntype.
#pragma once
#include <array>
#include <optional>
#include <string>
#include <vector>

#include <Eigen/Dense>

namespace openmtf {

using Vec3 = std::array<double, 3>;

struct Atom {
  int Z = 0;                    ///< atomic number (0 = Bq); Multiwfn a%index
  std::string symbol;           ///< element symbol as resolved by element_index (Bq if unknown)
  double nuclear_charge = 0.0;  ///< nuclear (or ECP effective) charge; Multiwfn a%charge. Differs from Z with ECP.
  Vec3 xyz_bohr{};              ///< position in Bohr
  std::string resname;          ///< residue name (pdb/pqr/gro; Multiwfn a%resname, iresinfo=1), empty otherwise
  int resid = 0;                ///< residue index (pdb/pqr/gro)
};

/// Periodic cell (Multiwfn ifPBC and cellv1..3). dims 0 isolated, 1/2/3 periodic along the first 1/2/3 vectors;
/// vectors in Bohr. Unused vectors stay as read (init_PBC fills temporary ones where periodic code needs them).
struct Cell {
  int dims = 0;
  std::array<Vec3, 3> v{};
};

/// One Cartesian GTF (see gtf.hpp for type numbering). Multiwfn primtype.
struct Primitive {
  int center = 0;  ///< 0-based atom index
  int type = 1;    ///< 1..56
  double exp = 0;  ///< exponent
};

/// Contracted basis shell (SP shells are already split into S and P, as Multiwfn does).
struct Shell {
  int center = 0;              ///< 0-based atom index
  int l = 0;                   ///< angular momentum 0..5
  bool pure = false;           ///< spherical harmonic (2l+1 functions) vs Cartesian ((l+1)(l+2)/2)
  std::vector<double> exps;    ///< primitive exponents
  std::vector<double> coefs;   ///< contraction coefficients as given in the file (normalized-primitive convention)
  /// GTF types (gtf.hpp numbering) of the Cartesian components in this basis's order (size (l+1)(l+2)/2).
  /// For a pure shell these are the Cartesian functions its spherical functions are built from.
  std::vector<int> cart_types;
  int size() const { return pure ? 2 * l + 1 : (l + 1) * (l + 2) / 2; }
};

/// Basis-function layer (present for .fch/.molden/.mwfn). Function order inside a shell follows the source
/// format (Gaussian order for .fch Cartesian shells; m = 0, +1, -1, +2, -2, ... for spherical shells).
struct BasisSet {
  std::vector<Shell> shells;
  int sph_prog = 1;  ///< which Multiwfn gensphcartab convention builds pure shells from cart_types (1 .fch, 2 .molden)
  int nbasis() const {
    int n = 0;
    for (const auto& s : shells) n += s.size();
    return n;
  }
};

/// GTF-level expansion of all orbitals: phi_i(r) = sum_j coef(i, j) * GTF_j(r). Always present.
struct PrimitiveExpansion {
  std::vector<Primitive> prims;
  Eigen::MatrixXd coef;  ///< nmo x nprims; includes normalization and contraction (Multiwfn CO)
};

/// One EDF (electron density function) primitive: coef * exp(-exp * r^2) centred on an atom. Multiwfn b_EDF/CO_EDF.
/// EDFs represent the core density replaced by an ECP; they are always s-type.
struct EdfPrimitive {
  int center = 0;  ///< 0-based atom index
  double exp = 0;
  double coef = 0;
};

/// Spin type of an orbital (Multiwfn MOtype).
enum class Spin : int { AlphaBeta = 0, Alpha = 1, Beta = 2 };

/// Wavefunction kind (Multiwfn wfntype 0..4).
enum class WfnKind : int {
  RestrictedSD = 0,         ///< "restricted closed-shell single-determinant"
  UnrestrictedSD = 1,       ///< "unrestricted single-determinant"
  RestrictedOpenShell = 2,  ///< "restricted open-shell"
  RestrictedMC = 3,         ///< "restricted multiconfiguration" (natural orbitals)
  UnrestrictedMC = 4,       ///< "unrestricted multiconfiguration"
};

const char* to_string(WfnKind k);

struct Wavefunction {
  std::string source_path;
  std::string format;  ///< "wfn", "wfx", "fch", "molden", "mwfn"; structure files: "xyz", "pdb", "pqr", "chg",
                       ///< "gro", "gjf", "mop", "mol", "mol2", "cif", "POSCAR"
  std::string level;   ///< .fch second line (calculation type / method / basis), if any
  std::string title;
  std::vector<Atom> atoms;
  PrimitiveExpansion gtf;
  std::optional<BasisSet> basis;  ///< basis-function layer if the format has one
  Eigen::MatrixXd basis_coef;     ///< nmo x nbasis (Multiwfn CObasa/CObasb stacked: alpha rows then beta rows)
  std::vector<double> occ;     ///< per orbital
  std::vector<double> energy;  ///< per orbital, Hartree
  std::vector<Spin> spin;      ///< per orbital
  WfnKind kind = WfnKind::RestrictedSD;
  /// Number of linearly independent basis functions (Multiwfn nindbasis): from .fch "Number of independent
  /// functions" (nbasis if absent) and .mwfn "Nindbasis="; 0 = undetermined (other formats).
  int n_indep_basis = 0;
  /// Orbital symmetry labels (Multiwfn MOsym, character(len=4)): filled by the .molden reader (corrsymlab; blank
  /// when the file has none) and the .mwfn reader ("?" by default); empty = not available (other formats).
  std::vector<std::string> orbital_sym;
  double total_energy = 0.0;
  double virial_ratio = 2.0;
  /// Alpha/beta electron counts declared by the file (.wfx <Number of Alpha/Beta Electrons>). Multiwfn reports
  /// these instead of summing occupations for such formats; if empty, counts come from occupations.
  std::optional<std::array<double, 2>> declared_electrons;
  /// Periodic cell from the file (structure formats: pdb CRYST1, xyz Tv_n/Lattice=, gjf Tv, gro box, mol2 CRYSIN,
  /// cif, POSCAR). dims == 0 for isolated systems.
  Cell cell;
  /// Periodic evaluation settings (settings.ini PBCnxnynz and expcutoff_PBC, reference values 1,1,1 and -15). Used by
  /// every GTF evaluation when cell.dims > 0 (Multiwfn orbderv_PBC / EDFrho_PBC), in place of the caller's expcutoff.
  std::array<int, 3> pbc_n{1, 1, 1};
  double expcutoff_pbc = -15.0;
  /// Multiwfn's neighbouring-GTF list (gen_neigh_GTF) has been built: from then on, points inside its reduced-grid
  /// box take the images around the cell of their reduced-grid centre (orbderv_PBC quick path), the others the images
  /// around their own cell. Set by the periodic grid calculations, as the original's list persists in the session.
  mutable bool pbc_neigh = false;
  /// Net charge and spin multiplicity given by a structure file (Multiwfn loadcharge/loadmulti: gjf, mop, xyz title).
  std::optional<int> load_charge, load_multi;
  /// Bond orders between atoms from .mol/.mol2 (Multiwfn connmat; 4 = aromatic), natoms x natoms; empty otherwise.
  std::vector<std::vector<int>> connectivity;
  /// Non-fatal load warnings (same situations where Multiwfn prints a warning and continues).
  std::vector<std::string> warnings;

  /// EDF core density (P2). Filled by read_wavefunction following Multiwfn's rules (see ReadOptions and
  /// attach_edf_library). As in Multiwfn it is added to rho, its gradient, Hessian and Laplacian, but NOT to the
  /// alpha/beta densities (fspindens) or any orbital-based quantity.
  std::vector<EdfPrimitive> edf;
  std::vector<int> edf_core_electrons;  ///< per atom (Multiwfn nEDFelecatm); empty when there is no EDF
  std::string edf_source;               ///< "" (none), "wfx" (file's own EDF section) or "library" (edflib)

  /// True if some atom has nuclear_charge != Z (ECP), Multiwfn's test any(a%index /= nint(a%charge)).
  bool needs_edf() const;
  bool has_edf() const { return !edf.empty(); }

  int nmo() const { return static_cast<int>(occ.size()); }
  int nprims() const { return static_cast<int>(gtf.prims.size()); }
  int natoms() const { return static_cast<int>(atoms.size()); }

  /// Electron counts, Multiwfn `updatenelec`: Alpha+Beta orbitals contribute occ/2 to each spin.
  double n_alpha() const;
  double n_beta() const;
  double n_electrons() const { return n_alpha() + n_beta(); }
};

}  // namespace openmtf

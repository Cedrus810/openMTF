// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Main menu 6 (modwfn, sub.f90:1): checking and modifying the wavefunction. The functions return the text the
// original prints (screen, or the file it writes for the "print to file" choices).
#pragma once
#include <string>
#include <vector>

#include <Eigen/Dense>

#include "openmtf/wavefunction.hpp"

namespace openmtf {

std::string list_gtfs(const Wavefunction& w);             ///< 6 -> 1
std::string list_basis_functions(const Wavefunction& w);  ///< 6 -> 2 (needs the basis layer)
std::string list_orbitals(const Wavefunction& w);         ///< 6 -> 3
std::string orbital_details(const Wavefunction& w, int orbital);  ///< 6 -> 4 (1-based orbital index)
std::string coefficient_matrix_text(const Wavefunction& w);       ///< 6 -> 5 (Cmat.txt / screen)
std::string density_matrix_text(const Wavefunction& w);           ///< 6 -> 6 (Pmat.txt / screen)
/// 6 -> 7: integral matrix between basis functions, type 1 overlap, 2 electric dipole, 3 magnetic dipole,
/// 4 velocity, 5 kinetic energy, 6 quadrupole, 7 octopole, 8 hexadecapole (intmat.txt / screen).
std::string integral_matrix_text(const Wavefunction& w, int type);

/// Fock/KS matrices in the basis functions (Multiwfn FmatA, FmatB; FmatB only for unrestricted kinds).
struct FockMatrices {
  Eigen::MatrixXd alpha, beta;
};
/// MOene2Fmat (sub.f90:5416): F = S C E C^-1 from orbital energies and coefficients (single-determinant kinds only).
/// `note` receives the original's screen lines.
FockMatrices fock_from_orbitals(const Wavefunction& w, std::string* note = nullptr);
/// loadFockfile (sub.f90:3922): lower triangle from a plain text file, from the $FOCK field of a .47 file, or from the
/// "1-e Hamiltonian matrix" field of a .mwfn file (as the original does), an ORCA output file, or a CP2K .csr file.
/// Unrestricted ORCA reads operator 1 from the same file; unrestricted CP2K requires `beta_path`. For the text-like
/// formats the beta matrix follows alpha (if it cannot be read, alpha is used with the original's warning in `note`).
FockMatrices load_fock_file(const Wavefunction& w, const std::string& path, std::string* note = nullptr,
                            const std::string& beta_path = {});
/// 6 -> 7 -> 0: the printed Fock/KS matrices (lower triangle).
std::string fock_matrix_text(const Wavefunction& w, const FockMatrices& f);

// ---- modifications (6 -> -4/-3, 11, 21-38). Each changes `w` and returns the original's screen messages. Orbital
// and atom lists use Multiwfn's syntax ("2,4,13-16,20"; "0" = all orbitals where the original allows it). `initial`
// is the wavefunction as loaded (MOocc_org / MOene_org).

/// Entering menu 6 (updatenelec): electron counts from the occupations from now on.
void enter_modwfn(Wavefunction& w);
/// -3 (exclude = false: keep only the GTFs on `atoms`) / -4 (exclude = true: discard the GTFs on `atoms`).
std::string wfn_keep_gtfs_of_atoms(Wavefunction& w, const std::string& atoms, bool exclude);
/// 11: what 1 all, 2 center, 3 type, 4 exponent, 5 orbital expansion coefficients.
std::string wfn_swap_gtfs(Wavefunction& w, int i, int j, int what);
std::string wfn_set_gtf_center(Wavefunction& w, int gtf, int center);     ///< 21
std::string wfn_set_gtf_type(Wavefunction& w, int gtf, const std::string& name);  ///< 22 (S, X, ..., XXXXX)
std::string wfn_set_gtf_exponent(Wavefunction& w, int gtf, double exp);   ///< 23
std::string wfn_set_gtf_coefficient(Wavefunction& w, int gtf, int orbital, double value);  ///< 24
/// 25: mode 1 GTFs (CO), 2 basis functions (CObasa/CObasb only). Conditions empty = ignored; type: a function name
/// or S/P/D/F/G/H, "-" prefix = all other types; orbitals empty = all.
std::string wfn_set_coefficients(Wavefunction& w, int mode, const std::string& indices, const std::string& atoms, const std::string& type,
                                 const std::string& orbitals, double value);
/// 26: orbitals "0" = all, or "noa"/"nob" (unrestricted kinds); value "1.2", "+1.1", "-1.1", "*1.1", "/1.1", "i"
/// (initial occupations) or "odd" (natural orbitals: min(2-n, n), EDF removed).
/// FOD (sub.f90:1113): orbital occupations of the selected orbitals (1-based) turned into the FOD case (wfntype 3:
/// 2 - n below the HOMO; otherwise 1 - n within the occupied range of each spin); N_FOD or the sum is reported.
std::string wfn_fod(Wavefunction& w, const std::vector<int>& orbitals);
/// Main-menu "fod" (FOD_wrapper): FOD on all orbitals.
std::string wfn_fod_all(Wavefunction& w);
std::string wfn_set_occupations(Wavefunction& w, const std::string& orbitals, const std::string& value, const Wavefunction& initial);
std::string wfn_set_orbital_types(Wavefunction& w, const std::string& orbitals, int type);  ///< 27: 0 A+B, 1 alpha, 2 beta
/// 28: op 0 initial energies, 1 set (eV), 2 add (eV), 3 subtract (eV), 4 multiply, 5 divide.
std::string wfn_set_energies(Wavefunction& w, const std::string& orbitals, int op, double value, const Wavefunction& initial);
std::string wfn_swap_orbitals(Wavefunction& w, int i, int j);              ///< 29
std::string wfn_exchange_energies_occupations(Wavefunction& w, int unit);  ///< 30: 1 eV, 2 Hartree
std::string wfn_translate(Wavefunction& w, const Vec3& v, bool angstrom);  ///< 31
std::string wfn_translate_duplicate(Wavefunction& w, const Vec3& v, bool angstrom, int copies);  ///< 32
std::string wfn_rotate_xyz(Wavefunction& w, int orbital, bool rotate_coordinates);  ///< 33 (orbital 0 = all)
std::string wfn_zero_inner_occupations(Wavefunction& w);                   ///< 34
/// 35 (selMO_IRREP, sub.f90:1225; needs orbital symmetry labels, wfntype 0/1): starting from the initial occupations,
/// apply the actions in order — "1:LIST" discard irreducible representations, "2" recover, "3" reverse — then save.
std::string wfn_select_irreps(Wavefunction& w, const std::vector<std::string>& actions, const Wavefunction& initial);
std::string wfn_invert_phases(Wavefunction& w, const std::string& orbitals);  ///< 36
std::string wfn_split_spins(Wavefunction& w);                              ///< 37
std::string wfn_aufbau_occupations(Wavefunction& w);                       ///< 38

}  // namespace openmtf

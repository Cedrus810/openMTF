// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Orbital tools of the "other functions" menus (100, 200, 300) that work on the orbitals of the loaded wavefunction.
// The functions return the text the original prints.
#pragma once
#include <array>
#include <string>
#include <vector>

#include "openmtf/grids.hpp"
#include "openmtf/wavefunction.hpp"

namespace openmtf {

/// 100 -> 5 (aboverlap, otherfunc.f90:1319): overlap between alpha and beta orbitals (unrestricted kinds).
/// type 1: all pairs (with <S**2> and maximum pairing; ovlpmat receives ovlpmat.txt if not null), 2: same indices.
std::string alpha_beta_overlap(const Wavefunction& w, int type, std::string* ovlpmat = nullptr);

/// 100 -> 11 (ovlpdistorb, otherfunc.f90:1935): centroids of the two orbital densities, their distance, overlap
/// integrals of |phi_i||phi_j| and phi_i^2 phi_j^2 on Becke's grid (iautointgrid: 20 x 170 points, radcut 18 Bohr).
/// add_dummies: append the two centroids as Bq atoms to `w` (the original's "y").
std::string orbital_overlap_centroid(Wavefunction& w, int orb_i, int orb_j, bool add_dummies = false, int nthreads = 1);

/// 100 -> 17 (genFock, otherfunc.f90:5099): the Fock/KS matrix from orbital energies and coefficients as the file
/// the original exports (lower triangle, 4E18.8E3; beta after alpha for unrestricted kinds). note receives the
/// screen lines.
std::string fock_export_text(const Wavefunction& w, std::string* note = nullptr);

/// 100 -> 12 (biortho, otherfunc.f90:1420; unrestricted SCF with basis functions): biorthogonalization between alpha
/// and beta orbitals by SVD of their overlap (stage 1 occupied/occupied, stage 2 singly occupied alpha vs beta
/// beyond nbelec, stage 3 unoccupied if range = 2). energies: 0 none (orbital energies := singular values),
/// 1 Fock from orbital energies and coefficients, 2 Fock loaded from `fock_file`; order: sort each batch by the
/// average alpha/beta energy. Receives biortho.txt and biortho.fch; `result` (if not null) receives the
/// biorthogonalized wavefunction (the original's "load biortho.fch").
std::string biorthogonalize(const Wavefunction& w, int range, int energies, const std::string& fock_file, bool order,
                            std::string* biortho_txt, std::string* biortho_fch, Wavefunction* result = nullptr);

/// 300 -> 6 (calc_orb_energy, otherfunc3.f90:1806; requires basis functions): orbital energies diag(C^T F C) of the
/// present orbitals with the Fock/KS matrix loaded from `fock_file` (load_fock_file). isel: 0 nothing, 1 orbene.txt
/// (into `orbene_txt`), 2 replace the orbital energies of `w`, 3 both. Returns the screen lines.
std::string orbital_energies_from_fock(Wavefunction& w, const std::string& fock_file, int isel, std::string* orbene_txt = nullptr);

/// 200 -> 21 (occorb_Lowdinorth_wrapper, sub.f90:5728): Löwdin orthogonalization among the occupied orbitals
/// (restricted or unrestricted single determinant; S^-1/2 of their overlap matrix), unoccupied orbitals unchanged;
/// the GTF coefficients are regenerated (CObas2CO). Densities are computed on demand in openMTF, so the original's
/// stale Ptot for unrestricted wavefunctions is not reproduced (fixed, see ledger README).
std::string lowdin_orthogonalize_occupied(Wavefunction& w);

/// 200 -> 16 (fch_gennatorb, otherfunc2.f90:1924; gennatorb :2007): natural orbitals from the "Total <denstype>
/// Density" matrix of the loaded .fch/.fchk (w.source_path) and, for notype 2/3, the section that follows it (spin
/// density). notype 1 spatial NOs (-> restricted multiconfiguration kind), 2 alpha/beta NOs (-> unrestricted), 3 spin
/// NOs (-> restricted); orbitals sorted by decreasing occupation, energies set to 0, n_indep_basis = nbasis. The GTF
/// coefficients are regenerated (the original keeps the old ones until new.mwfn is reloaded). Returns the screen
/// lines from "Loading density matrix..." on (or the original's error lines).
std::string fch_natural_orbitals(Wavefunction& w, const std::string& denstype, int notype);

/// 200 -> 10 (outorbint, otherfunc2.f90:897): integrals between orbitals over the GTFs. type 1 electric dipole
/// (dodipoleint), 2 magnetic dipole, 3 velocity, 4 kinetic energy, 5 overlap. range 1 occupied-occupied,
/// 2 occupied-unoccupied, 3 all, 4 same orbital, 5 i in [i1,i2] and j in [j1,j2] (1-based), 6 the listed pairs (screen
/// only). For multiconfiguration kinds the original does not ask the range (uninitialized: all pairs); here 3.
/// orbint receives orbint.txt (range != 6). Returns the screen lines (the wall-clock line prints 0 s).
std::string orbital_integrals(const Wavefunction& w, int type, int range, std::array<int, 4> bounds,
                              const std::vector<std::array<int, 2>>& pairs, std::string* orbint, int nthreads = 1);

/// 100 -> 19 (gencombwfn, otherfunc.f90:4166): combine fragment wavefunctions (fragment 1 = frags[0]). ifile 1
/// combine.wfn, 2 combine.mwfn, 3 combine.fch (2/3 need basis functions in every fragment). samebas: the original's
/// negative fragment count (same basis and atoms in every fragment, only occupied orbitals are taken). flip[i]: flip
/// the spin of open-shell fragment i. `out` receives the combined wavefunction (orbitals sorted by decreasing
/// occupation unless samebas). Returns the screen lines from the first per-fragment report on (fragment loading
/// lines excluded). Original bugs fixed: closed-shell fragments of an open-shell combination get MOtype 1/2 (the
/// original writes 0 and then drops them from .mwfn); samebas atoms that are ghosts in every fragment are taken from
/// the last fragment (uninitialized in the original); closed-shell samebas with basis functions has nbasis orbitals
/// (the original allocates 2*nbasis and writes past CObasa into .mwfn).
std::string combine_fragments(const std::vector<Wavefunction>& frags, int ifile, bool samebas, const std::vector<int>& flip,
                              Wavefunction* out);

/// 100 -> 15 (intmolovlp, otherfunc.f90:707), wavefunction-file mode: overlap matrix between the MOs of two monomers
/// (alpha then beta for unrestricted ones) with the overlap matrix of the dimer's basis functions; the monomers'
/// basis functions are placed in order (monomer 1 first). queries: "i,j" prints one element, "o" writes ovlpint.txt
/// (showmatgau f14.8) into `ovlpint`. The Gaussian-output mode (iop(3/33=1), pop=full) is not implemented (no
/// reference input). Returns the screen lines from the monomer-1 basis count on.
std::string intermolecular_orbital_overlap(const Wavefunction& dimer, const Wavefunction& m1, const Wavefunction& m2,
                                           const std::vector<std::string>& queries, std::string* ovlpint);

/// 200 -> 6 (orbcorres, otherfunc2.f90:579): correspondence between the orbitals of w1 (present) and w2 on Becke's
/// grid of w1 (iautointgrid: 30 x 302 points, radcut 15 Bohr): overlap (convmat), overlap of |phi| (Snormmat) and of
/// phi^2 (Snorm2mat). range {s1,e1,s2,e2} (1-based; 0 = all orbitals). queries: orbital index prints its details,
/// -1/-2/-3 write convmat.txt / Snormmat.txt / Snorm2mat.txt. Returns the screen lines (wall clock printed as 0 s).
std::string orbital_correspondence(const Wavefunction& w1, const Wavefunction& w2, std::array<int, 4> range,
                                   const std::vector<int>& queries, std::string* convmat_txt, std::string* snorm_txt,
                                   std::string* snorm2_txt, int nthreads = 1);

/// setgridfixspc (grid.f90:576) options 5 (v = {spacing}; box = atoms +- aug3D, n = nint(len/spacing)+1) and 7
/// (v = {orgx,orgy,orgz, dx,dy,dz, nx,ny,nz}); screen receives the original's grid summary lines.
GridSpec grid_fixed_spacing(const Wavefunction& w, int sel, const std::vector<double>& v, double aug3D = 6.0, std::string* screen = nullptr);

/// 200 -> 17 (orb_coulexcint, otherfunc2.f90:2498), GTF mode: Coulomb (ii|jj) and exchange (ij|ji) integrals of two
/// orbitals by double summation over the uniform grid g (orbital values as savecubmat). actions in order: "1" Coulomb,
/// "3" exchange, "2=V" / "4=V" set the truncation of the outer density (defaults 1E-6 / 1E-5). The inner sums are
/// serial and accumulated in the outer-point order (the original's single-thread order). Returns the screen lines.
std::string orbital_coulomb_exchange(const Wavefunction& w, int iorb, int jorb, const GridSpec& g, const std::vector<std::string>& actions,
                                     int nthreads = 1);

/// 200 -> 2 (atmbonddip, otherfunc2.f90:83): molecular nuclear/electron dipole moments from Ptot and Dbas, then the
/// actions in order: "1:ATOM" (or "1:-1" all atoms) atomic dipole in Hilbert space, "2:I,J" or "2:b" (all bonds by
/// 1.15 x sum of covalent radii) bond dipoles, "3:ATOM" atomic overall dipole (Mulliken partition), "10" the three
/// P*D matrices (dipmat[0..2] receive dipmatx/y/z.txt, lower triangle f14.8). Returns the screen lines.
std::string atomic_bond_dipoles(const Wavefunction& w, const std::vector<std::string>& actions, std::string* dipmat = nullptr);

/// 300 -> 5 (calc_multipole, otherfunc3.f90:1495; ispecial = 0): electric dipole, quadrupole (Cartesian, traceless,
/// spherical), octopole and hexadecapole moments and the electronic spatial extent <r^2>, from the basis-function
/// density matrix and multipole integrals, or from the GTF density matrix when there are no basis functions, or from
/// the atomic charges of a .chg file. Returns the screen lines.
std::string multipole_moments(const Wavefunction& w);

/// 1000 -> 15 / -15 (Multiwfn.f90:813): alpha orbitals := basis functions (15) or Loewdin orthogonalized basis
/// functions S^-1/2 (-15; the original uses S^1/2 by mistake), GTF coefficients regenerated (CObas2CO).
std::string wfn_orbitals_as_basis(Wavefunction& w, bool lowdin);
/// 1000 -> 90 (attene_orb_fragnuc, otherfunc.f90:4699): -int phi_i^2 sum_{A in fragment} Z_A/|r-R_A| on Becke's grid
/// (radpot 75, sphpot 434, radcut 10). atoms 1-based. Returns the screen lines from the atom count on.
std::string orbital_fragment_nuclear_attraction(const Wavefunction& w, int iorb, const std::vector<int>& atoms, int nthreads = 1);
/// 1000 -> 91 (Multiwfn.f90:879): swap occupation and energy of every orbital (wfntype unchanged).
std::string wfn_swap_occupations_energies(Wavefunction& w);
/// 1000 -> 99 (Multiwfn.f90:900): EDF information.
std::string edf_information(const Wavefunction& w);
/// 1000 -> 100 (wfnsanity, sub.f90:1352): 1 orbital normalization over GTFs, 2 over basis functions (alpha),
/// 3 Tr(P*S). Without basis functions only 1 is available.
std::string wfn_sanity(const Wavefunction& w, int itype);

/// 1000 -> 17 (generate_promolwfn(1), sub.f90:2089; setpromol :1790): promolecular wavefunction from the element
/// wavefunctions <atomwfn_dir>/<element>.wfn moved to the atoms (coordinates rounded as outwfn's f12.8), GTFs and
/// orbitals concatenated atom by atom. replace: the original's "y" (the in-memory orbitals become the promolecular
/// ones; the molecule's own GTF list is kept if it has one, which requires equal GTF counts). Missing element files
/// (the original would run Gaussian) throw Unsupported.
std::string promolecular_wavefunction(Wavefunction& w, const std::string& atomwfn_dir, bool replace);

}  // namespace openmtf

// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#pragma once
#include <string>

#include "openmtf/wavefunction.hpp"

namespace openmtf {

struct ReadOptions {
  /// Multiwfn settings.ini `isupplyEDF` (default 2): how to supply EDF core density for ECP atoms when the file
  /// has none. 0 = don't, 2 = built-in library (edflib). 1 (atomic .wfx files chosen interactively) is not supported.
  int supply_edf = 2;
  /// Multiwfn settings.ini `readEDF` (default true): load the EDF section of a .wfx file if present.
  bool read_edf = true;
};

/// Read a wavefunction file, dispatching on the extension (case-insensitive).
/// Supported: .wfn, .wfx, .fch/.fchk, .molden/.molden.input, .mwfn. Throws ParseError (file:line) or Unsupported.
/// EDF is then supplied as Multiwfn does (readwfn + readinfile, fileIO.f90:3745 and :185): .wfn gets the library
/// EDF if any(Z != nint(charge)); any file that still has no EDF but has a non-Bq atom with Z != charge gets it too.
Wavefunction read_wavefunction(const std::string& path, const ReadOptions& opts = {});

/// Structure-only files (fileIO.f90 readchg, readpdb_pqr, readxyz, readgro, readgjf, readmop, readPOSCAR, readmol,
/// readmol2, readcif): atoms, cell, residue/charge/multiplicity/bond information, electron counts by guessnelec (or
/// from charge and multiplicity for gjf/mop). `type` is chg, pqr, pdb, xyz, gro, gjf, mop, POSCAR, mol, mol2 or cif.
Wavefunction read_structure_file(const std::string& path, const std::string& type);

/// Gaussian formatted checkpoint .fch/.fchk reader, mirroring Multiwfn readfch (basis layer + GTF expansion).
Wavefunction read_fch(const std::string& path);

/// Multiwfn native .mwfn reader, mirroring Multiwfn readmwfn (single frame, non-periodic).
Wavefunction read_mwfn(const std::string& path);

/// Molden input (.molden/.molden.input) reader, mirroring Multiwfn readmolden (ORCA/xtb/CFour special cases).
Wavefunction read_molden(const std::string& path);

/// AIM eXtended .wfx reader, mirroring Multiwfn readwfx (electron counts and spin types taken from the file).
/// With read_edf the file's EDF section (if any) is loaded into Wavefunction::edf.
Wavefunction read_wfx(const std::string& path, bool read_edf = true);

/// Multiwfn readEDFlib: for every atom with ncore = Z - nint(charge) != 0 (Bq skipped) append the built-in EDF
/// of (Z, ncore); atoms without a library entry get a warning and no EDF. Replaces any EDF already present.
void attach_edf_library(Wavefunction& w);

/// AIMPAC .wfn reader, mirroring Multiwfn readwfn (fixed-width fields, g-order conversion, wfntype inference).
Wavefunction read_wfn(const std::string& path);
/// NBO plot files (fileIO.f90:2567 read31): basis from `path31`, orbitals (and the occupations of .37/.39) from
/// `path3x` (.32-.40). GTF layer only, energies 0, kind 3 (one orbital set) or 4 (ALPHA/BETA SPIN sections).
/// read_wavefunction("x.37") loads x.31 with it.
Wavefunction read_nbo_plot(const std::string& path31, const std::string& path3x);
/// GAMESS-US / Firefly output (fileIO.f90:5050 readgms): C1 point group only; Cartesian basis (L shells split),
/// final eigenvectors (energies 100 for the orbitals dropped as spherical contaminants / linear dependencies),
/// occupations from the numbers of occupied orbitals (RHF, ROHF or UHF), ECP core charges subtracted.
Wavefunction read_gms(const std::string& path);

}  // namespace openmtf

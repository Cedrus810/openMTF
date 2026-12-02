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

}  // namespace openmtf

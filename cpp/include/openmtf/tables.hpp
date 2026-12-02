// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
//
// Built-in data tables of Multiwfn (P2-M1). The text files under data/ are produced from the Fortran source by
// tools/extract_tables.py (each header names the source file and lines) and embedded into the library at build
// time. Numbers are the source literals, parsed with std::from_chars (correctly rounded, like the compiler).
#pragma once
#include <string_view>
#include <vector>

namespace openmtf {

/// Raw text of the embedded table data/<name>.txt. Throws std::out_of_range for an unknown name.
std::string_view data_table_text(std::string_view name);

/// Numeric rows of a table (comment lines skipped). Parsed once and cached; thread-safe.
const std::vector<std::vector<double>>& data_table(std::string_view name);

/// One EDF entry of Multiwfn's built-in library (edflib.f90, EDFLIB Ver.5): s-type GTFs exp(-a r^2) with
/// coefficients as stored (EDF density = sum_i coef_i exp(-exp_i r^2)).
struct EdfFunctions {
  std::vector<double> exps, coefs;
};

/// Multiwfn EDFLIB(iz, ncore): nullptr when the library has no entry for (Z, ncore) (nfun = 0 in the original).
const EdfFunctions* edf_lookup(int Z, int ncore);

}  // namespace openmtf

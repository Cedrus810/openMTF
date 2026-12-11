// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
// Internal: pieces shared by the structured command implementations (pilot_commands.cpp, population_commands.cpp,
// p4_commands.cpp, session_commands.cpp).
#pragma once

#include <cmath>
#include <stdexcept>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "openmtf/result.hpp"
#include "openmtf/wavefunction.hpp"

namespace openmtf::command_util {

inline ResultMeta make_meta(const char* command, const std::string& input_path,
                            std::map<std::string, std::string> parameters = {},
                            std::map<std::string, std::string> units = {}) {
  ResultMeta meta;
  meta.command = command;
  meta.input_path = input_path;
  meta.input_sha256 = file_sha256(input_path);
  meta.parameters = std::move(parameters);
  meta.units = std::move(units);
  return meta;
}

inline ResultMeta make_meta(const char* command, const Wavefunction& w,
                            std::map<std::string, std::string> parameters = {},
                            std::map<std::string, std::string> units = {}) {
  return make_meta(command, w.source_path, std::move(parameters), std::move(units));
}

inline void note_nonfinite(std::vector<Diagnostic>& diagnostics, const std::string& path, double value) {
  if (std::isfinite(value)) return;
  diagnostics.push_back({DiagnosticSeverity::warning, "nonfinite_value",
                         path + (std::isnan(value) ? " is NaN" : " is infinite")});
}


/// Media type of an artifact from its file name.
inline std::string media_type(const std::string& name) {
  auto ends = [&](const char* e) {
    const std::string x(e);
    return name.size() >= x.size() && name.compare(name.size() - x.size(), x.size(), x) == 0;
  };
  if (ends(".cub") || ends(".cube")) return "chemical/x-cube";
  if (ends(".pdb")) return "chemical/x-pdb";
  if (ends(".pqr")) return "chemical/x-pqr";
  if (ends(".chg")) return "chemical/x-multiwfn-chg";
  if (ends(".xyz")) return "chemical/x-xyz";
  if (ends(".gjf")) return "chemical/x-gaussian-input";
  return "text/plain";
}

/// Runs `body`; an exception becomes CommandFailure carrying the report and artifacts produced so far.
template <class T, class F>
Result<T> guarded(Result<T>& result, F&& body) {
  try {
    body();
  } catch (const CommandFailure&) {
    throw;
  } catch (const std::invalid_argument& e) {
    throw CommandFailure(e.what(), true, result.report, result.artifacts);
  } catch (const std::exception& e) {
    throw CommandFailure(e.what(), false, result.report, result.artifacts);
  }
  return std::move(result);
}

}  // namespace openmtf::command_util

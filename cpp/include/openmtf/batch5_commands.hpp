// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161,
// 082503 (2024). P8-M4 batch 5: the remaining legacy commands on registry arguments and structured Results.
#pragma once

#include <string>

#include "openmtf/command_spec.hpp"
#include "openmtf/result.hpp"

namespace openmtf {

// Legacy JSON is command-specific: point-report/nbo/fuzzy printed a bare object, aigm/anci/vdwpot a
// {"command","report","files",...} object, and the other commands ignored --json. The canonical envelope always
// carries result_json. Keeping both strings here makes the compatibility boundary explicit.
struct Batch5CommandResult {
  std::string legacy_json;
  std::string result_json;
  bool legacy_wrapped = false;
};

Result<Batch5CommandResult> run_point_report(const std::string& path, const ArgValues& v);
Result<Batch5CommandResult> run_intgrid(const std::string& path, const ArgValues& v);
Result<Batch5CommandResult> run_line(const std::string& path, const ArgValues& v);
Result<Batch5CommandResult> run_plane(const std::string& path, const ArgValues& v);
Result<Batch5CommandResult> run_grid(const std::string& path, const ArgValues& v);
Result<Batch5CommandResult> run_aom(const std::string& path, const ArgValues& v);
Result<Batch5CommandResult> run_nbo(const std::string& path, const ArgValues& v);
Result<Batch5CommandResult> run_excitation(const std::string& path, const ArgValues& v);
Result<Batch5CommandResult> run_spectrum(const std::string& path, const ArgValues& v);
Result<Batch5CommandResult> run_dos(const std::string& path, const ArgValues& v);
Result<Batch5CommandResult> run_polar(const std::string& path, const ArgValues& v);
Result<Batch5CommandResult> run_aigm(const std::string& path, const ArgValues& v);
Result<Batch5CommandResult> run_anci(const std::string& path, const ArgValues& v);
Result<Batch5CommandResult> run_vdwpot(const std::string& path, const ArgValues& v);
Result<Batch5CommandResult> run_fuzzy(const std::string& path, const ArgValues& v);
Result<Batch5CommandResult> run_export(const std::string& path, const ArgValues& v);
Result<Batch5CommandResult> run_scfmon(const std::string& path, const ArgValues& v);

}  // namespace openmtf

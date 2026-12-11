// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#pragma once

#include "openmtf/batch5_commands.hpp"
#include "openmtf/pilot_commands.hpp"
#include "openmtf/p4_commands.hpp"
#include "openmtf/population_commands.hpp"
#include "openmtf/session_commands.hpp"

namespace openmtf {

enum class JsonMode { legacy, envelope };

std::string render_text(const Result<InfoResult>& result);
std::string render_text(const Result<OrthonormResult>& result);
std::string render_text(const Result<PointResult>& result);
std::string render_text(const Result<FuncResult>& result);
std::string render_text(const Result<IntegrateCommandResult>& result);

std::string render_json(const Result<InfoResult>& result, JsonMode mode);
std::string render_json(const Result<OrthonormResult>& result, JsonMode mode);
std::string render_json(const Result<PointResult>& result, JsonMode mode);
std::string render_json(const Result<FuncResult>& result, JsonMode mode);
std::string render_json(const Result<IntegrateCommandResult>& result, JsonMode mode);

// P8-M4 batch 2 (render_population.cpp): text = Result::report; legacy JSON = the objects the CLI printed before.
std::string render_text(const Result<ChargeCommandResult>& result);
std::string render_text(const Result<OrbcompCommandResult>& result);
std::string render_text(const Result<BondorderCommandResult>& result);
std::string render_text(const Result<ChargeInteraction>& result);

std::string render_json(const Result<ChargeCommandResult>& result, JsonMode mode);
std::string render_json(const Result<OrbcompCommandResult>& result, JsonMode mode);
std::string render_json(const Result<BondorderCommandResult>& result, JsonMode mode);
std::string render_json(const Result<ChargeInteraction>& result, JsonMode mode);

// P8-M4 batch 3 (render_p4.cpp): text = Result::report; legacy JSON = {"command", "report", "files", fields...}.
std::string render_text(const Result<WeakCommandResult>& result);
std::string render_text(const Result<IgmCommandResult>& result);
std::string render_text(const Result<GridprocCommandResult>& result);
std::string render_text(const Result<TopoCommandResult>& result);
std::string render_text(const Result<BasinCommandResult>& result);
std::string render_text(const Result<SurfaceCommandResult>& result);
std::string render_json(const Result<WeakCommandResult>& result, JsonMode mode);
std::string render_json(const Result<IgmCommandResult>& result, JsonMode mode);
std::string render_json(const Result<GridprocCommandResult>& result, JsonMode mode);
std::string render_json(const Result<TopoCommandResult>& result, JsonMode mode);
std::string render_json(const Result<BasinCommandResult>& result, JsonMode mode);
std::string render_json(const Result<SurfaceCommandResult>& result, JsonMode mode);
/// A failed batch-3 command: legacy {"command", "error", "report", "files"} or an envelope with status "error".
// P8-M4 batch 4. Action sessions have no legacy JSON object (their --json never changed the output); render_json
// gives the envelope for both modes.
std::string render_text(const Result<GeomCommandResult>& result);
std::string render_text(const Result<ModwfnCommandResult>& result);
std::string render_text(const Result<ActionSessionResult>& result);
std::string render_json(const Result<GeomCommandResult>& result, JsonMode mode);
std::string render_json(const Result<ModwfnCommandResult>& result, JsonMode mode);
std::string render_json(const Result<ActionSessionResult>& result, JsonMode mode);

// P8-M4 batch 5. Bare legacy JSON is kept verbatim; wrapped legacy objects are rebuilt from report/artifacts.
std::string render_text(const Result<Batch5CommandResult>& result);
std::string render_json(const Result<Batch5CommandResult>& result, JsonMode mode);

std::string render_failure(const ResultMeta& meta, const CommandFailure& failure, JsonMode mode);

}  // namespace openmtf

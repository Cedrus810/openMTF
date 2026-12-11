// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
// P8-M4 batch 4: geom (main function 26 and related), modwfn (main function 6 and the wavefunction writers), and the
// action sessions adndp (14), cda (16), cdft (22), etsnocv (23) and other (100/200/300). The CLI and openmtf.run()
// fill the arguments from validated registry values (ArgValues) and render the same Result<...>: the screen text is
// Result::report, the files the original writes are Result::artifacts (in the order written).
//
// geom and modwfn are sessions: their options are actions run in the order given, repeatable (SessionArgs::steps).
// With write_through the files are also written to the working directory when they are produced, as the CLI did
// before (a later action may read them back, e.g. a wavefunction written and loaded again); openmtf.run() keeps them
// in the result only. A failure after output was produced throws CommandFailure with the report and files until then.
//
// adndp, cda, cdft, etsnocv and other run the ';'-separated --actions of their session (see adndp.hpp, cda.hpp,
// cdft.hpp, ets_nocv.hpp, otherfunc.hpp); the report and the files come at the end, an error throws as before.
#pragma once

#include <map>
#include <string>
#include <vector>

#include "openmtf/command_spec.hpp"
#include "openmtf/p4_commands.hpp"
#include "openmtf/result.hpp"

namespace openmtf {

/// geom: the JSON members the legacy object has after "files" (format, atoms, cell, electrons), as JSON text.
struct GeomCommandResult {
  std::string fields;
};

/// modwfn: the JSON members after "files" (format, nmo, nprims), as JSON text.
struct ModwfnCommandResult {
  std::string fields;
};

Result<GeomCommandResult> run_geom(const std::string& path, const SessionArgs& a, bool write_through = false);
Result<ModwfnCommandResult> run_modwfn(const std::string& path, const SessionArgs& a, bool write_through = false);

/// adndp, cda, cdft, etsnocv, other: the session arguments.
struct ActionSessionArgs {
  std::map<std::string, std::string> parameters;  ///< given and default values by Python name (envelope)
  std::vector<std::string> actions;               ///< --actions split at ';' (empty fields dropped)
  std::vector<std::string> fragments;             ///< --frags split at ';' (cda, etsnocv)
  int nthreads = 1;
};

struct ActionSessionResult {
  std::string session;  ///< adndp, cda, cdft, etsnocv or other
};

ActionSessionArgs action_session_args(const ArgValues& v);
/// command: adndp, cda, cdft, etsnocv or other.
Result<ActionSessionResult> run_action_session(const std::string& command, const std::string& path,
                                               const ActionSessionArgs& a);

}  // namespace openmtf

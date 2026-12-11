// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#pragma once

// P8-M2 command registry: the single description of every CLI command (options, types, defaults, units, index
// conventions, Python names, documentation anchor). The CLI validates stable commands against it, `openmtf help`
// and `openmtf commands --json` print it, the Python module exposes it, and tools/api/check_consistency.py compares
// it with the CLI usage text, the Python API and doc/cli*.md.

#include <stdexcept>
#include <string>
#include <utility>
#include <string_view>
#include <vector>

namespace openmtf {

/// `unspecified` is used by legacy commands whose options are registered by name only (types follow in P8-M4).
/// index_set: 1-based indices in Multiwfn's str2arr syntax, e.g. 1,3-6,8 (atoms of a fragment).
enum class OptionKind { flag, integer, real, string, enumeration, int_list, index_set, vec3, unspecified };

/// stable: parsed and validated through the registry; legacy: registered, parsed by the old per-command code.
enum class CommandStatus { stable, legacy };

struct OptionSpec {
  std::string name;                  ///< "--method"
  OptionKind kind = OptionKind::unspecified;
  int arity = 0;                     ///< number of argv tokens after the option (flag 0, --xyz 3)
  bool optional_value = false;       ///< arity 1, but the value is taken only if the next token does not start with --
  bool required = false;
  bool repeatable = false;
  std::string default_value;         ///< as written on the command line; empty = no default
  std::vector<std::string> choices;  ///< enumeration values
  std::string unit;                  ///< bohr / angstrom / "" (dimensionless)
  std::string index_base;            ///< "1" for 1-based atom/orbital indices, "" otherwise
  std::string python_name;           ///< keyword of openmtf.run(); empty = CLI only (see cli_only_reason)
  std::string cli_only_reason;       ///< why there is no Python counterpart (output format, no-op, ...)
  std::string help;
};

struct CommandSpec {
  std::string name;
  std::string summary;
  std::vector<std::string> positionals;
  std::vector<OptionSpec> options;
  CommandStatus status = CommandStatus::legacy;
  std::vector<std::string> python_api;  ///< existing Python entry points covering the command ("Wavefunction.func")
  std::string cli_only_reason;          ///< set when the command has no Python entry point
  std::string doc_anchor;               ///< heading anchor in doc/cli.md; empty = undocumented
  bool ordered = false;                 ///< options are actions run in the order given (topo, basin, surface)
};

const char* to_string(OptionKind kind);
const char* to_string(CommandStatus status);

const std::vector<CommandSpec>& command_specs();
const CommandSpec* find_command_spec(std::string_view name);
const OptionSpec* find_option(const CommandSpec& spec, std::string_view name);

/// The registry as JSON (schema_version 1), the same data the Python module returns.
std::string command_specs_json();

/// Help text of one command, generated from the registry.
std::string command_help(const CommandSpec& spec);

/// Thrown for command-line usage errors detected through the registry (the CLI exits with status 2).
struct UsageError : std::invalid_argument {
  using std::invalid_argument::invalid_argument;
};

/// Checks argv[first..argc) of a stable command against its spec: unknown options, missing or malformed values,
/// enumeration and integer choices, and required options. Throws UsageError.
void validate_arguments(const CommandSpec& spec, int argc, const char* const* argv, int first);

/// Multiwfn str2arr syntax: comma-separated positive indices and ranges, e.g. "1,3-6,8" -> {1,3,4,5,6,8}.
/// Throws std::invalid_argument on anything else.
std::vector<int> parse_index_set(const std::string& text);

/// Option values of one validated command call. Values are kept as written (a vec3 as "x y z"); accessors fall back
/// to the registry default. The CLI fills it from argv, openmtf.run() from its keyword arguments (converted to the
/// same tokens), so both go through the same checks and the same conversion to a command's argument struct.
class ArgValues {
 public:
  /// One option occurrence as given: its value tokens (none for a flag or an omitted optional value).
  struct Entry {
    std::string option;
    std::vector<std::string> tokens;
  };
  explicit ArgValues(const CommandSpec& spec) : spec_(&spec) {}
  const CommandSpec& spec() const { return *spec_; }
  void add(const std::string& option, std::string value);
  void add(const std::string& option, std::vector<std::string> tokens);  ///< value = tokens joined by spaces
  const std::vector<Entry>& entries() const { return entries_; }          ///< every occurrence, in order
  bool has(const std::string& option) const;            ///< given explicitly
  std::string text(const std::string& option) const;    ///< last value, else the default ("" if none)
  std::vector<std::string> all(const std::string& option) const;  ///< every occurrence (repeatable options)
  bool flag(const std::string& option) const { return has(option); }
  int integer(const std::string& option) const;         ///< throws std::invalid_argument if absent without default
  double real(const std::string& option) const;
  std::vector<int> index_set(const std::string& option) const;  ///< empty if absent
  std::vector<int> int_list(const std::string& option) const;   ///< empty if absent

 private:
  const OptionSpec& option(const std::string& name) const;
  const CommandSpec* spec_;
  std::vector<std::pair<std::string, std::string>> values_;
  std::vector<Entry> entries_;
};

/// validate_arguments() and then the values of argv[first..argc).
ArgValues collect_arguments(const CommandSpec& spec, int argc, const char* const* argv, int first);

}  // namespace openmtf

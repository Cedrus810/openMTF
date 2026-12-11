// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#pragma once

#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace openmtf {

enum class DiagnosticSeverity { info, warning, error };

struct Diagnostic {
  DiagnosticSeverity severity = DiagnosticSeverity::info;
  std::string code;
  std::string message;
};

struct Artifact {
  std::string name;
  std::string media_type;
  std::string content;
};

struct ResultMeta {
  std::string command;
  std::string input_path;
  std::string input_sha256;
  std::map<std::string, std::string> parameters;
  std::map<std::string, std::string> units;
};

template <class T>
struct Result {
  ResultMeta meta;
  T value{};
  std::string report;
  std::vector<Artifact> artifacts;
  std::vector<Diagnostic> diagnostics;
};

/// A command that failed after it had produced output: the message plus the report text and the files it had
/// produced until then. The CLI prints and writes those before the error, as the P4 commands did when they printed
/// and wrote as they went (P8-M4 batch 3). `invalid_argument`: the cause was std::invalid_argument (Python ValueError).
class CommandFailure : public std::runtime_error {
 public:
  CommandFailure(const std::string& message, bool invalid_argument, std::string report, std::vector<Artifact> artifacts)
      : std::runtime_error(message), invalid_argument(invalid_argument), report(std::move(report)),
        artifacts(std::move(artifacts)) {}
  bool invalid_argument;
  std::string report;
  std::vector<Artifact> artifacts;
};

const char* to_string(DiagnosticSeverity severity);
std::string sha256(const std::string& data);
std::string file_sha256(const std::string& path);

}  // namespace openmtf

// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
// Internal: JSON pieces shared by the result renderers (render.cpp, render_population.cpp).
#pragma once

#include <cmath>
#include <cstdio>
#include <map>
#include <string>
#include <vector>

#include <Eigen/Dense>

#include "openmtf/result.hpp"
#include "openmtf/wavefunction.hpp"

namespace openmtf::render_util {


inline std::string json_quote(const std::string& text) {
  std::string out = "\"";
  for (unsigned char c : text) {
    switch (c) {
      case '"': out += "\\\""; break;
      case '\\': out += "\\\\"; break;
      case '\b': out += "\\b"; break;
      case '\f': out += "\\f"; break;
      case '\n': out += "\\n"; break;
      case '\r': out += "\\r"; break;
      case '\t': out += "\\t"; break;
      default:
        if (c < 0x20) {
          char buffer[8];
          std::snprintf(buffer, sizeof buffer, "\\u%04x", c);
          out += buffer;
        } else {
          out += static_cast<char>(c);
        }
    }
  }
  return out + "\"";
}

/// Quoting of the CLI's legacy objects (json_str in apps/openmtf/main.cpp): '"' and '\\' escaped, other control
/// characters as \u00XX (also newlines).
inline std::string legacy_quote(const std::string& s) {
  std::string o = "\"";
  for (char c : s) {
    if (c == '"' || c == '\\') o += '\\';
    if (static_cast<unsigned char>(c) < 0x20) {
      char b[8];
      std::snprintf(b, sizeof b, "\\u%04x", c);
      o += b;
      continue;
    }
    o += c;
  }
  return o + "\"";
}

inline std::string number(double x) {
  char buffer[64];
  std::snprintf(buffer, sizeof buffer, "%.17g", x);
  return buffer;
}

inline std::string strict_number(double x) { return std::isfinite(x) ? number(x) : "null"; }

inline std::string legacy_number(double x) {
  if (std::isnan(x)) return "NaN";
  if (std::isinf(x)) return x > 0 ? "Infinity" : "-Infinity";
  return number(x);
}

inline std::string vec3_json(const Vec3& v, bool strict = true) {
  return "[" + (strict ? strict_number(v[0]) : legacy_number(v[0])) + "," +
         (strict ? strict_number(v[1]) : legacy_number(v[1])) + "," +
         (strict ? strict_number(v[2]) : legacy_number(v[2])) + "]";
}

template <class Values>
inline std::string values_json(const Values& values, bool strict = true) {
  std::string out = "[";
  for (Eigen::Index i = 0; i < values.size(); ++i) {
    if (i) out += ",";
    out += strict ? strict_number(values(i)) : legacy_number(values(i));
  }
  return out + "]";
}

inline std::string map_json(const std::map<std::string, std::string>& values) {
  std::string out = "{";
  bool first = true;
  for (const auto& [key, value] : values) {
    if (!first) out += ",";
    first = false;
    out += json_quote(key) + ":" + json_quote(value);
  }
  return out + "}";
}

inline std::string diagnostics_json(const std::vector<Diagnostic>& diagnostics) {
  std::string out = "[";
  bool first = true;
  for (const auto& diagnostic : diagnostics) {
    if (!first) out += ",";
    first = false;
    out += "{\"severity\":" + json_quote(to_string(diagnostic.severity)) +
           ",\"code\":" + json_quote(diagnostic.code) + ",\"message\":" + json_quote(diagnostic.message) + "}";
  }
  return out + "]";
}

inline std::string envelope(const ResultMeta& meta, const std::string& payload, const std::string& report,
                     const std::vector<Diagnostic>& diagnostics, const std::vector<Artifact>& artifacts) {
  std::string status = "ok";
  for (const auto& diagnostic : diagnostics) {
    if (diagnostic.severity == DiagnosticSeverity::error) status = "error";
    else if (diagnostic.severity == DiagnosticSeverity::warning && status == "ok") status = "ok_with_warnings";
  }
  std::string artifact_json = "[";
  for (std::size_t i = 0; i < artifacts.size(); ++i) {
    if (i) artifact_json += ",";
    artifact_json += "{\"name\":" + json_quote(artifacts[i].name) +
                     ",\"media_type\":" + json_quote(artifacts[i].media_type) + "}";
  }
  artifact_json += "]";
  return "{\"schema_version\":1,\"command\":" + json_quote(meta.command) + ",\"status\":" + json_quote(status) +
         ",\"input\":{\"path\":" + json_quote(meta.input_path) + ",\"sha256\":" + json_quote(meta.input_sha256) + "}" +
         ",\"parameters\":" + map_json(meta.parameters) + ",\"units\":" + map_json(meta.units) +
         ",\"result\":" + payload + ",\"report\":" + json_quote(report) + ",\"artifacts\":" + artifact_json +
         ",\"diagnostics\":" + diagnostics_json(diagnostics) + "}\n";
}

/// %.17g exactly as printf writes it, also for NaN/Inf ("nan", "-nan", "inf"): some legacy --json objects were
/// written with it and must stay byte-identical.
inline std::string g17(double x) {
  char buffer[40];
  std::snprintf(buffer, sizeof buffer, "%.17g", x);
  return buffer;
}

/// Legacy (NaN/Infinity) or strict (null) number lists of Eigen vectors and matrices.
inline std::string vec_json(const Eigen::VectorXd& v, bool strict) {
  std::string s = "[";
  for (Eigen::Index i = 0; i < v.size(); ++i) s += (i ? "," : "") + (strict ? strict_number(v(i)) : legacy_number(v(i)));
  return s + "]";
}

inline std::string mat_json(const Eigen::MatrixXd& m, bool strict) {
  std::string s = "[";
  for (Eigen::Index i = 0; i < m.rows(); ++i) {
    if (i) s += ",";
    s += "[";
    for (Eigen::Index j = 0; j < m.cols(); ++j)
      s += (j ? "," : "") + (strict ? strict_number(m(i, j)) : legacy_number(m(i, j)));
    s += "]";
  }
  return s + "]";
}

}  // namespace openmtf::render_util

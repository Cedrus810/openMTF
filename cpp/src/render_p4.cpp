// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
// Renderers of gridproc, weak, igm, topo, basin and surface (P8-M4 batch 3), geom, modwfn and the action sessions
// (batch 4). Text = Result::report. Legacy JSON
// reproduces the object the CLI printed before the migration byte for byte: {"command", "report", "files" (written,
// in order), the command's fields}; a failure {"command", "error", "report", "files"}. The envelope carries the same
// fields as its result.
#include "openmtf/render.hpp"

#include <string>

#include "render_util.hpp"

namespace openmtf {
namespace {

using namespace render_util;

std::string num(double x) { return strict_number(x); }  // the CLI's json_num: %.17g, null if not finite
std::string vec(const Vec3& v) { return "[" + num(v[0]) + "," + num(v[1]) + "," + num(v[2]) + "]"; }
std::string ints(const std::array<int, 3>& n) {
  return "[" + std::to_string(n[0]) + "," + std::to_string(n[1]) + "," + std::to_string(n[2]) + "]";
}

std::string spacing_grid(const GridBox& g) {
  return "{\"origin_bohr\":" + vec(g.origin) + ",\"spacing_bohr\":" + vec({g.axes[0][0], g.axes[1][1], g.axes[2][2]}) +
         ",\"n\":" + ints(g.n) + "}";
}

std::string axes_grid(const GridBox& g) {
  return "{\"origin_bohr\":" + vec(g.origin) + ",\"axes_bohr\":[" + vec(g.axes[0]) + "," + vec(g.axes[1]) + "," +
         vec(g.axes[2]) + "],\"n\":" + ints(g.n) + "}";
}

std::string files_json(const std::vector<Artifact>& artifacts, bool legacy) {
  std::string s = "[";
  for (std::size_t i = 0; i < artifacts.size(); ++i)
    s += (i ? "," : "") + (legacy ? legacy_quote(artifacts[i].name) : json_quote(artifacts[i].name));
  return s + "]";
}

/// fields: ",key:value..." as the CLI appended them after "files".
template <class T>
std::string finish(const Result<T>& r, const std::string& fields, JsonMode mode) {
  if (mode == JsonMode::legacy)
    return "{\"command\":" + legacy_quote(r.meta.command) + ",\"report\":" + legacy_quote(r.report) +
           ",\"files\":" + files_json(r.artifacts, true) + fields + "}\n";
  return envelope(r.meta, "{" + fields.substr(1) + "}", r.report, r.diagnostics, r.artifacts);
}

std::string cps_json(const std::vector<TopoCp>& cps) {
  static const char* kType[] = {"?", "(3,-3)", "(3,-1)", "(3,+1)", "(3,+3)"};
  std::string c = "[";
  for (std::size_t k = 0; k < cps.size(); ++k)
    c += std::string(k ? "," : "") + "{\"index\":" + std::to_string(k + 1) + ",\"type\":" +
         legacy_quote(cps[k].type >= 1 && cps[k].type <= 4 ? kType[cps[k].type] : kType[0]) +
         ",\"xyz_bohr\":" + vec(cps[k].xyz) + "}";
  return c + "]";
}

}  // namespace

std::string render_text(const Result<WeakCommandResult>& r) { return r.report; }
std::string render_text(const Result<IgmCommandResult>& r) { return r.report; }
std::string render_text(const Result<GridprocCommandResult>& r) { return r.report; }
std::string render_text(const Result<TopoCommandResult>& r) { return r.report; }
std::string render_text(const Result<BasinCommandResult>& r) { return r.report; }
std::string render_text(const Result<SurfaceCommandResult>& r) { return r.report; }

std::string render_json(const Result<WeakCommandResult>& r, JsonMode mode) {
  const std::string option = mode == JsonMode::envelope ? ",\"option\":" + std::to_string(r.value.option) : "";
  return finish(r, option + ",\"grid\":" + spacing_grid(r.value.grid), mode);
}

std::string render_json(const Result<IgmCommandResult>& r, JsonMode mode) {
  const std::string type = mode == JsonMode::envelope ? ",\"type\":" + std::to_string(r.value.type) : "";
  return finish(r, type + ",\"grid\":" + spacing_grid(r.value.grid), mode);
}

std::string render_json(const Result<GridprocCommandResult>& r, JsonMode mode) {
  const std::string option = mode == JsonMode::envelope ? ",\"option\":" + std::to_string(r.value.option) : "";
  return finish(r, option + ",\"grid\":" + axes_grid(r.value.grid), mode);
}

std::string render_json(const Result<TopoCommandResult>& r, JsonMode mode) {
  return finish(r, ",\"cps\":" + cps_json(r.value.cps) + ",\"num_paths\":" + std::to_string(r.value.num_paths), mode);
}

std::string render_json(const Result<BasinCommandResult>& r, JsonMode mode) {
  std::string at = "[";
  for (std::size_t k = 0; k < r.value.attractors.size(); ++k)
    at += std::string(k ? "," : "") + "{\"index\":" + std::to_string(k + 1) + ",\"xyz_bohr\":" +
          vec(r.value.attractors[k]) + ",\"value\":" + num(r.value.attractor_values[k]) + "}";
  return finish(r,
                ",\"function\":" + std::to_string(r.value.function) + ",\"attractors\":" + at + "]" +
                    ",\"grid\":" + axes_grid(r.value.grid),
                mode);
}

std::string render_json(const Result<SurfaceCommandResult>& r, JsonMode mode) {
  return finish(r,
                ",\"num_vertices\":" + std::to_string(r.value.num_vertices) +
                    ",\"num_triangles\":" + std::to_string(r.value.num_triangles) + ",\"area_bohr2\":" +
                    num(r.value.area) + ",\"volume_bohr3\":" + num(r.value.volume),
                mode);
}

std::string render_text(const Result<GeomCommandResult>& r) { return r.report; }
std::string render_text(const Result<ModwfnCommandResult>& r) { return r.report; }
std::string render_text(const Result<ActionSessionResult>& r) { return r.report; }
std::string render_json(const Result<GeomCommandResult>& r, JsonMode mode) { return finish(r, r.value.fields, mode); }
std::string render_json(const Result<ModwfnCommandResult>& r, JsonMode mode) { return finish(r, r.value.fields, mode); }
std::string render_json(const Result<ActionSessionResult>& r, JsonMode) {
  return envelope(r.meta, "{\"session\":" + json_quote(r.value.session) + "}", r.report, r.diagnostics, r.artifacts);
}

std::string render_failure(const ResultMeta& meta, const CommandFailure& f, JsonMode mode) {
  if (mode == JsonMode::legacy)
    return "{\"command\":" + legacy_quote(meta.command) + ",\"error\":" + legacy_quote(f.what()) +
           ",\"report\":" + legacy_quote(f.report) + ",\"files\":" + files_json(f.artifacts, true) + "}\n";
  return envelope(meta, "null", f.report, {{DiagnosticSeverity::error, "run_failed", f.what()}}, f.artifacts);
}

}  // namespace openmtf

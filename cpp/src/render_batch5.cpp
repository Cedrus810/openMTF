// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#include "openmtf/render.hpp"

#include "render_util.hpp"

namespace openmtf {
namespace {
using namespace render_util;

std::string files_json(const std::vector<Artifact>& artifacts) {
  std::string s = "[";
  for (std::size_t i = 0; i < artifacts.size(); ++i) s += (i ? "," : "") + legacy_quote(artifacts[i].name);
  return s + "]";
}
}  // namespace

std::string render_text(const Result<Batch5CommandResult>& r) { return r.report; }

std::string render_json(const Result<Batch5CommandResult>& r, JsonMode mode) {
  if (mode == JsonMode::legacy) {
    if (!r.value.legacy_json.empty()) return r.value.legacy_json;
    if (r.value.legacy_wrapped)
      return "{\"command\":" + legacy_quote(r.meta.command) + ",\"report\":" + legacy_quote(r.report) +
             ",\"files\":" + files_json(r.artifacts) + "," + r.value.result_json.substr(1, r.value.result_json.size() - 2) + "}\n";
    return r.report;
  }
  return envelope(r.meta, r.value.result_json.empty() ? "{}" : r.value.result_json, r.report, r.diagnostics,
                  r.artifacts);
}

}  // namespace openmtf

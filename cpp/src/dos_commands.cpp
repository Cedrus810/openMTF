// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161,
// 082503 (2024). `openmtf dos` (main menu 10): registry arguments -> dos.hpp -> structured result.
#include <sstream>
#include <stdexcept>

#include "command_util.hpp"
#include "openmtf/batch5_commands.hpp"
#include "openmtf/dos.hpp"
#include "openmtf/threads.hpp"
#include "payload_json.hpp"

namespace openmtf {
namespace {

using payload::add;
using render_util::json_quote;

std::optional<double> given(const ArgValues& v, const std::string& name) {
  return v.has(name) ? std::optional<double>(v.real(name)) : std::nullopt;
}

std::vector<std::vector<int>> index_sets(const ArgValues& v, const std::string& name) {
  std::vector<std::vector<int>> out;
  for (const auto& s : v.all(name))
    out.push_back(parse_index_set(s));
  return out;
}

Vec3 point(const ArgValues& v, const std::string& name) {
  Vec3 p{};
  std::istringstream s(v.text(name));
  if (!v.has(name) || !(s >> p[0] >> p[1] >> p[2]))
    throw std::invalid_argument(name + " X Y Z (Bohr) is needed");
  return p;
}

DosOptions options_of(const ArgValues& v) {
  DosOptions o;
  const std::string unit = v.text("--unit"), spin = v.text("--spin"), method = v.text("--method"),
                    shift = v.text("--shift");
  if (!unit.empty())
    o.unit = unit == "ev" ? DosUnit::Ev : DosUnit::Hartree;
  if (!spin.empty())
    o.spin = spin == "alpha" ? DosSpin::Alpha : spin == "beta" ? DosSpin::Beta : DosSpin::Both;
  if (!method.empty())
    o.method = method == "mulliken"    ? DosMethod::Mulliken
               : method == "scpa"      ? DosMethod::Scpa
               : method == "hirshfeld" ? DosMethod::Hirshfeld
                                       : DosMethod::Becke;
  o.broadening = broadening_function_from_string(v.text("--broadening"));
  o.gaussian_weight = v.real("--gaussian-weight");
  o.fwhm = given(v, "--fwhm"), o.scale = given(v, "--scale");
  o.xlow = given(v, "--xlow"), o.xhigh = given(v, "--xhigh");
  if (shift == "homo")
    o.shift_homo = true;
  else {
    size_t used = 0;
    try {
      o.shift = std::stod(shift, &used);
    } catch (const std::exception&) {
      used = 0;
    }
    if (used == 0 || used != shift.size())
      throw std::invalid_argument("--shift needs a number or homo");
  }
  o.npoints = v.integer("--points");
  o.atom_fragments = index_sets(v, "--frag");
  o.basis_fragments = index_sets(v, "--frag-basis");
  o.mo_fragments = index_sets(v, "--frag-mo");
  o.opdos = !v.flag("--no-opdos");
  o.opdos_nearest = v.flag("--opdos-nearest");
  o.degeneracy_ev = given(v, "--degeneracy");
  for (const auto& s : v.all("--set"))
    o.overrides.push_back(dos_override_from_string(s));
  o.fock_file = v.text("--fock-file");
  o.lowdin = v.flag("--lowdin");
  o.nthreads = resolve_nthreads(v.integer("--nthreads"));
  return o;
}

}  // namespace

Result<Batch5CommandResult> run_dos(const std::string& path, const ArgValues& v) {
  Result<Batch5CommandResult> r;
  r.meta = command_util::make_meta("dos", path);
  return command_util::guarded(r, [&] {
    const std::string type = v.text("--type");
    auto artifact = [&](const std::string& option, const std::string& fallback, const std::string& content) {
      const std::string name = v.has(option) ? v.text(option) : fallback;
      r.artifacts.push_back({name, command_util::media_type(name), content});
    };
    auto finish = [&](auto payload) {
      r.value.legacy_json = payload(false) + "}\n";
      r.value.result_json = payload(true) + "}";
    };
    const DosOptions opt = options_of(v);
    DosInput in = read_dos_input(path, opt.spin == DosSpin::Beta);
    const std::string head = "{\"type\":" + json_quote(type);
    if (type == "pes") {
      PesOptions p;
      p.shift = opt.shift, p.fwhm = opt.fwhm, p.npoints = opt.npoints;
      if (opt.xlow)
        p.xlow = *opt.xlow;
      if (opt.xhigh)
        p.xhigh = *opt.xhigh;
      if (opt.scale)
        p.scale = *opt.scale;
      const PesResult d = compute_pes(in, p);
      r.report = d.report;
      artifact("--curve-out", "PES_curve.txt", d.curve_text);
      artifact("--line-out", "PES_line.txt", d.line_text);
      if (v.flag("--levels"))
        artifact("--levels-out", "PESinfo.txt", d.levels_text);
      finish([&](bool strict) {
        std::string s = head + ",\"unit\":\"ev\",\"homo\":" +
                        (strict ? render_util::strict_number(d.homo) : render_util::legacy_number(d.homo));
        add(s, "binding_energy", d.binding_energy, strict), add(s, "strength", d.strength, strict),
            add(s, "fwhm", d.fwhm, strict);
        add(s, "x", d.x, strict), add(s, "y", d.y, strict), add(s, "line_x", d.line_x, strict),
            add(s, "line_y", d.line_y, strict);
        return s;
      });
      return;
    }
    // A Gaussian output holds the chosen spin as its only set of levels.
    DosOptions o = opt;
    if (!in.wfn && (o.spin == DosSpin::Alpha || o.spin == DosSpin::Beta))
      o.spin = DosSpin::Default;
    if (type == "ldos-line") {
      const LdosLineResult d =
          compute_ldos_line(in, point(v, "--from"), point(v, "--to"), v.integer("--line-points"), o);
      r.report = d.report;
      artifact("--curve-out", "LDOS.txt", d.text);
      finish([&](bool strict) {
        std::string s = head + ",\"unit\":" + (d.unit == DosUnit::Ev ? "\"ev\"" : "\"au\"");
        add(s, "x", d.x, strict), add(s, "position", d.position, strict), add(s, "map", d.map, strict);
        return s;
      });
      return;
    }
    const DosResult d = type == "cohp"   ? compute_cohp(in, o)
                        : type == "ldos" ? compute_ldos_point(in, point(v, "--point"), o)
                                         : compute_dos(in, o);
    const std::string name = type == "cohp" ? "COHP" : type == "ldos" ? "LDOS" : "DOS";
    r.report = (v.flag("--levels") ? dos_level_list(d) : "") + d.report;
    artifact("--curve-out", name + "_curve.txt", d.curve_text);
    artifact("--line-out", name + "_line.txt", d.line_text);
    if (v.flag("--levels"))
      artifact("--levels-out", "orginfo.txt", d.levels_text);
    finish([&](bool strict) {
      auto num = [&](double x) { return strict ? render_util::strict_number(x) : render_util::legacy_number(x); };
      std::string s = head + ",\"unit\":" + (d.unit == DosUnit::Ev ? "\"ev\"" : "\"au\"") + ",\"xlow\":" + num(d.xlow) +
                      ",\"xhigh\":" + num(d.xhigh) + ",\"scale\":" + num(d.scale) +
                      ",\"homo\":" + (d.homo ? num(*d.homo) : "null");
      if (type == "dos")
        s += ",\"tdos_center\":" + num(d.tdos_center);
      add(s, "pdos_center", d.pdos_center, strict);
      add(s, "energy", d.energy, strict), add(s, "occ", d.occ, strict), add(s, "strength", d.strength, strict),
          add(s, "fwhm", d.fwhm, strict);
      add(s, "x", d.x, strict), add(s, "tdos", d.tdos, strict), add(s, "pdos", d.pdos, strict),
          add(s, "opdos", d.opdos, strict);
      add(s, "ldos", d.ldos, strict), add(s, "cohp", d.cohp, strict), add(s, "line_x", d.line_x, strict);
      add(s, "line_tdos", d.line_tdos, strict), add(s, "line_pdos", d.line_pdos, strict),
          add(s, "line_opdos", d.line_opdos, strict);
      add(s, "line_ldos", d.line_ldos, strict), add(s, "line_cohp", d.line_cohp, strict);
      add(s, type == "cohp" ? "level_cohp" : "overlap_population", d.overlap_population, strict);
      if (type == "cohp")
        s += ",\"cohp_occupied\":" + num(d.cohp_occupied) + ",\"cohp_unoccupied\":" + num(d.cohp_unoccupied);
      return s;
    });
  });
}

}  // namespace openmtf

// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
// P8-M4 batch 2: charge, orbcomp, bondorder, chgint as structured commands. The computations and the text are the
// ones apps/openmtf/main.cpp produced before the migration (golden outputs: tools/api/golden.py, set m4_b2).
#include "openmtf/population_commands.hpp"

#include <algorithm>
#include <cmath>
#include <cstdarg>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <stdexcept>

#include "openmtf/threads.hpp"
#include "command_util.hpp"

namespace openmtf {
using namespace command_util;
namespace {

std::string strf(const char* fmt, ...) {
  va_list ap;
  va_start(ap, fmt);
  va_list copy;
  va_copy(copy, ap);
  const int n = std::vsnprintf(nullptr, 0, fmt, copy);
  va_end(copy);
  std::string out(static_cast<std::size_t>(n > 0 ? n : 0), '\0');
  std::vsnprintf(out.data(), out.size() + 1, fmt, ap);
  va_end(ap);
  return out;
}

std::vector<double> parse_list(std::string s) {  // "1,2,3" or "1 2 3" (as the CLI's --mk-layers parser)
  for (char& c : s)
    if (c == ',' || c == 'A' || c == 'a') c = ' ';
  std::istringstream ss(s);
  std::vector<double> v;
  for (double x; ss >> x;) v.push_back(x);
  return v;
}

std::optional<Fragment> optional_set(const ArgValues& v, const char* option) {
  if (!v.has(option)) return std::nullopt;
  return v.index_set(option);
}

std::map<std::string, std::string> given_parameters(const ArgValues& v) {
  std::map<std::string, std::string> p;
  for (const auto& o : v.spec().options)
    if (!o.python_name.empty() && (v.has(o.name) || !o.default_value.empty())) p[o.python_name] = v.text(o.name);
  return p;
}

std::string read_text_file(const std::string& path, const std::string& missing_message) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error(missing_message + path);
  std::ostringstream ss;
  ss << in.rdbuf();
  return ss.str();
}

std::string input_stem(const std::string& path) {  // file name up to the first '.' (eoutatommpl/outatommpl)
  std::string stem = path.substr(path.find_last_of('/') == std::string::npos ? 0 : path.find_last_of('/') + 1);
  if (stem.find('.') != std::string::npos) stem.erase(stem.find('.'));
  return stem;
}

}  // namespace

// ---------------------------------------------------------------- charge

ChargeArgs charge_args(const ArgValues& v) {
  ChargeArgs a;
  a.parameters = given_parameters(v);
  a.method = v.integer("--method");
  a.nthreads = resolve_nthreads(v.integer("--nthreads"));
  a.fragment1 = optional_set(v, "--frag1");
  a.atoms = v.index_set("--atoms");
  a.atmrad = v.text("--atmrad");
  if (v.has("--net-charge")) a.net_charge = v.real("--net-charge");
  a.eem_set = v.integer("--eem-set");
  a.qeq_variant = v.integer("--qeq-variant");
  a.eqeq = v.flag("--eqeq");
  a.pbc_grid = v.integer("--pbc-grid");
  a.pbc_spacing = v.real("--pbc-spacing");
  a.esp_type = v.integer("--esp-type");
  a.fit_radii = v.integer("--fit-radii");
  a.mk_density = v.real("--mk-density");
  if (v.has("--mk-layers")) a.mk_layers = parse_list(v.text("--mk-layers"));
  a.chelpg_spacing = v.real("--chelpg-spacing");
  a.chelpg_extension = v.real("--chelpg-extension");
  a.resp_one_stage = v.flag("--resp-one-stage");
  a.resp_grid = v.integer("--resp-grid");
  a.resp_eqv = v.integer("--resp-eqv");
  a.resp_eqv_file = v.text("--resp-eqv-file");
  a.resp_chgcons_file = v.text("--resp-chgcons-file");
  a.cmbis_grid = v.integer("--cmbis-grid");
  a.cmbis_constraint = v.integer("--cmbis-constraint");
  a.cmbis_dblint = v.flag("--cmbis-dblint");
  a.cmbis_plot = v.text("--cmbis-plot");
  a.cmbis_mpl = v.flag("--cmbis-mpl");
  a.chg = v.text("--chg");
  return a;
}

Result<ChargeCommandResult> run_charge(const Wavefunction& w, const ChargeArgs& a) {
  const int method = a.method;
  if (w.cell.dims > 0 && (method == 2 || method == 10 || method == 11 || method == 12 || method == 13 || method == 18))
    throw std::invalid_argument("Error: This method currently does not support periodic wavefunction!");  // population.f90:72
  Result<ChargeCommandResult> result;
  result.meta = make_meta("charge", w, a.parameters);
  result.value.method = method;
  auto add_chg = [&](const Eigen::VectorXd& charge) {
    if (!a.chg.empty()) result.artifacts.push_back({a.chg, "chemical/x-multiwfn-chg", chg_file_text(w, charge)});
  };
  if (method == 18) {
    RespOptions ro;
    ro.points.nthreads = a.nthreads;
    ro.two_stage = !a.resp_one_stage;
    ro.grid_type = a.resp_grid;
    ro.equivalence = a.resp_eqv;
    if (a.fragment1) ro.points.fragment = *a.fragment1;
    ro.points.esp_type = a.esp_type;
    ro.points.radii = a.fit_radii;
    ro.points.mk_density = a.mk_density;
    ro.points.chelpg_spacing = a.chelpg_spacing;
    ro.points.chelpg_extension = a.chelpg_extension;
    ro.points.mk_layers = a.mk_layers;
    if (!a.resp_eqv_file.empty()) {  // one group per line, e.g. 1,3-5 (str2arr syntax)
      std::ifstream in(a.resp_eqv_file);
      if (!in) throw std::runtime_error("cannot open " + a.resp_eqv_file);
      std::string line;
      while (std::getline(in, line))
        if (line.find_first_not_of(" \t\r") != std::string::npos) {
          line.erase(std::remove(line.begin(), line.end(), ' '), line.end());
          ro.equivalence_groups.push_back(parse_index_set(line));
        }
      ro.equivalence = 1;
    }
    if (!a.resp_chgcons_file.empty()) {  // "atoms value" per line, atoms in str2arr syntax
      std::ifstream in(a.resp_chgcons_file);
      if (!in) throw std::runtime_error("cannot open " + a.resp_chgcons_file);
      std::string line;
      while (std::getline(in, line)) {
        while (!line.empty() && (line.back() == ' ' || line.back() == '\r')) line.pop_back();
        if (line.empty()) continue;
        const std::size_t sp = line.rfind(' ');
        if (sp == std::string::npos) throw std::runtime_error("bad charge constraint line: " + line);
        std::string at = line.substr(0, sp);
        at.erase(std::remove(at.begin(), at.end(), ' '), at.end());
        ro.charge_constraints.push_back({parse_index_set(at), std::stod(line.substr(sp + 1))});
      }
    }
    RespResult r = resp_charges(w, ro);
    add_chg(r.charge);
    result.report = r.report;
    result.value.value = std::move(r);
    return result;
  }
  if (method == 12 || method == 13) {
    EspFitOptions eo;
    eo.nthreads = a.nthreads;
    if (a.fragment1) eo.fragment = *a.fragment1;
    eo.atoms = a.atoms;
    eo.esp_type = a.esp_type;
    eo.radii = a.fit_radii;
    eo.mk_density = a.mk_density;
    eo.chelpg_spacing = a.chelpg_spacing;
    eo.chelpg_extension = a.chelpg_extension;
    eo.mk_layers = a.mk_layers;
    EspFitResult r = esp_fit_charges(w, method, eo);
    add_chg(r.charge);
    result.report = r.report;
    result.value.value = std::move(r);
    return result;
  }
  if (method == 21 || method == 22 || method == 23) {
    CmbisOptions co;
    co.nthreads = a.nthreads;
    co.pbc_spacing = a.pbc_spacing;
    co.grid_quality = a.cmbis_grid;
    co.constraint = a.cmbis_constraint;
    co.double_integration = a.cmbis_dblint;
    if (!a.cmbis_plot.empty()) co.plot_input = read_text_file(a.cmbis_plot, "fort.80 file not found: ");
    CmbisResult r = method == 21 ? cmbis(w, co) : (method == 22 ? embis(w, co) : aembis(w, co));
    add_chg(r.charge);  // imode=0: printatmchg prints the raw charges, not normalized
    if (a.cmbis_mpl) {  // eoutatommpl/outatommpl: <name>.<ext>, name = input file name up to the first '.'
      const std::string stem = input_stem(w.source_path);
      result.artifacts.push_back({stem + "." + (method == 21 ? "mbis_mpl" : (method == 22 ? "embis_mpl" : "aembis_mpl")),
                                  "text/plain", r.mpl_file});
      if (r.has_constrained)
        result.artifacts.push_back({stem + "." + (method == 21 ? "cmbis_mpl" : "cembis_mpl"), "text/plain",
                                    r.constrained_mpl_file});
    }
    result.report = r.report + r.plot_output;
    result.value.value = std::move(r);
    return result;
  }
  ChargeOptions opt;
  opt.nthreads = a.nthreads;
  opt.fragment = a.fragment1;
  opt.atmrad_dir = a.atmrad;
  opt.net_charge = a.net_charge;
  opt.eem_parameter_set = a.eem_set;
  opt.qeq_variant = a.qeq_variant;
  opt.pbc_algorithm = a.pbc_grid;
  opt.pbc_spacing = a.pbc_spacing;
  opt.eqeq = a.eqeq;
  ChargeResult r = compute_charges(w, static_cast<ChargeMethod>(method), opt);
  add_chg(chg_charges(r));
  result.report = r.report.empty() ? format_charge_report(w, r) : r.report;
  result.value.value = std::move(r);
  return result;
}

// ---------------------------------------------------------------- orbcomp

OrbcompArgs orbcomp_args(const ArgValues& v) {
  OrbcompArgs a;
  a.parameters = given_parameters(v);
  a.method = v.integer("--method");
  a.nthreads = resolve_nthreads(v.integer("--nthreads"));
  a.orbitals = v.int_list("--orbitals");
  a.loba_threshold = v.real("--loba-threshold");
  a.mloba = v.flag("--mloba");
  a.fragment1 = optional_set(v, "--frag1");
  a.fragment2 = optional_set(v, "--frag2");
  a.atmrad = v.text("--atmrad");
  return a;
}

Result<OrbcompCommandResult> run_orbcomp(const Wavefunction& w, const OrbcompArgs& a) {
  Result<OrbcompCommandResult> result;
  result.meta = make_meta("orbcomp", w, a.parameters);
  result.value.method = a.method;
  if (a.method == 100) {
    LobaOptions lo;
    lo.nthreads = a.nthreads;
    lo.mloba = a.mloba;
    if (a.loba_threshold > 0) lo.threshold_percent = a.loba_threshold;
    lo.fragment = a.fragment1;
    LobaResult r = loba(w, lo);
    result.report = r.report;
    result.value.value = std::move(r);
    return result;
  }
  std::vector<int> selected;
  for (int k : a.orbitals) {
    if (k < 1 || k > w.nmo()) throw std::invalid_argument("orbital index out of range");
    selected.push_back(k - 1);
  }
  OrbCompOptions opt;
  opt.nthreads = a.nthreads;
  opt.method = static_cast<OrbCompMethod>(a.method);
  opt.atmrad_dir = a.atmrad;
  opt.fragment1 = a.fragment1;
  opt.fragment2 = a.fragment2;
  OrbCompResult r = orbital_composition(w, selected, opt);
  result.report = format_orbital_composition(w, r, opt);
  result.value.value = std::move(r);
  return result;
}

// ---------------------------------------------------------------- bondorder

BondorderArgs bondorder_args(const ArgValues& v) {
  BondorderArgs a;
  a.parameters = given_parameters(v);
  a.method = v.integer("--method");
  a.nthreads = resolve_nthreads(v.integer("--nthreads"));
  a.atoms = v.index_set("--atoms");
  if (v.has("--orbital")) a.orbital = v.integer("--orbital");
  a.bod_mode = v.integer("--bod-mode");
  a.bod_file = v.text("--bod-file");
  a.bod_energy = v.integer("--bod-energy");
  a.bod_fock = v.text("--bod-fock");
  a.bod_out = v.text("--bod-out");
  a.ibsi_grid = v.integer("--ibsi-grid");
  a.ibsi_igm = v.integer("--ibsi-igm");
  a.mcbo_type = v.integer("--mcbo-type");
  a.fragment1 = optional_set(v, "--frag1");
  a.fragment2 = optional_set(v, "--frag2");
  if (v.has("--pbc-spacing")) a.pbc_spacing = v.real("--pbc-spacing");
  return a;
}

Result<BondorderCommandResult> run_bondorder(const Wavefunction& w, const BondorderArgs& a) {
  const int method = a.method;
  Result<BondorderCommandResult> result;
  result.meta = make_meta("bondorder", w, a.parameters);
  result.value.method = method;
  if (method == 7 || method == 8) {
    FuzzyBondOptions fo;
    fo.nthreads = a.nthreads;
    if (a.pbc_spacing) fo.pbc_spacing = *a.pbc_spacing;
    fo.fragment1 = a.fragment1;
    fo.fragment2 = a.fragment2;
    FuzzyBondResult r = method == 7 ? fuzzy_bond_order(w, fo) : laplacian_bond_order(w, fo);
    result.report = r.report;
    result.value.value = std::move(r);
    return result;
  }
  if (method == 20) {
    BodOptions bo;
    bo.mode = a.bod_mode;
    bo.file = a.bod_file;
    bo.energy_mode = a.bod_energy;
    bo.fock_file = a.bod_fock;
    bo.output_file = a.bod_out;
    if (a.bod_mode == 1 || a.bod_mode == 2) {
      if (a.atoms.size() != 2) throw std::invalid_argument("BOD modes 1/2 need --atoms i,j");
      bo.center1 = a.atoms[0];
      bo.center2 = a.atoms[1];
    } else if (a.bod_mode == 3) {
      bo.fragment1 = a.fragment1.value_or(Fragment{});
      bo.fragment2 = a.fragment2.value_or(Fragment{});
    }
    BodResult r = bod_nado(w, bo);
    result.report = r.report;
    if (!bo.output_file.empty()) result.artifacts.push_back({bo.output_file, "chemical/x-mwfn", r.mwfn_file});
    result.value.value = std::move(r);
    return result;
  }
  if (method == 10) {
    IbsiOptions io;
    io.nthreads = a.nthreads;
    io.grid = a.ibsi_grid;
    io.igm_type = a.ibsi_igm;
    io.fragment1 = a.fragment1;
    io.fragment2 = a.fragment2;
    io.atoms = a.atoms;
    IbsiResult r = ibsi(w, io);
    result.report = r.report;
    result.value.value = std::move(r);
    return result;
  }
  const Fragment& atoms = a.atoms;
  if (method == 2 || method == 11) {
    if (atoms.empty()) throw std::invalid_argument("this bond-order method requires --atoms");
    if (method == 2) {
      McboOptions mo;
      mo.type = a.mcbo_type;
      const McboResult r = multicenter_bond_order(w, atoms, mo);
      std::string& t = result.report;
      t += strf("The multicenter bond order: %.10f\n", r.mixed);
      t += strf("The normalized multicenter bond order: %.10f\n", r.normalized_mixed);
      if (r.total != r.mixed) {
        t += strf("Alpha: %.7f\nBeta: %.7f\nTotal: %.7f\n", r.alpha, r.beta, r.total);
        t += strf("Normalized total: %.7f\n", r.normalized_total);
      }
      result.value.value = r;
    } else {
      const Av1245Result r = av1245(w, atoms);
      std::string& t = result.report;
      for (std::size_t i = 0; i < r.four_center.size(); ++i)
        t += strf("4-center electron sharing index of %d %d %d %d: %.8f\n", atoms[i], atoms[(i + 1) % atoms.size()],
                  atoms[(i + 3) % atoms.size()], atoms[(i + 4) % atoms.size()], r.four_center[i]);
      t += strf("AV1245 times 1000 for the selected atoms is %.8f\n", r.av1245 * 1000.0);
      t += strf("AVmin times 1000 for the selected atoms is %.6f\n", r.avmin * 1000.0);
      result.value.value = r;
    }
    return result;
  }
  if (method == 5 || method == 6) {
    if (atoms.size() != 2) throw std::invalid_argument("this bond-order method requires --atoms a,b");
    if (method == 5) {
      std::vector<BondOrderOrbitalContribution> rows;
      if (a.orbital > 0) rows.push_back(decompose_mulliken_bond_order(w, atoms[0], atoms[1], a.orbital - 1));
      else
        for (int i = 0; i < w.nmo(); ++i)
          if (w.occ[static_cast<std::size_t>(i)] != 0.0)
            rows.push_back(decompose_mulliken_bond_order(w, atoms[0], atoms[1], i));
      for (const auto& r : rows)
        result.report += strf("Orbital %6d Occ: %10.6f Energy: %12.6f contributes %14.8f\n", r.orbital + 1, r.occupancy,
                              r.energy, r.value);
      result.value.value = std::move(rows);
    } else {
      OrbitalPerturbationResult r = orbital_perturbed_mayer(w, atoms[0], atoms[1]);
      std::string& t = result.report;
      t += strf("Mayer bond order before orbital occupancy-perturbation: %.6f\n", r.before_total);
      for (const auto& p : r.perturbations)
        t += strf("%6d %12.5f %11.5f %12.6f %12.6f\n", p.orbital + 1, p.occupancy, p.energy, p.total, p.variance);
      t += strf("Summing up occupancy perturbation from all orbitals: %.5f\n", r.summed_variance);
      result.value.value = std::move(r);
    }
    return result;
  }
  BondOrderOptions opt;
  opt.fragment1 = a.fragment1;
  opt.fragment2 = a.fragment2;
  BondOrderResult r = bond_order_matrix(w, static_cast<BondOrderMethod>(method), opt);
  result.report = format_bond_order_report(w, r, opt);
  result.value.value = std::move(r);
  return result;
}

// ---------------------------------------------------------------- chgint

ChgintArgs chgint_args(const ArgValues& v) {
  ChgintArgs a;
  a.parameters = given_parameters(v);
  a.fragment1 = v.index_set("--frag1");
  a.fragment2 = v.index_set("--frag2");
  return a;
}

Result<ChargeInteraction> run_chgint(const std::string& chg_path, const ChgintArgs& a) {
  const auto atoms = read_chg_file(chg_path);  // before hashing: a missing file reports "cannot open"
  Result<ChargeInteraction> result;
  result.meta = make_meta("chgint", chg_path, a.parameters, {{"energy", "hartree, kJ/mol, kcal/mol"}});
  result.value = fragment_charge_interaction(atoms, a.fragment1, a.fragment2);
  result.report = result.value.report;
  return result;
}

}  // namespace openmtf

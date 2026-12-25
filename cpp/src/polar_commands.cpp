// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161,
// 082503 (2024). `openmtf polar` (main menu 24): registry arguments -> polar.hpp -> structured result.
#include <cmath>
#include <fstream>
#include <stdexcept>
#include <type_traits>

#include "command_util.hpp"
#include "fortran_fmt.hpp"
#include "fortran_io.hpp"
#include "openmtf/batch5_commands.hpp"
#include "openmtf/io.hpp"
#include "openmtf/polar.hpp"
#include "openmtf/threads.hpp"
#include "payload_json.hpp"

namespace openmtf {
namespace {

using payload::add;
using render_util::json_quote;

std::string num(double x, bool strict) {
  return strict ? render_util::strict_number(x) : render_util::legacy_number(x);
}

template <class T>
std::string nested(const T& t, bool strict) {
  std::string s = "[";
  for (size_t i = 0; i < 3; ++i) {
    if (i)
      s += ",";
    if constexpr (std::is_same_v<std::decay_t<decltype(t.c[i])>, double>)
      s += num(t.c[i], strict);
    else
      s += nested(t.c[i], strict);
  }
  return s + "]";
}

std::vector<double> numbers(const std::string& text, const std::string& option) {
  std::vector<double> v;
  for (auto t : detail::tokens(text)) {
    double x;
    if (!detail::parse_fortran_real(t, x))
      throw std::invalid_argument(option + ": not a number: " + std::string(t));
    v.push_back(x);
  }
  return v;
}

/// Comma-separated frequencies in a.u., or in nm when the text ends with "nm"; empty = static.
std::vector<double> frequencies(const ArgValues& v, size_t n) {
  std::string s = v.text("--freq");
  if (s.empty())
    return std::vector<double>(n, 0.0);
  const auto p = s.find("nm");
  if (p != std::string::npos)
    s.resize(p);
  auto w = numbers(s, "--freq");
  if (w.size() != n)
    throw std::invalid_argument("--freq: " + std::to_string(n) + " frequencies are needed");
  if (p != std::string::npos)
    for (double& x : w)
      x = 1239.842 / 27.2113838 / x;
  return w;
}

std::vector<double> scan(const ArgValues& v, const std::string& option) {
  const auto r = numbers(v.text(option), option);
  if (r.size() != 3)
    throw std::invalid_argument(option + " needs three numbers");
  return r;
}

std::vector<std::vector<double>> frequency_list(const ArgValues& v) {
  std::vector<std::vector<double>> out;
  if (v.has("--freq-file")) {
    std::ifstream f(v.text("--freq-file"));
    if (!f)
      throw std::invalid_argument("cannot open " + v.text("--freq-file"));
    for (std::string s; std::getline(f, s);)
      if (auto w = numbers(s, "--freq-file"); !w.empty())
        out.push_back(w);
    return out;
  }
  const auto a = scan(v, "--scan-w1"), b = scan(v, "--scan-w2");  // begin, end, number of steps
  const int na = static_cast<int>(a[2]), nb = static_cast<int>(b[2]);
  if (na < 1 || nb < 1)
    throw std::invalid_argument("--scan-w1/--scan-w2 need a positive number of steps");
  const double da = (a[1] - a[0]) / na, db = (b[1] - b[0]) / nb;
  for (int i = 0; i <= na; ++i)
    for (int j = 0; j <= nb; ++j)
      out.push_back({a[0] + i * da, b[0] + j * db});
  return out;
}

struct Writer {
  Result<Batch5CommandResult>& r;
  const std::string head;
  void artifact(const std::string& name, const std::string& content) {
    r.artifacts.push_back({name, command_util::media_type(name), content});
  }
  template <class F>
  void finish(F members) {
    r.value.legacy_json = head + members(false) + "}\n";
    r.value.result_json = head + members(true) + "}";
  }
};

void parse(const std::string& path, const ArgValues& v, Writer& w) {
  PolarParseOptions o;
  o.task = v.integer("--task");
  o.unit = v.text("--unit") == "si" ? PolarUnit::Si : v.text("--unit") == "esu" ? PolarUnit::Esu : PolarUnit::Au;
  if (v.has("--frequency")) {
    o.frequency = v.integer("--frequency");
    if (o.frequency < 1)
      throw std::invalid_argument("--frequency starts from 1");
  }
  o.shg = v.flag("--shg");
  if (v.has("--hrs-angle"))
    o.hrs_start = v.real("--hrs-angle");
  const PolarParseResult d = parse_gaussian_polar(path, o);
  for (size_t i = 0; i < d.frequencies.size(); ++i) {
    const double f = d.frequencies[i];
    w.r.report += detail::fmt_I(static_cast<long long>(i) + 1, 8) + "   w=" + detail::fmt_F(f, 12, 6) +
                  (f == 0 ? " (     Static    )" : " (" + detail::fmt_F(1239.842 / (f * 27.2113838), 12, 2) + "nm )") +
                  "\n";
  }
  w.r.report += d.text;
  if (v.flag("--tensors")) {
    w.artifact("alpha.txt", tensor_text(d.alpha));
    if (d.beta)
      w.artifact("beta.txt", tensor_text(*d.beta));
    if (d.gamma)
      w.artifact("gamma.txt", tensor_text(*d.gamma));
  }
  if (!d.hrs_text.empty())
    w.artifact("HRS_angle.txt", d.hrs_text);
  w.finish([&](bool strict) {
    std::string s;
    add(s, "frequencies", d.frequencies, strict);
    if (d.dipole)
      add(s, "dipole", std::vector<double>(d.dipole->begin(), d.dipole->end()), strict);
    s += ",\"alpha\":" + nested(d.alpha, strict);
    if (d.beta)
      s += ",\"beta\":" + nested(*d.beta, strict);
    if (d.gamma)
      s += ",\"gamma\":" + nested(*d.gamma, strict);
    return s;
  });
}

void sos(const std::string& path, const ArgValues& v, Writer& w) {
  const SosData d = read_sos(path);
  const std::string order = v.text("--order");
  const int n = v.has("--states") ? v.integer("--states") : d.nstates();
  w.r.report = sos_state_list(d);
  const bool by_states = v.flag("--scan-states"),
             by_freq = v.has("--freq-file") || v.has("--scan-w1") || v.has("--scan-w2") || v.has("--scan-freq");
  if (by_states + by_freq + v.has("--levels") > 1)
    throw std::invalid_argument("--scan-states, a frequency scan and --levels exclude each other");
  if (v.has("--levels")) {
    const std::string t = v.text("--levels");
    const auto states = parse_index_set(t);
    w.r.report += sos_level_table(d) + sos_level_model(d, states, t.find('-') != std::string::npos);
    w.finish([](bool) { return std::string(); });
    return;
  }
  auto table = [&](const SosScan& s) {
    const std::string tail = by_states ? "_n" : "_w";
    w.artifact(order + tail + ".txt", s.text);
    if (!s.components.empty())
      w.artifact(order + tail + "_comp.txt", s.components);
    if (!s.components1.empty())
      w.artifact(order + "_I" + tail + "_comp.txt", s.components1);
    if (!s.components2.empty())
      w.artifact(order + "_II" + tail + "_comp.txt", s.components2);
    w.r.report += std::string(" Column 1") + (by_states          ? ": number of states"
                                              : order == "alpha" ? ": frequency"
                                              : order == "beta"  ? "-2: w1, w2"
                                                                 : "-3: w1, w2, w3");
    w.r.report += order == "alpha"
                      ? "; then isotropic average, anisotropy (definitions 1 and 2), XX, YY, ZZ, XY, XZ, YZ\n"
                  : order == "beta"
                      ? "; then Beta_X, Beta_Y, Beta_Z, magnitude, projection on the dipole moment, ||, ||(z), _|_(z)\n"
                      : "; then Gamma_X, Gamma_Y, Gamma_Z, magnitude, average (definitions 1 and 2)\n";
    w.finish([&](bool strict) {
      std::string x;
      add(x, "table", Eigen::MatrixXd(s.table.transpose()), strict);  // one list per row of the file
      return x;
    });
  };
  auto tensor = [&](const auto& t, const std::vector<double>& f, const std::string& report) {
    w.r.report += sos_frequency_text(f) + report;
    w.finish([&](bool strict) {
      std::string x;
      add(x, "frequencies", f, strict);
      return x + ",\"" + order + "\":" + nested(t, strict);
    });
  };
  if (by_freq && v.has("--scan-freq") != (order == "alpha"))
    throw std::invalid_argument(
        "--scan-freq is for alpha; beta uses --freq-file or --scan-w1/--scan-w2, gamma --freq-file");
  if (order == "alpha") {
    if (by_freq) {
      const auto s = scan(v, "--scan-freq");
      return table(sos_scan_alpha_frequency(d, s[0], s[1], s[2]));
    }
    const auto f = frequencies(v, 1);
    if (by_states) {
      w.r.report += sos_frequency_text(f);
      return table(sos_scan_alpha_states(d, f[0]));
    }
    const Tensor2 a = sos_alpha(d, f[0], n);
    return tensor(a, f, sos_alpha_report(a));
  }
  if (order == "beta") {
    if (by_freq)
      return table(sos_scan_beta_frequency(d, frequency_list(v)));
    const auto f = frequencies(v, 2);
    if (by_states) {
      w.r.report += sos_frequency_text(f);
      return table(sos_scan_beta_states(d, f[0], f[1]));
    }
    const Tensor3 b = sos_beta(d, f[0], f[1], n);
    return tensor(b, f, sos_beta_report(b, {d.dipole[0](0, 0), d.dipole[1](0, 0), d.dipole[2](0, 0)}));
  }
  if (order == "gamma") {
    if (by_freq) {
      if (!v.has("--freq-file"))
        throw std::invalid_argument("the frequencies of gamma are read from --freq-file");
      return table(sos_scan_gamma_frequency(d, frequency_list(v), n));
    }
    const auto f = frequencies(v, 3);
    const std::array<double, 3> a{f[0], f[1], f[2]};
    if (by_states) {
      w.r.report += sos_frequency_text(f);
      return table(sos_scan_gamma_states(d, a, n, v.integer("--states-step")));
    }
    const Tensor4 g = sos_gamma(d, a, n).total;
    return tensor(g, f, sos_gamma_report(g));
  }
  if (by_states || by_freq)
    throw std::invalid_argument("delta is only available for one set of frequencies");
  const auto f = frequencies(v, 4);
  const Tensor5 t = sos_delta(d, {f[0], f[1], f[2], f[3]}, n);
  tensor(t, f, sos_delta_report(t));
}

int order_of(const ArgValues& v) {
  const std::string o = v.text("--order");
  if (o == "delta")
    throw std::invalid_argument("delta is only available with --type sos");
  return o == "alpha" ? 1 : o == "beta" ? 2 : 3;
}

void vectors(const std::string& path, const ArgValues& v, Writer& w) {
  PolarVectorOptions o;
  if (v.has("--structure"))
    o.sphere_radius = polar_sphere_radius(read_wavefunction(v.text("--structure")));
  if (v.has("--sphere-radius"))
    o.sphere_radius = v.real("--sphere-radius");
  o.npoints = v.integer("--sphere-points");
  o.scale = v.real("--arrow-scale"), o.radius = v.real("--arrow-radius");
  o.vector_scale = v.real("--vector-scale"), o.vector_radius = v.real("--vector-radius");
  o.color = !v.flag("--no-color");
  if (v.has("--longest"))
    o.longest = v.real("--longest");
  const PolarVectorResult d = polar_vectors(path, order_of(v), o);
  w.r.report = d.report;
  w.artifact(v.text("--order") + ".tcl", d.sphere_script);
  w.artifact(v.text("--order") + "_vec.tcl", d.vector_script);
  w.finish([&](bool strict) {
    std::string s;
    add(s, "representation", std::vector<double>(d.representation.begin(), d.representation.end()), strict);
    add(s, "points", Eigen::MatrixXd(d.points.transpose()), strict),
        add(s, "vectors", Eigen::MatrixXd(d.vectors.transpose()), strict);
    return s;
  });
}

void density(const std::string& path, const ArgValues& v, Writer& w, bool inputs) {
  const Wavefunction wfn = read_wavefunction(path);
  const int order = order_of(v), dir = v.text("--direction")[0] - 'x';
  if (inputs) {
    double z = 0;
    for (const auto& a : wfn.atoms)
      z += a.nuclear_charge;
    const bool orbitals = wfn.nmo() > 0;
    const int charge = v.has("--charge") ? v.integer("--charge")
                       : orbitals        ? static_cast<int>(z - wfn.n_electrons())
                                         : 0;
    const int multi = v.has("--multiplicity") ? v.integer("--multiplicity")
                      : orbitals ? static_cast<int>(std::lround(wfn.n_alpha()) - std::lround(wfn.n_beta())) + 1
                                 : 1;
    const auto names = polar_density_names(order, dir);
    const auto text = polar_density_inputs(wfn, order, dir, charge, multi);
    for (size_t i = 0; i < names.size(); ++i)
      w.artifact(names[i] + ".gjf", text[i]);
    w.r.report = " Run these files with Gaussian and use the .wfx files with --type density\n";
    w.finish(
        [&](bool) { return ",\"charge\":" + std::to_string(charge) + ",\"multiplicity\":" + std::to_string(multi); });
    return;
  }
  GridSpec g;
  if (v.has("--grid-n")) {
    const auto n = v.int_list("--grid-n");
    if (n.size() != 3 || n[0] < 2 || n[1] < 2 || n[2] < 2)
      throw std::invalid_argument("--grid-n needs nx,ny,nz");
    g = grid_counts(wfn, n[0], n[1], n[2]);
  } else if (v.has("--grid-spacing")) {
    const double h = v.real("--grid-spacing");
    if (h <= 0)
      throw std::invalid_argument("--grid-spacing must be positive");
    g = grid_spacing(wfn, h, h, h);
  } else {
    g = grid_quality(wfn, v.integer("--grid-quality"));
  }
  const Eigen::VectorXd x = polar_density(v.text("--wfx-dir"), order, dir, v.flag("--contribution"), g,
                                          resolve_nthreads(v.integer("--nthreads")));
  const double integral = x.sum() * (g.dx * g.dy * g.dz);
  w.r.report = grid_setup_text(g) + "\n Integral of grid data:" + detail::fmt_F(integral, 16, 6) + " a.u.\n";
  w.artifact(v.text("--cube-out"), cube_text(wfn, g, x));
  w.finish([&](bool strict) {
    return ",\"n\":[" + std::to_string(g.nx) + "," + std::to_string(g.ny) + "," + std::to_string(g.nz) +
           "],\"integral\":" + num(integral, strict);
  });
}

}  // namespace

Result<Batch5CommandResult> run_polar(const std::string& path, const ArgValues& v) {
  Result<Batch5CommandResult> r;
  r.meta = command_util::make_meta("polar", path);
  return command_util::guarded(r, [&] {
    const std::string type = v.text("--type");
    Writer w{r, "{\"type\":" + json_quote(type)};
    if (type == "parse")
      parse(path, v, w);
    else if (type == "sos")
      sos(path, v, w);
    else if (type == "vectors")
      vectors(path, v, w);
    else
      density(path, v, w, type == "inputs");
  });
}

}  // namespace openmtf

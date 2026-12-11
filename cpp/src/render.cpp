// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
#include "openmtf/render.hpp"

#include <cmath>
#include <cstdio>
#include <sstream>

#include "fortran_fmt.hpp"
#include "render_util.hpp"

namespace openmtf {
namespace {

using namespace render_util;

std::string info_payload(const InfoResult& out, bool strict, bool with_coef) {
  std::string json = "{\"format\":" + json_quote(out.format) + ",\"title\":" + json_quote(out.title) +
                     ",\"kind\":" + std::to_string(out.kind) + ",\"kind_name\":" + json_quote(out.kind_name) +
                     ",\"natoms\":" + std::to_string(out.natoms) + ",\"nprims\":" + std::to_string(out.nprims) +
                     ",\"nmo\":" + std::to_string(out.nmo) + ",\"nbasis\":" + std::to_string(out.nbasis) +
                     ",\"nelec\":" + (strict ? strict_number(out.nelec) : legacy_number(out.nelec)) +
                     ",\"nalpha\":" + (strict ? strict_number(out.nalpha) : legacy_number(out.nalpha)) +
                     ",\"nbeta\":" + (strict ? strict_number(out.nbeta) : legacy_number(out.nbeta)) +
                     ",\"total_energy\":" + (strict ? strict_number(out.total_energy) : legacy_number(out.total_energy)) +
                     ",\"virial_ratio\":" + (strict ? strict_number(out.virial_ratio) : legacy_number(out.virial_ratio)) +
                     ",\"needs_edf\":" + (out.needs_edf ? "true" : "false") +
                     ",\"edf_prims\":" + std::to_string(out.edf_prims) +
                     ",\"edf_source\":" + json_quote(out.edf_source) + ",\"atoms\":[";
  for (std::size_t i = 0; i < out.atoms.size(); ++i) {
    if (i) json += ",";
    const auto& atom = out.atoms[i];
    json += "{\"Z\":" + std::to_string(atom.Z) + ",\"symbol\":" + json_quote(atom.symbol) +
            ",\"charge\":" + (strict ? strict_number(atom.charge) : legacy_number(atom.charge)) +
            ",\"xyz\":" + vec3_json(atom.xyz_bohr, strict) + "}";
  }
  json += "],\"gtf\":[";
  for (std::size_t i = 0; i < out.gtf.size(); ++i) {
    if (i) json += ",";
    json += "[" + std::to_string(out.gtf[i].center) + "," + json_quote(out.gtf[i].type) + "," +
            (strict ? strict_number(out.gtf[i].exponent) : legacy_number(out.gtf[i].exponent)) + "]";
  }
  json += "],\"orbitals\":[";
  for (std::size_t i = 0; i < out.orbitals.size(); ++i) {
    if (i) json += ",";
    json += "[" + (strict ? strict_number(out.orbitals[i].energy) : legacy_number(out.orbitals[i].energy)) + "," +
            (strict ? strict_number(out.orbitals[i].occupation) : legacy_number(out.orbitals[i].occupation)) + "," +
            std::to_string(out.orbitals[i].spin) + "]";
  }
  json += "]";
  if (with_coef) {
    json += ",\"gtf_coef\":[";
    for (Eigen::Index i = 0; i < out.gtf_coef.rows(); ++i) {
      if (i) json += ",";
      json += "[";
      for (Eigen::Index j = 0; j < out.gtf_coef.cols(); ++j) {
        if (j) json += ",";
        json += strict ? strict_number(out.gtf_coef(i, j)) : legacy_number(out.gtf_coef(i, j));
      }
      json += "]";
    }
    json += "]";
  }
  return json + "}";
}

}  // namespace

std::string render_text(const Result<InfoResult>& result) {
  const auto& out = result.value;
  std::string text;
  auto line = [&](const std::string& value) { text += value + "\n"; };
  char buffer[512];
  text += "format: " + out.format + "\ntitle: " + out.title + "\n" + out.kind_name + "\n";
  std::snprintf(buffer, sizeof buffer, "atoms: %d  basis functions: %d  GTFs: %d  orbitals: %d\n", out.natoms,
                out.nbasis, out.nprims, out.nmo);
  text += buffer;
  for (const auto& warning : out.warnings) line("warning: " + warning);
  std::snprintf(buffer, sizeof buffer, "electrons total/alpha/beta: %.4f %.4f %.4f\n", out.nelec, out.nalpha,
                out.nbeta);
  text += buffer;
  std::snprintf(buffer, sizeof buffer, "total energy: %.12f  virial ratio: %.8f\n", out.total_energy,
                out.virial_ratio);
  text += buffer;
  if (out.edf_prims)
    text += "EDF: " + std::to_string(out.edf_prims) + " primitives from " + out.edf_source + "\n";
  else if (out.needs_edf)
    text += "note: ECP atoms present but no EDF was supplied\n";
  for (std::size_t i = 0; i < out.atoms.size(); ++i) {
    const auto& atom = out.atoms[i];
    std::snprintf(buffer, sizeof buffer, "%5zu %-2s Z=%3d q=%6.2f %16.8f %16.8f %16.8f\n", i + 1,
                  atom.symbol.c_str(), atom.Z, atom.charge, atom.xyz_bohr[0], atom.xyz_bohr[1], atom.xyz_bohr[2]);
    text += buffer;
  }
  return text;
}

std::string render_json(const Result<InfoResult>& result, JsonMode mode) {
  const bool with_coef = result.value.with_coef;
  const std::string payload = info_payload(result.value, mode == JsonMode::envelope, with_coef);
  if (mode == JsonMode::legacy) return payload + "\n";
  return envelope(result.meta, payload, render_text(result), result.diagnostics, result.artifacts);
}

std::string render_text(const Result<OrthonormResult>& result) {
  const auto& out = result.value;
  char buffer[1024];
  std::snprintf(buffer, sizeof buffer,
                "nbasis %d  orbitals present %zu (occupied %zu)\nmax |CSC^T - I|: present %.3e  occupied %.3e\n"
                "worst |CSC^T - I| / bound: %.3f at orbitals %d,%d (|dev| %.3e, bound %.3e); occupied %.3f -> %s\n"
                "diag(S) range: %.15f .. %.15f\n",
                out.nbasis, out.n_present, out.n_occupied, out.max_dev_present, out.max_dev_occupied,
                out.max_ratio_present, out.worst_a, out.worst_b, out.dev_at_worst, out.bound_at_worst,
                out.max_ratio_occupied, out.pass ? "PASS" : "FAIL", out.diagS_min, out.diagS_max);
  return buffer;
}

std::string render_json(const Result<OrthonormResult>& result, JsonMode mode) {
  const auto& out = result.value;
  auto num = [&](double value) { return mode == JsonMode::envelope ? strict_number(value) : number(value); };
  const std::string payload = "{\"nbasis\":" + std::to_string(out.nbasis) +
                              ",\"n_present\":" + std::to_string(out.n_present) +
                              ",\"n_occupied\":" + std::to_string(out.n_occupied) +
                              ",\"max_dev_present\":" + num(out.max_dev_present) +
                              ",\"max_dev_occupied\":" + num(out.max_dev_occupied) +
                              ",\"max_ratio_present\":" + num(out.max_ratio_present) +
                              ",\"worst_pair\":[" + std::to_string(out.worst_a) + "," + std::to_string(out.worst_b) + "]" +
                              ",\"dev_at_worst\":" + num(out.dev_at_worst) +
                              ",\"bound_at_worst\":" + num(out.bound_at_worst) +
                              ",\"max_ratio_occupied\":" + num(out.max_ratio_occupied) +
                              ",\"diagS_min\":" + num(out.diagS_min) +
                              ",\"diagS_max\":" + num(out.diagS_max) +
                              ",\"pass\":" + (out.pass ? "true" : "false") + "}";
  if (mode == JsonMode::legacy) return payload + "\n";
  return envelope(result.meta, payload, render_text(result), result.diagnostics, result.artifacts);
}

std::string render_text(const Result<PointResult>& result) {
  const auto& out = result.value;
  std::string text;
  char buffer[512];
  for (std::size_t p = 0; p < out.points.size(); ++p) {
    const auto i = static_cast<Eigen::Index>(p);
    std::snprintf(buffer, sizeof buffer, "point %zu (Bohr): %.10f %.10f %.10f\n", p + 1, out.points[p][0],
                  out.points[p][1], out.points[p][2]);
    text += buffer;
    std::snprintf(buffer, sizeof buffer, "  rho %.10E  alpha %.10E  beta %.10E  spin %.10E\n", out.density.rho(i),
                  out.density.rho_alpha(i), out.density.rho_beta(i),
                  out.density.rho_alpha(i) - out.density.rho_beta(i));
    text += buffer;
    if (out.deriv >= 1) {
      std::snprintf(buffer, sizeof buffer, "  grad %.10E %.10E %.10E\n", out.density.grad(i, 0),
                    out.density.grad(i, 1), out.density.grad(i, 2));
      text += buffer;
    }
    if (out.deriv >= 2) {
      const auto& hessian = out.density.hess[static_cast<std::size_t>(i)];
      std::snprintf(buffer, sizeof buffer, "  laplacian %.10E\n", hessian.trace());
      text += buffer;
      for (int row = 0; row < 3; ++row) {
        std::snprintf(buffer, sizeof buffer, "  hess %.10E %.10E %.10E\n", hessian(row, 0), hessian(row, 1),
                      hessian(row, 2));
        text += buffer;
      }
    }
    for (std::size_t k = 0; k < out.orbitals.size(); ++k) {
      std::snprintf(buffer, sizeof buffer, "  orbital %d: %.10E\n", out.orbitals[k],
                    out.values(i, static_cast<Eigen::Index>(k)));
      text += buffer;
    }
  }
  return text;
}

std::string render_json(const Result<PointResult>& result, JsonMode mode) {
  const auto& out = result.value;
  const bool strict = mode == JsonMode::envelope;
  auto num = [&](double value) { return strict ? strict_number(value) : legacy_number(value); };
  std::string payload = "{\"npoints\":" + std::to_string(out.points.size()) + ",\"points\":[";
  for (std::size_t p = 0; p < out.points.size(); ++p) {
    if (p) payload += ",";
    payload += vec3_json(out.points[p], strict);
  }
  payload += "],\"rho\":" + values_json(out.density.rho, strict) +
             ",\"rho_alpha\":" + values_json(out.density.rho_alpha, strict) +
             ",\"rho_beta\":" + values_json(out.density.rho_beta, strict);
  if (out.deriv >= 1) {
    payload += ",\"grad\":[";
    for (Eigen::Index i = 0; i < out.density.grad.rows(); ++i) {
      if (i) payload += ",";
      payload += "[" + num(out.density.grad(i, 0)) + "," + num(out.density.grad(i, 1)) + "," +
                 num(out.density.grad(i, 2)) + "]";
    }
    payload += "]";
  }
  if (out.deriv >= 2) {
    payload += ",\"hess\":[";
    for (std::size_t p = 0; p < out.density.hess.size(); ++p) {
      if (p) payload += ",";
      payload += "[";
      const auto& hessian = out.density.hess[p];
      for (int row = 0; row < 3; ++row) {
        for (int col = 0; col < 3; ++col) {
          if (row || col) payload += ",";
          payload += num(hessian(row, col));
        }
      }
      payload += "]";
    }
    payload += "]";
  }
  payload += ",\"orbitals\":{";
  for (std::size_t k = 0; k < out.orbitals.size(); ++k) {
    if (k) payload += ",";
    payload += json_quote(std::to_string(out.orbitals[k])) + ":[";
    for (Eigen::Index i = 0; i < out.values.rows(); ++i) {
      if (i) payload += ",";
      payload += num(out.values(i, static_cast<Eigen::Index>(k)));
    }
    payload += "]";
  }
  payload += "},\"orbital_abs_scale\":{";
  for (std::size_t k = 0; k < out.orbitals.size(); ++k) {
    if (k) payload += ",";
    payload += json_quote(std::to_string(out.orbitals[k])) + ":[";
    for (Eigen::Index i = 0; i < out.abs_scale.rows(); ++i) {
      if (i) payload += ",";
      payload += num(out.abs_scale(i, static_cast<Eigen::Index>(k)));
    }
    payload += "]";
  }
  payload += "}}";
  if (mode == JsonMode::legacy) return payload + "\n";
  return envelope(result.meta, payload, render_text(result), result.diagnostics, result.artifacts);
}

std::string render_text(const Result<FuncResult>& result) {
  std::string text;
  char buffer[64];
  for (Eigen::Index i = 0; i < result.value.values.size(); ++i) {
    std::snprintf(buffer, sizeof buffer, "%.17g\n", result.value.values(i));
    text += buffer;
  }
  return text;
}

std::string render_json(const Result<FuncResult>& result, JsonMode mode) {
  const bool strict = mode == JsonMode::envelope;
  const std::string payload = "{\"func\":" + std::to_string(result.value.func) +
                              ",\"values\":" + values_json(result.value.values, strict) + "}";
  if (mode == JsonMode::legacy) return payload + "\n";
  return envelope(result.meta, payload, render_text(result), result.diagnostics, result.artifacts);
}

std::string render_text(const Result<IntegrateCommandResult>& result) {
  const auto& out = result.value;
  std::string text;
  char buffer[512];
  std::snprintf(buffer, sizeof buffer, " Radial points:%5d    Angular points:%5d   Total:%10d per center\n",
                out.radpot, out.sphpot, out.radpot * out.sphpot);
  text += buffer;
  for (std::size_t i = 0; i < out.integral.per_atom.size(); ++i) {
    std::snprintf(buffer, sizeof buffer, " Accumulated value:%20.10f  Current center:%20.10f\n",
                  out.integral.accumulated[i], out.integral.per_atom[i]);
    text += buffer;
  }
  std::snprintf(buffer, sizeof buffer, "\n Final result:%20.10f\n", out.integral.total);
  text += buffer;
  if (out.func == 9 || out.func == 10) {
    const char* name = out.func == 9 ? "ELF" : "LOL";
    std::snprintf(buffer, sizeof buffer, "\n int(%s*r2*%s):%s Bohr\n", name, name,
                  detail::fmt_E(out.integral.elf_sqr_r2, 14, 6).c_str());
    text += buffer;
    std::snprintf(buffer, sizeof buffer, " int(%s*%s):   %s\n", name, name,
                  detail::fmt_E(out.integral.elf_sqr, 14, 6).c_str());
    text += buffer;
    std::snprintf(buffer, sizeof buffer, " Spherically symmetric average %s:%s Bohr\n", name,
                  detail::fmt_F(std::sqrt(out.integral.elf_sqr_r2 / out.integral.elf_sqr), 12, 6).c_str());
    text += buffer;
  }
  return text;
}

std::string render_json(const Result<IntegrateCommandResult>& result, JsonMode mode) {
  const auto& out = result.value;
  const bool strict = mode == JsonMode::envelope;
  auto num = [&](double value) { return strict ? strict_number(value) : legacy_number(value); };
  std::string payload = "{\"func\":" + std::to_string(out.func) + ",\"radpot\":" + std::to_string(out.radpot) +
                        ",\"sphpot\":" + std::to_string(out.sphpot) + ",\"iradcut\":" + std::to_string(out.iradcut) +
                        ",\"npoints\":" + std::to_string(out.npoints) + ",\"total\":" + num(out.integral.total) +
                        ",\"per_atom\":[";
  for (std::size_t i = 0; i < out.integral.per_atom.size(); ++i) {
    if (i) payload += ",";
    payload += num(out.integral.per_atom[i]);
  }
  payload += "],\"accumulated\":[";
  for (std::size_t i = 0; i < out.integral.accumulated.size(); ++i) {
    if (i) payload += ",";
    payload += num(out.integral.accumulated[i]);
  }
  payload += "]";
  if (out.func == 9 || out.func == 10)
    payload += ",\"elf_sqr\":" + num(out.integral.elf_sqr) + ",\"elf_sqr_r2\":" + num(out.integral.elf_sqr_r2);
  payload += "}";
  if (mode == JsonMode::legacy) return payload + "\n";
  return envelope(result.meta, payload, render_text(result), result.diagnostics, result.artifacts);
}

}  // namespace openmtf

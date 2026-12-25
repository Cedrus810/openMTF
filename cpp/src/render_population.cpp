// openMTF — derived from Multiwfn 2026.11.29 (Tian Lu). Cite: J. Comput. Chem. 33, 580 (2012); J. Chem. Phys. 161, 082503 (2024).
// Renderers of charge, orbcomp, bondorder and chgint (P8-M4 batch 2). Legacy JSON reproduces the objects the CLI
// printed before the migration byte for byte: numbers written with %.17g where the CLI used g17() (NaN as "nan"),
// with NaN/Infinity where it used vec_json/mat_json. The envelope uses the same keys with strict numbers (null).
#include "openmtf/render.hpp"

#include <string>

#include "render_util.hpp"

namespace openmtf {
namespace {

using namespace render_util;

struct Num {
  bool strict;
  std::string g(double x) const { return strict ? strict_number(x) : g17(x); }  ///< where the CLI used g17
  std::string v(const Eigen::VectorXd& x) const { return vec_json(x, strict); }
  std::string m(const Eigen::MatrixXd& x) const { return mat_json(x, strict); }
};

template <class T>
std::string finish(const Result<T>& result, const std::string& payload, JsonMode mode) {
  if (mode == JsonMode::legacy) return payload + "\n";
  return envelope(result.meta, payload, result.report, result.diagnostics, result.artifacts);
}

std::string charge_payload(int method, const ChargeResult& r, const Num& n) {
  std::string o = "{\"method\":" + std::to_string(method) +
                  (r.iterations ? ",\"iterations\":" + std::to_string(r.iterations) : "") +
                  ",\"population\":" + n.v(r.population) + ",\"alpha_population\":" + n.v(r.alpha_population) +
                  ",\"beta_population\":" + n.v(r.beta_population) + ",\"spin_population\":" + n.v(r.spin_population) +
                  ",\"charge\":" + n.v(r.charge) +
                  (r.normalized_charge.size() ? ",\"normalized_charge\":" + n.v(r.normalized_charge) : "") +
                  ",\"basis_population\":" + n.v(r.basis_population) +
                  ",\"basis_alpha_population\":" + n.v(r.basis_alpha_population) +
                  ",\"basis_beta_population\":" + n.v(r.basis_beta_population) +
                  ",\"basis_spin_population\":" + n.v(r.basis_spin_population) +
                  ",\"shell_population\":" + n.v(r.shell_population) +
                  ",\"shell_alpha_population\":" + n.v(r.shell_alpha_population) +
                  ",\"shell_beta_population\":" + n.v(r.shell_beta_population) +
                  ",\"shell_spin_population\":" + n.v(r.shell_spin_population) + ",\"gross_atom\":" + n.m(r.gross_atom);
  if (r.fragment_charge) o += ",\"fragment_charge\":" + n.g(*r.fragment_charge);
  if (r.fragment_population) o += ",\"fragment_population\":" + n.g(*r.fragment_population);
  if (r.fragment_spin_population) o += ",\"fragment_spin_population\":" + n.g(*r.fragment_spin_population);
  return o + "}";
}

std::string cmbis_payload(int method, const CmbisResult& r, const Num& n) {
  auto mpl = [&](const MbisMultipoles& m) {
    return "{\"achg\":" + n.m(m.achg) + ",\"adip\":" + n.m(m.adip) + ",\"aquad\":" + n.m(m.aquad) +
           ",\"aquadt\":" + n.m(m.aquadt) + ",\"aoct\":" + n.m(m.aoct) + ",\"aoctt\":" + n.m(m.aoctt) +
           ",\"ahex\":" + n.m(m.ahex) + ",\"ahext\":" + n.m(m.ahext) + ",\"mchg\":" + n.g(m.mchg) +
           ",\"mdip\":" + n.m(m.mdip) + ",\"mquad\":" + n.m(m.mquad) + ",\"mquadt\":" + n.m(m.mquadt) +
           ",\"moct\":" + n.m(m.moct) + ",\"moctt\":" + n.m(m.moctt) + ",\"mhex\":" + n.m(m.mhex) +
           ",\"mhext\":" + n.m(m.mhext) + ",\"tsum1\":" + n.g(m.tsum1) + ",\"tsum2\":" + n.g(m.tsum2) + "}";
  };
  std::string o = "{\"method\":" + std::to_string(method) + ",\"cycles\":" + std::to_string(r.cycles) +
                  ",\"converged\":" + (r.converged ? "true" : "false") + ",\"charge\":" + n.v(r.charge) +
                  ",\"atomic_volume\":" + n.v(r.atomic_volume) + ",\"bond_order\":" + n.m(r.bond_order) +
                  ",\"dsinfo\":" + n.g(r.dsinfo) + ",\"multipoles\":" + mpl(r.mpl);
  if (r.has_dblint)
    o += ",\"dblint\":{\"nelec\":" + n.g(r.dbl_nelec) + ",\"vnn\":" + n.g(r.dbl_vnn) + ",\"vne\":" + n.g(r.dbl_vne) +
         ",\"jee\":" + n.g(r.dbl_jee) + ",\"vaa_total\":" + n.g(r.dbl_vaa_total) + ",\"vaa\":" + n.m(r.dbl_vaa) + "}";
  if (r.has_constrained) {
    Eigen::VectorXd kap(static_cast<Eigen::Index>(r.kappa.size()));
    for (std::size_t k = 0; k < r.kappa.size(); ++k) kap[static_cast<Eigen::Index>(k)] = r.kappa[k];
    o += ",\"constrained\":{\"multipoles\":" + mpl(r.constrained_mpl) + ",\"dsinfo\":" + n.g(r.constrained_dsinfo) +
         ",\"kappa\":" + n.v(kap) + "}";
  }
  return o + "}";
}

std::string fit_payload(int method, const Eigen::VectorXd& charge, std::size_t npoints, double rmse, double rrmse,
                        const Num& n) {
  return "{\"method\":" + std::to_string(method) + ",\"charge\":" + n.v(charge) + ",\"npoints\":" +
         std::to_string(npoints) + ",\"rmse\":" + n.g(rmse) + ",\"rrmse\":" + n.g(rrmse) + "}";
}

}  // namespace

// ---- text: the report assembled by run_*()
std::string render_text(const Result<ChargeCommandResult>& result) { return result.report; }
std::string render_text(const Result<OrbcompCommandResult>& result) { return result.report; }
std::string render_text(const Result<BondorderCommandResult>& result) { return result.report; }
std::string render_text(const Result<ChargeInteraction>& result) { return result.report; }

std::string render_json(const Result<ChargeCommandResult>& result, JsonMode mode) {
  const Num n{mode == JsonMode::envelope};
  const int method = result.value.method;
  std::string payload;
  if (const auto* r = std::get_if<RespResult>(&result.value.value))
    payload = fit_payload(18, r->charge, r->points.size(), r->rmse, r->rrmse, n);
  else if (const auto* r = std::get_if<EspFitResult>(&result.value.value))
    payload = fit_payload(method, r->charge, r->points.size(), r->rmse, r->rrmse, n);
  else if (const auto* r = std::get_if<CmbisResult>(&result.value.value))
    payload = cmbis_payload(method, *r, n);
  else
    payload = charge_payload(method, std::get<ChargeResult>(result.value.value), n);
  return finish(result, payload, mode);
}

std::string render_json(const Result<OrbcompCommandResult>& result, JsonMode mode) {
  const Num n{mode == JsonMode::envelope};
  std::string o;
  if (const auto* r = std::get_if<LobaResult>(&result.value.value)) {
    o = "{\"method\":100,\"oxidation_state\":[";
    for (std::size_t i = 0; i < r->oxidation_state.size(); ++i) o += (i ? "," : "") + std::to_string(r->oxidation_state[i]);
    o += "],\"sum\":" + std::to_string(r->sum) + ",\"atom_composition\":" + n.m(r->atom_composition);
    if (r->fragment_oxidation_state) o += ",\"fragment\":" + std::to_string(*r->fragment_oxidation_state);
    o += "}";
  } else {
    const auto& oc = std::get<OrbCompResult>(result.value.value);
    o = "{\"method\":" + std::to_string(result.value.method) + ",\"orbitals\":[";
    for (std::size_t k = 0; k < oc.orbitals.size(); ++k) {
      const auto& x = oc.orbitals[k];
      if (k) o += ",";
      o += "{\"orbital\":" + std::to_string(x.orbital + 1) + ",\"basis_local\":" + n.v(x.basis_local) +
           ",\"basis_cross\":" + n.v(x.basis_cross) + ",\"basis_total\":" + n.v(x.basis_total) +
           ",\"shell_total\":" + n.v(x.shell_total) + ",\"atom_total\":" + n.v(x.atom_total) +
           ",\"fragment1\":" + n.g(100.0 * (x.fragment1 + x.fragment_internal_cross + x.fragment_external_cross)) +
           ",\"fragment12_total\":" + n.g(100.0 * x.fragment12_total) +
           ",\"delocalization_index\":" + n.g(x.delocalization_index) +
           ",\"sum_before_normalization\":" + n.g(x.sum_before_normalization) + "}";
    }
    o += "]}";
  }
  return finish(result, o, mode);
}

std::string render_json(const Result<BondorderCommandResult>& result, JsonMode mode) {
  const Num n{mode == JsonMode::envelope};
  const int method = result.value.method;
  const auto& v = result.value.value;
  std::string o;
  if (const auto* r = std::get_if<FuzzyBondResult>(&v)) {
    o = "{\"method\":" + std::to_string(method) + ",\"total\":" + n.m(r->total);
    if (r->spin_resolved) o += ",\"alpha\":" + n.m(r->alpha) + ",\"beta\":" + n.m(r->beta);
    if (method == 7) o += ",\"aom_error\":" + n.g(r->aom_error);
    if (r->fragment_total) o += ",\"fragment_total\":" + n.g(*r->fragment_total);
    o += "}";
  } else if (const auto* r = std::get_if<BodResult>(&v)) {
    o = "{\"method\":20,\"eigenvalues\":" + n.v(r->eigenvalues);
    if (r->eigenvalues_beta.size()) o += ",\"eigenvalues_beta\":" + n.v(r->eigenvalues_beta);
    if (r->energy.size()) o += ",\"energy\":" + n.v(r->energy);
    if (r->energy_beta.size()) o += ",\"energy_beta\":" + n.v(r->energy_beta);
    o += "}";
  } else if (const auto* r = std::get_if<IbsiResult>(&v)) {
    o = "{\"method\":10,\"dg_pair\":" + n.m(r->dg_pair) + ",\"ibsi\":" + n.m(r->ibsi) + "}";
  } else if (const auto* r = std::get_if<McboResult>(&v)) {
    o = "{\"method\":2,\"mixed\":" + n.g(r->mixed) + ",\"alpha\":" + n.g(r->alpha) + ",\"beta\":" + n.g(r->beta) +
        ",\"total\":" + n.g(r->total) + ",\"normalized_mixed\":" + n.g(r->normalized_mixed) +
        ",\"normalized_total\":" + n.g(r->normalized_total) + "}";
  } else if (const auto* r = std::get_if<Av1245Result>(&v)) {
    o = "{\"method\":11,\"four_center\":[";
    for (std::size_t i = 0; i < r->four_center.size(); ++i) o += (i ? "," : "") + n.g(r->four_center[i]);
    o += "],\"av1245\":" + n.g(r->av1245) + ",\"avmin\":" + n.g(r->avmin) + ",\"avmin_atoms\":[";
    for (std::size_t i = 0; i < r->avmin_atoms.size(); ++i) o += (i ? "," : "") + std::to_string(r->avmin_atoms[i]);
    o += "]}";
  } else if (const auto* rows = std::get_if<std::vector<BondOrderOrbitalContribution>>(&v)) {
    o = "{\"method\":5,\"contributions\":[";
    for (std::size_t i = 0; i < rows->size(); ++i) {
      const auto& r = (*rows)[i];
      if (i) o += ",";
      o += "{\"orbital\":" + std::to_string(r.orbital + 1) + ",\"occ\":" + n.g(r.occupancy) +
           ",\"energy\":" + n.g(r.energy) + ",\"value\":" + n.g(r.value) + "}";
    }
    o += "]}";
  } else if (const auto* r = std::get_if<OrbitalPerturbationResult>(&v)) {
    o = "{\"method\":6,\"before\":" + n.g(r->before_total) + ",\"perturbations\":[";
    for (std::size_t i = 0; i < r->perturbations.size(); ++i) {
      const auto& p = r->perturbations[i];
      if (i) o += ",";
      o += "{\"orbital\":" + std::to_string(p.orbital + 1) + ",\"occ\":" + n.g(p.occupancy) +
           ",\"energy\":" + n.g(p.energy) + ",\"total\":" + n.g(p.total) + ",\"variance\":" + n.g(p.variance) + "}";
    }
    o += "],\"summed_variance\":" + n.g(r->summed_variance) + "}";
  } else {
    const auto& bo = std::get<BondOrderResult>(v);
    o = "{\"method\":" + std::to_string(method) + ",\"total\":" + n.m(bo.total) + ",\"alpha\":" + n.m(bo.alpha) +
        ",\"beta\":" + n.m(bo.beta) + ",\"valence\":" + n.v(bo.valence) + ",\"free_valence\":" + n.v(bo.free_valence);
    if (bo.fragment_total) o += ",\"fragment_total\":" + n.g(*bo.fragment_total);
    o += "}";
  }
  return finish(result, o, mode);
}

std::string render_json(const Result<ChargeInteraction>& result, JsonMode mode) {
  const Num n{mode == JsonMode::envelope};
  const auto& r = result.value;
  return finish(result, "{\"hartree\":" + n.g(r.hartree) + ",\"kj_mol\":" + n.g(r.kj_mol) + ",\"kcal_mol\":" +
                            n.g(r.kcal_mol) + "}",
                mode);
}

}  // namespace openmtf

#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <fstream>

#include "example_guard.hpp"
#include "openmtf/cmbis.hpp"
#include "openmtf/esp_fit.hpp"
#include "openmtf/fuzzy_bond.hpp"
#include "openmtf/io.hpp"
#include "openmtf/matrix_analysis.hpp"

using namespace openmtf;

namespace {
const char* kBenzene = OPENMTF_EXAMPLES_DIR "/benzene.fch";
const char* kO2 = OPENMTF_EXAMPLES_DIR "/O2.fch";
const char* kH2O2 = OPENMTF_EXAMPLES_DIR "/H2O2.fch";

}  // namespace

TEST_CASE("Mulliken and Lowdin populations match Multiwfn benzene reference", "[matrix]") {
  require_examples();
  const auto w = read_wavefunction(kBenzene);
  const auto m = compute_charges(w, ChargeMethod::Mulliken);
  REQUIRE(m.population.size() == 12);
  CHECK(std::abs(m.population.sum() - 42.0) < 1e-7);
  CHECK(std::abs(m.basis_population[0] - 1.991881018869768) < 1e-12);
  CHECK(std::abs(m.charge[0] + 0.1286354359860873) < 1e-12);
  CHECK(std::abs(m.gross_atom(0, 1) - 0.5524760057325009) < 1e-12);

  const auto l = compute_charges(w, ChargeMethod::Lowdin);
  CHECK(std::abs(l.population.sum() - 42.0) < 1e-7);
  CHECK(std::abs(l.charge[0] + 0.15238188933123986) < 1e-12);
  CHECK(std::abs(l.basis_population[0] - 1.97791) < 1e-5);
}

TEST_CASE("modified Mulliken populations conserve electrons", "[matrix]") {
  require_examples();
  const auto w = read_wavefunction(kBenzene);
  for (auto method : {ChargeMethod::Scpa, ChargeMethod::StoutPolitzer, ChargeMethod::Bickelhaupt}) {
    const auto r = compute_charges(w, method);
    CHECK(std::abs(r.population.sum() - 42.0) < 1e-7);
    CHECK(std::abs(r.charge.sum()) < 1e-7);
  }
  const auto sp = compute_charges(w, ChargeMethod::StoutPolitzer);
  CHECK(std::abs(sp.charge[0] + 0.4482030240048305) < 1e-12);
}

TEST_CASE("open-shell Mulliken populations separate alpha and beta", "[matrix]") {
  require_examples();
  const auto w = read_wavefunction(kO2);
  const auto r = compute_charges(w, ChargeMethod::Mulliken);
  CHECK(r.open_shell);
  CHECK(std::abs(r.alpha_population[0] - 4.5) < 1e-7);
  CHECK(std::abs(r.beta_population[0] - 3.5) < 1e-7);
  CHECK(std::abs(r.spin_population[0] - 1.0) < 1e-7);
  CHECK(std::abs(r.basis_spin_population[2] - 0.38374) < 1e-5);
}

TEST_CASE("Mayer Wiberg and Mulliken bond orders match benzene reference", "[matrix]") {
  require_examples();
  const auto w = read_wavefunction(kBenzene);
  const auto mayer = bond_order_matrix(w, BondOrderMethod::Mayer);
  CHECK(std::abs(mayer.total(0, 1) - 1.4526810551094183) < 1e-12);
  CHECK(std::abs(mayer.total(0, 6) - 0.9294903081807149) < 1e-12);
  CHECK(std::abs(mayer.valence[0] - 3.9404223209507077) < 1e-12);
  CHECK((mayer.total - mayer.total.transpose()).cwiseAbs().maxCoeff() == 0.0);

  const auto wiberg = bond_order_matrix(w, BondOrderMethod::Wiberg);
  CHECK(std::abs(wiberg.total(0, 1) - 1.504991725043225) < 1e-12);
  CHECK(std::abs(wiberg.total(0, 6) - 0.901934895986418) < 1e-12);

  const auto mulliken = bond_order_matrix(w, BondOrderMethod::Mulliken);
  CHECK(std::abs(mulliken.total(0, 1) - 1.1049520114650018) < 1e-12);
  CHECK(std::abs(mulliken.total(0, 6) - 0.7148420594903745) < 1e-12);
}

TEST_CASE("multicenter AV1245 perturbation and decomposition match benzene", "[matrix]") {
  require_examples();
  const auto w = read_wavefunction(kBenzene);
  const auto mc = multicenter_bond_order(w, {1, 2, 3, 4, 5, 6});
  CHECK(std::abs(mc.mixed - 0.086280424176844631) < 1e-12);
  CHECK(std::abs(mc.normalized_mixed - 0.66474035587287839) < 1e-12);

  const auto av = av1245(w, {1, 2, 3, 4, 5, 6});
  CHECK(std::abs(av.av1245 - 0.016544733658066829) < 1e-10);
  CHECK(std::abs(av.avmin - 0.016544733583472308) < 1e-10);

  const auto pert = orbital_perturbed_mayer(w, 1, 2);
  CHECK(std::abs(pert.before_total - 1.4526810551094183) < 1e-12);
  REQUIRE(pert.perturbations.size() == 21);
  CHECK(std::abs(pert.perturbations[0].variance - 0.10660015179719617) < 1e-12);

  double sum = 0.0;
  for (int i = 0; i < w.nmo(); ++i)
    if (w.occ[static_cast<size_t>(i)] != 0.0)
      sum += decompose_mulliken_bond_order(w, 1, 2, i).value;
  CHECK(std::abs(sum - 1.1049520114650018) < 1e-12);
}

TEST_CASE("AV1245 preserves duplicate positional permutations", "[matrix]") {
  require_examples();
  const auto w = read_wavefunction(kH2O2);
  const auto av = av1245(w, {1, 2, 3, 4});
  CHECK(std::abs(av.av1245 - 0.00029414980954725567) < 1e-12);
  CHECK(std::abs(av.avmin - 0.00012311892418709032) < 1e-12);
  const auto mc = multicenter_bond_order(w, {1, 2, 4, 1}, {2});
  CHECK(std::abs(mc.mixed - 0.0013955420847222575) < 1e-15);
}

TEST_CASE("orbital composition and fragment modes are normalized", "[matrix]") {
  require_examples();
  const auto w = read_wavefunction(kBenzene);
  for (auto method : {OrbCompMethod::Mulliken, OrbCompMethod::StoutPolitzer, OrbCompMethod::Scpa}) {
    OrbCompOptions opt;
    opt.method = method;
    const auto r = orbital_composition(w, {20}, opt);
    REQUIRE(r.orbitals.size() == 1);
    CHECK(std::abs(r.orbitals[0].atom_total.sum() - 100.0) < 1e-6);
  }
  OrbCompOptions frag;
  frag.method = OrbCompMethod::FragmentMulliken;
  frag.fragment1 = Fragment{1, 2};
  frag.fragment2 = Fragment{3, 4, 5, 6};
  const auto r = orbital_composition(w, {}, frag);
  CHECK(r.orbitals.size() == static_cast<size_t>(w.nmo()));
  CHECK(std::abs(r.orbitals[20].fragment12_total) >= 0.0);
}

TEST_CASE("matrix analyses reject missing basis and invalid fragments", "[matrix]") {
  require_examples();
  const auto w = read_wavefunction(OPENMTF_EXAMPLES_DIR "/acetic_acid.wfn");
  CHECK_THROWS_AS(compute_charges(w, ChargeMethod::Mulliken), std::invalid_argument);
  CHECK_THROWS_AS(bond_order_matrix(w, BondOrderMethod::Mayer), std::invalid_argument);
  const auto b = read_wavefunction(kBenzene);
  ChargeOptions opt;
  opt.fragment = Fragment{13};
  CHECK_THROWS_AS(compute_charges(b, ChargeMethod::Mulliken, opt), std::invalid_argument);
}

TEST_CASE("grid charge methods match Multiwfn benzene references", "[matrix][grid]") {
  require_examples();
  const auto w = read_wavefunction(kBenzene);
  const auto check = [&](ChargeMethod method, const std::vector<double>& ref, double tol) {
    const auto r = compute_charges(w, method);
    REQUIRE(r.charge.size() == static_cast<Eigen::Index>(ref.size()));
    for (size_t i = 0; i < ref.size(); ++i)
      CHECK(std::abs(r.charge[static_cast<Eigen::Index>(i)] - ref[i]) < tol);
  };
  check(ChargeMethod::Hirshfeld,
        {-0.04352306, -0.04346160, -0.04346160, -0.04352306, -0.04346160, -0.04346160, 0.04346116, 0.04347224,
         0.04347224, 0.04346116, 0.04347224, 0.04347224},
        1e-8);
  check(ChargeMethod::Vdd,
        {-0.06084058, -0.06175355, -0.06175355, -0.06084058, -0.06175355, -0.06175355, 0.05733550, 0.05970820,
         0.05970820, 0.05733550, 0.05970820, 0.05970820},
        1e-8);
  {
    // Menu 10 = Becke charge with atomic dipole moment correction: "Becke charge of atom" lines are the uncorrected
    // charges; "Final atomic charges" are the ADC-corrected, normalized ones (2026-12-04 probe, becke/stdout.txt).
    const auto r = compute_charges(w, ChargeMethod::Becke);
    const std::vector<double> raw{-0.21199620, -0.21200156, -0.21200156, -0.21199620, -0.21200156, -0.21200156,
                                  0.21200280,  0.21200279,  0.21200279,  0.21200280,  0.21200279,  0.21200279};
    const std::vector<double> fin{-0.04127382, -0.04127833, -0.04127833, -0.04127382, -0.04127833, -0.04127833,
                                  0.04127892,  0.04127579,  0.04127579,  0.04127892,  0.04127579,  0.04127579};
    for (size_t i = 0; i < raw.size(); ++i) {
      CHECK(std::abs(r.uncorrected_charge[static_cast<Eigen::Index>(i)] - raw[i]) < 1e-8);
      CHECK(std::abs(r.normalized_charge[static_cast<Eigen::Index>(i)] - fin[i]) < 1e-8);
      CHECK(std::abs(chg_charges(r)[static_cast<Eigen::Index>(i)] - fin[i]) < 1e-8);
    }
  }
  check(ChargeMethod::Adch,
        {-0.126483, -0.126330, -0.126330, -0.126483, -0.126330, -0.126330, 0.126362, 0.126370, 0.126370, 0.126362,
         0.126370, 0.126370},
        1e-6);
  check(ChargeMethod::Cm5,
        {-0.097209, -0.097147, -0.097147, -0.097209, -0.097147, -0.097147, 0.097147, 0.097158, 0.097158, 0.097147,
         0.097158, 0.097158},
        1e-6);
  check(ChargeMethod::Mbis,
        {-0.12248600, -0.12245877, -0.12245877, -0.12248600, -0.12245877, -0.12245877, 0.12238021, 0.12233478,
         0.12233478, 0.12238021, 0.12233478, 0.12233478},
        1e-8);
}

TEST_CASE("grid-method fragment values use the final charges as the original prints them", "[matrix][grid]") {
  require_examples();
  // spacecharge (population.f90:1301): sum(charge(frag1)) and sum(a(frag1)%charge) - sum(charge(frag1)) after
  // normalization. Original 2026.11.29, acetic_acid.wfn (experiments/2026-12-04_P3_acceptance/frag_*/ref.out).
  const auto w = read_wavefunction(OPENMTF_EXAMPLES_DIR "/acetic_acid.wfn");
  ChargeOptions o;
  o.fragment = Fragment{1};
  auto r = compute_charges(w, ChargeMethod::Vdd, o);
  CHECK(std::abs(*r.fragment_charge - (-0.21322504)) < 1e-8);
  CHECK(std::abs(*r.fragment_population - 8.21322504) < 1e-8);
  o.fragment = Fragment{3, 4, 5};
  r = compute_charges(w, ChargeMethod::Becke, o);
  CHECK(std::abs(*r.fragment_charge - (-0.17733070)) < 1e-8);
  CHECK(std::abs(*r.fragment_population - 20.17733070) < 1e-8);
  r = compute_charges(w, ChargeMethod::Mbis, o);  // MBIS(20): raw charges, not normalized
  CHECK(std::abs(*r.fragment_charge - (-0.33713026)) < 1e-8);
  CHECK(std::abs(*r.fragment_population - 20.33713026) < 1e-8);
}

TEST_CASE("Hirshfeld-I charges and grid orbital compositions match Multiwfn benzene", "[matrix][grid]") {
  require_examples();
  // References: original Multiwfn 2026.11.29, nt=1, atmrad copied from examples (2026-12-03 probes:
  // experiments/2026-12-03_P3R_probe/hirshfeldI and experiments/2026-12-03_P3_M2_orbcomp on local scratch).
  const auto w = read_wavefunction(kBenzene);
  ChargeOptions co;
  co.atmrad_dir = OPENMTF_EXAMPLES_DIR "/atmrad";
  const auto r = compute_charges(w, ChargeMethod::HirshfeldI, co);
  CHECK(r.iterations == 11);
  CHECK(std::abs(r.charge.sum() - (-0.00049726)) < 1e-8);
  const std::vector<double> ref{-0.09770289, -0.09748731, -0.09748731, -0.09770289, -0.09748731, -0.09748731,
                                0.09758055,  0.09754848,  0.09754848,  0.09758055,  0.09754848,  0.09754848};
  for (size_t i = 0; i < ref.size(); ++i)
    CHECK(std::abs(r.normalized_charge[static_cast<Eigen::Index>(i)] - ref[i]) < 1e-8);

  const auto comp = [&](OrbCompMethod m, double sum_ref, std::vector<double> atoms) {
    OrbCompOptions o;
    o.method = m;
    o.atmrad_dir = OPENMTF_EXAMPLES_DIR "/atmrad";
    const auto c = orbital_composition(w, {20}, o).orbitals.at(0);
    CHECK(std::abs(c.sum_before_normalization - sum_ref) < 1e-6);
    for (size_t i = 0; i < atoms.size(); ++i)
      CHECK(std::abs(c.atom_total[static_cast<Eigen::Index>(i)] - atoms[i]) < 1e-3);
  };
  comp(OrbCompMethod::Hirshfeld, 99.997024,
       {4.109, 21.338, 21.338, 4.109, 21.338, 21.338, 0.155, 1.530, 1.530, 0.155, 1.530, 1.530});
  comp(OrbCompMethod::Becke, 99.999199,
       {2.530, 23.346, 23.346, 2.530, 23.346, 23.346, 0.007, 0.385, 0.385, 0.007, 0.385, 0.385});
  comp(OrbCompMethod::HirshfeldI, 99.997469,
       {4.259, 21.440, 21.440, 4.259, 21.440, 21.440, 0.135, 1.363, 1.363, 0.135, 1.363, 1.363});
}

TEST_CASE("cMBIS EMBIS AEMBIS match Multiwfn small molecules", "[matrix][grid][cmbis]") {
  require_examples();
  // References: original Multiwfn 2026.11.29, nt=1, default answers (2026-12-03/04 runs in
  // experiments/2026-12-03_P3_M2_cmbis: H2_dbl.out, e_H2O_c0.out, a_H2O.out). Tolerance: 1 unit of the printed digit.
  const auto close = [](double a, double b, double unit) { return std::abs(a - b) <= unit * (1 + 1e-9); };
  {
    const auto w = read_wavefunction(OPENMTF_EXAMPLES_DIR "/H2.fch");
    CmbisOptions o;
    o.double_integration = true;
    const auto r = cmbis(w, o);
    CHECK(r.converged);
    CHECK(close(r.charge[0], 0.00000057, 1e-8));
    CHECK(close(r.charge[1], 0.00000057, 1e-8));
    CHECK(close(r.atomic_volume[0], 5.004915, 1e-6));
    CHECK(close(r.dsinfo, 0.09031722, 1e-8));
    REQUIRE(r.has_dblint);
    CHECK(close(r.dbl_nelec, 1.99999886, 1e-8));
    CHECK(close(r.dbl_vne, -3.64154356, 1e-8));
    CHECK(close(r.dbl_jee, 1.31533941, 1e-8));
  }
  const auto w = read_wavefunction(OPENMTF_EXAMPLES_DIR "/H2O.fch");
  {
    const auto r = embis(w);
    CHECK(r.converged);
    CHECK(r.cycles == 17);
    const double q[3] = {-0.76655333, 0.38321397, 0.38321397};
    for (int i = 0; i < 3; ++i)
      CHECK(close(r.charge[i], q[i], 1e-8));
    CHECK(close(r.atomic_volume[0], 25.706451, 1e-6));
    CHECK(close(r.dsinfo, 0.06127686, 1e-8));
    const auto c = compute_charges(w, ChargeMethod::Embis);
    for (int i = 0; i < 3; ++i)
      CHECK(close(c.charge[i], q[i], 1e-8));
  }
  {
    const auto r = aembis(w);
    CHECK(r.converged);
    CHECK(r.cycles == 315);
    const double q[3] = {0.09765044, -0.04888792, -0.04888792};
    for (int i = 0; i < 3; ++i)
      CHECK(close(r.charge[i], q[i], 1e-8));
    CHECK(close(r.atomic_volume[0], 20.293122, 1e-6));
    CHECK(close(r.dsinfo, 0.04260899, 1e-8));
    CHECK(close(r.shell_alpha[0][0][0], 311.685361, 1e-6));
    CHECK(close(r.shell_alpha[1][0][5], 0.978341, 1e-6));  // H2 shell 1, (2,3)
    CHECK(close(r.shell_beta_rot[1][0][0], -0.596778, 1e-6));
    CHECK(close(r.shell_beta_rot[1][0][2], -0.022771, 1e-6));
    CHECK(close(r.shell_beta_rot[0][1][1], -0.084029, 1e-6));
    const auto c = compute_charges(w, ChargeMethod::Aembis);
    for (int i = 0; i < 3; ++i)
      CHECK(close(c.charge[i], q[i], 1e-8));
  }
}

TEST_CASE("FBO LBO IBSI match Multiwfn H2O and O2", "[matrix][grid][fuzzybond]") {
  require_examples();
  // References: original Multiwfn 2026.11.29, nt=1 (2026-12-04, experiments/2026-12-04_P3_M2_bondorder H2O/O2).
  const auto close = [](double a, double b, double unit) { return std::abs(a - b) <= unit * (1 + 1e-9); };
  const auto h2o = read_wavefunction(OPENMTF_EXAMPLES_DIR "/H2O.fch");
  const auto f = fuzzy_bond_order(h2o);
  CHECK(close(f.total(0, 1), 0.95978017, 1e-8));
  CHECK(close(f.total(0, 2), 0.95978017, 1e-8));
  CHECK(close(f.aom_error, 0.00001059, 1e-8));
  const auto l = laplacian_bond_order(h2o);
  CHECK(close(l.total(0, 1), 0.638425, 1e-6));
  const auto b = ibsi(h2o);
  CHECK(close(b.dg_pair(0, 1), 0.40373, 1e-5));
  CHECK(close(b.ibsi(0, 1), 0.76459, 1e-5));
  CHECK(close(b.ibsi(1, 2), 0.06680, 1e-5));
  const auto o2 = read_wavefunction(OPENMTF_EXAMPLES_DIR "/O2.fch");
  const auto fo = fuzzy_bond_order(o2);
  REQUIRE(fo.spin_resolved);
  CHECK(close(fo.alpha(0, 1), 0.920256, 1e-6));
  CHECK(close(fo.beta(0, 1), 1.557759, 1e-6));
}

TEST_CASE("EEM QEq EQEq Gasteiger match Multiwfn", "[matrix][empirical]") {
  require_examples();
  // References: original Multiwfn 2026.11.29 (2026-12-04, experiments/2026-12-04_P3_M4_empirical).
  const auto close = [](double a, double b, double unit) { return std::abs(a - b) <= unit * (1 + 1e-9); };
  const auto h2o = read_wavefunction(OPENMTF_EXAMPLES_DIR "/H2O.fch");
  const auto eem = compute_charges(h2o, ChargeMethod::Eem);
  CHECK(close(eem.charge[0], -0.6411864563, 1e-10));
  CHECK(close(eem.charge[1], 0.3205932281, 1e-10));
  CHECK(close(eem.chi_eq, 2.484433, 1e-6));
  const auto qeq = compute_charges(h2o, ChargeMethod::Qeq);
  CHECK(qeq.iterations == 9);
  CHECK(close(qeq.charge[0], -0.70235502, 1e-8));
  CHECK(close(qeq.chi_eq, 6.831348, 1e-6));
  ChargeOptions eo;
  eo.eqeq = true;
  const auto eq = compute_charges(h2o, ChargeMethod::Qeq, eo);
  CHECK(close(eq.charge[0], -0.35771873, 1e-8));
  CHECK(close(eq.chi_eq, 6.384457, 1e-6));
  const auto gas = compute_charges(h2o, ChargeMethod::Gasteiger);
  CHECK(gas.iterations == 10);
  CHECK(close(gas.charge[0], -0.41146057, 1e-8));
  const auto ura = read_wavefunction(OPENMTF_EXAMPLES_DIR "/uracil.wfn");
  const auto gu = compute_charges(ura, ChargeMethod::Gasteiger);  // includes sp2 N ("na") parameters
  CHECK(gu.iterations == 11);
  CHECK(close(gu.charge[0], 0.30855482, 1e-8));
  CHECK(close(gu.charge[6], -0.25347317, 1e-8));
}

TEST_CASE("CHELPG MK RESP match Multiwfn", "[matrix][espfit]") {
  require_examples();
  // References: original Multiwfn 2026.11.29 (2026-12-04, experiments/2026-12-04_P3_M3_espfit and _resp).
  const auto close = [](double a, double b, double unit) { return std::abs(a - b) <= unit * (1 + 1e-9); };
  const auto h2o = read_wavefunction(OPENMTF_EXAMPLES_DIR "/H2O.fch");
  const auto c = esp_fit_charges(h2o, 12);
  CHECK(c.points.size() == 3964);
  CHECK(close(c.charge[0], -0.7290097443, 1e-10));
  const auto m = esp_fit_charges(h2o, 13);
  CHECK(close(m.charge[0], -0.7250899363, 1e-10));
  CHECK(close(m.rmse, 0.002613, 1e-6));
  CHECK(close(m.rrmse, 0.124572, 1e-6));
  const auto eth = read_wavefunction(OPENMTF_EXAMPLES_DIR "/ethane.wfn");
  const auto r = resp_charges(eth);
  CHECK(r.points.size() == 5912);
  CHECK(close(r.charge[0], -0.0521757040, 1e-10));
  CHECK(close(r.charge[4], -0.0521757040, 1e-10));
}

TEST_CASE("LOBA mLOBA and charge interaction match Multiwfn", "[matrix][loba]") {
  require_examples();
  // References: original Multiwfn 2026.11.29 (2026-12-04, experiments/2026-12-04_P3_M4_loba, _chgint).
  const auto w = read_wavefunction(OPENMTF_EXAMPLES_DIR "/CH3CONH2.fch");
  const auto l = loba(w);
  CHECK(l.oxidation_state == std::vector<int>{4, 1, 1, 1, 4, 0, 3, 1, 1});
  CHECK(l.sum == 16);
  LobaOptions m;
  m.mloba = true;
  const auto r = loba(w, m);
  CHECK(r.sum == 0);
  CHECK(r.oxidation_state[5] == -4);
  CHECK(r.oxidation_state[6] == -3);
  const std::vector<ChgAtom> at{{"O", 8, {0, 0, 0}, -0.8}, {"H", 1, {0, 0, 1.8}, 0.4}, {"H", 1, {0, 1.8, 0}, 0.4}};
  const auto e = fragment_charge_interaction(at, {1}, {2, 3});
  CHECK(std::abs(e.hartree - static_cast<float>(-0.8 * 0.4 / 1.8 + -0.8 * 0.4 / 1.8)) < 1e-7);
}

TEST_CASE("AOM export and BOD NAdO match Multiwfn", "[matrix][bod]") {
  require_examples();
  // References: original Multiwfn 2026.11.29 (2026-12-04, experiments/2026-12-04_P3_M4_bod/H2O).
  const auto close = [](double a, double b, double unit) { return std::abs(a - b) <= unit * (1 + 1e-9); };
  const auto w = read_wavefunction(OPENMTF_EXAMPLES_DIR "/H2O.fch");
  const auto a = atomic_overlap_matrices(w);
  REQUIRE(a.aom.size() == 3);
  CHECK(close(a.aom[0](0, 0), 0.99999744, 1e-8));
  CHECK(close(a.aom[0](3, 1), 0.13417124, 1e-8));
  const std::string fn = std::string(OPENMTF_TEST_TMPDIR) + "/AOM_h2o.txt";
  {
    std::ofstream out(fn);
    out << a.file_text;
  }
  BodOptions bo;
  bo.file = fn;
  bo.center1 = 1;
  bo.center2 = 2;
  const auto b = bod_nado(w, bo);
  const double ev[5] = {0.82970, 0.07309, 0.04428, 0.01271, 0.00000};
  for (int i = 0; i < 5; ++i)
    CHECK(close(b.eigenvalues[i], ev[i], 1e-5));
  CHECK(close(b.eigenvalues.sum(), 0.95978, 1e-5));

  bo.energy_mode = 1;
  bo.output_file = "";
  const auto with_energy = bod_nado(w, bo);
  REQUIRE(with_energy.energy.size() == b.eigenvalues.size());
  CHECK(with_energy.energy.cwiseAbs().maxCoeff() > 1e-6);
  CHECK(!with_energy.mwfn_file.empty());
  const std::string nado_path = std::string(OPENMTF_TEST_TMPDIR) + "/NAdOs_h2o.mwfn";
  {
    std::ofstream out(nado_path);
    out << with_energy.mwfn_file;
  }
  const auto reloaded = read_wavefunction(nado_path);
  CHECK(reloaded.nmo() == w.nmo());
  CHECK(std::abs(reloaded.n_electrons() - with_energy.eigenvalues.sum()) < 1e-6);
  CHECK((reloaded.basis_coef.row(0) - with_energy.nado_coef.row(0)).norm() < 1e-8);
}
